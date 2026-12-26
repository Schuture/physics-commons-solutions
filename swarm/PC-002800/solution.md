# PC-002800: Scalable Joint Inference, De-biased Network Projection, and Waveform-Systematic Mitigation for Overlapping 3G CBC Foregrounds and Cosmological SGWBs

**Verdict:** `partial` (explicitly scoped; see §7)  
**Network:** CE-H (40 km, Hanford) + CE-L (40 km, Livingston) + ET-10 triangle (ET1, ET2, ET3, Virgo site) using official Bilby noise curves `CE_asd.txt` and `ET_D_asd.txt` (SHA-256 recorded in §8).  
**Compute:** 1 CPU core (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1`), peak RAM ~0.59 GB at $N=128$, zero cluster/GPU usage, NumPy/SciPy/Matplotlib only.

---

## 1. Executive Summary & What Is New vs. Prior Work

Third-generation (3G) detector networks (Einstein Telescope and Cosmic Explorer) will detect $10^5$–$10^6$ compact binary coalescences (CBCs) per year with overlapping time-frequency tracks, creating both parameter-estimation (PE) biases and an astrophysical foreground masking faint cosmological stochastic gravitational-wave backgrounds (SGWBs). Prior published work through December 2026 splits this problem across separate silos:

| Paper | What it does | What remains open |
|---|---|---|
| Sharma & Harms (2020), [arXiv:2006.16116](https://arxiv.org/abs/2006.16116) | Single-event, **single-detector** projection $P_i = I - \Gamma_i^{\alpha\beta}\lvert\partial_\alpha \hat h_i\rangle\langle\partial_\beta \hat h_i\rvert$ for BBH subtraction residuals (no cross-detector network projection) | No overlapping multi-event cluster coupling, no cross-detector trace-bias correction, no BNS or waveform-systematic mitigation |
| Zhong et al. (2024), [arXiv:2406.10757](https://arxiv.org/abs/2406.10757); Zhong et al. (2025), *PRL* 135, 111401 ([arXiv:2501.17717](https://arxiv.org/abs/2501.17717)) | Time-frequency notching of resolved BBHs + factorized hierarchical inference of resolved BNS + BNS foreground + CGWB ($5\sigma$ at $\Omega_{\rm ref} \ge 2.7\times 10^{-12}/\sqrt{T_{\rm obs}/\mathrm{yr}}$; 10-day demo) | Notes possible double-counting of resolved BNS (Sec. IV); no overlapping joint PE (uses mock Newtonian redshift likelihoods), no waveform systematics, ignores NSBH and PSD errors |
| Belgacem et al. (2024), [arXiv:2411.04029](https://arxiv.org/abs/2411.04029) | First-principles astrophysical confusion noise from single-event subtraction residuals optimally filtered for cosmological searches | Does not treat jointly overlapping multi-event projection, trace debiasing, or waveform-systematic leakage |
| Hu (2025), [arXiv:2507.05209](https://arxiv.org/abs/2507.05209) | Iterative hierarchical subtraction using neural density estimators (NDEs) + likelihood resampling for overlapping BBH pairs | No SGWB recovery, foreground covariance propagation, BNS clusters, or waveform systematics |
| Baka et al. (2025), *PRD* 112, 082001 ([arXiv:2507.10304](https://arxiv.org/abs/2507.10304)) | Relative-binning joint PE (JPE) + posterior-reweighting overlap-bias diagnostic for BBH **pairs** (~11 days/pair on 16 CPU cores at avg SNR 53; $N(N+1)/2$ inner products) | Does not treat $N\ge 3$ clusters, BNS overlaps, waveform systematics, or SGWB recovery |
| Clarke, Biscoveanu & Haster (2026), [arXiv:2609.15931](https://arxiv.org/abs/2609.15931) | Extends Templated Background Search (TBS) to non-overlapping CE (40+20 km) BBHs (3000 × 32 s, $\xi=0.05$); shows low-$f$ ($<20$ Hz) waveform systematics cause false CGWB detections ($\ln\mathcal{B}=6.5$ for XPHM/Pv2 at $f_{\min}=10$ Hz) | No overlapping signals, no BNS/NSBH, and cutting $f_{\min}$ to 20 Hz costs $\sim 8\times$ observation time (dropping top 10% $\mathcal{D}=\mathcal{M}\rho^2$ still leaves diverging bias) |
| Kuwahara et al. (2026), [arXiv:2512.10648](https://arxiv.org/abs/2512.10648); Yamamoto (2026), [arXiv:2601.18378](https://arxiv.org/abs/2601.18378); Zhong & Mandic (2026), [arXiv:2509.15014](https://arxiv.org/abs/2509.15014) | Anisotropic shot-noise check (too faint for ET+CE); DECIGO single-event Cutler–Harms projection; BNS shot-noise notching | None jointly treats overlapping 3G CBC inference + network projection debiasing + waveform-systematic subspace projection + non-double-counted SGWB recovery |

**Main contributions of this work (J-GNP-QML & J-GNP-QML-Ext):**

1. **Exact Cross-Detector Projected REML / Quadratic ML Estimator (`J-GNP-QML`, §2–§3):** We formulate the overlapping-CBC-marginalized cosmological SGWB search as a block-sparse **connected-component cluster Gauss-Newton/Levenberg-Marquardt (LM)** joint fit followed by **joint network orthogonal projection** $P_\perp = I - J G^+ J^T$ and a **cross-detector-only** (inter-site baseline) Restricted Maximum Likelihood (REML) score estimator. We derive exact, $O(N)$-cluster-computable (zero $M\times M$ matrices) expressions for:
   - the coherent **noise-projection trace bias** $-\mathrm{tr}_{\mathbb{R}}(P_\parallel W^{(b)}) = -\mathrm{tr}(G^+ J^T W^{(b)} J)$,
   - the exact **mode-coupling / signal-attenuation matrix** $M_{bb'} = \mathrm{tr}_{\mathbb{R}}(P_\perp W^{(b)} P_\perp \Sigma_{,b'})$, and
   - the exact **weak- and finite-$\Omega$ score covariance** $F^{\rm cross}_{bb'} = \frac{1}{2}\mathrm{tr}_{\mathbb{R}}(P_\perp W^{(b)} P_\perp C_{\rm tot} P_\perp W^{(b')} P_\perp C_{\rm tot})$,
   verified to **$2.9\times 10^{-15}$–$4.6\times 10^{-14}$** against explicit dense $480\times 480$ real matrix algebra and to $1.3\%$ against 2000-draw MC even at $\Omega=10^{-8}$.
2. **Quantification of the Un-debiased Network-Projection Bias at 1 Year (§4.3):** Evaluating actual 5-detector network Jacobians over a cosmological BBH+BNS population shows that **omitting the trace-bias correction in joint network projection produces a systematic negative bias of**
   - **`-4.96e-13` (`-5.71σ`)** for $10^5$ BBH + $3\times 10^5$ BNS yr$^{-1}$ (standard tangent projection; **`-8.88e-13`, `-10.21σ`** with extended basis on $\rho>40$ events), and
   - **`-1.37e-12` (`-15.75σ`)** for $10^5$ BBH + $10^6$ BNS yr$^{-1}$ (`-1.91e-12`, `-22.02σ` extended),
   exceeding the entire $5\sigma$ 1-year flat-SGWB threshold ($4.35\times 10^{-13}$ for CE-40+CE-40+ET-10). Exact C-REML debiasing removes this bias completely with only **`+0.053%` (`+0.084%` extended)** variance inflation at $10^5$ BBH + $3\times 10^5$ BNS yr$^{-1}$ (versus $\times 2.15$ in $\sigma$, i.e. $4.6\times$ observation time, for cutting $f_{\min}$ to 20 Hz).
3. **Extended-Subspace Projection (`J-GNP-QML-Ext`) for Waveform Systematics (§5):** Augmenting $J_a$ on loud events with blind low-rank error modes preserves low-frequency SGWB sensitivity with $0.7$–$5.0\%$ obs-time penalty:
   - Missing higher modes `(3,3)+(2,1)` in overlapping BBHs: bias drops from **`+5.30σ` to `+0.007σ`** (`796×`) via blind linearized `(3,3)+(2,1)` modes (`+0.7%` obs time), whereas dominant-mode Chebyshev splines alone fail (`+5.00σ`) and $f\ge 20$ Hz still leaves `+4.26σ` at $4.61\times$ obs time.
   - Missing 3PN/3.5PN + 5PN tidal deformability ($\tilde\Lambda=500$, `pn_rec=5`): bias drops from **`+75.18σ` to `+0.32σ` (Cheb-12, `+1.3%` obs time) and `+0.028σ` (Cheb-16, `2,732×`, `+1.6%` obs time)** — nonlinearly capturing large $\Delta\Psi$ where linearized PN modes alone fail (`+58.7σ`). Isolated **pure BNS tidal-only** ($\tilde\Lambda=500, 1500$, `pn_rec=7`) drops **`680–860×`** with blind `{i v^{k-5} h_0}` modes (`+0.0003σ` / `+0.003σ` extrapolated to 1 yr at $7.4\times 10^5$ BNS yr$^{-1}$).
   - Extreme missing spin-orbit + low-$f$ precession beating ($\mathcal{D}\sim 3\text{--}6\times 10^4$): Cheb-16 reduces slow beating ($f_p=1.5$) from **`+323.4σ` to `+1.68σ`** (`193×`, `+1.7%` obs time), while rapid beating ($f_p=4.0, 7.0$) drops **`31–40×`** to **`+7.10σ` / `+8.88σ`** with low-$f$ Cheb-20 (`+5.0%` obs time) — honestly demonstrating the limit of moderate-order blind splines for fast oscillatory precession residuals.
4. **Zero-Double-Counting Unresolved-BNS + CGWB Separation (§6):** Because `J-GNP-QML` subtracts and projects out all resolved BNSs ($\rho > 12$), the post-projection cross-correlation contains *only* the unresolved subthreshold BNS population ($\Omega_{\rm BNS,unres}(25\text{ Hz}) = 2.87\times 10^{-11}$, $5.1\times$ below total $1.47\times 10^{-10}$). In a 10-day joint 4D grid inference at the exact astrophysically degenerate spectral index $\alpha = 2/3$ ($\Omega_{\rm ref}=1.5\times 10^{-11}$), `J-GNP-QML` recovers **`1.51 ± 0.11 × 10^{-11}`** ($\alpha=0.676\pm 0.152$, $\ln\mathcal{B}=177.2$, within 8% of ideal no-foreground `1.50 ± 0.10 × 10^{-11}`), vs. leaving resolved BNS in the spectrum (`1.12 ± 0.29 × 10^{-11}`, $\ln\mathcal{B}=9.5$, $2.7\times$ wider) or SGWB-only ($\ln\mathcal{B}=-1.73$).
5. **Scaling & Convergence (§7):** Sparse connected-component clustering yields empirical scaling $t \propto N^{0.89}$ (vs. dense $N^{1.30}$ and rising toward $O(N^2\text{--}N^3)$; $4.1\times$ faster and $4.3\times$ lower RAM at $N=64$, $2.74$ s / $585$ MB at $N=128$ on 1 core), while adaptive relative binning cuts a 512 s BNS from `128,512` to `139` bins (**`924×` compression, `146×` speedup**, $|\Delta\ln\mathcal{L}|=0.0086$).

---

## 2. Exact Mathematical Derivation

### 2.1 Whitened Frequency-Domain Data Model & Normalization
For a $D$-channel detector network ($D=5$: CE-H, CE-L, ET1, ET2, ET3) on positive frequency bins $f_k = f_{\min} + k\Delta f$ ($\Delta f = 1/T$), define the whitened complex strain
$$y_I(f_k) = \sqrt{\frac{4\Delta f}{S_I(f_k)}}\,\tilde d_I(f_k).$$
Under one-sided PSD convention $\mathbb{E}[\lvert\tilde n_I(f_k)\rvert^2] = S_I(f_k)/(2\Delta f)$, each real and imaginary part of whitened stationary Gaussian noise satisfies $n_{I,k,\mathrm{Re}}, n_{I,k,\mathrm{Im}} \stackrel{\mathrm{iid}}{\sim} \mathcal{N}(0, 1)$, so the real inner product
$$\langle a \mid b \rangle = \mathrm{Re}\sum_{I,k} a_I^*(f_k)\,b_I(f_k) = \sum_{I=1}^D 4\Delta f\,\mathrm{Re}\sum_k \frac{\tilde a_I^*(f_k)\tilde b_I(f_k)}{S_I(f_k)}$$
coincides identically with the Euclidean dot product on $\mathbb{R}^{2DN_f}$.

For an isotropic, unpolarized SGWB $\Omega_{\rm gw}(f) = \sum_{b=1}^{N_b} \Omega_b \phi_b(f)$, the cross-spectral strain density is $S_{IJ}^{\rm gw}(f) = \gamma_{IJ}(f)\,\kappa_0(f)\,\Omega_{\rm gw}(f)$ with $\kappa_0(f) = \frac{3 H_0^2}{10\pi^2 f^3}$ and overlap reduction function (ORF) $\gamma_{IJ}(f)$ normalized so $\gamma_{II}(0)=1$ for a $90^\circ$ L-shaped interferometer, $\gamma_{II}(0)=\sin^2 60^\circ = 3/4$ for a $60^\circ$ ET channel, and $\gamma_{\mathrm{ET1,ET2}}(0)=-3/8$. Defining
$$\rho_{IJ}(f_k) \equiv \frac{\gamma_{IJ}(f_k)\,\kappa_0(f_k)}{\sqrt{S_I(f_k) S_J(f_k)}},$$
we have $\mathbb{E}[y_{I,k,\mathrm{Re}} y_{J,k,\mathrm{Re}}] = \mathbb{E}[y_{I,k,\mathrm{Im}} y_{J,k,\mathrm{Im}}] = \delta_{IJ} + \rho_{IJ}(f_k)\Omega_{\rm gw}(f_k)$. Thus in $\mathbb{R}^{2DN_f}$, the covariance is $C(\boldsymbol{\Omega}) = I + \sum_b \Omega_b \Sigma_{,b}$, where $\Sigma_{,b}$ contains **all** pairs $(I,J)$ (including auto-power $I=J$ and colocated ET1–ET2/1–3/2–3 GW correlations).

To stay immune to auto-PSD mismodeling and colocated ET instrumental noise correlations, we construct the symmetric quadratic filter matrix $W^{(b)}$ from **inter-site baselines only** ($\mathcal{B} = \{\text{CE-H–CE-L},\,\text{CE-H–ET}k,\,\text{CE-L–ET}k\}$):
$$(W^{(b)} a)_I(f_k) = \sum_{J:\,(I,J)\in\mathcal{B}} \rho_{IJ}(f_k)\,\phi_b(f_k)\,a_J(f_k), \qquad W^{(b)}_{II} = 0.$$

### 2.2 Joint-Cluster Residual & Exact C-REML / QML Identities
Given data $\mathbf{y} = \mathbf{n} + \mathbf{g}(\boldsymbol{\Omega}) + \mathbf{u} + \sum_{a=1}^N [\mathbf{h}_a(\boldsymbol{\theta}_a) + \Delta\mathbf{h}_a]$ (resolved templates $\mathbf{h}_a$, waveform errors $\Delta\mathbf{h}_a$, unresolved foreground $\mathbf{u}$), we partition signals into connected overlap clusters via union-find on normalized overlap $\lvert\langle h_a \mid h_b\rangle\rvert / (\lVert h_a\rVert\lVert h_b\rVert) > \epsilon_{\rm ov}$. Within each cluster $c$, block-coupled Levenberg-Marquardt solves the joint normal equations $J_c^T(\mathbf{y}_c - \sum_{a\in c}\mathbf{h}_a(\hat{\boldsymbol{\theta}}_a)) = 0$.

Linearizing around $\boldsymbol{\theta}_0$ ($\delta\boldsymbol{\theta} = G^+ J^T(\mathbf{n}+\mathbf{g}+\mathbf{u}+\Delta\mathbf{h}) + O(\rho^{-2})$, $G = J^T J$), the projected residual $\mathbf{r} = P_\perp \mathbf{y}$ with $P_\perp = I - P_\parallel$, $P_\parallel = J G^+ J^T$ satisfies
$$\mathbf{r} = P_\perp(\mathbf{n} + \mathbf{g} + \mathbf{u}) + P_\perp \Delta\mathbf{h} - \tfrac{1}{2} P_\perp \mathbf{H}[\delta\boldsymbol{\theta},\delta\boldsymbol{\theta}] + O(\rho^{-3}).$$
Note that Laplace-marginalizing $\mathcal{L}(\mathbf{y}\mid\boldsymbol{\theta},\boldsymbol{\Omega})$ over $\boldsymbol{\theta}$ under a flat prior yields the Restricted Maximum Likelihood (REML) log-likelihood $\ln\mathcal{L}_{\rm REML} = -\frac{1}{2}\mathbf{r}^T C^{-1}\mathbf{r} - \frac{1}{2}\ln\det C - \frac{1}{2}\ln\det(J^T C^{-1} J)$, whose score at $C=I$ with $\Sigma_{,b}\to W^{(b)}$ is
$$s_b = \tfrac{1}{2}\mathbf{r}^T W^{(b)} \mathbf{r} - \tfrac{1}{2}\mathrm{tr}_{\mathbb{R}}(P_\perp W^{(b)}) = \tfrac{1}{2}\mathbf{r}^T W^{(b)} \mathbf{r} + \tfrac{1}{2}\mathrm{tr}_{\mathbb{R}}(P_\parallel W^{(b)}),$$
since $\mathrm{tr}_{\mathbb{R}}(W^{(b)}) = 0$ identically! **Because $P_\parallel$ couples distinct detectors coherently along each binary's sky location, $\mathbb{E}[\mathbf{r}^T W^{(b)}\mathbf{r}]\big|_{\boldsymbol{\Omega}=0} = -\mathrm{tr}_{\mathbb{R}}(P_\parallel W^{(b)}) \neq 0$:** joint network subtraction/projection produces a coherent *negative* noise-correlation bias even for pure uncorrelated Gaussian noise and zero waveform error.

Using $P_\perp = I - J G^+ J^T$ and cyclicity of trace, every quantity reduces to small $P_c \times P_c$ traces summed over disjoint clusters $c$ (never forming a $2DN_f \times 2DN_f$ matrix):
$$\begin{aligned}
b_b^{\rm noise} &= -\mathrm{tr}_{\mathbb{R}}(P_\parallel W^{(b)}) = -\sum_c \mathrm{tr}\!\left(G_c^+ H_c^{(b)}\right), \qquad H_c^{(b)} = J_c^T W^{(b)} J_c, \\
M_{bb'} &= \mathrm{tr}_{\mathbb{R}}(P_\perp W^{(b)} P_\perp \Sigma_{,b'}) = \mathrm{tr}_{\mathbb{R}}(W^{(b)}\Sigma_{,b'}) - 2\sum_c \mathrm{tr}\!\left(G_c^+ J_c^T W^{(b)}\Sigma_{,b'} J_c\right) + \sum_c \mathrm{tr}\!\left(G_c^+ H_c^{(b)} G_c^+ K_c^{(b')}\right), \\
F_{bb'}^{\rm cross} &= \tfrac{1}{2}\left[\mathrm{tr}_{\mathbb{R}}(W^{(b)} W^{(b')}) - 2\sum_c \mathrm{tr}\!\left(G_c^+ J_c^T W^{(b)} W^{(b')} J_c\right) + \sum_c \mathrm{tr}\!\left(G_c^+ H_c^{(b)} G_c^+ H_c^{(b')}\right)\right],
\end{aligned}$$
where $K_c^{(b')} = J_c^T \Sigma_{,b'} J_c$, $\mathrm{tr}_{\mathbb{R}}(W^{(b)}\Sigma_{,b'}) = 2\sum_k (\sum_{I,J} \rho_{IJ}^w \rho_{JI}^{\rm full}) \phi_b \phi_{b'}$ (factor 2 for Re+Im), and the unbiased deconvolved bandpower estimator is
$$\hat{\boldsymbol{\Omega}} = M^{-1}\!\left(\mathbf{q}_{\rm raw} - \mathbf{b}^{\rm noise} - \mathbf{b}^{\rm unres}\right), \qquad \mathrm{Cov}(\hat{\boldsymbol{\Omega}}) = M^{-1}\,(4 F^{\rm cross})\,M^{-T}.$$
*(Factor-of-2 check: for $P_\perp=I$, 2 detectors, flat band, $M_{00}=4\sum_k \rho_{12}^2$, $F_{00}^{\rm cross}=2\sum_k \rho_{12}^2$, giving $\mathrm{Var}(\hat\Omega_0) = 1/(2\sum_k \rho_{12}^2)$, matching [arXiv:2501.17717](https://arxiv.org/abs/2501.17717) Eq. S1 exactly.)*

**Comparison to single-detector projection (`sdet_proj`):** Applying $P_{c,I} = I - J_{c,I}(J_{c,I}^T J_{c,I})^+ J_{c,I}^T$ independently in each detector (generalizing [arXiv:2006.16116](https://arxiv.org/abs/2006.16116) to clusters with SVD regularization) sets $b_b^{\rm noise} = 0$ identically (since $Q_I$ is detector-diagonal while $W^{(b)}$ is off-diagonal), but requires SVD truncation for single-detector degeneracies and removes $\sim 2.8\times$ more DOF for standard 9D templates ($50$ vs $18$ for a BBH pair) and **`3.91×` more DOF** for extended BNS templates (`90` vs `23`), increasing signal attenuation $M$ loss by $1.46\times$.

### 2.3 Extended-Subspace Projection (`J-GNP-QML-Ext`) for Waveform Systematics
Standard tangent projection kills $\delta\theta$ errors but leaves the orthogonal waveform error $P_\perp \Delta\mathbf{h}_a$ intact, leaking coherently into cross-correlations. Augmenting high-SNR/flagged binaries with a blind low-rank error basis $U_a$, $J_a^{\rm ext} = [J_a, U_a]$, yields $P_\perp^{\rm ext} = I - J^{\rm ext}(J^{\rm ext\,T}J^{\rm ext})^+ J^{\rm ext\,T}$ while the exact same C-REML formulas automatically debias and propagate variance:
1. **Model-agnostic log-$f$ Chebyshev amp+phase modes:** $\{T_m(x)\mathbf{h}_a,\, i T_m(x)\mathbf{h}_a\}_{m=1}^r$ on $x \in [-1,1]$ spanning $\ln f$ (global or smoothly windowed to $[f_{\min}, 25\text{ Hz}]$). Because both $T_m\mathbf{h}_a$ and $iT_m\mathbf{h}_a$ are included, they capture *nonlinear* phase errors ($\cos\Delta\Psi-1$ and $\sin\Delta\Psi$) without knowing the mismatch model.
2. **Blind harmonic & PN/tidal modes:** Detector-frame $(3,3)+(2,1)$ polarization templates $\{F_I^{+,\times} \tilde h_{lm},\,i F_I^{+,\times} \tilde h_{lm}\}$ (8 columns/BBH) and high-order PN/tidal phase directions $\{i v^{k-5}\mathbf{h}_a\}_{k\in\{6,7,10\}}$ (3 columns/event), evaluated blindly at $\hat{\boldsymbol{\theta}}_a$.

---

## 3. Exact Mathematical & Numerical Verification (Exp 0)

- **Network ORFs vs. direct 3D sky+polarization Gauss-Legendre quadrature** ($80\times 160$ grid, $f\in[0.001,500]$ Hz):
  - `CE-H–CE-L`: $\gamma(0)=-0.89067$, $\gamma(25)=-0.65995$, $\gamma(64)=-0.00374$, $\gamma(100)=+0.06978$, max $\lvert\text{ana}-\text{quad}\rvert = 1.12\times 10^{-14}$ (exact textbook H1–L1 anti-aligned ORF!).
  - `ET1–ET2`: $\gamma(0)=-0.37500$ (exact $-3/8$), max err $2.16\times 10^{-15}$.
  - `CE-H–CE-H`: $\gamma(0)=1.00000$ ($2.33\times 10^{-15}$); `ET1–ET1`: $\gamma(0)=0.75000$ ($4.77\times 10^{-15}$).
  - `CE-H–ET1`: $\gamma(0)=+0.16814$ ($3.94\times 10^{-15}$); `CE-L–ET1`: $\gamma(0)=-0.30804$ ($1.55\times 10^{-15}$).
- **Ideal 1-yr flat-SGWB sensitivity ($f\in[5,256]$ Hz):** CE-H–CE-L alone: $\sigma_{\rm 1yr}=8.78\times 10^{-14}$ ($5\sigma = 4.39\times 10^{-13}$); all 7 inter-site CE+ET baselines: $\sigma_{\rm 1yr}=8.69\times 10^{-14}$ ($5\sigma = 4.35\times 10^{-13}$; $\sigma_{\rm 128s}=4.32\times 10^{-11}$, $\sigma_{\rm 1d}=1.66\times 10^{-12}$).
- **Jacobian analytic vs. central FD** (all 9 params, `bbh`): max rel err $2.18\times 10^{-6}$ (`eta`); `ln_dL` $1.48\times 10^{-10}$, `tc` $1.94\times 10^{-7}$, `phi_c` $1.93\times 10^{-9}$, `ln_Mc` $3.13\times 10^{-8}$.
- **Cluster-trace formulas vs. explicit dense $480\times 480$ real matrix algebra** (2 overlapping BBHs, 2 bands, $D=5, N_f=48$):
  - `J-GNP-QML`: `q_raw` $2.87\times 10^{-15}$, `trace_bias` $2.52\times 10^{-14}$, `M` $3.58\times 10^{-14}$, `F_cross` $4.65\times 10^{-14}$.
  - `sdet_proj`: $\max\lvert b^{\rm noise}_{\rm sdet}\rvert = 0.0$, `q_raw` $1.82\times 10^{-16}$, `M` $3.48\times 10^{-16}$, `F_cross` $3.48\times 10^{-16}$.
  - **10D aligned-spin ($\chi_{\rm eff}$) post-edit check** (`extra_checks.py`): `dof_removed = 10.000000000`, `trace_bias` $2.11\times 10^{-12}$, `M00` $3.75\times 10^{-11}$, `F00` $6.09\times 10^{-11}$.
- **2000-draw MC covariance check (including strong SGWB):** At $\Omega=0$, `emp_std / exact_std = [1.020, 0.977]`; at $\Omega=10^{-10}$, `[1.011, 1.009]`; at $\Omega=10^{-8}$ (where weak-SGWB formula underpredicts band 0 by **`6.18×`**!), the exact finite-$\Omega$ formula matches MC to **`[1.013, 0.982]`** (`mean_z = [+1.26, -1.53]`).
- **Relative binning (512 s BNS, `128,512` full bins, 1 core):**

| RB tol | RB bins | Compression | $\lvert\ln\mathcal{L}_{\rm RB}-\ln\mathcal{L}_{\rm full}\rvert$ | $t_{\rm RB}$ [ms] | Speedup vs full (71.2 ms) |
|---:|---:|---:|---:|---:|---:|
| 0.500 | 26 | 4,943× | 2.066 | 0.41 | 174× |
| 0.100 | 31 | 4,146× | 0.454 | 0.41 | 174× |
| 0.020 | 69 | 1,862× | 0.064 | 0.44 | 163× |
| 0.005 | 139 | 925× | 0.0086 | 0.49 | 146× |
| 0.001 | 315 | 408× | 0.0015 | 0.59 | 120× |

---

## 4. Overlapping 3G BBH+BNS Recovery, Trace Bias & PSD Immunity (Exp 1)

Fiducial mock stream (`T=128 s`, `f=[5,256] Hz`, `N_f=32,128` bins, 6 overlapping signals: BBH1/2 at $\Delta t_c=0.03$ s [SNRs `241.6, 178.5`, overlap `6.54%`], BBH3/BNS1 at $\Delta t_c=0.04$ s [`176.0, 46.6`], BNS2/3 at $\Delta t_c=0.35$ s [`43.4, 46.8`]). Waveforms are 3.5PN TaylorF2 (BNS, ISCO-tapered) and smooth Ajith+2008-like IMR amplitude + 3.5PN/linear-ringdown phase (BBH), parameterized in 9D `theta = [ln_Mc, eta, ln_dL, cos_iota, tc, phi_c, psi, ra, sin_dec]`.

### 4.1 Nonlinear Joint Cluster LM vs. Naive Sequential Subtraction (Exp 1a, 3$\sigma$ perturbed init)
Clustering at $\epsilon_{\rm ov}=0.01$ groups `[0,1,4,5]` (BBH1+BBH2+BNS2+BNS3, since BBH1 overlaps BNS2/3 at `1.1–1.2%` in band), `[2]`, and `[3]`.
- **Naive sequential LM (19.8 s, 1 core):** $\Delta\chi^2$ vs. true noise = **`+994.8`** (catastrophic!), `||r-n||^2 = 1109.8`, BBH1 max error **`16.7σ`**, BBH2 **`5.3σ`**.
- **2-pass joint cluster LM (23.9 s, 1 core):** $\Delta\chi^2$ vs. true noise = **`-64.1`** (expected $-P = -54$), `||r-n||^2 = 78.8` (**`14.1×` cleaner!**), BBH1 error **`1.5σ`**, BBH2 **`2.0σ`**. *(Note: BNS2 has `max_sigma_err_jnt = 13.8` vs `seq = 13.8`, reflecting the curved `cos_iota–ln_dL` degeneracy valley at SNR 43 — Fisher correlation $r=-0.960$ — not overlap failure; the residual lies strictly below the true-parameter $\chi^2$.)* For context, Baka et al. (2025) report ~11 days per BBH pair on 16 cores for full multimodal nested-sampling JPE with precession/HOMs; our LM solver targets fast local Laplace point estimates and covariances rather than multimodal posteriors.

### 4.2 200-Realization MC Recovery & Exact 4-Band Calibration (Exp 1b)

![Fig 1: Overlapping recovery and 4-band calibration](figures/fig1_overlapping_recovery.png)

| Estimator | Null ($\Omega=0$) bias [$\times 10^{-11}$] | Null $\sigma_{\rm MC}$ / $\sigma_{\rm pred}$ | Injected ($1.5\times 10^{-10}$) bias [$\times 10^{-11}$] | Inj $\sigma_{\rm MC}$ / $\sigma_{\rm pred}$ |
|---|---:|---:|---:|---:|
| Oracle (no CBC) | $-0.278 \pm 0.333$ | $4.71 / 4.32$ | $+0.103 \pm 0.310$ | $4.38 / 4.32$ |
| `net_proj_raw` (no debias) | **$-0.518 \pm 0.335$** | $4.73 / -$ | **$-0.154 \pm 0.308$** | $4.36 / -$ |
| `sdet_proj` (SVD) | $-0.301 \pm 0.335$ | $4.74 / 4.32$ | $+0.095 \pm 0.310$ | $4.38 / 4.32$ |
| **`j_gnp_qml` (debiased)** | **$-0.299 \pm 0.336$** | $4.75 / 4.33$ | **$+0.112 \pm 0.309$** | $4.37 / 4.33$ |
| `notch_1e-2` (25 draws, 52.5% kept) | $+13.8 \pm 16.2$ | $81.1 / 79.7$ | $-0.148 \pm 16.8$ | $84.0 / 79.7$ |
| `notch_1e-3` (25 draws, 15.9% kept) | $+385 \pm 1309$ | $6547 / 6713$ | $-1046 \pm 1469$ | $7347 / 6713$ |

- The exact trace-bias prediction is **`tb/M_0 = -2.204e-12`** (`tb/M_net = -2.211e-12`), and at $\Omega_{\rm ref}=1.5\times 10^{-10}$ the signal attenuation shift is **`-0.457e-12`** ($1 - M_{\rm net}/M_0 = 0.003043$). Together they give `-2.204e-12 - 0.457e-12 = -2.661e-12`, matching the observed `net_proj_raw - j_gnp_qml` shift (`-2.664e-12` injected; `-2.195e-12` null).
- **4-band `J-GNP-QML` (`inj = 1.5e-10`):** `[5–18] Hz`: `1.502 ± 0.559 e-10` (pred `0.534 e-10`); `[18–40] Hz`: `1.531 ± 0.747 e-10` (pred `0.742 e-10`); `[40–90] Hz`: `1.210 ± 9.768 e-10` (pred `9.834 e-10`); `[90–256] Hz`: `6.55 ± 281.1 e-10` (pred `273.5 e-10`). Note `notch_1e-2`/`1e-3` inflate $\sigma$ by $18\times$–$1550\times$ here because the 3 BNS chirps cover nearly all low-$f$ ($<25$ Hz) pixels in a 128 s window; in a separate **BBH-only** check (`extra_checks.py`, 3 BBHs / 128 s, $\sim 7\times$ denser than average 3G BBH rates, 4 s Gabor STFT), `thr=5e-2/1e-2/1e-3` retain `74.4%/55.1%/15.7%` of pixels with $\sigma/\sigma_{\rm ideal} = 3.15\times / 11.3\times / 121\times$ (note sparse real-rate BBH notching in Zhong+2025 suffers far less low-$f$ loss).
- **Full nonlinear LM MC (`1b-NL`, zero linear-signal approximation, tight BBH pair $\Delta t_c=0.03$ s, 6 draws/SNR):**
  - Low SNR (`30.2, 22.3`): `jnt` mean `+0.012σ` (RMS `0.017σ` vs oracle), `seq` `+0.004σ` (RMS `0.029σ`).
  - Med SNR (`80.5, 59.5`): `jnt` mean `+0.005σ` (RMS `0.019σ`), `seq` `+0.014σ` (RMS `0.045σ`).
  - High SNR (`241.6, 178.5`): `jnt` mean **`+0.003σ` (RMS `0.016σ`)**, vs `seq` **`+0.410σ` (RMS `0.453σ`)** — a **$28\times$ RMS reduction** and **$139\times$ bias reduction**!

### 4.3 Realistic 1-Year 3G Trace-Bias Scaling Forecast (Exp 1c) & PSD Immunity (Exp 1d)

![Fig 2: 1-year projected DOF fraction and un-debiased bias](figures/fig2_oneyr_trace_bias.png)

Averaging exact 5-detector network traces over 50 detected BBHs ($\rho>8$) and 50 detected BNSs ($\rho>12$) drawn from the delay-convolved Madau-Dickinson SFR ($p=-1$, $t_{\min}=20$ Myr, $\sigma_{\rm 1yr}=8.69\times 10^{-14}$, $5\sigma=4.35\times 10^{-13}$):

| Population (yr$^{-1}$) | Raw bias $\Delta\Omega_{\rm bias}^{\rm std}$ | Raw / $\sigma_{\rm 1yr}$ | Raw / $\sigma_{\rm 1yr}$ (ext $\rho>40$) | Debiased $M$ loss (std / ext) | Debiased $\sigma$ inflation (std / ext) |
|---|---:|---:|---:|---:|---:|
| BBH $5\times 10^4$ | $-6.10\times 10^{-14}$ | $-0.70\sigma$ | $-2.57\sigma$ | $0.010\% / 0.030\%$ | $+0.007\% / +0.020\%$ |
| BBH $1\times 10^5$ | $-1.22\times 10^{-13}$ | $-1.40\sigma$ | **$-5.15\sigma$** | $0.020\% / 0.060\%$ | $+0.013\% / +0.041\%$ |
| BNS $3\times 10^5$ | $-3.74\times 10^{-13}$ | **$-4.30\sigma$** | **$-5.06\sigma$** | $0.061\% / 0.066\%$ | $+0.040\% / +0.044\%$ |
| BNS $1\times 10^6$ | $-1.25\times 10^{-12}$ | **$-14.34\sigma$** | **$-16.87\sigma$** | $0.202\% / 0.220\%$ | $+0.132\% / +0.146\%$ |
| **Combined $10^5$ BBH + $3\times 10^5$ BNS** | **$-4.96\times 10^{-13}$** | **$-5.71\sigma$** | **$-10.21\sigma$** | **$0.081\% / 0.126\%$** | **$+0.053\% / +0.084\%$** |
| **Combined $10^5$ BBH + $10^6$ BNS** | **$-1.37\times 10^{-12}$** | **$-15.75\sigma$** | **$-22.02\sigma$** | **$0.222\% / 0.280\%$** | **$+0.145\% / +0.186\%$** |

Because $\Delta\Omega_{\rm bias}^{\rm raw} = b^{\rm noise}/M_{00}$ is independent of $T_{\rm obs}$ while $\sigma_\Omega \propto T_{\rm obs}^{-1/2}$, the un-debiased bias $z$-score grows as $\sqrt{T_{\rm obs}}$. The subtracted DOF fraction per real mode (`1e5 BBH + 3e5 BNS/yr`) peaks at low frequencies where SGWB sensitivity concentrates: **`4.06e-4` (5–10 Hz)**, `2.26e-4` (10–20 Hz), `1.07e-4` (20–40 Hz), `3.94e-5` (40–100 Hz), and `1.94e-5` (100–256 Hz).

**Auto-PSD mismodeling test (Exp 1d, 60 MC draws):** Perturbing CE-H true PSD by $+10\%\,(1 + 0.5\cos\ln(f/20))$ yields **`-0.0017σ`** mean bias for cross-detector `J-GNP-QML` versus **`+5.41σ`** (`+1.40e-10`) when auto-detector diagonals are included in $W$.

---

## 5. Waveform-Modeling Systematics & Extended-Subspace Mitigation (Exp 2)

![Fig 3: Waveform-systematic bias and Chebyshev order suppression](figures/fig3_waveform_systematics.png)

Zero-noise deterministic systematic bias $\Delta\Omega_{\rm sys}/\sigma_\Omega$ on the 6-event overlapping 128 s stream (`sig_ideal_128s = 4.32e-11`), with `obs_pen` $= (\sigma/\sigma_{\rm ideal})^2$:

| Method (`obs_pen`) | `hom_bbh` ($D\le 746$) | `precess_fp1.5` ($D\le 6.1\times 10^4$) | `precess_fp4.0` ($D\le 5.9\times 10^4$) | `precess_fp7.0` ($D\le 5.9\times 10^4$) | `tidal_pn_bns`† ($D\le 8.4\times 10^4$) |
|---|---:|---:|---:|---:|---:|
| `naive_sub` (`1.000×`) | $+6.57\sigma$ | $+436.4\sigma$ | $+394.6\sigma$ | $+394.4\sigma$ | $+86.12\sigma$ |
| `j_gnp_qml_std` (`1.004×`) | $+5.30\sigma$ | $+323.4\sigma$ | $+280.8\sigma$ | $+277.8\sigma$ | $+75.18\sigma$ |
| `sdet_proj_std` (`1.004×`, 150 DOF) | $+5.17\sigma$ | $+294.2\sigma$ | $+258.6\sigma$ | $+253.7\sigma$ | $+63.06\sigma$ |
| `fmin_20Hz` (`4.609×`) | $+4.26\sigma$ | $+80.46\sigma$ | $+59.06\sigma$ | $+55.58\sigma$ | $+20.90\sigma$ |
| `ext_cheb4` (`1.007×`) | $+5.07\sigma$ | $+118.9\sigma$ | $+110.8\sigma$ | $+104.8\sigma$ | $+12.08\sigma$ |
| `ext_cheb8` (`1.010×`) | $+5.03\sigma$ | $+36.43\sigma$ | $+54.66\sigma$ | $+52.47\sigma$ | $+3.03\sigma$ |
| `ext_cheb12` (`1.013×`) | $+5.01\sigma$ | $+4.83\sigma$ | $+29.25\sigma$ | $+25.73\sigma$ | **$+0.322\sigma$** |
| `ext_cheb16` (`1.017×`) | $+5.00\sigma$ | **$+1.68\sigma$** | $+11.15\sigma$ | $+17.00\sigma$ | **$+0.028\sigma$** |
| `ext_lowf_cheb20` (`1.050×`) | $+4.83\sigma$ | $+5.69\sigma$ | **$+7.10\sigma$** | **$+8.88\sigma$** | $+3.43\sigma$ |
| `ext_phys_hom_pn` (`1.007×`) | **$+0.007\sigma$** | $+293.9\sigma$ | $+263.9\sigma$ | $+258.9\sigma$ | $+58.74\sigma$ |
| `ext_cheb8_plus_phys` (`1.013×`) | **$+0.004\sigma$** | $+35.15\sigma$ | $+54.39\sigma$ | $+51.17\sigma$ | $+2.48\sigma$ |

†`tidal_pn_bns` truncates `pn_rec=5` on all 6 events, so BBH 3PN/3.5PN truncation dominates `D`. Isolating **pure BNS tidal-only mismatch** (`pn_rec=7`, zero BBH mismatch, `extra_checks.py`; note 3 BNSs per 128 s corresponds to $7.40\times 10^5\text{ BNS yr}^{-1}$, while Exp 3's $R_0=320, p=-1, z\le 5.5$ population yields $4.86\times 10^5\text{ BNS yr}^{-1}$):
- $\tilde\Lambda=500$ ($D=19.8, 15.8, 11.5$): `std = +0.00047σ` (`+0.23σ` / 1 yr at $7.40\times 10^5$ yr$^{-1}$, `+0.15σ` at $4.86\times 10^5$ yr$^{-1}$, `+0.09σ` at $3\times 10^5$ yr$^{-1}$), `ext_pn = +5.4e-7σ` (`+0.0003σ` / 1 yr at $7.40\times 10^5$ yr$^{-1}$, **`860×` suppression**), `ext_cheb8 = +2.2e-6σ`.
- $\tilde\Lambda=1500$ ($D=148, 115, 90$): `std = +0.00420σ` (`+2.08σ` / 1 yr at $7.40\times 10^5$ yr$^{-1}$, `+1.37σ` at $4.86\times 10^5$ yr$^{-1}$, `+0.84σ` at $3\times 10^5$ yr$^{-1}$), `ext_pn = +6.2e-6σ` (`+0.0031σ` / 1 yr at $7.40\times 10^5$ yr$^{-1}$, **`680×` suppression**).

**Key nuance & honesty checks:**
- Dominant-mode splines **cannot** remove distinct-frequency higher harmonics (`hom_bbh` plateaus at $+5.0\sigma$ even at Cheb-16), whereas blind linearized `(3,3)+(2,1)` modes kill `99.9%` (`+5.30σ -> +0.007σ`, **`796×`**) at `+0.7%` obs time. *(Note: `higher_mode_h0` in `waveforms.py` uses an approximate `0.5*(1+cos^2 iota)` inclination factor in the `(2,1)` plus polarization rather than the exact `_{-2}Y_{21}` angular factor; this affects only the amplitude of the injected `(2,1)` perturbation, not the validity of the linear harmonic-subspace projection.)*
- Linearized PN modes **cannot** remove large $\Delta\Psi \gg 1$ rad phase errors (`tidal_pn_bns` stays $+58.7\sigma$), whereas blind amp+phase Cheb-16 captures $\cos\Delta\Psi-1$ and $\sin\Delta\Psi$ nonlinearly, crushing bias **`2,732×`** (`+75.18σ -> +0.028σ`) at `+1.6%` obs time.
- Fast oscillatory low-$f$ precession beating (`fp=4,7`, $D\sim 6\times 10^4$) leaves `+7.1–8.9σ` even with low-$f$ Cheb-20: blind moderate-order bases reduce it $31\text{--}40\times$ but do not substitute for precessing templates.
- **Noisy SGWB recovery check ($\Omega_{\rm ref}=1.5\times 10^{-10}$):** For `hom_bbh`, `std` errs by `+3.26σ` while `ext` recovers `7.94e-11` (`-1.62σ` random noise fluctuation); for `tidal_pn_bns`, `std` errs by `+77.3σ` while `ext` recovers `1.95e-10` (`+1.04σ`).
- **Null selection-bias test (200 MC draws, $\Omega=0$, zero mismatch, $+1.5\sigma$ trigger):** `apriori_ext` `z_mean = -1.15`; `same_data_triggered` (12/200 triggered) `z_mean = -1.12`; `split_band_triggered` (even/odd bins, strictly independent, 6/200 triggered) `z_mean = -0.93` (with expected $\sqrt{2}$ larger std `6.18e-11` vs `4.11e-11`).

---

## 6. Zero-Double-Counting Unresolved-BNS + CGWB Separation (Exp 3)

For a Madau-Dickinson $\otimes\,t_d^{-1}$ BNS population ($R_0 = 320\text{ Gpc}^{-3}\text{yr}^{-1}$, $p=-1$, $t_{\min}=20$ Myr, $m_{1,2}\sim U[1,2]\,M_\odot$, $z\le 5.5$) observed for $T_{\rm obs}=10$ days (matching [arXiv:2501.17717](https://arxiv.org/abs/2501.17717)): `7,518` of `13,313` BNSs are resolved at $\rho>12$ (**`56.5%`**, comparable to Zhong+2025's `50.4%`). Total $\Omega_{\rm BNS}(25\text{ Hz})=1.47\times 10^{-10}$; unresolved-only $\Omega_{\rm BNS,unres}(25\text{ Hz})=2.87\times 10^{-11}$ (**`5.1×` lower**).

Exact 4D grid posteriors over $(R_0, p, \Omega_{\rm ref}, \alpha)$ combining a Poisson 11-bin redshift catalog likelihood with the 120-bin cross-correlation likelihood:

| Scenario (10 days) | Estimator | $\Omega_{\rm ref}$ [$10^{-11}$] | $\alpha$ | $\ln\mathcal{B}$ vs $\Omega_{\rm ref}=0$ |
|---|---|---:|---:|---:|
| Null ($\Omega=0$) | `j_gnp_qml` (unres-only) | $0.016 \pm 0.037$ | $0.39 \pm 1.04$ | $-3.73$ |
| Null ($\Omega=0$) | Double-counted (full BNS) | $0.073 \pm 0.093$ | $0.50 \pm 0.98$ | $-3.19$ |
| Null ($\Omega=0$) | Ideal (no foreground) | $0.008 \pm 0.026$ | $0.34 \pm 1.04$ | $-3.83$ |
| Flat ($2.0\times 10^{-11}, 0$) | **`j_gnp_qml` (unres-only)** | **$1.941 \pm 0.103$** | **$-0.076 \pm 0.095$** | **$+524.4$** |
| Flat ($2.0\times 10^{-11}, 0$) | Double-counted (full BNS) | $1.611 \pm 0.274$ | $-0.198 \pm 0.149$ | $+101.0$ |
| Flat ($2.0\times 10^{-11}, 0$) | Ideal (no foreground) | $1.928 \pm 0.095$ | $-0.080 \pm 0.094$ | $+716.0$ |
| Flat ($2.0\times 10^{-11}, 0$) | SGWB-only (no catalog) | $2.32 \pm 1.06$ | $-0.09 \pm 0.35$ | $+28.7$ |
| Degenerate ($1.5\times 10^{-11}, 2/3$) | **`j_gnp_qml` (unres-only)** | **$1.510 \pm 0.107$** | **$0.676 \pm 0.152$** | **$+177.2$** |
| Degenerate ($1.5\times 10^{-11}, 2/3$) | Double-counted (full BNS) | $1.123 \pm 0.287$ | $0.685 \pm 0.224$ | $+9.49$ |
| Degenerate ($1.5\times 10^{-11}, 2/3$) | Ideal (no foreground) | $1.498 \pm 0.099$ | $0.676 \pm 0.153$ | $+240.6$ |
| Degenerate ($1.5\times 10^{-11}, 2/3$) | SGWB-only (no catalog) | $1.21 \pm 1.22$ | $0.67 \pm 0.58$ | $-1.73$ |

Subtracting and projecting resolved BNSs eliminates both statistical double-counting and the $5.1\times$ larger foreground-rate propagation variance: even at the exact BNS spectral slope $\alpha=2/3$, $\sigma_\Omega$ is within **`7.8%`** of the ideal no-foreground limit (and $2.7\times$ tighter than retaining resolved BNSs). In a direct mock-stream check injecting 150 subthreshold BNSs ($\rho<12$) into 128 s, projecting out 2 loud overlapping BBHs changes the recovered subthreshold cross-power from `9.570e-10` to `9.566e-10` (`0.047%` shift).

---

## 7. Scaling, Convergence Tables & Explicit Scope (Exp 4)

![Fig 4: Scaling and convergence](figures/fig4_scaling_convergence.png)

### 7.1 Sparse Cluster vs. Dense Global Scaling (1 CPU core, 6,080 bins, 50 s crowded window)
| $N$ | Clusters (max size) | $t_{\rm sparse}$ [s] | RAM$_{\rm sparse}$ [MB] | $t_{\rm dense}$ [s] | RAM$_{\rm dense}$ [MB] | Speedup | Trace rel. diff |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 4 (1) | 0.147 | 33.9 | 0.157 | 84.1 | 1.06× | $0.29\%$ |
| 8 | 8 (1) | 0.171 | 50.6 | 0.313 | 167.9 | 1.84× | $0.45\%$ |
| 16 | 16 (1) | 0.331 | 84.0 | 0.672 | 336.0 | 2.03× | $0.84\%$ |
| 32 | 32 (1) | 0.667 | 150.8 | 1.912 | 674.1 | 2.87× | $1.93\%$ |
| 64 | 61 (3) | 1.396 | 317.9 | 5.732 | 1359.2 | 4.11× | $4.85\%$† |
| 128 | 119 (3) | 2.742 | 585.1 | — | — | — | — |

Empirical log-log slopes: **sparse `0.89`** ($\sim O(N)$) vs. **dense `1.30`** (growing toward $O(N^2\text{--}N^3)$). †The $4.85\%$ trace-bias discrepancy vs. dense at $N=64$ arises primarily from the clustering threshold **`eps_ov=0.05`** (weak 1–5% cross-BNS inspiral overlaps dropped from the block-diagonal approximation), not `max_dt_screen=1.0 s`: removing the time screen (`max_dt_screen=None`) at `eps_ov=0.05` still gives `4.76%` (`n_cl=60, max_cl=3`), while tightening to `eps_ov=0.01` with `max_dt_screen=None` **percolates all 64 events into a single dense cluster** (`0.00%` error, losing sparsity). Note also that `df=1/32 Hz` implies $T_{\rm eff}=32\text{ s} < 50\text{ s}$, introducing cyclic wrap-around in `t_c` inside this synthetic scaling benchmark (not present in Exp 1–2 where $T=128$ s cleanly encloses all merger times).

### 7.2 Convergence Suite (One & Two Resolutions Beyond Relied Values)
Relied settings in Exp 1–2: $T=128$ s ($\Delta f=1/128$ Hz), $f_{\max}=256$ Hz, $\epsilon_{\rm ov}=0.01$, `rcond=1e-10` (net) / `1e-8` (sdet).

- **Frequency resolution ($T = 64, 128, 256, 512$ s; BBH pair):**
  - `T=64`: `trace_bias = -8.3864e8`, $\sigma\sqrt{T}=4.8908\times 10^{-10}$, $1-M/M_0 = 2.13\times 10^{-3}$
  - `T=128` *(relied)*: **`-8.3878e8`** (`0.016%`), $4.8873\times 10^{-10}$, $1.06\times 10^{-3}$
  - `T=256`: **`-8.3885e8`** (`0.008%`), $4.8855\times 10^{-10}$, $5.32\times 10^{-4}$
  - `T=512`: **`-8.3888e8`** (`0.004%`), $4.8846\times 10^{-10}$, $2.66\times 10^{-4}$
- **Upper cutoff ($f_{\max} = 128, 256, 512, 1024$ Hz; BBH pair):**
  - `128`: `-8.4296e8`, $\sigma=4.31982\times 10^{-11}$; `256` *(relied)*: `-8.3878e8`, $4.31977\times 10^{-11}$; `512`: `-8.3822e8` (`0.066%`), $4.31976\times 10^{-11}$; `1024`: `-8.3822e8` (`0.000%`), $4.31976\times 10^{-11}$.
- **Overlap clustering threshold ($\epsilon_{\rm ov}$ on 6-event stream):**
  - `0.2` (6 clusters): rel err $2.98\times 10^{-3}$; `0.05` (5): $2.16\times 10^{-4}$; `0.01` *(relied, 3)*: **`1.82\times 10^{-4}`**; `0.002` (1): `0.0`; `0.0` (dense): `0.0`.
- **SVD cutoff (`rcond` in $10^{-4}\text{--}10^{-12}$, BBH pair):** `net_dof = 18.000000000000` and `net_tb = -838778572.1728032` unchanged to 16 digits; `sdet_dof = 50.0` (`2.78×` higher).

### 7.3 Explicit Scope & Limitations (What Remains Open)
This is a **`partial`** construction, not a full end-to-end 3G production pipeline. Specifically NOT treated here:
1. **Waveform models & global search:** Uses analytical 3.5PN TaylorF2 (BNS) and smooth IMR-like (BBH) frequency-domain waveforms in 9D (plus 10D aligned-spin dense check) rather than full NR-calibrated precessing/eccentric EOB/Phenom waveforms (`SEOBNRv5PHM`, `IMRPhenomXPHM`, `NRSur7dq4`). Local LM requires matched-filter-scale initialization ($\sim 3\sigma$) and does not replace multimodal nested sampling when posterior skewness/bimodality matters.
2. **Rapid oscillatory precession residuals:** Blind moderate-order Chebyshev modes leave $+7.1\text{--}8.9\sigma$ for rapid beating ($f_p=4,7$) at $\mathcal{D}\sim 6\times 10^4$; full precessing recovery models are still needed.
3. **Real-data noise & 1-yr continuous stream effects:** Assumes stationary Gaussian noise (apart from the $+10\%$ tilted CE-H auto-PSD test), zero glitches, zero calibration errors, zero Earth-rotation modulation for hours-long $<10$ Hz BNS inspirals, and excludes colocated ET baselines from $W$ rather than modeling correlated ET noise.
4. **Catalog inference approximations:** Exp 3 omits individual-event $d_L$ posterior widths, fixes the BNS mass distribution and SFR functional form, and excludes the NSBH population.
5. **Connected-component percolation & scaling-test caveats:** At high BNS density, lowering `eps_ov` from `0.05` to `0.01` eliminates weak cross-cluster bias (`4.85% -> 0.00%`) at the cost of percolating the entire crowded window into a single dense cluster (losing sparsity). Production 3G pipelines therefore need iterative block-Gauss-Seidel / conjugate-gradient / Schur-complement solvers or time-frequency-band localization rather than naive `t_c` union-find alone. Also note `exp4`'s scaling benchmark uses `df=1/32 Hz` ($T_{\rm eff}=32\text{ s} < 50\text{ s}$ window, introducing cyclic `t_c` wrap-around) purely for runtime scaling.

---

## 8. Files, Noise-Curve Provenance & Exact Reproduce Command

- `submission/PC-002800/data/ET_D_asd.txt` — Bilby official `ET_D_asd.txt` (SHA-256 `58ba7f0ac9acd49e711a24b0fe731461b7018cca56b6483b75a7c75e7bd6519c`)
- `submission/PC-002800/data/CE_asd.txt` — Bilby official `CE_asd.txt` (SHA-256 `3e9052fad76fcd674e13263c5f240ddf5232f0e266bb6055276371aea406dddc`)
- `submission/PC-002800/gw3g_network.py`, `waveforms.py`, `jg_np_qml.py` — network/ORF/cosmology, waveforms/extended bases, sparse-cluster LM + C-REML/QML + RB + sdet + notching
- `submission/PC-002800/run_benchmarks.py`, `extra_checks.py`, `make_figures.py` — Exp 0–4, targeted follow-ups, figure generation
- `submission/PC-002800/results/{benchmarks.json,extra_checks.json}` and `figures/fig{1..4}_*.png`

**Exact reproduce command (1 CPU core, `<0.6 GB` RAM; ~15 min full rerun, or pass `--only=exp0,exp3,exp4` for ~56 s):**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  TMPDIR=$PWD/.tmp/PC-002800 python3 -u submission/PC-002800/run_benchmarks.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  TMPDIR=$PWD/.tmp/PC-002800 python3 -u submission/PC-002800/extra_checks.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  TMPDIR=$PWD/.tmp/PC-002800 python3 submission/PC-002800/make_figures.py
```
