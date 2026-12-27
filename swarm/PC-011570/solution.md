# PC-011570 — Weights for quasi-localized motion in mixed harmonic spectra

**Partial result.** We assign a fraction of each original normal mode to a selected subspace of bond dipoles. At a specified cutoff this gives a frequency-resolved estimate even when a participation-ratio cut selects almost nothing. We report how it changes with the cutoff and compare it with a separately measured, dispersive acoustic baseline. The physical fraction of quasi-localized motion in a glass is still uncertain.

## 1. What the tests establish

**Planted motion.** At full host–defect coupling $\gamma_h=1$ and unit stiffness, every nonzero raw direction $S^T b_m$ with response eigenvalue $\lambda_m\ne1$ belongs to the planted subspace by construction (§3). The $\sigma_k=0.35$ test probes a modest departure from this identity. It does **not** validate the weights in prestressed glasses with broad stiffness variation.

| Spring test at $\sigma_k=0.35$ | Cutoff $\kappa$ | Per-mode $r$ | Signed error in integrated weight |
|---|---:|---:|---:|
| 2D, $N=1600$, $\gamma_h=1$ | 1.5 | 0.991 | −2.6% |
| 3D FCC, $N=500$, $\gamma_h=1$ | 1.5 | 1.000 (rounded) | +1.6% |
| 2D, $N=1024$, $\gamma_h=0,0.25,0.60$ | 1.5 | 0.999, 0.982, 0.953 | −22.1%, −28.7%, −32.0% |
| 2D, $N=576,1024,1600$, $\gamma_h=1$ | 2 (glass comparison) | 0.923, 0.936, 0.936 | −40.6%, −28.2%, −33.1% |

**Elastic disorder.** In the unplanted spring networks, $\lambda\le 1/(1-\sigma_k)$. At $\sigma_k=0.35$ this ceiling is 1.5385. With the measured medians near one, selection at $\kappa=2,3$ is excluded and at 1.5 there is little room for it. Empty selections here give no evidence of general rejection of elastic disorder. In five unplanted 2D $N=256$ samples, disorder alone selected 40–47 directions at $(\sigma_k,\kappa)=(0.50,1.5)$ and 28–33 at $(0.70,2)$ (§3.2).

**Computer glasses.** The $\kappa=2$ weights correlate with two other measures of local structure or departure from plane waves. Pearson $r$ spans **0.79–0.98** for the finite comparisons originally tabulated and **0.19–0.98** over all stored slices of the six main $N=1000$ ensembles (§4.3). The measures share the same harmonic modes. Raising $\kappa$ from 2 to 8 reduces the window weight by factors of **3.62–30.06** (§5). The correlations do not calibrate that magnitude.

### Relation to the open problem

The platform record includes [Lerner and Bouchbinder on nonlinear phonon dispersion](https://arxiv.org/abs/2605.04986), [Festi et al. on scattering and calorimetry in vapor-deposited glasses](https://journals.aps.org/prx/abstract/10.1103/311v-1ftn) and [Ramdin and Lerner on molecular and atomistic glasses](https://arxiv.org/abs/2608.20049). These constrain contributions to an aggregate spectrum or compare specific materials. An excess above the Debye spectrum can include dispersion effects. Even a good acoustic fit leaves open how to apportion the weight of an individual mixed mode.

We use the bond-force-response operator of [Giannini et al.](https://arxiv.org/abs/2106.16231). The quantity estimated here is the squared projection onto a span of **raw** dipoles, evaluated at the frequencies of the original Hessian. This differs from counting response eigenvalues or constructing a separate library of soft modes. Related comparisons include [low-frequency mode enumeration](https://arxiv.org/abs/2404.12735), [Debye subtraction](https://arxiv.org/abs/2404.16996) and [local response in a mean-field model](https://arxiv.org/abs/2607.23603). Our synthetic target is prescribed. Our computer-glass examples have no such labels.

## 2. Definition of the estimate

Use unit masses, $N$ particles in $d$ dimensions and the fixed-box Hessian $M$. Work orthogonally to translations, with $M e_\alpha=\omega_\alpha^2 e_\alpha$ and orthonormal positive-frequency modes. $M^+$ denotes the inverse on this subspace and zero on translations. For any weights $0\le w_\alpha\le1$ define

$$
D_Q(\omega)=\frac1N\sum_\alpha w_\alpha\,\delta(\omega-\omega_\alpha),\qquad
D_{\rm rest}(\omega)=\frac1N\sum_\alpha(1-w_\alpha)\,\delta(\omega-\omega_\alpha).
$$

Then $D_Q+D_{\rm rest}=D$ also after convolution with the same kernel. This identity is bookkeeping. Interpreting the complement as purely phononic requires evidence beyond conservation. Below, $D_{\rm ph}^{\rm fit}$ is a separate acoustic estimate, and $D-D_{\rm ph}^{\rm fit}$ can be negative. The bond projector is **not fitted** to that difference.

### 2.1 Acoustic reference with nonlinear dispersion

For each allowed $\mathbf q=2\pi(n_i/L_i)_i$ and longitudinal or transverse unit polarization $\hat p$, subtract the mean from $f_i=\hat p\exp(i\mathbf q\cdot\mathbf r_i)$. Let $p_\alpha=|e_\alpha^\dagger f|^2/\|f\|^2$ and take expectations with these weights.

**Proposition 1 (imposed-wave moments).** The imposed-wave (IW) frequency from the linear response $u=M^+f$ satisfies

$$
\omega_{\rm IW}^2=\frac{u^\dagger M u}{u^\dagger u}
=\frac{\mathbb E[\omega^{-2}]}{\mathbb E[\omega^{-4}]}
\le \frac{1}{\mathbb E[\omega^{-2}]}\le\mathbb E[\omega^2].
$$

The two inequalities follow from nonnegative variance of $\omega^{-2}$ and Cauchy–Schwarz. For weight $1-\epsilon$ at $\omega_{\rm ph}$ and $\epsilon$ at $\eta\omega_{\rm ph}$,

$$
\frac{\omega_{\rm IW}^2}{\omega_{\rm ph}^2}
=\frac{1-\epsilon+\epsilon\eta^{-2}}{1-\epsilon+\epsilon\eta^{-4}}.
$$

For $\epsilon=0.001$ and $\eta=0.1$ this gives $\omega_{\rm IW}/\omega_{\rm ph}=0.3161$. The example shows sensitivity to soft leakage. The sign relative to a measured acoustic peak depends on the spectral distribution. For instance, under the extra assumptions of a per-particle $A_g\omega^4$ tail on $(0,\omega_c)$ and constant weight $(qa_0)^2/N$ per tail mode, the tail contributes $(qa_0)^2A_g\omega_c^3/3$ and $(qa_0)^2A_g\omega_c$ to the two **normalized** moments. Their ratio is $\omega_c^2/3$, which can lie on either side of $(cq)^2$.

**Current peaks (SQ).** Sum squared plane-wave overlaps over the polarizations in branch $s$ (transverse) or $\ell$ (longitudinal) and the reciprocal vectors in a shell. In `compute_current_spectrum` each squared overlap uses $1/N$ and the multiplicity of the wavevector, including its negative. Broaden the resulting mode lines by a Gaussian. Up to a shell normalization, the current profile is

$$
C_j(q,\omega)\propto\sum_\alpha p_j(q,\alpha)G_{\sigma}(\omega-\omega_\alpha).
$$

It has no inverse-fourth-moment weighting. `sq_dispersion_from_current` follows a local maximum from shell to shell and fits the damped-oscillator profile $a\,\omega^2\Gamma/[(\omega^2-\Omega^2)^2+4\omega^2\Gamma^2]$ near it. If the local fit fails it uses the grid maximum. With truncated modes, the code omits shells with peak above $0.85\,\omega_{\rm cov}$ or predicted center above $0.90\,\omega_{\rm cov}$, where $\omega_{\rm cov}$ is the fifth percentile of the per-sample upper frequencies. Smoothing, tracking the wrong branch and limited coverage can still bias the result.

We compare a linear fit $cq$, a softening fit $cq/\sqrt{1+\xi^2 q^2/48}$ (`bvk`), and a signed fit $cq+bq^3$ (`odd_cubic`). Inverting each rising branch up to its first turning point or the Debye wavevector gives the isotropic continuum reference

$$
D_{\rm ph}^{\rm fit}(\omega)
=\frac{S_{d-1}}{(2\pi)^d\rho}\sum_{j=s,\ell}
 g_j\,q_j(\omega)^{d-1}\left|\frac{dq_j}{d\omega}\right|,
\qquad g_s=d-1,\quad g_\ell=1.
$$

Here $S_{d-1}$ is unit-sphere area and $\rho=N/V_{\rm box}$. The Debye cutoff obeys $S_{d-1}q_D^d/[d(2\pi)^d]=\rho$. The discrete reference instead sums $g_j G_{\sigma_w}(\omega-\Omega_j(q))/N$ over both signs of the allowed nonzero wavevectors on those branches. The smooth-reference comparison uses the continuum Jacobian directly, whereas the discrete reference uses the same smoothing as $D$. Finite boxes, extrapolation beyond fitted shells and branch truncation matter for these subtractions.

### 2.2 Bond projector and resonant pair

For a bond $b=(i,j)$, $(S u)_b=\hat r_{ij}\cdot(u_j-u_i)$. The rows of $S$ carry **no stiffness weights**. Form

$$
A=S M^+ S^T=B B^T,\qquad B=S(M^+)^{1/2},
\qquad A b_m=\lambda_m b_m .
$$

The dense implementation uses an SVD of $S[e_\alpha]\operatorname{diag}(1/\omega_\alpha)$ over the full positive spectrum. Set $\lambda_{\rm med}$ (`lam_ph` in the code) to the median of the eigenvalues of $A$ above $10^{-10}$ and keep $\lambda_m>\kappa\lambda_{\rm med}$. The median sets a scale by convention. It supplies no evidence for a boundary between populations. For comparisons with a partial eigensolve, specify the reference separately (§5).

Orthonormalize the selected $x_m=S^T b_m$ by thin QR, giving $U$. The raw-dipole estimate, denoted `A_d`, is

$$
w_\alpha^{A,d}(\kappa)=\|U^T e_\alpha\|^2,\qquad
\sum_{\alpha\ {\rm all}} w_\alpha^{A,d}= \operatorname{tr}(UU^T)=M_Q,
$$

where $M_Q$ is the selected dimension. Use zero for an empty selection. For positive eigenvalues the selected $x_m$ are independent since $x_m^TM^+x_n=\lambda_m\delta_{mn}$. The sum rule requires the full positive-frequency basis. Orthogonal changes of basis within the selected span leave its projector unchanged. In an exactly degenerate harmonic multiplet use the sum of weights at the common frequency, since individual eigenvectors there are arbitrary.

The alternative `A_v` projects onto the already orthonormal right singular vectors $v_m=(M^+)^{1/2}x_m/\sqrt{\lambda_m}$. Its extra inverse frequency factor changes how a shared direction contributes to a pair of modes.

**Proposition 2 (aligned resonant pair).** Take

$$
M=\begin{pmatrix}\omega_0^2&V\\ V&\omega_0^2\end{pmatrix},\qquad
S=\omega_0\,\operatorname{diag}(1,\sqrt{\Lambda}),\qquad
t=V/\omega_0^2,\quad |t|<1,\quad \Lambda>1.
$$

The second coordinate is the bare defect. For $e_\pm=(1,\pm1)^T/\sqrt2$ with squared frequencies $\omega_0^2(1\pm t)$, the true weights are $1/2$ each. Select only the leading eigenvector of $A$. The larger eigenvalue of

$$
(1-t^2)A=\begin{pmatrix}1&-\sqrt{\Lambda}\,t\\ -\sqrt{\Lambda}\,t&\Lambda\end{pmatrix}
$$

is $\mu=(1+\Lambda+\sqrt{(\Lambda-1)^2+4\Lambda t^2})/2$. Thus $b_1\propto(-\sqrt{\Lambda}\,a,1)^T$ where $a=t/(\mu-1)$. Applying $S^T$ and normalizing gives $\hat x_1=(-a,1)^T/\sqrt{1+a^2}$. Squaring its overlaps gives

$$
w_\pm^{A,d}=\frac{(1\mp a)^2}{2(1+a^2)}
=\frac12\mp\frac{a}{1+a^2}
=\boxed{\frac12\mp\frac{V}{\Lambda\omega_0^2}+O(\Lambda^{-2})}.
$$

In particular, $e_-$ receives the **plus** correction and is the lower hybrid when $V>0$. For `A_v` divide the two raw weights by $1\pm t$, respectively, then renormalize the pair. This gives $w_\pm^{A,v}=\tfrac12\mp V/(2\omega_0^2)+O(\Lambda^{-1})$. The raw estimate approaches the bare weights in this example because its leading direction aligns with the chosen defect as $\Lambda$ grows. A rotation of that direction relative to the target would change the result.

### 2.3 Other mode diagnostics

- **Cage-relative motion (CR).** For each particle subtract the mean displacement of its bond neighbors, as in [Mahajan et al.](https://arxiv.org/abs/2409.13169). The slice statistic is the *unclipped* squared norm $R_\alpha=\sum_i\|e_{\alpha i}-\langle e_{\alpha j}\rangle_{j\sim i}\|^2$. `cr_nl` clips $(R_\alpha-\gamma_{\rm ph})/\max(\gamma_Q-\gamma_{\rm ph},0.05)$ to $[0,1]$ with default $\gamma_Q=1$. The plane-wave response $\gamma_{\rm ph}(\omega)$ averages $|1-\langle e^{i\mathbf q\cdot\mathbf r_{ij}}\rangle_{j\sim i}|^2$ over 32 directions and at most 200 sites, then combines the inverted branches with their DOS weights. Glass runs use the first configuration for this transfer function.
- **Adaptive current shells (`sq_adapt`).** Sum $p_j(q,\alpha)$ within $\eta\,\max(\Gamma_j,\sigma_w)/\max(v_{g,j},0.1c_j)$ of the predicted $q_j(\omega_\alpha)$ for each branch, up to $q_D$. Here $v_g$ is the group velocity and $\Gamma_j$ is estimated from the local weighted interquartile width divided by two, with a fallback in `pw_and_matched_filter_weights`. Clip one minus the sum to $[0,1]$. The default $\eta$ is 2. This is the SQ statistic in §4.3. The separate `sq_mf` and `sq_trough` comparisons use a pseudo-Voigt filter or a cutoff based on the drop from peak to trough in the shell profile, respectively, with normalization by the larger of unity and the total plane-wave projection. See [Mizuno and Minamitani](https://arxiv.org/abs/2601.19118) for the structure-factor context.
- **Pseudoharmonic modes (PHM) and spatial threshold.** The PHM comparison projects onto an orthonormalized, finite library found from localized seeds by minimizing $(z^TMz)^2/\sum_{\langle i,j\rangle}\|z_i-z_j\|^4$ ([Richard, Kapteijns and Lerner](https://arxiv.org/abs/2303.12887)). A spatial cut assigns either zero or one according as $\mathrm{PR}_\alpha=1/(N\sum_i\|e_{\alpha i}\|^4)$ is above or below the threshold (`pr_010` uses strictly below 0.10). Its integral counts selected harmonic modes per particle. It is not the fraction of planted defects detected.

## 3. What the planted benchmark measures

The hosts are periodic 2D triangular or 3D face-centered cubic (FCC) networks, with $M_0=S^T K S$, $K_{bb}=k_b=1+\sigma_k\eta_b$ and independent $\eta_b$ uniform on $[-1,1]$. The plant uses orthonormal columns of $F=[d_1,\ldots,d_{N_d}]$ in the same displacement space. Each column is a radial quadrupole on the neighbors of a center. Opposite sites cancel its net force, radiality cancels torque and disjoint supports make the columns orthogonal. Let $P=FF^T$ and $Q=I-P$. The constructed Hessian and target weights are

$$
M=Q M_0 Q+F C F^T+\gamma_h(P M_0 Q+Q M_0 P),\qquad
w_\alpha^{\rm true}=\|F^T e_\alpha\|^2.
$$

Here $C$ is diagonal. In [the benchmark](benchmark_synthetic.py), let $\Sigma=F^TM_0Q(QM_0Q)^+QM_0F$. Start from $C_{jj}=\omega_{{\rm target},j}^2+\gamma_h^2\Sigma_{jj}$ and add a common nonnegative shift if needed to make $\lambda_{\min}(C-\gamma_h^2\Sigma)\ge0.03$. With the host stable on the translation-free space this Schur complement gives positive stiffness there. The targets interpolate between 0.25 and 1.15 in 2D or 0.30 and 1.25 in 3D using $u^{0.55}$ with $u$ uniform on $[0,1]$. Thus $\gamma_h$ controls the off-diagonal block and also affects the bare frequencies. It is not a measured mixing fraction.

**Why full coupling is favorable.** Write $G=S^TS$. For $A b=\lambda b$ with $\lambda>0$, set $x=S^T b$ and $y=M^+ x$. Then $M y=x$ since $x$ is orthogonal to translations, while $G y=S^T A b=\lambda x$. It follows that

$$
(\lambda-1)x=(G-M)y.
$$

At $\gamma_h=1$,

$$
M-M_0=F(C-F^T M_0 F)F^T .
$$

This includes any off-diagonal entries of $F^T M_0 F$. For unit stiffness $M_0=G$. Applying $Q$ therefore gives $(\lambda-1)Qx=0$. **Every positive non-unit eigenvalue gives a raw direction in the planted span.** A null eigenvalue of $A$ has $S^Tb=0$ and supplies no direction. If all $N_d$ independent directions are selected the projector is exactly $P$. A threshold can still omit some of them.

For $\gamma_h=1$ with varying stiffness the remaining term is $(\lambda-1)Qx=QS^T(I-K)S y$. At $\gamma_h<1$ there is an additional $(1-\gamma_h)Q M_0 P y$. The first identity explains why a modest perturbation of unit stiffness can look favorable, without supplying an error bound near $\lambda=1$. The containment concerns raw $x$. Acting with $(M^+)^{1/2}$ can rotate it out of this subspace. The glass Hessian also has transverse prestress terms (§4) and no prescribed low-rank modification of $G$.

### 3.1 Numerical checks of the identities

On unit-stiffness hosts with $\gamma_h=1$, [review_checks.py](review_checks.py) solves $G y=\lambda M y$ on the quotient by translations by fixing one node in both quadratic forms. Any displacement can be translated uniquely to that representative without changing either form. For a representative with $y^T M y=1$, $b=S y/\sqrt{\lambda}$, $x=G y/\sqrt{\lambda}$ and $v=M^{1/2}y$. In the last equality translations in $y$ drop out. Thus the coefficient of $v$ on $e_\alpha$ is $\omega_\alpha e_\alpha^T y$. The code compares the positive eigenvalues and the selected weight vectors against the unpinned SVD. For the containment test it uses **all** $|\lambda-1|>10^{-8}$ in the positive spectrum, before imposing a cutoff.

| Uniform host, $N=256$, seed 1 | $N_d$ | Positive non-unit count | Largest $\lVert Qx\rVert/\lVert x\rVert$ | Ranks at $\kappa=1.5,2,3$ |
|---|---:|---:|---:|---:|
| 2D triangular | 9 | 9 | $6.23\times10^{-15}$ | 9, 5, 2 |
| 3D FCC | 4 | 4 | $1.91\times10^{-15}$ | 4, 4, 4 |

Selecting all these non-unit directions reproduces the planted per-mode weights to within $10^{-13}$ in these samples. In the first row the cutoff 2 already discards four of nine directions even though containment holds.

**Resonant pair at $\Lambda=100$.** Both true weights equal $1/2$. Values below use the finite-$\Lambda$ eigenvectors, with $t=V/\omega_0^2>0$.

| $t$ | $w_-^{A,d}$ | $w_+^{A,d}$ | $1/2+t/\Lambda$ | $w_-^{A,v}$ |
|---:|---:|---:|---:|---:|
| 0.02 | 0.50020 | 0.49980 | 0.50020 | 0.51020 |
| 0.10 | 0.50101 | 0.49899 | 0.50100 | 0.55100 |
| 0.25 | 0.50252 | 0.49748 | 0.50250 | 0.62736 |
| 0.50 | 0.50504 | 0.49496 | 0.50500 | 0.75376 |

The check includes negative $t$ with the labels $e_\pm$ fixed. At $t=0.50$ the scaled correction $\Lambda(w_-^{A,d}-1/2)/t$ is 1.00751, 1.00075 and 1.00008 for $\Lambda=100,1000,10000$. This checks the coefficient of one in Proposition 2. Results are in [review_checks.json](data/review_checks.json).

### 3.2 Unplanted controls and the stiffness bound

When $N_d=0$, $M=M_0$. Using the same $y$ as above gives the Rayleigh quotient

$$
\lambda=\frac{y^T G y}{y^T M_0 y}
=\frac{\|S y\|^2}{\sum_b k_b |(S y)_b|^2},\qquad
\frac{1}{k_{\max}}\le\lambda\le\frac{1}{k_{\min}}\le\frac{1}{1-\sigma_k}.
$$

Thus a cutoff $\kappa\lambda_{\rm med}\ge1/(1-\sigma_k)$ selects nothing by construction. More generally the strict test depends on **both** the ceiling and the measured median. With $\sigma_k=0.35$ the upper bound is $1/0.65\simeq1.5385$. For the original disordered 2D $N=1024$ and 3D $N=500$ hosts, the positive medians were 1.00282 and 0.99686. The cuts at 2 and 3 exceed the bound. The 1.5 cuts (1.50423 and 1.49529) leave narrow intervals below it. Both selections were empty at 1.5, with measured maxima of 1.49350 and 1.38615. The bound alone permits some directions to pass there. At $\sigma_k=0$ the entire positive host spectrum is 1.

**Wider disorder.** The target is zero by definition when there is no plant. False directions count the rank $M_Q$ selected out of $2N-2=510$ positive directions. This count is shared by `A_d` and `A_v`. It is distinct from their window integrals per particle. The table uses 2D $16\times16$ hosts with the same five random streams (NumPy `default_rng`, seeds 0–4 in order) at each $\sigma_k$. It shows ranges across seeds using the original smoothed integration convention (§3.3).

| $\sigma_k$ | $\lambda_{\max}/\lambda_{\rm med}$ | $\kappa$ | Ranks by seed | $I_d$ | $I_v$ |
|---:|---:|---:|---|---:|---:|
| 0.35 | 1.431–1.493 | 1.5, 2, 3 | all zero | 0 | 0 |
| 0.50 | 1.755–1.880 | 1.5 | 47, 40, 43, 46, 47 | 0.04277–0.04852 | 0.08239–0.09558 |
| 0.50 | 1.755–1.880 | 2, 3 | all zero | 0 | 0 |
| 0.70 | 2.516–2.848 | 1.5 | 100, 96, 106, 106, 103 | 0.13731–0.15812 | 0.23341–0.25739 |
| 0.70 | 2.516–2.848 | 2 | 32, 28, 33, 33, 32 | 0.05088–0.05856 | 0.08108–0.09279 |
| 0.70 | 2.516–2.848 | 3 | all zero | 0 | 0 |

Direct sums with no smoothing give $I_d=0.04254$–$0.04764$ at $(0.50,1.5)$ and $0.05189$–$0.05883$ at $(0.70,2)$. Thus the false weight is present inside the window itself. The zero rows describe only those samples and cuts. Broad stiffness disorder alone can supply large response eigenvalues. This test labels any such selection as false **relative to the planted definition**. It does not establish that disordered hosts lack spatially concentrated vibrations.

The other estimators also have background. On the original 2D and 3D unplanted $\sigma_k=0.35$ hosts, `cr_nl` gives 0.0630 and 0.0594, and `sq_mf` gives 0.0455 and 0.1555. Even the 2D unit-stiffness lattice gives 0.0614 and 0.0427, respectively. An attribution of all that background to elastic disorder alone would be unwarranted.

### 3.3 Error in the planted window

Let $I$ be the window integral of a per-particle spectrum. The signed relative error is $100(I_{\rm est}-I_{\rm true})/I_{\rm true}$ in percent. For a zero target we report the absolute integral as in §3.2. Pearson $r$ compares unsmoothed weights on the modes in the nominal window. `maeD` is the mean absolute pointwise difference of the smoothed spectra on its sampled grid. These diagnostics need not move together.

The nominal windows are $[0.20,1.25]$ in 2D and $[0.25,1.40]$ in 3D. The posted integral uses Gaussian standard deviations 0.055 and 0.065, respectively, then the trapezoidal rule on grid points passing the inclusive window mask. The grids are `linspace(0.05,1.65,161)` and `linspace(0.05,1.85,181)`. Floating-point endpoints make the included spans 0.21–1.25 and 0.25–1.39. We retain this convention for direct comparison with the posted errors.

**Integration check.** We also integrate each Gaussian analytically between the nominal limits $a,b$, replacing its grid area by $\Phi((b-\omega_\alpha)/\sigma_w)-\Phi((a-\omega_\alpha)/\sigma_w)$ with $\Phi$ the standard normal CDF. Recomputing both numerator and denominator changes the 14 signed `A_d` errors below by at most 0.176 percentage points. The largest change is from −40.588% to −40.412% at $N=576,\kappa=2$. This checks the quadrature and endpoints at fixed smoothing width. Across all ten synthetic cases and these two cutoffs, the largest absolute residual $|D_Q+D_{\rm rest}-D|$ from separately accumulating the smoothed spectra is $1.55\times10^{-15}$.

Each row below is one realization with $\sigma_k=0.35$. The four $N=1024$ rows reuse seed 1 with identical sites, orientations and target draws. The $N=576,1600$ and FCC rows use seeds 2, 3 and 4. The planting seed is the network seed plus 101. One draw per size at full coupling limits the inference to these examples.

| $d$, $N$, $N_d$ | $\gamma_h$ | Rank at 1.5 / 2 / 3 | $I_{\rm true}$ | `A_d` at 1.5, $r$ / `maeD` / error | `A_d` at 2, $r$ / `maeD` / error | `A_v` at 2, error | PR < 0.10, error |
|---|---:|---|---:|---|---|---:|---:|
| 2, 1024, 36 | 0 | 36 / 36 / 26 | 0.03504 | 0.999 / 0.0076 / −22.1% | 0.999 / 0.0076 / −22.1% | −6.7% | 0.0% |
| 2, 1024, 36 | 0.25 | 36 / 36 / 21 | 0.03370 | 0.982 / 0.0098 / −28.7% | 0.982 / 0.0098 / −28.7% | −9.5% | −82.9% |
| 2, 1024, 36 | 0.60 | 36 / 26 / 14 | 0.02755 | 0.953 / 0.0084 / −32.0% | 0.951 / 0.0116 / −43.8% | −24.2% | −100.0% |
| 2, 576, 20 | 1 | 18 / 10 / 6 | 0.01818 | 0.984 / 0.0016 / −8.9% | 0.923 / 0.0071 / −40.6% | −30.2% | −100.0% |
| 2, 1024, 36 | 1 | 33 / 23 / 11 | 0.01893 | 0.984 / 0.0013 / −7.0% | 0.936 / 0.0051 / −28.2% | −8.6% | −100.0% |
| 2, 1600, 56 | 1 | 55 / 33 / 20 | 0.01908 | 0.991 / 0.0005 / −2.6% | 0.936 / 0.0061 / −33.1% | −19.3% | −100.0% |
| 3, 500, 16 | 1 | 16 / 16 / 11 | 0.02130 | 1.000 / 0.0003 / +1.6% | 1.000 / 0.0003 / +1.6% | +33.8% | −85.4% |

**How the target is shared.** At $N=1024$ and $\gamma_h=0$, the span of $F$ is invariant under $M$ and the target weights are binary up to numerical roundoff. As $\gamma_h$ goes from 0.25 through 0.60 to 1, the largest target weight in the window falls from 0.5203 to 0.1765 to 0.1067. At full coupling only one of the 515 modes carries more than 0.10 in this window. Here the planted contribution is distributed among many modes. The equal sharing in Proposition 2 describes a different, two-mode limit.

In the 2D $N=1600$ case even the largest planted weight among the 800 modes in the window is only 0.0928. In the FCC case the largest is 0.557 and the reported correlation is 0.999687 before rounding. At $\gamma_h=0$ in 2D, selecting 36 directions and achieving $r=0.999$ still undercounts the window by 22.1%. The full-spectrum sum rule permits redistribution in frequency.

**Alignment and rank.** The overlap $T=\mathrm{tr}(P U U^T)=\lVert F^T U\rVert_F^2$ is the sum of squared cosines of the principal angles. $T/M_Q$ is the mean squared projection of a selected orthonormal direction into the planted span. It uses the full displacement space. At $N=1024$, $\gamma_h=0$, $\kappa=1.5$ we get $T=26.20$ out of 36, or 72.8%, despite matching the target rank. At full coupling in that box, the overlap is $27.63/33$ (83.7%) at $\kappa=1.5$ and $20.85/23$ (90.7%) at $\kappa=2$. The retained directions become better aligned on average, but their total overlap falls.

For the favorable $\kappa=1.5$ cases the same statistic $T/M_Q$ is $44.72/55$ (81.3%) in 2D at $N=1600$ and $15.04/16$ (94.0%) in the FCC box. The high correlations of the diagonal weights therefore coexist with appreciable differences between projectors. This diagnostic uses knowledge of $F$ only after selection.

At $\gamma_h=1$, changing $\kappa$ from 1.5 to 2 lowers the selected rank in all three 2D runs. There is no common plateau at $N_d$. At $N=1600$, $I_d$ falls from 0.01858 to 0.01277. The latter has a larger absolute integral error than `A_v` despite the higher per-mode correlation.

**Acoustic comparison.** The spring fits use SQ peaks for the linear baseline ($q\le1.35$) and the nonlinear SQ reference ($q\le2.8$). The IW fit uses $q\le2.2$. Both nonlinear fits here use the softening form in §2.1, with only available shells included. The $N=1600$ linear, IW and SQ fits give signed subtraction errors of +281.0%, −8590.9% and +2.3% (SQ continuum) or −2.8% (SQ discrete). The IW fit strongly overestimates the baseline here. The same SQ continuum procedure gives −26.7% in 2D at $N=1024,\gamma_h=1$ and +204.6% in the small FCC box. A fitted dispersion can improve a subtraction without making it a reliable target for the projector. At $N=1600$, `sq_mf` and `cr_nl` have errors of +166.2% and +290.0% and per-mode $r=-0.655,-0.470$ with the planted weight. This also limits what can be learned from their glass correlations.

![Synthetic spectra, integrated errors and disorder-only selections](figures/fig1_synthetic_ground_truth.png)

[Full synthetic data](data/synthetic_benchmark.json) include the other baselines and the frequency curves at $N=1024,\gamma_h=1$.

## 4. Comparisons on model glasses

The glass evidence consists of the archived ensemble spectra, integrals and correlation records in [data](data/). The model is a fixed-box polydisperse inverse-power-law (PIPL) system. Diameters have density proportional to $\sigma^{-3}$ on $[1,2.22]$ and $\sigma_{ij}=(\sigma_i+\sigma_j)(1-0.2|\sigma_i-\sigma_j|)/2$. In terms of $x=r/\sigma_{ij}$, the potential is $x^{-10}+c_0+c_2x^2+c_4x^4$ below $x_c=1.25$, continued by zero with two continuous derivatives. Densities are 0.65 in 2D and 0.58 in 3D. A pair contributes a relative-displacement stiffness block

$$
\phi''(r)\,\hat r\hat r^T+\frac{\phi'(r)}r(I-\hat r\hat r^T).
$$

The longitudinal stiffness varies by bond and the transverse term includes prestress. Neither the bounded unit-spring control nor the planted-subspace identity supplies a calibration for this operator.

**Provenance.** These configurations came from swap Monte Carlo and FIRE quenches. The original record discloses a neighbor-pair accounting error in swap acceptance before the correction in [gen_pipl.cpp](gen_pipl.cpp). It also notes an earlier sign error in the stored affine bulk modulus, which [analyze_glass.py](analyze_glass.py) recomputes from the bonds. Thus $T_p$ labels the preparation runs. We make no claim of exact equilibrium sampling. For the six main $N=1000$ ensembles, the archived maximum RMS forces are below $10^{-12}$, and both the negative-eigenvalue count (cut at $-10^{-7}$) and count with $G_{\rm raw}-P\le0$ are zero. These checks address mechanical stability. They leave the sampling distribution and the interpretation of $w_\alpha$ uncertain.

### 4.1 Dispersion

For $N=1000$, the transverse fits use the peak of the pooled current spectrum. The elastic comparison uses $c_s^{\rm el}=\sqrt{(G_{\rm raw}-P)/\rho}$ with the nonaffine correction in `compute_elastic_moduli`. The two-parameter SQ fit has the form $c_s q+b_s q^3$. IW entries are parameters of the softening fit in §2.1. RMSE is in frequency units over the fitted SQ shells.

| $d$ | $T_p$ | Samples | Mean $c_s^{\rm el}$ | IW $c_s$ / $\xi_s$ | SQ $c_s$ / $b_s$ | RMSE | SQ $c_\ell$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 0.70 | 18 | 3.133 | 3.107 / 15.92 | 3.123 / +0.619 | 0.038 | 8.396 |
| 2 | 0.40 | 16 | 3.222 | 3.098 / 14.62 | 3.175 / +0.517 | 0.034 | 8.254 |
| 2 | 0.12 | 10 | 3.922 | 3.923 / 6.16 | 3.835 / +0.0003 | 0.006 | 8.243 |
| 3 | 0.70 | 6 | 3.198 | 3.147 / 9.43 | 3.070 / +0.203 | 0.027 | 8.601 |
| 3 | 0.45 | 6 | 2.996 | 2.967 / 9.74 | 3.112 / +0.178 | 0.023 | 8.554 |
| 3 | 0.18 | 6 | 3.619 | 3.664 / 6.25 | 3.382 / +0.047 | 0.018 | 8.491 |

The fitted transverse curvature is positive in these records and smaller at the lowest $T_p$. This is a description of the fitted intervals, without a claim of a universal sign or an asymptotic law. The 2D transverse fits use 20, 21 and 20 accepted shells, respectively, from $q=0.160$ up to $1.013,1.026,1.013$. All three 3D transverse fits use six shells from $0.524$ to $1.284$. The longitudinal SQ fits in 2D use a signed cubic on five shells from $0.160$ to $0.453$. Each 3D $N=1000$ file has **one** accepted longitudinal shell ($q\simeq0.524$) and uses a linear fit through the origin (`fit_l_odd.model = linear`, `n_pts = 1`). A nonlinear longitudinal dispersion is unresolved there. Each squared residual is divided by the square of its assigned frequency uncertainty. The code uses the peak-fit uncertainty with a 2% floor, 5% for a grid maximum and 1% if a scale is missing or at most $10^{-6}$ times the frequency. The reported RMSE is unweighted. The audit independently refits the linear and signed-cubic SQ coefficients from the archived peaks.

At the common 2D $T_p=0.70$ shell $q\simeq0.22654$, the saved transverse peak frequencies divided by $q$ are 3.105, 3.093 and 3.077 at $N=1000,4000,8000$. IW gives 2.772, 2.668 and 2.334. This is a comparison at one shell. These data alone cannot isolate the source of the IW changes.

![Transverse phase velocities from current peaks, imposed waves and elasticity](figures/fig2_dispersion_iw_vs_sq.png)

### 4.2 Window weights on the original spectrum

[glass_spectra.csv](data/glass_spectra.csv) gives the frequency-resolved result on each of the six main grids. For each $\omega$, it reports $D$, $D_Q$ and $D_{\rm rest}$ at $\kappa=2,3,5,8$, along with the elastic and two dispersive acoustic references and the PR selection. Only the pair $D_Q,D_{\rm rest}$ is constrained to sum to the total.

Use $[0.25,4.00]$ in 2D and $[0.45,5.50]$ in 3D. The first table uses **direct sums** over the modes inside each window, divided by $N$ and averaged over configurations. The uncertainties shown are sample standard deviations of configuration sums divided by $\sqrt{n_{\rm cfg}}$. They exclude cutoff, dispersion-model and preparation uncertainties. `All` is the mode count in the same window divided by $N n_{\rm cfg}$.

| $d$ | $T_p$ | All | `A_d_2` | `cr_nl` | `sq_adapt` | `sq_mf` | PR < 0.10 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 0.70 | 0.2194 | 0.0616 ± 0.0011 | 0.0700 ± 0.0020 | 0.1082 ± 0.0026 | 0.0795 ± 0.0023 | 0.0008 |
| 2 | 0.40 | 0.2199 | 0.0595 ± 0.0013 | 0.0644 ± 0.0022 | 0.0945 ± 0.0027 | 0.0497 ± 0.0022 | 0.0004 |
| 2 | 0.12 | 0.1805 | 0.0279 ± 0.0012 | 0.0274 ± 0.0020 | 0.0547 ± 0.0033 | 0.0262 ± 0.0027 | 0.0002 |
| 3 | 0.70 | 0.4323 | 0.2201 ± 0.0063 | 0.2591 ± 0.0108 | 0.2764 ± 0.0117 | 0.1898 ± 0.0101 | 0.0022 |
| 3 | 0.45 | 0.4345 | 0.2201 ± 0.0059 | 0.2625 ± 0.0112 | 0.2791 ± 0.0116 | 0.1924 ± 0.0108 | 0.0028 |
| 3 | 0.18 | 0.4000 | 0.1918 ± 0.0061 | 0.2282 ± 0.0109 | 0.2501 ± 0.0118 | 0.1779 ± 0.0109 | 0.0028 |

For example, at $T_p=0.70$, PR < 0.10 selects 14 of 3949 modes in 2D and 13 of 2594 in 3D. These are small selected counts. There are no labels here with which to compute a miss rate. At the same temperature, the 2D adaptive-shell integral 0.1082 differs appreciably from 0.0616 even where mode rankings are similar.

For an acoustic comparison use the **same grid integration** for all columns below, including `A_d_2`. We use the archived 75-point grids from 0.10 to the upper endpoint, mask to the window and apply the trapezoidal rule. Particle spectra use Gaussian widths 0.25 (2D) and 0.32 (3D). Subtraction columns give $D-D_{\rm ph}^{\rm fit}$ integrated with the indicated baseline. The elastic Debye estimate uses the mean transverse elastic speed and $c_\ell^2=[\langle K\rangle+2(d-1)\langle G_{\rm raw}-P\rangle/d]/\rho$.

| $d$ | $T_p$ | Total | `A_d_2` | Elastic Debye | SQ continuum | SQ discrete |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 0.70 | 0.2190 | 0.06167 | −0.0071 | 0.0578 | 0.0604 |
| 2 | 0.40 | 0.2195 | 0.05961 | 0.0035 | 0.0542 | 0.0568 |
| 2 | 0.12 | 0.1811 | 0.02810 | 0.0263 | 0.0195 | 0.0207 |
| 3 | 0.70 | 0.4325 | 0.21946 | 0.1293 | 0.2096 | 0.2225 |
| 3 | 0.45 | 0.4351 | 0.21967 | 0.0675 | 0.2094 | 0.2215 |
| 3 | 0.18 | 0.4011 | 0.19157 | 0.1897 | 0.1668 | 0.1752 |

A numerical match at one cutoff does not select that cutoff. The SQ subtraction columns use the signed fits in §4.1 including the one-point longitudinal fallback. For the **mode diagnostics** `cr_nl` and `sq_*`, the original analysis notes identify 2D $N=1000,T_p=0.70$ as using `odd_cubic` and the other five rows as retaining earlier `bvk` weights. The individual archive files lack this flag, so this provenance is taken from those notes. The supplied analysis code defaults to `odd_cubic` for new runs and accepts `--weight_dispersion bvk` for the older convention. Neither `A_d` nor PR uses these fits.

### 4.3 Within-slice correlations

The archived `slice_corr` entries pool individual harmonic modes across configurations at fixed $d,T_p,N=1000$ in half-open frequency bins. The tables use Pearson correlations with `A_d_2`. CR refers to **raw** $R_\alpha$, and SQ to **`sq_adapt`**. The original selection below has 21 finite CR or SQ comparisons, ranging from **0.794128 to 0.983372** ($r=0.79$–$0.98$). The lower endpoint is the 2D $T_p=0.70$ SQ comparison in $[2.20,3.60)$. The upper one is the 3D $T_p=0.18$ CR comparison in $[1.00,1.80)$. The two rightmost columns are separate comparators.

| $d$ | $T_p$ | Frequency bin | Modes | CR | SQ | `A_v_2` | −PR |
|---:|---:|---|---:|---:|---:|---:|---:|
| 2 | 0.70 | [0.30,0.80) | 173 | 0.975 | 0.937 | 0.673 | 0.856 |
| 2 | 0.70 | [0.80,1.40) | 420 | 0.949 | 0.897 | 0.652 | 0.725 |
| 2 | 0.70 | [1.40,2.20) | 793 | 0.944 | 0.848 | 0.717 | 0.610 |
| 2 | 0.70 | [2.20,3.60) | 1910 | 0.883 | **0.794** | 0.397 | 0.418 |
| 2 | 0.12 | [0.80,1.40) | 161 | 0.946 | 0.974 | 0.629 | 0.756 |
| 2 | 0.12 | [1.40,2.20) | 305 | 0.967 | 0.940 | 0.836 | 0.744 |
| 3 | 0.70 | [0.45,1.00) | 17 | 0.933 | — | 0.735 | 0.692 |
| 3 | 0.70 | [1.00,1.80) | 147 | 0.965 | 0.843 | 0.873 | 0.609 |
| 3 | 0.70 | [1.80,2.80) | 376 | 0.934 | 0.865 | 0.301 | 0.143 |
| 3 | 0.18 | [1.00,1.80) | 62 | **0.983** | 0.939 | 0.897 | 0.799 |
| 3 | 0.18 | [1.80,2.80) | 311 | 0.970 | 0.904 | 0.815 | 0.458 |

**Coverage check.** The original table omitted some bins and intermediate temperatures. Including all 23 saved bins of the six main ensembles gives 44 finite CR or SQ comparisons, **0.185871–0.983372**. The remaining rows are shown here so the narrower range cannot be mistaken for agreement throughout the spectrum.

| $d$ | $T_p$ | Frequency bin | Modes | CR | SQ |
|---:|---:|---|---:|---:|---:|
| 2 | 0.40 | [0.30,0.80) | 143 | 0.978 | 0.958 |
| 2 | 0.40 | [0.80,1.40) | 361 | 0.950 | 0.934 |
| 2 | 0.40 | [1.40,2.20) | 701 | 0.948 | 0.817 |
| 2 | 0.40 | [2.20,3.60) | 1716 | 0.888 | 0.680 |
| 2 | 0.12 | [0.30,0.80) | 42 | 0.957 | 0.981 |
| 2 | 0.12 | [2.20,3.60) | 931 | 0.942 | 0.866 |
| 3 | 0.70 | [2.80,4.20) | 881 | 0.483 | 0.302 |
| 3 | 0.45 | [0.45,1.00) | 19 | 0.891 | — |
| 3 | 0.45 | [1.00,1.80) | 150 | 0.962 | 0.834 |
| 3 | 0.45 | [1.80,2.80) | 372 | 0.939 | 0.867 |
| 3 | 0.45 | [2.80,4.20) | 882 | 0.466 | 0.186 |
| 3 | 0.18 | [2.80,4.20) | 833 | 0.676 | 0.193 |

A dash denotes an undefined or unreported coefficient, excluded from both ranges. The code skips bins with fewer than 10 modes and omits correlations with standard deviation at most $10^{-10}$ in either variable. Both ranges include only the CR and SQ comparisons with `A_d_2`. Binning reduces frequency trends but can leave variation within each bin. The same eigenvectors enter all measures, modes from a configuration are dependent, and a high $r$ can coexist with a large scale error (§3.3).

![Frequency-resolved weights and within-bin correlations in PIPL glasses](figures/fig3_real_glass_decomposition.png)

## 5. Sensitivity and numerical limits

### Cutoff dependence

The following are direct sums as in §4.2, with ratios formed **before rounding**. `A_d_15` in §3 denotes $\kappa=1.5$. The dense glass comparisons start at 2. The columns quantify sensitivity to the subspace choice. They have no confidence-level interpretation.

| $d$ | $T_p$ | $\kappa=2$ | 3 | 5 | 8 | Ratio 2 / 8 |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 0.70 | 0.0616 | 0.0489 | 0.0313 | 0.0170 | 3.62 |
| 2 | 0.40 | 0.0595 | 0.0468 | 0.0289 | 0.0149 | 4.00 |
| 2 | 0.12 | 0.0279 | 0.0172 | 0.0063 | 0.0009 | 30.06 |
| 3 | 0.70 | 0.2201 | 0.1756 | 0.0993 | 0.0507 | 4.34 |
| 3 | 0.45 | 0.2201 | 0.1743 | 0.0976 | 0.0499 | 4.41 |
| 3 | 0.18 | 0.1918 | 0.1462 | 0.0702 | 0.0278 | 6.90 |

For fixed $S,M$, increasing $\kappa$ selects a nested sequence of smaller spans, so each weight is nonincreasing. The size of the decrease is the diagnostic. Even the 2 / 5 ratios range from 1.96 to 4.46. Other estimators also have choices. In 2D at $T_p=0.70$, raising $\gamma_Q$ from 0.85 to 1.25 moves `cr_nl` from 0.0837 to 0.0550, raising $\eta$ from 1.5 to 3 moves `sq_adapt` from 0.1236 to 0.0881, and changing the PR threshold from 0.10 to 0.20 moves the selected count per particle from 0.0008 to 0.0067.

### Size and minimization checks

At $T_p=0.70$ in 2D compare $N=1000$ (18 samples) with $N=4000$ (6). The dense calculation uses each sample's median, with mean 0.025128. The larger calculation fixes the reference at 0.02513 and keeps the largest 360 eigenpairs of $A$. The smallest returned eigenvalue **over all samples** divided by that reference is 4.495. Consequently cuts 2 and 3 are capped in every sample. The minimum alone does not certify that cuts 5 and 8 are uncapped in **every** sample. That would require the largest of the per-sample last eigenvalues to fall below the cut. We give the stored results as a numerical comparison.

The entries below are $100[D_Q(4000)/D_Q(1000)-1]$ in percent using linear interpolation of each stored spectrum at the same $\omega$, before rounding.

| $\omega$ | 0.40 | 0.70 | 1.00 | 1.31 | 1.60 |
|---|---:|---:|---:|---:|---:|
| `A_d_5` | −9.83 | −8.60 | −4.49 | −0.04 | −5.13 |
| `A_d_8` | −9.90 | −8.93 | −4.48 | +0.40 | −3.66 |
| `cr_nl` | −13.24 | −10.63 | −4.99 | −0.62 | −6.79 |

The $N=8000$ records have limited mode coverage (upper usable frequency about 1.03 at $T_p=0.70$), an unreliable longitudinal fit and no bond-projector spectrum. One configuration reached RMS force $2.55\times10^{-11}$. In 3D at $T_p=0.70$ the $N=1000$ to 2000 comparison gives 0.2096 to 0.1972 for the SQ continuum subtraction, 0.1898 to 0.1803 for `sq_mf` and 0.2591 to 0.2485 for `cr_nl`. There is no `A_d` comparison at these two 3D sizes. The $N=4000$ 3D record used linear solves only. These tests do not establish size-independent glass weights.

The archived paired tolerance summary concerns 10 configurations of the 2D $N=1000,T_p=0.70$ run. It records `A_d_2` of 0.06287 at both RMS-force tolerances $10^{-12}$ and $10^{-10}$, with a relative shift of about −0.024% for `sq_trough`. The [archived subset](data/paired_g12_summary.json) preserves the tighter-tolerance means and standard errors from the posted summary. The full 18-configuration mean is **not** a paired reference. This limited numerical check does not address the preparation error.

## 6. Operational protocol and reproduction

1. **Specify the inputs.** State the interaction, bond list and unweighted $S$, mass convention, boundary conditions, nullspace removal and the frequency coverage. Use full positive modes or solve with the full Hessian on the translation-free space. Replacing $M^+$ by a truncated low-mode sum changes $A$.
2. **Report the spectrum as a family.** State the reference median or its external value, $\kappa$, the selected dimension and any numerical cap. For a sparse solve, check the last returned eigenvalue in each configuration. Report $D_Q(\omega;\kappa)$ at several thresholds and retain the original frequencies. Use the same kernel for its complement. For a repeated harmonic eigenvalue report the whole multiplet.
3. **Check selectivity.** Include controls spanning the relevant stiffness variation. The bound in §3.2 can make a narrow host test empty by design. A wider host can pass the same cutoff with no plant. Even a high $r$ in the planted test should be accompanied by an integral error. A threshold optimal on these lattices has no established transfer to a glass.
4. **Estimate the acoustic spectrum separately.** Fit the resolved current peaks with a dispersion that allows curvature. Give the fit range, missing shells and any branch fallback. Compare with linear and discrete baselines, checking stability to the analysis window. Use CR, SQ and PR as diagnostics. Agreement or disagreement leaves the absolute normalization in question.

### Reproducing the data

Run in the folder containing this file. The numerical checks use Python 3, NumPy 2, SciPy and Matplotlib. Set one thread for the linear algebra libraries.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 review_checks.py
python3 summarize_results.py
python3 verify_results.py
python3 make_figures.py
```

- [review_checks.py](review_checks.py) recomputes the small host and uniform-plant experiments and the signed resonant check. It compares to [the per-seed data](data/review_checks.json). Use `--write` to regenerate them.
- [verify_results.py](verify_results.py) recalculates synthetic statistics from [the mode arrays](data/synthetic_modes.npz), checks the glass grid integrals and extracts the two ranges of slice correlations. [summarize_results.py](summarize_results.py) builds [summary_tables.json](data/summary_tables.json) and [glass_spectra.csv](data/glass_spectra.csv) from the supplied records. [make_figures.py](make_figures.py) redraws the three figures.
- For a full synthetic recalculation, run `python3 benchmark_synthetic.py` before the commands above. This is the more expensive option. It builds all ten seeded cases, diagonalizes the Hessians and recalculates the comparisons. It uses the SVD of §2.2 and also exports `cr_nl` and `sq_mf` in the mode table.
- To reproduce just the projector tests, run `python3 recompute_projectors.py --out-dir work` and then `python3 verify_results.py --synthetic-dir work`. [recompute_projectors.py](recompute_projectors.py) rebuilds the same ten seeded systems and solves the pinned problem in §3.1. It compares medians, ranks and per-mode and spectral metrics against the saved SVD summaries. The supplied [mode table](data/synthetic_modes.npz) uses this second solve. Arrays are keyed by case name and the column order is `mode_columns` in [synthetic_benchmark.json](data/synthetic_benchmark.json). The original comparison-method summaries are retained. The audit reconstructs the acoustic subtractions from their fit coefficients.
- **Archive boundary.** The `glass_*.json` files are the provided ensemble-level inputs to the glass tables. Historical directory names are metadata only. Missing values are stored as JSON null. They contain sampled curves, fit parameters, mode-sum statistics and slice coefficients. They do not contain the original binary configurations or the individual mode vectors. The saved correlation **ranges** can be recomputed from the coefficients. We use those coefficients as inputs. We refit individual correlations from mode data only in the separate example below. New simulations using the corrected swap code need not reproduce the historical samples.

**Reproducible glass example.** A [separate 2D run](data/example/) with the corrected generator includes a configuration, a mode table and its summary. In this single $N=256$ example there are 81 modes in $[0.25,4.00]$. At $\kappa=2,3,5,8$ the ranks are 80, 41, 20 and 10, and the direct window sums per particle are 0.08883, 0.06044, 0.03552 and 0.01856. Ranks refer to the full space. The independent pinned solve checks the weights on the original modes. This example exercises the analysis pipeline and is excluded from the ensemble comparisons.

```bash
mkdir -p work/cfg
g++ -O3 -std=c++17 gen_pipl.cpp -o work/gen_pipl
work/gen_pipl 2 256 0.70 1 1000 0 work/cfg 42 1e-12 60000
python3 analyze_glass.py work/cfg work/example.json --max_cfg 1 --run_A 1 \
  --run_phm 0 --sigma_w 0.25 --q_disp_max 2.0 --q_fit_max 1.2 --w_hi 4.0 \
  --mode_file work/example_modes.npz
python3 verify_results.py --example-dir work
```

## 7. What remains open

The method specifies how much of a mode lies in a chosen span. It leaves unresolved how much of that span represents localized cores with elastic tails in a prestressed glass, how to separate these from weak bonds and ordinary elastic heterogeneity, and how to set a cutoff without known targets. A weak tail is particularly sensitive to background. A finite PHM seed budget also limits that comparison. The glass evidence is restricted to fixed-box inherent structures from one repulsive model family. Other bonding chemistries, stability when cell strains are allowed and microscopic weights from scattering data alone remain outside this test.
