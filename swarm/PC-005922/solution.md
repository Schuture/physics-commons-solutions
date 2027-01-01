# Persistence of Landau Damping versus Stochastic-Echo Fluidization in Sub-Larmor Kinetic Plasma Turbulence (`PC-005922`)

## Executive Summary

We investigate the open spatial-partitioning and high-Hermite-order questions of **PC-005922** within the three-dimensional low-$\beta$, drift-kinetic **Kinetic Reduced Electron Heating Model (KREHM)**—the exact model of Zocco & Schekochihin (2011), Zhou, Liu & Loureiro (2023, PNAS 120, e2220927120), and Adkins, Meyrand & Squire (2025, ApJ 990:138)—combining **four exact analytical theorems** (symbolically verified to zero residual in [`theory_proofs.py`](theory_proofs.py)) with a **31-run, independently validated 3D pseudospectral KREHM campaign** ([`krehm3d.c`](krehm3d.c), $48^2\times 16$ through $128^2\times 32$, $M=16\text{--}128$, $\beta_e m_i/m_e \in [0.5, 400]$) audited directly against a **structureless jointly Gaussian and common-phase-randomized surrogate baseline** ([`surrogate_baseline.py`](surrogate_baseline.py)).

### Revised Direct Answers to the Open Problem (`still_open`)

1. **Structureless Baseline Audit of Low-Kurtosis Sub-Ion Runs (Why Raw $m=1\to 2$ Shares Are Not Enrichment):**  
   By **Theorem 4**, for *any* statistically homogeneous, jointly Gaussian random fields with **no current sheets** ($K_{J_z} = 3$), the antisymmetric $m=1\to 2$ Hermite flux $\Gamma_{3/2}(\mathbf{x}) = -\frac{\rho_s}{\sqrt{2}}[J_z\tilde{\nabla}_\parallel g_2 - g_2\tilde{\nabla}_\parallel J_z]$ (which contains $J_z$ explicitly as a factor) already places
   $$F_{\Gamma,\rm Gauss}^{(m=1)}(\theta) = \mathrm{erfc}\!\left(\frac{\theta}{\sqrt{2}}\right) + \frac{\theta}{\sqrt{2\pi}}e^{-\theta^2/2}$$
   inside $|J_z| > \theta J_{\rm rms}$: **$55.93\%$** inside $|J_z|>J_{\rm rms}$ ($\theta=1$), **$15.35\%$** inside $|J_z|>2J_{\rm rms}$ ($\theta=2$), and **$26.96\%$** inside the top $10\%$ of $|J_z|$. Across our 20 purely sub-ion / low-kurtosis KREHM runs ($K_{J_z} = 2.78\text{--}3.20$), the reported $m=1\to 2$ shares ($55.4\%\text{--}58.0\%$ at $\theta=1$, $13.8\%\text{--}17.6\%$ at $\theta=2$) show **no systematic excess** ($\Delta F_\Gamma \in [-0.5\%, +2.1\%]$ at $\theta=1$, $[-1.5\%, +2.3\%]$ at $\theta=2$) over this structureless Gaussian baseline. Direct online common-phase-randomized surrogate tests (`Surr_S25_64_M32`, $K_{J_z}=3.04$; `Surr_Adk_b1_64_M32`, $K_{J_z}=3.17$; independently verified in pure NumPy to Parseval invariance $\le 4.3\times 10^{-16}$) confirm that the **entire $m=1\to 2\to 3\to 5\to 7\dots$ monotonic decay** in those low-kurtosis runs is reproduced by the structureless surrogate through decaying linear two-point correlations $\mathrm{Corr}(J_z, g_m)$ (top-10% excess $\Delta F_\Gamma(m=1) = +1.0\%\pm 0.7\%$, $\Delta F_\Gamma(m=7) = +0.7\%\pm 0.2\%$, $\Delta F_{\rm diss} = +0.1\%\pm 0.3\%$ on `Surr_S25_64_M32`). Consequently, those low-kurtosis runs do **not** show current-sheet enrichment and cannot by themselves settle whether phase-mixing flux concentrates at intermittent current sheets.

2. **Resolution-Checked Intermittent Current Sheets ($K_{J_z} \gg 3$): Genuine Positive Excess Coexisting with Bulk Phase Mixing:**  
   Purely sub-ion forcing ($k_f \rho_i > 1$) yields an infrared-weighted current spectrum $E_J(k_\perp) = k_\perp^2 E_B(k_\perp) \propto k_\perp^{-2/3\text{ to }-1}$ dominated by Gaussian forcing modes ($K_{J_z} \approx 2.8\text{--}3.2$; even purely sub-ion coherent 3D Orszag–Tang `CS_OT_subion_96_M16` with $k_0\rho_i=1.25$ stays sub-Gaussian at $K_{J_z}=2.64$). Genuine intermittent current sheets arise in KREHM via a **trans-ion RMHD $\to$ sub-ion KAW cascade** ($k_f\rho_i < 1$, where $E_J \propto k_\perp^{+1/3}$ peaks near $k_\perp\rho_i \sim 1$ and extends down to $k_\perp d_e \sim 1$):
   - **Coherent 3D Orszag–Tang trans-ion collapse ($\rho_i=0.12, d_e=0.03, \beta_e m_i/m_e=16$, checked from scratch across $N_\perp: 64^2 \to 96^2 \to 128^2$ resolving $k_{\max} d_e = 0.63 \to 0.93 \to 1.26$, parallel $N_z: 16 \to 32$, and Hermite $M: 16 \to 32$):** Develops clearly intermittent current sheets whose kurtosis increases monotonically with spatial resolution across identical snapshot times $t \in [0.90, 1.38]$: mean $K_{J_z} = \mathbf{5.90 \to 7.06 \to 7.72}$ (peak $\mathbf{6.65 \to 8.37 \to 9.41}$; surrogate $K^{\rm surr} = 2.99\text{--}3.04$). Doubling parallel resolution $N_z = 16 \to 32$ at $64^2$ (`CS_OT_64_nz32_M16`) confirms full parallel convergence ($K_{J_z} = 5.90 \to 6.20$, peak $7.03$; matched 5-snapshot top-10% excess $+16.7\%$ at $m=1$, $+8.1\%$ at $m=7$, $+5.3\%$ for $D_\nu$, and exact $+9.6\%$ late-window heating excess; strictly sub-ion $K_{J_z}^{\rm sub}=9.19$). Comparing at equal volume (top $10\%$ of $|J_z|$) against the common-phase-randomized surrogate (`S2`), **every Hermite order $m=1\dots 15$ and collisional heating $D_\nu$ shows a clear, resolution-robust positive excess that strengthens with resolution**:
     - Matched 5-snapshot average ($64^2 \to 96^2 \to 128^2$, $M=16$): $\Delta F_\Gamma(m=1) = \mathbf{+15.9\% \to +18.5\% \to +19.8\%}$, $\Delta F_\Gamma(m=3) = \mathbf{+12.5\% \to +14.9\% \to +16.0\%}$, $\Delta F_\Gamma(m=7) = \mathbf{+8.1\% \to +9.9\% \to +10.8\%}$, $\Delta F_{\rm diss} = \mathbf{+5.7\% \to +6.7\% \to +7.1\%}$; at $|J_z|>2J_{\rm rms}$ ($V \approx 4.7\%$), $\Delta F_\Gamma(m=7) = \mathbf{+5.9\% \to +7.5\% \to +8.3\%}$ and $\Delta F_{\rm diss} = \mathbf{+4.5\% \to +5.3\% \to +5.6\%}$.
     - At peak collapse ($t=1.26\text{--}1.38$, $128^2\times 16$, $K_{\rm mean}=8.00$), top-10% shares reach **$49.1\%$ vs $27.0\%$** surrogate at $m=1$ ($\Delta = +22.1\%$), **$37.1\%$ vs $17.6\%$** at $m=3$ ($\Delta = +19.6\%$), **$28.8\%$ vs $12.6\%$** at $m=7$ ($\Delta = +16.3\%$, $2.3\times$ surrogate), and **$24.1\%$ vs $11.5\%$** for $D_\nu$ ($\Delta = +12.6\%$, $2.1\times$ surrogate). Even after subtracting the heavy-tailed $J_z^2$ linear-factor weighting $\frac{1}{2}F_{E_1} + \frac{1}{2}V$ at $m=1$, a $+12.9\%$ structural excess remains.
     - **Strictly sub-ion filtered ($k_\perp\rho_i \ge 1$, i.e. $k_\perp \ge 8.3$) on the $128^2\times 16$ checkpoint:** Sub-ion current kurtosis reaches **$K_{J_z}^{\rm sub} = 12.72$** ($\max/\mathrm{rms} = 12.41$, vs surrogate $2.99$), with top-10% excesses **$\Delta F_\Gamma^{\rm sub}(m=1) = +27.9\%$** ($54.6\%$ vs $26.7\%$), **$\Delta F_\Gamma^{\rm sub}(m=3) = +25.5\%$**, **$\Delta F_\Gamma^{\rm sub}(m=7) = +23.1\%$** ($34.5\%$ vs $11.4\%$, $3.0\times$ surrogate), and **$\Delta F_{\rm diss}^{\rm sub} = +21.4\%$** ($32.8\%$ vs $11.4\%$, $2.9\times$ surrogate).
     - **Hermite $M$-dependence ($M=16 \to 32$ at $64^2\times 16$):** Flux excesses $\Delta F_\Gamma(m=1, 3, 7)$ are identical to four digits ($M$-converged), while $\Delta F_{\rm diss}(\text{top }10\%)$ declines modestly (late peak-collapse snaps: $+9.6\% \to +6.0\%$; 5-snap average $+5.7\% \to +1.7\%$ including transient cascade lag to $m\sim 30$), consistent with **parallel-streaming export** ($\mathcal{T}_\parallel/|\mathcal{T}_{E\times B}| = 7.2\text{--}8.0\times$ at $128^2$) delocalizing part of the kinetic free energy along $\hat{\mathbf{b}}$ over longer $\tau_{\rm pm}(M)\propto\sqrt{M}$.
     - **Advection weakening & persistent bulk phase mixing:** Unlike the flat low-$K$ runs, unbiased advection-to-phase-mixing ratios drop by **$27\text{--}31\%$** inside intermittent sheets ($\chi_{\rm geom}: 1.25 \to 0.88$ and $\langle\mathrm{adv}\rangle/\langle\mathrm{pm}\rangle: 1.56 \to 1.14$ at $m=7$ on `CS_OT_128_M16`), directly supporting moderate local advection weakening around sharp sheets (Zhou, Liu & Loureiro 2023). Simultaneously, local echo cancellation stays weak in both sheets and bulk ($R_{\rm loc}^{\rm in}=0.026$, $R_{\rm loc}^{\rm out}=0.025$ at $m=7$ on `CS_OT_128_M16`), and **$55.8\%\text{--}62.3\%$ of $m=7$ flux and $60.6\%\text{--}68.2\%$ of collisional heating still occur outside $|J_z|>J_{\rm rms}$** ($65.5\%\text{--}67.2\%$ outside the top $10\%$ even strictly at $k_\perp\rho_i\ge 1$).
   - **Forced steady trans-ion runs (`CS_F_64_M16`, `CS_F_96_M16` at $\rho_i=0.15, d_e=0.0375$; and wider-RMHD `CS_F_r08_64_M16` at $\rho_i=0.08, d_e=0.02$, all $\beta_e m_i/m_e=16$):** Reach only modest intermittency ($K_{J_z} = 3.78$ at $64^2$, $3.47$ at $96^2$, rising to $K_{J_z} = 4.12$, peak $4.99$ at wider RMHD range $\rho_i=0.08$ where $k_{\max}\rho_i=1.71, k_{\max}d_e=0.43$; strictly sub-ion $K_{J_z}^{\rm sub} = 3.69\text{--}3.95$) because random Gaussian forcing at $k_f\in[1,1.5]$ continually refreshes low-$k$ current on CPU-scale grids, showing small but statistically consistent positive excesses that scale smoothly with $K_{J_z}$ (Fig. 4c: $\Delta F_\Gamma(m=7,\text{top }10\%) = +1.2\%\pm 0.1\%$ at $K=3.47$, $+2.5\%\pm 0.3\%$ at $K=3.78$, $+3.2\%\pm 0.7\%$ at $K=4.12$; $\Delta F_{\rm diss}(\text{top }10\%) = +1.6\%\to +2.7\%\to +3.7\%$). Strongly intermittent *forced steady* KREHM turbulence ($K_{J_z}\gg 5$ while resolving $d_e$) therefore remains an open high-$Re$ regime ($N_\perp\ge 256\text{--}512$).

3. **Resolution of Adkins, Meyrand & Squire (2025, Sec. 3.1.4)'s Open $M \to \infty$ Caveat:**  
   At $\beta_e m_i/m_e = 1.0$, extending $M = 16 \to 32 \to 64 \to 128$ confirms that $D_{\rm coll}/D_{\rm tot}$ decreases monotonically toward zero (**$19.4\% \to 13.4\% \to 6.7\% \to 2.0\%$**), **not** via stochastic-echo fluidization ($\Gamma_{m+1/2} > 0$ for all $m = 1 \dots 127$, $\Gamma_{3/2}/\varepsilon = 0.65\text{--}0.84$, $R_{\rm loc} \to 0.003$), but via a $\nu_\perp$-independent 2D $(k_\perp, m)$ perpendicular kinetic cascade ($D_\perp^{\rm kin}/D_{\rm tot} = 40.2\% \to 63.0\%$, invariant within $\sim 1\%$ under a **$22.7\times$** reduction of $\nu_\perp$ on $96^2\times 24$).

---

## 1. Governing 3D KREHM Equations and Dimensionless Conventions

We solve the exact 3D Kinetic Reduced Electron Heating Model (Zocco & Schekochihin 2011; Zhou, Liu & Loureiro 2023, `arXiv:2208.02441` Eqs. 1–10; Adkins, Meyrand & Squire 2025, `arXiv:2504.16177` Sec. 2) on a triply periodic box $(x, y, z) \in [0, 2\pi)^3$ with $\tau \equiv T_{0i}/T_{0e} = 1$, $\rho_s \equiv \rho_i/\sqrt{2\tau}$, electron skin depth $d_e$, and streaming parameter
$$\Lambda \equiv \frac{\sqrt{2}\,\rho_s}{d_e} = \frac{\rho_i}{\sqrt{\tau}\,d_e} = \sqrt{\frac{\beta_e m_i}{m_e}}, \qquad \beta_e \frac{m_i}{m_e} = \Lambda^2.$$

With $\hat{\Phi}_{\mathbf{k}} = \bar{\tau}(k_\perp)\hat{n}_{\mathbf{k}}$, $\bar{\tau}^{-1}(k_\perp) = (1 - \Gamma_0(\alpha))/\tau$, $\alpha = \frac{1}{2}k_\perp^2\rho_i^2$, $\Gamma_0(\alpha) = I_0(\alpha)e^{-\alpha}$, $\psi \equiv (1 - d_e^2\nabla_\perp^2)A$, $J_z \equiv -\nabla_\perp^2 A$, $g_1 \equiv -d_e J_z = d_e \nabla_\perp^2 A$, $\mathbf{v}_E = (-\partial_y\Phi, \partial_x\Phi, 0)$, $\hat{\mathbf{b}} = (\partial_y A/\rho_s, -\partial_x A/\rho_s, 1)$, and $\tilde{\nabla}_\parallel Q \equiv \hat{\mathbf{b}}\cdot\nabla Q = \partial_z Q - \rho_s^{-1}\{A, Q\}$ (related to standard KREHM sign conventions by an exact reflection isomorphism preserving all quadratic invariants and dispersion roots), the energy-conserving hierarchy implemented in [`krehm3d.c`](krehm3d.c) is
$$\frac{\partial n}{\partial t} + \{\Phi, n\} = \rho_s \tilde{\nabla}_\parallel (\nabla_\perp^2 A) - \nu_\perp(-\nabla_\perp^2)^{h_\perp} n + f_n, \tag{1}$$
$$\frac{\partial \psi}{\partial t} - d_e^2\{\Phi, \nabla_\perp^2 A\} = -\rho_s \tilde{\nabla}_\parallel \!\left(\Phi + n - \sqrt{2}\,g_2\right) - \nu_\perp(-\nabla_\perp^2)^{h_\perp} \psi + f_\psi, \tag{2}$$
$$\frac{\partial g_m}{\partial t} + \{\Phi, g_m\} + \frac{\Lambda}{\sqrt{2}}\,\tilde{\nabla}_\parallel\!\left(\sqrt{m+1}\,g_{m+1} + \sqrt{m}\,g_{m-1}\right) = -\nu_\perp(-\nabla_\perp^2)^{h_\perp} g_m - \nu_m g_m \quad (2 \le m \le M), \tag{3}$$
with $g_{M+1}\equiv 0$, $h_\perp = 4$, and $\nu_m = \nu_{\rm coll}(m/M)^6$ ($m \ge 3$, hypercollisions) or $\nu_m = \nu_{\rm LB}\,m$ ($m\ge 3$, Lenard–Bernstein). Ideal free energy $W = W_{\rm fl} + W_{\rm kin} = \frac{1}{2}\int[\Phi n + n^2 + |\nabla_\perp A|^2 + d_e^2(\nabla_\perp^2 A)^2 + \sum_{m=2}^M g_m^2]\,d^3x$ is conserved identically ($\frac{dW}{dt} = 0$).

---

## 2. Exact Analytical Theorems (Symbolically Verified to Zero Residual)

All four theorems below are proved symbolically with **exact zero residual** in [`theory_proofs.py`](theory_proofs.py) and numerically verified to machine precision on nonlinear 3D checkpoints in [`validate_krehm.py`](validate_krehm.py), [`highpass_cs_analysis.py`](highpass_cs_analysis.py), and [`surrogate_baseline.py`](surrogate_baseline.py).

### Theorem 1 (Exact Local Free-Energy Continuity & Unique Antisymmetric Hermite Flux)

*For every $m \ge 2$ of Eq. (3), $e_m(\mathbf{x}, t) \equiv \frac{1}{2}g_m^2$ obeys*
$$\frac{\partial e_m}{\partial t} + \nabla\cdot\!\left(\mathbf{v}_E e_m + \hat{\mathbf{b}}\,\mathcal{S}_{\parallel, m}\right) + \Gamma_{m+1/2}(\mathbf{x}) - \Gamma_{m-1/2}(\mathbf{x}) = -d_{\perp, m}(\mathbf{x}) - d_{\nu, m}(\mathbf{x}), \tag{4}$$
$$\mathcal{S}_{\parallel, m} = \frac{\Lambda}{2\sqrt{2}}\!\left(\sqrt{m+1}\,g_m g_{m+1} + \sqrt{m}\,g_{m-1} g_m\right), \qquad \Gamma_{m+1/2} = \frac{\Lambda}{2}\sqrt{\frac{m+1}{2}}\!\left[g_m\tilde{\nabla}_\parallel g_{m+1} - g_{m+1}\tilde{\nabla}_\parallel g_m\right]. \tag{5}$$

Summing Eq. (4) over $m = 2 \dots M$ inside any region $\Omega_\theta = \{|J_z| > \theta J_{\rm rms}\}$ yields
$$\int_{\Omega_\theta} (\Gamma_{3/2} - d_\nu - d_\perp^{\rm kin})\,d^3x = \underbrace{\int_{\Omega_\theta}\nabla\cdot(\mathbf{v}_E E_{\rm kin})\,d^3x}_{\mathcal{T}_{E\times B}(\theta)} + \underbrace{\int_{\Omega_\theta}\nabla\cdot\!\left(\hat{\mathbf{b}}\sum_{m=2}^M\mathcal{S}_{\parallel, m}\right)d^3x}_{\mathcal{T}_\parallel(\theta)} + \int_{\Omega_\theta}\frac{\partial E_{\rm kin}}{\partial t}\,d^3x. \tag{6}$$

### Theorem 2 (Exact Pointwise $m$-Invariance & Parallel-Wronskian Form under Phase-Mixing Balance)

*Under the lowest-order phase-mixing recurrence $\tilde{\nabla}_\parallel(\sqrt{m+1}\,g_{m+1} + \sqrt{m}\,g_{m-1}) = 0$ ($g_{m+1} = -\sqrt{m/(m+1)}\,g_{m-1}$), Eq. (5) is identically $m$-invariant:*
$$\Gamma_{m+1/2}(\mathbf{x}) \equiv \Gamma_{3/2}(\mathbf{x}) = -\frac{\rho_s}{\sqrt{2}}\!\left[J_z(\mathbf{x})\,\tilde{\nabla}_\parallel g_2(\mathbf{x}) - g_2(\mathbf{x})\,\tilde{\nabla}_\parallel J_z(\mathbf{x})\right] \qquad \forall m \ge 1. \tag{7}$$

In dynamic 3D turbulence, propagating a Hermite packet from $m=2$ to $m$ requires $\tau_{\rm pm}(m) \sim \sqrt{2m}/(|k_\parallel|\Lambda)$, displacing it along $\hat{\mathbf{b}}$ by $\Delta s_\parallel(m) \sim \sqrt{2m}\,\ell_\parallel$ and breaking Eq. (7) progressively with $m$.

### Theorem 3 (Exact 3-Factor Decomposition of $\chi_m(\mathbf{x})$ & Quasi-1D Sheet Floor)

*At any point $\mathbf{x}$ and Hermite order $m$, Zhou, Liu & Loureiro (2023, Fig. 8)'s advection-to-phase-mixing ratio factorizes identically as*
$$\chi_m(\mathbf{x}) \equiv \frac{|\{\Phi, g_m\}|}{\frac{\Lambda}{\sqrt{2m}}|\tilde{\nabla}_\parallel g_m|} = \frac{\sqrt{2m}}{\Lambda}\,\underbrace{\frac{\rho_s|\nabla_\perp\Phi|}{|\nabla_\perp A|}}_{\mathcal{R}_{\rm amp}}\;\underbrace{\frac{|\sin\theta_{\Phi, g_m}|}{|\sin\theta_{A, g_m}|}}_{\mathcal{R}_{\rm align}}\;\underbrace{\frac{|\rho_s^{-1}\{A, g_m\}|}{|\partial_z g_m - \rho_s^{-1}\{A, g_m\}|}}_{\mathcal{R}_{\rm nl}}. \tag{8}$$
*On any strictly quasi-1D perpendicular sheet ($\Phi, A, g_m$ depending only on $(x,z)$) with $\partial_z g_m \neq 0$, both perpendicular Poisson brackets vanish so $\mathcal{R}_{\rm nl}=0$ and $\chi_m\equiv 0$ while $|\tilde{\nabla}_\parallel g_m|=|\partial_z g_m|>0$.*

### Theorem 4 (Exact Jointly Gaussian Structureless Baseline)

*Let $(X, U, V)$ be zero-mean jointly Gaussian random variables with $\mathbb{E}[X^2]=1$, and define the linear-projection covariance fraction $c \equiv \mathbb{E}[XU]\mathbb{E}[XV]/\mathbb{E}[UV]$. Then for any threshold $\theta > 0$,*
$$\frac{\mathbb{E}[UV\,\mathbf{1}_{|X|>\theta}]}{\mathbb{E}[UV]} = \mathrm{erfc}\!\left(\frac{\theta}{\sqrt{2}}\right) + c\,\sqrt{\frac{2}{\pi}}\,\theta e^{-\theta^2/2}. \tag{9}$$
*Applied to $X = J_z/J_{\rm rms}$ and the antisymmetric $m=1\to 2$ flux $\Gamma_{3/2} = -\frac{\rho_s}{\sqrt{2}}(J_z\tilde{\nabla}_\parallel g_2 - g_2\tilde{\nabla}_\parallel J_z)$ of statistically homogeneous jointly Gaussian fields obeying KREHM reflection symmetry ($z\to -z, A\to -A, g_m\to (-1)^m g_m$):*
1. *By integration by parts, the two terms have equal volume average $\frac{1}{2}\langle\Gamma_{3/2}\rangle$. Term 1 ($U = J_z$) has $c_1 = 1$, whereas Term 2 ($\mathbb{E}[J_z\tilde{\nabla}_\parallel J_z] = 0$, $\mathbb{E}[J_z g_2] = 0$) has $c_2 = 0$, giving $c = 1/2$ and*
$$F_{\Gamma,\rm Gauss}^{(m=1)}(\theta) = \mathrm{erfc}\!\left(\frac{\theta}{\sqrt{2}}\right) + \frac{\theta}{\sqrt{2\pi}}e^{-\theta^2/2}, \qquad F_{\Gamma,\rm Gauss}^{\rm raw,(m=1)}(\theta) = \mathrm{erfc}\!\left(\frac{\theta}{\sqrt{2}}\right) + \sqrt{\frac{2}{\pi}}\,\theta e^{-\theta^2/2}. \tag{10}$$
*Numerically, with **no current sheets whatsoever**:*
- *At $\theta = 1$: $V = 31.73\%$, $F_{\Gamma,\rm Gauss}^{(m=1)} = \mathbf{55.93\%}$ ($1.763\times$ volume), $F_{\rm raw,\rm Gauss}^{(m=1)} = \mathbf{80.13\%}$.*
- *At $\theta = 2$: $V = 4.55\%$, $F_{\Gamma,\rm Gauss}^{(m=1)} = \mathbf{15.35\%}$ ($3.373\times$ volume), $F_{\rm raw,\rm Gauss}^{(m=1)} = \mathbf{26.15\%}$.*
- *At top $10\%$ quantile ($\theta_{0.10} = \sqrt{2}\mathrm{erfc}^{-1}(0.10) = 1.6449$): $F_{\Gamma,\rm Gauss}^{(m=1)} = \mathbf{26.96\%}$ ($2.70\times$).*
2. *For higher orders $m \ge 2$, non-zero two-point linear correlations $\mathrm{Corr}(J_z, g_m)$ and $\mathrm{Corr}(J_z, \tilde{\nabla}_\parallel g_m)$ produce $c_m > 0$ that decays toward $0$ with $m$ even in a completely structureless Gaussian random field. Likewise, the $m=1\to 2$ parallel-streaming divergence alone yields a positive Gaussian baseline $\int_{|J_z|>\theta}\frac{1}{2}\tilde{\nabla}_\parallel(g_1 g_2)\,d^3x / \langle\Gamma_{3/2}\rangle = +\frac{\theta}{\sqrt{2\pi}}e^{-\theta^2/2} = +24.20\%$ at $\theta=1$.*

**Direct Phase-Randomized Surrogate Construction (`S2` and `S1`):**  
To isolate genuine coherent-structure concentration from all two-point linear correlations at every $m$ and in $d_\nu(\mathbf{x})$, we construct **common-phase-randomized surrogates** (`S2`) both online at every snapshot in [`krehm3d.c`](krehm3d.c) (4 independent Hermitian-symmetric random phase realizations per snapshot via a separate PRNG leaving trajectories bit-for-bit unchanged) and independently in pure NumPy in [`surrogate_baseline.py`](surrogate_baseline.py) (8 realizations, also auditing primary-field surrogate `S1`). Multiplying $(J_z, g_m, \tilde{\nabla}_\parallel g_m)$ at each wavevector $\mathbf{k}$ by the **same** unit-modulus random phase $e^{i\theta_{\mathbf{k}}}$ destroys all coherent current sheets ($K_{J_z}^{\rm surr} \to 3.00$) while preserving **all two-point auto- and cross-spectra**, exact mean flux $\langle\Gamma_{m+1/2}^{\rm surr}\rangle = \langle\Gamma_{m+1/2}\rangle$, and exact mean heating $\langle d_\nu^{\rm surr}\rangle = \langle d_\nu\rangle$ to machine precision ($\le 7.4\times 10^{-16}$ by Parseval's theorem). Because intermittent fields have smaller $V(|J_z|>J_{\rm rms})$ than Gaussian fields, we evaluate the **excess over the structureless baseline** $\Delta F = F_{\rm true} - F_{\rm surr}$ at both fixed thresholds ($\theta = 1, 2, 3$) and **equal-volume top quantiles** ($q = 1\%, 5\%, 10\%, 20\%, 30\%$ of $|J_z|$).

---

## 3. Numerical Method & Exact Validation

Eqs. (1)–(3) are solved in C99 + FFTW3 + OpenMP ([`krehm3d.c`](krehm3d.c)) with exact $\Gamma_0(\alpha)$ ($<10^{-15}$), $2/3$ dealiasing, integrating-factor RK4, CFL timestepping, and OU Elsässer forcing (`mode=0`) or coherent 3D Orszag–Tang initial conditions (`mode=3`, and Alfvén-equipartitioned `mode=4` where $\Phi = A_0[\cos x + \cos y + 0.30(\cos(x+z)+\cos(y-z)) + 0.15\sin(2x-y+z)]$ and $A = A_0\rho_s[\cos x + 0.5\cos 2y + 0.25(\cos(x+y+z)+\cos(x-y-z))]$ so $W_\phi \approx W_B$ and $\delta B_\perp/B_0 \sim v_E \sim A_0$).

### Table 1: Exact Conservation, Continuity Identity, Linear KAW, & Parseval Surrogate Validation

| Benchmark Test | Exact / Theoretical | Numerical Result | Error / Scaling |
|---|---|---|---|
| Ideal free-energy conservation ($\Delta t = 2\times 10^{-3} \to 10^{-3} \to 5\times 10^{-4}$) | $\Delta W/W_0 = 0$ | $2.91\times 10^{-8} \to 9.13\times 10^{-10} \to 2.87\times 10^{-11}$ | Halving ratios $31.86, 31.78$ (exact RK4 $2^5=32$) |
| Theorem 1 pointwise continuity & $\langle\Gamma^{\rm anti}\rangle = \langle\Gamma^{\rm raw}\rangle$ ($m=3$) | $0$ | $3.3\text{--}7.7\times 10^{-16}$, $0\text{--}3.4\times 10^{-15}$ | Machine precision |
| Linear KAW dispersion & Landau damping ($k_\perp d_e = 0.2\text{--}1.6, M=64$) | Faddeeva $Z(\zeta)$ | $\delta\omega \le 1.15\times 10^{-3}$, $\delta\gamma \le 1.81\times 10^{-3}$ | Verified across 4 wavenumbers |
| Surrogate `S2` Parseval invariance of $\langle\Gamma_m\rangle$ and $\langle D_\nu\rangle$ | $0$ | $\le 7.36\times 10^{-16}$, $\le 5.16\times 10^{-16}$ | Machine precision across all 11 audited checkpoints |

---

## 4. Main Results

### 4.1 Structureless Baseline Audit of Low-Kurtosis Sub-Ion Runs (Review Point 1)

![Structureless surrogate baseline on low-K sub-ion runs versus genuine positive excess in intermittent current sheets](figures/fig1_spatial_delocalization.png)

**Figure 1a** compares two representative forced purely sub-ion runs equipped with online phase-randomized surrogates (`Surr_S25_64_M32` at $\beta_e m_i/m_e=25, K_{J_z}=3.04$; `Surr_Adk_b1_64_M32` at $\beta_e m_i/m_e=1.0, K_{J_z}=3.17$) directly against their own common-phase-randomized surrogates (`S2`, dashed curves) and Theorem 4's exact Gaussian value at $m=1$ ($55.93\%$, black star):

- Across **all 20 original low-kurtosis runs** ($K_{J_z} = 2.78\text{--}3.20$, Table 3), $F_\Gamma(|J_z|>J_{\rm rms}; m=1) = 55.4\%\text{--}58.0\%$ has excess $\Delta F = -0.5\%\text{ to }+2.1\%$ over Theorem 4's $55.93\%$, and $F_\Gamma(|J_z|>2J_{\rm rms}; m=1) = 13.8\%\text{--}17.6\%$ has excess $-1.5\%\text{ to }+2.3\%$ over $15.35\%$.
- On `Surr_S25_64_M32` (8 snapshots, 32 surrogate realizations), the true and surrogate curves lie virtually on top of one another at **every Hermite order**: at $\theta=1$, $F_\Gamma(m=1) = 56.3\%$ vs $56.0\%$ surrogate ($+0.3\%$), $F_\Gamma(m=3) = 38.8\%$ vs $37.9\%$ ($+0.9\%$), $F_\Gamma(m=7) = 32.3\%$ vs $31.6\%$ ($+0.7\%$), $F_{\rm diss} = 32.6\%$ vs $32.2\%$ ($+0.4\%$); at top $10\%$ $|J_z|$, $\Delta F_\Gamma(m=1) = +1.0\%\pm 0.7\%$, $\Delta F_\Gamma(m=7) = +0.7\%\pm 0.2\%$, $\Delta F_{\rm diss} = +0.1\%\pm 0.3\%$.
- Similarly, on `Surr_Adk_b1_64_M32` ($K_{J_z}=3.17$), top-10% excesses are $\Delta F_\Gamma(m=1) = +1.3\%\pm 0.9\%$, $\Delta F_\Gamma(m=7) = +1.4\%\pm 0.3\%$, $\Delta F_{\rm diss} = +1.1\%\pm 0.2\%$ (and strictly sub-ion $k_\perp\rho_i\ge 1$ checkpoint excesses are $+0.6\%$ at $m=1$, $+0.1\%$ at $m=7$, $-0.1\%$ for $D_\nu$).
- **Key retraction/correction:** In these near-Gaussian ($K_{J_z}\approx 3$) sub-ion runs, the apparent $56\% \to 39\% \to 32\%$ drop from $m=1$ to $m=7$ is **not** current-sheet localization followed by delocalization; it is simply the linear two-point Gaussian correlation between $J_z$ and low-$m$ Hermite moments decaying with $m$.

### 4.2 Intermittent Current Sheets ($K_{J_z} \gg 3$), Resolution Convergence, and Genuine Excess over the Surrogate Baseline (Review Point 2)

![Local echo cancellation, unbiased advection-to-phase-mixing ratios, and resolution convergence of current-sheet excess](figures/fig2_echo_and_mechanism.png)

Why did our original sub-ion runs stay near-Gaussian ($K_{J_z}\approx 2.8\text{--}3.2$)? As shown in **Figure 4b**, forcing directly at $k_f\rho_i > 1$ produces an infrared-peaked current spectrum $E_J(k_\perp) = k_\perp^2 E_B(k_\perp) \propto k_\perp^{-2/3\text{ to }-1}$ dominated by the Gaussian-forced $k_\perp = 1\text{--}2$ modes. Even without random forcing, purely sub-ion coherent 3D Orszag–Tang evolution (`CS_OT_subion_96_M16`, $96^2\times 16, \rho_i=1.25, d_e=0.25, k_0\rho_i=1.25$) remains dispersive and sub-Gaussian ($K_{J_z}=2.64$, with negative excess $\Delta F < 0$ as dispersive KAWs propagate packets away from initial $J_z$ peaks). By contrast, in a **trans-ion RMHD $\to$ sub-ion KAW cascade** ($k_f\rho_i < 1$, Fig. 4b), $E_J(k_\perp) \propto k_\perp^{+1/3}$ rises across the RMHD range and peaks near $k_\perp\rho_i \sim 1$ before cascading into sub-ion KAW scales ($k_\perp\rho_i > 1$ down to $k_\perp d_e \sim 1$), forming sharp, intermittent current sheets with $K_{J_z} \gg 3$.

**Table 2: Resolution-Checked Intermittent Current-Sheet Runs vs Phase-Randomized Surrogate `S2` (Matched $t\in[0.90, 1.38]$ for OT Series; Full Window for Forced & Control Runs)**

| Run ID | Type & Grid | $M$ | $K_{J_z}$ mean (peak) | $K^{\rm surr}$ | $V_1$ | Top-10% $F_\Gamma(m=1)$ [$\Delta$] | Top-10% $F_\Gamma(m=3)$ [$\Delta$] | Top-10% $F_\Gamma(m=7)$ [$\Delta$] | Top-10% $F_{\rm diss}$ [$\Delta$] | $|J_z|>2\sigma$ $F_\Gamma(m=7)$ [$\Delta$] | $|J_z|>2\sigma$ $F_{\rm diss}$ [$\Delta$] |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Low-$K$ Sub-Ion Surrogate Controls** | | | | | | | | | | | |
| `Surr_S25_64_M32` | Forced sub-ion $64^2\times 16$ | 32 | $3.04$ ($3.35$) | $3.01$ | $0.319$ | $0.279$ [$+0.010\pm .007$] | $0.153$ [$+0.009\pm .004$] | $0.107$ [$+0.007\pm .002$] | $0.105$ [$+0.001\pm .003$] | $0.049$ [$+0.004$] | $0.046$ [$-0.001$] |
| `Surr_Adk_b1_64_M32` | Forced sub-ion $64^2\times 16$ | 32 | $3.17$ ($3.51$) | $2.99$ | $0.312$ | $0.281$ [$+0.013\pm .009$] | $0.129$ [$+0.021\pm .008$] | $0.125$ [$+0.014\pm .003$] | $0.112$ [$+0.011\pm .002$] | $0.063$ [$+0.010$] | $0.054$ [$+0.008$] |
| `CS_OT_subion_96_M16` | Coherent sub-ion $96^2\times 16$ | 16 | $2.64$ ($2.97$) | $2.77$ | $0.329$ | $0.144$ [$-0.109\pm .012$] | $0.047$ [$-0.057\pm .005$] | $0.047$ [$-0.050\pm .006$] | $0.053$ [$-0.043\pm .005$] | $0.016$ [$-0.025$] | $0.019$ [$-0.021$] |
| **Forced Trans-Ion ($\beta_e m_i/m_e=16$: $\rho_i=0.15$ and wider-RMHD $\rho_i=0.08$)** | | | | | | | | | | | |
| `CS_F_64_M16` | Forced $64^2\times 16$ ($\rho_i=.15$) | 16 | $3.78$ ($4.22$) | $2.99$ | $0.296$ | $0.295$ [$+0.026\pm .005$] | $0.218$ [$+0.024\pm .004$] | $0.151$ [$+0.025\pm .003$] | $0.134$ [$+0.027\pm .002$] | $0.082$ [$+0.020$] | $0.070$ [$+0.020$] |
| `CS_F_96_M16` | Forced $96^2\times 16$ ($\rho_i=.15$) | 16 | $3.47$ ($3.56$) | $2.99$ | $0.302$ | $0.278$ [$+0.008\pm .004$] | $0.191$ [$+0.011\pm .002$] | $0.125$ [$+0.012\pm .001$] | $0.118$ [$+0.016\pm .001$] | $0.064$ [$+0.010$] | $0.059$ [$+0.012$] |
| `CS_F_r08_64_M16` | Forced $64^2\times 16$ ($\rho_i=.08$) | 16 | $4.12$ ($4.99$) | $3.00$ | $0.287$ | $0.305$ [$+0.034\pm .011$] | $0.240$ [$+0.031\pm .009$] | $0.176$ [$+0.032\pm .007$] | $0.147$ [$+0.037\pm .005$] | $0.100$ [$+0.026$] | $0.081$ [$+0.029$] |
| **Intermittent Trans-Ion 3D OT ($\rho_i=0.12, d_e=0.03, \beta_e m_i/m_e=16$, matched 5 snaps $t\in[0.90, 1.38]$)** | | | | | | | | | | | |
| `CS_OT_64_M16` | Spatial L1: $64^2\times 16$ | 16 | **$5.90$ ($6.65$)** | $3.04$ | $0.258$ | $0.429$ [**$+0.159$**] | $0.309$ [**$+0.125$**] | $0.215$ [**$+0.081$**] | $0.177$ [**$+0.057$**] | $0.126$ [**$+0.059$**] | $0.103$ [**$+0.045$**] |
| `CS_OT_64_nz32_M16` | Parallel $N_z=32$: $64^2\times 32$ | 16 | **$6.20$ ($7.03$)** | $3.01$ | $0.256$ | $0.436$ [**$+0.167$**] | $0.312$ [**$+0.131$**] | $0.213$ [**$+0.081$**] | $0.172$ [**$+0.053$**] | $0.127$ [**$+0.061$**] | $0.101$ [**$+0.044$**] |
| `CS_OT_64_M32` | Hermite $M=32$: $64^2\times 16$ | 32 | **$5.90$ ($6.65$)** | $3.04$ | $0.258$ | $0.429$ [**$+0.159$**] | $0.309$ [**$+0.125$**] | $0.215$ [**$+0.081$**] | $0.122$ [$+0.017$]* | $0.126$ [**$+0.059$**] | $0.064$ [$+0.016$]* |
| `CS_OT_96_M16` | Spatial L2: $96^2\times 16$ | 16 | **$7.06$ ($8.37$)** | $3.02$ | $0.246$ | $0.457$ [**$+0.185$**] | $0.331$ [**$+0.149$**] | $0.232$ [**$+0.099$**] | $0.186$ [**$+0.067$**] | $0.141$ [**$+0.075$**] | $0.110$ [**$+0.053$**] |
| `CS_OT_128_M16` | Spatial L3: $128^2\times 16$ | 16 | **$7.72$ ($9.41$)** | $2.99$ | $0.242$ | $0.469$ [**$+0.198$**] | $0.338$ [**$+0.160$**] | $0.238$ [**$+0.108$**] | $0.189$ [**$+0.071$**] | $0.148$ [**$+0.083$**] | $0.113$ [**$+0.056$**] |
| **Peak-Collapse Late Window ($t = 1.26, 1.38$) & Strictly Sub-Ion ($k_\perp\rho_i \ge 1$) Audit** | | | | | | | | | | | |
| `CS_OT_64_M32` (late) | $64^2\times 16$ ($t=1.26,1.38$) | 32 | $6.07$ | $3.05$ | $0.242$ | $0.438$ [**$+0.166$**] | $0.327$ [**$+0.140$**] | $0.250$ [**$+0.113$**] | $0.166$ [**$+0.060$**] | $0.154$ [**$+0.086$**] | $0.094$ [**$+0.045$**] |
| `CS_OT_128_M16` (late) | $128^2\times 16$ ($t=1.26,1.38$) | 16 | **$8.00$ ($8.85$)** | $2.96$ | $0.220$ | $0.491$ [**$+0.221$**] | $0.371$ [**$+0.196$**] | $0.288$ [**$+0.163$**] | $0.241$ [**$+0.126$**] | $0.192$ [**$+0.130$**] | $0.155$ [**$+0.100$**] |
| `CS_OT_128_M16` ($k_\perp\rho_i\ge 1$) | Strictly sub-ion ($t=1.38$) | 16 | **$12.72$** | $2.99$ | $0.177$ | $0.546$ [**$+0.279$**] | $0.414$ [**$+0.255$**] | $0.345$ [**$+0.231$**] | $0.328$ [**$+0.214$**] | $0.238$ [**$+0.184$**] | $0.224$ [**$+0.170$**] |

*\*In `CS_OT_64_M32`, early snapshots ($t=0.90, 1.02$) lag the longer Hermite cascade transit time $\tau_{\rm pm}(M=32)$; in the developed late window ($t=1.26, 1.38$), $\Delta F_{\rm diss}(\text{top }10\%) = +6.0\%$ (rising to $+7.4\%$ at $t=1.50$, vs $+9.6\%$ at $M=16$). Full 6-snapshot averages for `CS_OT_64_M16/M32` and `CS_OT_96_M16` are in `data/all_summaries.json`.*

**Four quantitative findings from Table 2, Figure 1b–c, Figure 2, and Figure 4b–c:**
1. **Unambiguous, resolution-verified positive excess over the structureless baseline:** Across $64^2 \to 96^2 \to 128^2$ ($k_{\max} d_e = 0.63 \to 0.93 \to 1.26$, resolving both $\rho_i$ and $d_e$ with $7+$ decades of spectral decay), $K_{J_z}$ grows monotonically ($5.90 \to 7.06 \to 7.72$ mean; $6.65 \to 8.37 \to 9.41$ peak) and the excess concentration over the phase-randomized surrogate increases monotonically at **every Hermite order** ($m=1, 2, 3, 5, 7, 10, 15$) and in **collisional electron heating $D_\nu$** (Fig. 1c, Fig. 2c, Fig. 4c). Even at $m=1$, subtracting the heavy-tailed $J_z^2$ linear-factor weighting $\frac{1}{2}F_{E_1} + \frac{1}{2}V$ leaves a pure structural excess of **$+12.9\%$** at top-10% ($+13.8\%$ at $\theta=1$) on `CS_OT_128_M16` (vs $+0.0\text{--}0.8\%$ on low-$K$ runs).
2. **Strongest excess occurs specifically at sub-ion scales ($k_\perp\rho_i \ge 1$):** Filtering `CS_OT_64_M16`, `CS_OT_96_M16`, and `CS_OT_128_M16` checkpoints strictly to $k_\perp\rho_i \ge 1$ ($k_\perp \ge 8.3$) raises the sub-ion current kurtosis to **$K_{J_z}^{\rm sub} = 7.24 \to 8.99 \to 12.72$** and raises the top-10% excess at $m=7$ to **$+12.8\% \to +16.8\% \to +23.1\%$** ($34.5\%$ vs $11.4\%$ surrogate) and sub-ion heating excess to **$+13.6\% \to +16.3\% \to +21.4\%$** ($32.8\%$ vs $11.4\%$ surrogate).
3. **Partial parallel-streaming delocalization & moderate advection weakening:** Comparing `CS_OT_64_M16` and `CS_OT_64_M32`, $\Delta F_\Gamma(m=1,3,7)$ is identical to 4 digits ($M$-converged), while $\Delta F_\Gamma(m)$ decreases smoothly with $m$ (from $+15.3\%$ at $m=1$ to $+9.2\%$ at $m=7$ and $+3.9\%$ at $m=20$ in `CS_OT_64_M32` flux-weighted 6-snapshot average, Fig. 1c) and $\Delta F_{\rm diss}$ drops modestly from $M=16$ to $M=32$ ($+9.6\% \to +6.0\%$ in the late peak window) as parallel streaming ($\mathcal{T}_\parallel/|\mathcal{T}_{E\times B}| = 7.2\text{--}8.0\times$ across $\theta=1\text{--}3$ on `CS_OT_128_M16`) exports kinetic energy out of the thin sheets over $\tau_{\rm pm}(M)\propto\sqrt{M}$. Simultaneously, in contrast to the flat low-$K$ runs, unbiased advection-to-phase-mixing ratios **drop by $27\text{--}30\%$** inside intermittent sheets (Fig. 2b: on `CS_OT_128_M16` at $m=7$, $\chi_{\rm geom}$ falls from $1.25$ in $|J_z|<0.5J_{\rm rms}$ to $0.88$ in $|J_z|=2\text{--}3J_{\rm rms}$ and $\langle\mathrm{adv}\rangle/\langle\mathrm{pm}\rangle$ falls from $1.56$ to $1.14$ in $3\text{--}4J_{\rm rms}$, while local $\langle\Gamma_{15/2}\rangle$ is **$8.0\times$ higher** in $|J_z|>4J_{\rm rms}$ than in the bulk).
4. **Appreciable (majority) high-$m$ phase mixing still persists throughout the turbulent bulk:** Across all intermittent runs, local stochastic-echo cancellation stays weak in **both** sheets and bulk (Fig. 2a: $R_{\rm loc}^{\rm in}=0.026$, $R_{\rm loc}^{\rm out}=0.025$ at $m=7$ on `CS_OT_128_M16`, vs $0.035/0.042$ on the final checkpoint; $0.14\text{--}0.22$ on forced `CS_F_64/96_M16`). Consequently, even at $K_{\rm peak}=9.41$ ($K_{\rm subion}=12.72$), **$55.8\%\text{--}62.3\%$ of $m=7$ Hermite flux and $60.6\%\text{--}68.2\%$ of collisional heating $D_\nu$ occur outside $|J_z|>J_{\rm rms}$**, and **$65.5\%\text{--}67.2\%$ of strictly sub-ion $m=7$ flux and heating still occur outside the top $10\%$ of $|J_z^{\rm sub}|$**.

### 4.3 Resolution of Adkins, Meyrand & Squire (2025, Sec. 3.1.4)'s $M \to \infty$ Open Caveat & $\beta_e m_i/m_e$ Scan

![Resolution of Adkins+2025 M->infty caveat via 2D (k_perp, m) perpendicular cascade drainage and full beta_e*mi/me scan](figures/fig3_adkins_M_limit_and_beta.png)

**Figure 3** resolves the open $M \to \infty$ question posed by Adkins, Meyrand & Squire (2025, Sec. 3.1.4) at $\beta_e m_i/m_e = 1.0$:
- Extending $M = 16 \to 32 \to 64 \to 128$ ($4\times$ Adkins et al.'s maximum $M=32$) confirms $D_{\rm coll}/D_{\rm tot} = 19.4\% \to 13.4\% \to 6.7\% \to 2.0\%$ ($D_{\rm coll}/\varepsilon = 0.348 \to 0.198 \to 0.093 \to 0.021$), while $\Gamma_{m+1/2} > 0$ for **every** $m = 1 \dots 127$ ($\Gamma_{3/2}/\varepsilon = 0.65\text{--}0.84$, $R_{\rm loc}(m) \to 0.003$ at $m=120$): **zero stochastic-echo fluidization**.
- Instead, Landau-damped kinetic free energy cascades **sideways in 2D $(k_\perp, m)$ phase space** via perpendicular nonlinear advection ($D_\perp^{\rm kin}/D_{\rm tot} = 40.2\% \to 51.9\% \to 57.5\% \to 63.0\%$). Reducing $\nu_\perp$ by **$22.7\times$** on $96^2\times 24$ (`Adk_b1_96_M32`) leaves all three dissipation shares invariant within $\sim 1\%$ ($D_{\rm coll}/D_{\rm tot}=13.2\%$ vs $13.4\%$, $D_\perp^{\rm kin}/D_{\rm tot}=53.0\%$ vs $51.9\%$), proving that sideways perpendicular drainage is a genuine $\nu_\perp$-independent turbulent cascade flux.
- Across $\beta_e m_i/m_e \in [0.5, 400]$ (Fig. 3c), $D_{\rm coll}/D_{\rm tot}$ climbs smoothly from $7.2\%$ ($\beta=0.5$) $\to 13.4\%$ ($\beta=1$) $\to 46.0\%$ ($\beta=4$) $\to 55.5\text{--}68.4\%$ ($\beta=25$, and $65.7\%$ under strong imbalance $\sigma_\varepsilon=0.7$) $\to 71.2\%$ ($\beta=400$).

---

## 5. Complete Archived Production Dataset (Original 20 Low-$K$ Runs vs Gaussian Baseline)

![Linear KAW validation, sub-ion vs trans-ion E_J spectra, and excess concentration scaling with kurtosis](figures/fig4_validation_and_convergence.png)

### Table 3: Original 20 Low-Kurtosis Sub-Ion Runs Audited Against Theorem 4's Gaussian Baseline ($F_{\Gamma,\rm Gauss}^{(m=1)}(\theta=1)=0.5593$, $\theta=2: 0.1535$)

*(All 20 runs have $K_{J_z} \in [2.78, 3.20]$ and show no systematic excess $\Delta_G^{(1)} = F_\Gamma(m=1,\theta=1) - 0.5593$ over the structureless Gaussian baseline; direct online surrogate verification is in Table 2.)*

| Run ID | Grid | $M$ | $\beta_e\frac{m_i}{m_e}$ | $\frac{D_{\rm coll}}{D_{\rm tot}}$ | $\frac{D_\perp^{\rm kin}}{D_{\rm tot}}$ | $K_{J_z}$ | $V_1$ | $F_\Gamma(m=1)$ [$\Delta_G^{(1)}$] | $F_\Gamma(m=7)$ | $F_{\rm diss}$ | $R_{\rm in}(7)$ | $R_{\rm out}(7)$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `S25_48_M32` | $48^2\times 16$ | 32 | 25 | $0.541$ | $0.265$ | $3.03$ | $0.319$ | $0.577$ [$+0.018$] | $0.342$ | $0.330$ | $0.054$ | $0.049$ |
| `S25_64_M32` | $64^2\times 24$ | 32 | 25 | $0.555$ | $0.284$ | $2.92$ | $0.322$ | $0.554$ [$-0.005$] | $0.322$ | $0.325$ | $0.104$ | $0.094$ |
| `S25_96_M32` | $96^2\times 24$ | 32 | 25 | $0.669$ | $0.224$ | $3.03$ | $0.316$ | $0.565$ [$+0.006$] | $0.343$ | $0.321$ | $0.158$ | $0.157$ |
| `S25_128_M32` | $128^2\times 32$ | 32 | 25 | $0.684$ | $0.225$ | $2.78$ | $0.327$ | $0.556$ [$-0.003$] | $0.337$ | $0.331$ | $0.194$ | $0.181$ |
| `S25_64_M16` | $64^2\times 24$ | 16 | 25 | $0.697$ | $0.168$ | $2.97$ | $0.320$ | $0.571$ [$+0.011$] | $0.342$ | $0.336$ | $0.051$ | $0.047$ |
| `S25_64_M64` | $64^2\times 24$ | 64 | 25 | $0.493$ | $0.356$ | $2.90$ | $0.322$ | $0.566$ [$+0.006$] | $0.334$ | $0.316$ | $0.110$ | $0.103$ |
| `S25_64_nucoll50` | $64^2\times 24$ | 32 | 25 | $0.591$ | $0.271$ | $3.12$ | $0.313$ | $0.565$ [$+0.005$] | $0.341$ | $0.335$ | $0.096$ | $0.099$ |
| `S25_64_LB` | $64^2\times 24$ | 32 | 25 | $0.791$ | $0.101$ | $2.94$ | $0.322$ | $0.565$ [$+0.006$] | $0.333$ | $0.382$ | $0.031$ | $0.028$ |
| `S25_64_cfl1` | $64^2\times 24$ | 32 | 25 | $0.660$ | $0.227$ | $3.20$ | $0.313$ | $0.569$ [$+0.010$] | $0.325$ | $0.325$ | $0.073$ | $0.069$ |
| `S25_64_imb07` | $64^2\times 24$ | 32 | 25 | $0.657$ | $0.228$ | $2.92$ | $0.322$ | $0.558$ [$-0.001$] | $0.335$ | $0.329$ | $0.079$ | $0.080$ |
| `Adk_b1_64_M16` | $64^2\times 16$ | 16 | 1.0 | $0.194$ | $0.402$ | $3.05$ | $0.318$ | $0.563$ [$+0.003$] | $0.337$ | $0.335$ | $0.128$ | $0.122$ |
| `Adk_b1_64_M32` | $64^2\times 16$ | 32 | 1.0 | $0.134$ | $0.519$ | $3.03$ | $0.317$ | $0.565$ [$+0.005$] | $0.355$ | $0.329$ | $0.161$ | $0.164$ |
| `C_adkins_M64` | $64^2\times 16$ | 64 | 1.0 | $0.067$ | $0.575$ | $3.17$ | $0.309$ | $0.559$ [$-0.000$] | $0.355$ | $0.315$ | $0.178$ | $0.180$ |
| `Adk_b1_64_M128` | $64^2\times 16$ | 128 | 1.0 | $0.020$ | $0.630$ | $2.96$ | $0.320$ | $0.563$ [$+0.004$] | $0.350$ | $0.318$ | $0.154$ | $0.160$ |
| `Adk_b1_96_M32` | $96^2\times 24$ | 32 | 1.0 | $0.132$ | $0.530$ | $3.09$ | $0.312$ | $0.562$ [$+0.002$] | $0.349$ | $0.331$ | $0.240$ | $0.243$ |
| `P_b0p5_64_M32` | $64^2\times 16$ | 32 | 0.5 | $0.072$ | $0.532$ | $2.89$ | $0.322$ | $0.554$ [$-0.005$] | $0.331$ | $0.326$ | $0.104$ | $0.099$ |
| `P_b4_64_M32` | $64^2\times 16$ | 32 | 4.0 | $0.460$ | $0.355$ | $2.83$ | $0.326$ | $0.558$ [$-0.002$] | $0.330$ | $0.329$ | $0.097$ | $0.098$ |
| `A_zhou20` | $64^2\times 16$ | 24 | 400 | $0.712$ | $0.123$ | $3.18$ | $0.312$ | $0.560$ [$+0.000$] | $0.392$ | $0.338$ | $0.066$ | $0.079$ |
| `OT_b100_64_M32` | $64^2\times 24$ | 32 | 100 | $0.842$ | $0.083$ | $2.85$ | $0.319$ | $0.580$ [$+0.021$] | $0.321$ | $0.270$ | $0.003$ | $0.004$ |
| `OT_sharp_64_M32` | $64^2\times 16$ | 32 | 25 | $0.618$ | $0.169$ | $3.09$ | $0.311$ | $0.557$ [$-0.002$] | $0.344$ | $0.320$ | $0.125$ | $0.116$ |

---

## 6. Comparison to Prior Literature

1. **Schekochihin (2022, JPP 88, 155880501, `arXiv:2010.00699`, Sec. 14.3):** Posed the tension between stochastic-echo fluidization and persistent electron Landau damping. Our simulations show weak local echo cancellation ($R_{\rm loc} \le 0.24$ in forced $\beta\ge 1$ runs and $0.025\text{--}0.026$ at $m=7$ in intermittent trans-ion collapse) in both current sheets and ambient bulk.
2. **Zhou, Liu & Loureiro (2023, PNAS 120, e2220927120, `arXiv:2208.02441`):** Argued that electron Landau damping is enabled by local weakening of advective nonlinearities around current sheets. Auditing against a structureless phase-randomized surrogate confirms that when intermittent current sheets are actually present ($K_{J_z} = 5.9\text{--}9.4$, $K_{J_z}^{\rm sub}=7.2\text{--}12.7$), unbiased $\chi_{\rm geom}$ indeed drops by $\sim 30\%$ in sheets and both Hermite flux and heating show genuine excess concentration ($+10\text{--}28\%$ at top $10\%$), while bulk phase mixing still accounts for more than half of high-$m$ transfer and heating.
3. **Adkins, Meyrand & Squire (2025, ApJ 990:138, `arXiv:2504.16177`, Sec. 3.1.4):** Left open whether decaying $\Gamma_m$ at $\beta_e m_i/m_e=1.0$ implies vanishing collisional heating as $M\to\infty$. Extending to $M=128$ and $22.7\times$ lower $\nu_\perp$ demonstrates $D_{\rm coll}/D_{\rm tot}\to 0$ via $\nu_\perp$-independent 2D $(k_\perp, m)$ sideways kinetic cascade drainage, without echo fluidization.
4. **Nastac et al. (2024, PRE 109, 065210, `arXiv:2310.18211`), Larosa et al. (2025, `arXiv:2512.01492`), and Vo et al. (2026, `arXiv:2611.28546`):** Establish passive 1D–1V joint phase-space cascades and PSP/MMS ion Hermite observations; our work addresses self-consistent 3D electromagnetic electron Hermite flux and surrogate-referenced current-sheet partitioning in KREHM.

---

## 7. Honest Scope, Limitations, and What Remains Open

1. **Forced statistically steady high-kurtosis turbulence ($K_{J_z} \gg 5$) remains open:** Our strongest intermittent current sheets ($K_{J_z} = 5.9\text{--}9.4$ unfiltered, $K_{J_z}^{\rm sub} = 7.2\text{--}12.7$ strictly sub-ion, checked across $64^2 \to 96^2 \to 128^2$) come from **decaying** trans-ion 3D Orszag–Tang collapse (`mode=4`). Our CPU-scale **forced steady** trans-ion runs (`CS_F_64/96_M16`, `CS_F_r08_64_M16`) reach only modest kurtosis ($K_{J_z} = 3.5\text{--}4.1$, peak $5.0$, with $+1.2\text{--}3.7\%$ excess) because random outer-scale forcing refreshes low-$k$ current unless $N_\perp \ge 256\text{--}512$ separates $k_f \ll \rho_i^{-1} \ll d_e^{-1} \ll k_{\max}$.
2. **Asymptotic high-$Re$ & high-$M$ scaling of excess concentration:** Both $K_{J_z}$ and the top-10% excess grow from $64^2 \to 96^2 \to 128^2$ at $M=16$, while increasing $M=16\to 32$ reduces the collisional heating excess modestly ($+9.6\% \to +6.0\%$ in the late window) via parallel streaming. Whether ultra-high-$Re$ tearing/plasmoid-disrupted sheets ($K_{J_z}\gg 20$, $N_\perp\ge 512$) at asymptotic $M \gg m_{\rm cr}$ drive the current-sheet share above $50\%$ or saturate below it remains open.
3. **Model physics beyond KREHM:** Finite-$\beta$ ($\beta\sim 1$) compressible/kinetic-ion physics, electron-Larmor ($k_\perp\rho_e\sim 1$) scales, full 6D Vlasov–Maxwell / 3D PIC turbulence, and $M \gg m_{\rm cr}$ at $\beta_e m_i/m_e = 400$ remain open.

---

## 8. Self-Contained Reproduction Instructions

- **Fast Verification (~2 min on $\le 2$ CPU cores):**
  ```bash
  OMP_NUM_THREADS=2 python3 reproduce.py --fast
  ```
  Compiles [`krehm3d.c`](krehm3d.c), symbolically verifies Theorems 1–4 ([`theory_proofs.py`](theory_proofs.py)), validates ideal RK4 conservation and Faddeeva linear KAW dispersion ([`validate_krehm.py`](validate_krehm.py)), runs live low-kurtosis sub-ion and intermittent trans-ion 3D KREHM benchmarks with independent pure-NumPy spectral and phase-randomized surrogate audits ([`highpass_cs_analysis.py`](highpass_cs_analysis.py), [`surrogate_baseline.py`](surrogate_baseline.py)), and rebuilds `data/all_summaries.json` and all four figures in `figures/`.
- **Full Campaign:** `OMP_NUM_THREADS=2 python3 reproduce.py --full` executes all 31 runs in [`data/run_manifest.json`](data/run_manifest.json).
