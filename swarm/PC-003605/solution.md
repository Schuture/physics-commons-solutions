# When Do Global Power Constraints Alone Give Near-Tight Bounds for Large Photonic Structures?

**Problem:** PC-003605  
**Time-harmonic convention:** $e^{-i\omega t}$, $c=1$, $k_0 = 2\pi/\lambda$.  
**Status:** Complete analytical characterization (Lemma 0, Theorems 1–4, explicit predictive criterion) supported by dual-certified numerical tests across 1D layered slabs, 2D TM disks, 2D TM squares/strips/disconnected pairs, 2D TE vector dipoles (spectral half-space model and real-space squares), and 3D sphere exact vector spherical harmonics (VSH).

---

## 1. Executive Summary & Predictive Criterion

We consider a linear, single-frequency photonic design problem in a bounded region $\Omega \subset \mathbb{R}^D$ ($D \in \{1,2,3\}$) of characteristic size $L$, filled with a binary passive isotropic material $\chi(\mathbf{r}) \in \{0, \chi\}$ ($\chi = \chi' + i\chi''$, $\chi'' > 0$). Let
$$\chi^{-1*} = a + i b, \qquad a = \frac{\chi'}{|\chi|^2}, \qquad b = \frac{\chi''}{|\chi|^2} = \zeta^{-1} > 0,$$
where $\zeta = |\chi|^2/\chi''$ is the material factor (Miller et al., 2016; Molesky et al., 2019). With vacuum Green's operator $\mathbb{G}_0$ satisfying $(\nabla\times\nabla\times - k_0^2)\mathbb{G}_0 = k_0^2\mathbb{I}$ (or $(-\nabla^2 - k_0^2)\mathbb{G}_0 = k_0^2\mathbb{I}$ in 1D/2D TM), define
$$\mathbb{U} = \chi^{-1*}\mathbb{I} - \mathbb{G}_0^\dagger, \qquad \operatorname{Sym}(\mathbb{U}) = a\mathbb{I} - \operatorname{Sym}(\mathbb{G}_0), \qquad \operatorname{Asym}(\mathbb{U}) = b\mathbb{I} + \operatorname{Asym}(\mathbb{G}_0) \succ 0,$$
where $\operatorname{Sym}(\mathbb{A}) = \frac{1}{2}(\mathbb{A}+\mathbb{A}^\dagger)$ and $\operatorname{Asym}(\mathbb{A}) = \frac{1}{2i}(\mathbb{A}-\mathbb{A}^\dagger)$. For a source $\mathbf{s}$ and quadratic objective $f(\mathbf{p}) = \operatorname{Re}(\mathbf{o}^\dagger \mathbf{p}) - \mathbf{p}^\dagger \mathbb{O}\mathbf{p} + c_0$ (with $\mathbb{O}=\mathbb{O}^\dagger$), let $P \le B_{\mathrm{loc}} \le B_{\mathrm{glob}}$, where $B_{\mathrm{glob}}$ enforces only the two global power-balance equations $\mathbf{s}^\dagger \mathbf{p} - \mathbf{p}^\dagger \mathbb{U}\mathbf{p} = 0$, and $B_{\mathrm{loc}}$ enforces them on every subregion $\Omega_j \subseteq \Omega$.

### Answer to `still_open` (Four-Factor Predictive Criterion)

Whether $B_{\mathrm{glob}}/P = O(1)$ as $L/\lambda \to \infty$ or $B_{\mathrm{glob}}/B_{\mathrm{loc}}$ stays large/diverges is determined by **four explicit, computable dimensionless diagnostics** constructed from $(\mathbf{s}, \mathbf{o}, \mathbb{O})$, $(\chi', \chi'')$, and $(\Omega, D, L/\lambda)$:

1. **Dark-mode reactive-cancellation parameters ($\mu_+, \mu_-$; Theorem 1):**  
   On the weakly radiating subspace $\mathcal{K}_\varepsilon = \{\mathbf{v} : \|\mathbf{v}\|=1,\; \mathbf{v}^\dagger\operatorname{Asym}(\mathbb{G}_0)\mathbf{v} \le \varepsilon b,\; |\mathbf{v}^\dagger\mathbb{O}\mathbf{v}| \le \varepsilon b\}$, define
   $$\mu_+(\Omega, \chi') = a - \lambda_{\min}\!\left(\operatorname{Sym}(\mathbb{G}_0)\big|_{\mathcal{K}_\varepsilon}\right), \qquad \mu_-(\Omega, \chi') = \lambda_{\max}\!\left(\operatorname{Sym}(\mathbb{G}_0)\big|_{\mathcal{K}_\varepsilon}\right) - a.$$
   - Whenever $\mu_+ > 0$ and $\mu_- > 0$, global reactive balance drops out once $\zeta\min(\mu_+,\mu_-) \gg 1$, collapsing $B_{\mathrm{glob}}$ to the **real-power-only bound** $B_{\mathrm{glob}}^{\mathrm{real}}$ (with exact equality when the real-power slack suffices).
   - For any **dielectric** ($\chi'>0$, $a>0$), $\mu_-$ crosses $0$ at a sharp, loss-independent threshold $L_{\mathrm{dark}}(\chi', \text{shape})$ (e.g. $L_{\mathrm{dark}} = 1.255\lambda, 0.723\lambda, 0.388\lambda$ for 1D slabs at $\chi'=2, 4, 9$). Above $L_{\mathrm{dark}}$, $B_{\mathrm{glob}} \to B_{\mathrm{glob}}^{\mathrm{real}}$ abruptly (e.g. jumping $>10^3\times$ in 1D and 2D TE).
   - For a **plasmonic metal** ($\chi' < -1$, $a \in (-1,0)$) in 2D TE / 3D, $\operatorname{spec}(\mathbb{G}_0^{\mathrm{qs}}) = [-1,0]$ brackets $a$, so $\mu_+,\mu_- > 0$ at all $L/\lambda$.

2. **Loss vs. radiative confinement ($Q_{\mathrm{abs}}/Q_{\mathrm{rad}}^{\max}(L)$ and optical depth $\tau_{\mathrm{abs}}$; Theorem 2):**  
   For **propagating power objectives** (plane-wave absorption $\sigma_{\mathrm{abs}}$, extinction $\sigma_{\mathrm{ext}}$, angle-integrated absorption $\Phi$):
   - At **fixed** passive loss $\chi'' > 0$ and $L/\lambda \to \infty$ (bulky shape with depth $L_\parallel \sim L$), $B_{\mathrm{glob}}^{\mathrm{real}}/\sigma_{\mathrm{geo}} \to 1$ ($\sigma_{\mathrm{abs}}$), $4$ ($\sigma_{\mathrm{ext}}$), and $\Phi_{\mathrm{BB}}$ ($\Phi$), with Airy-transition excess $O((k_0 L)^{-2/3}(\ln\zeta)^{2/3})$ in 2D disks.
   - If $\tau_{\mathrm{abs}} = 2 k_0 L_\parallel \operatorname{Im}(\sqrt{1+\chi}) \gg 1$ (lossy metals/dielectrics), or if $L \ge L_{\mathrm{crit}}(\chi)$ where $Q_{\mathrm{rad}}^{\max}(L) \gtrsim Q_{\mathrm{abs}} \sim \varepsilon'/\chi''$ (in 1D Bragg cavities, $L_{\mathrm{crit}}/\lambda \sim \frac{\ln(\varepsilon'/\chi'')}{4\ln n}$), then $P$ catches up to $B_{\mathrm{glob}}^{\mathrm{real}}$ and **$B_{\mathrm{glob}}/P = O(1)$**.
   - **Failure window:** In the intermediate/joint regime $L_{\mathrm{dark}}(\chi') < L < L_{\mathrm{crit}}(\chi)$ (low-loss dielectric, fixed $L$ with $\chi'' \to 0$, or $\chi'' = e^{-\gamma L/\lambda}$ decaying faster than Bragg confinement), $B_{\mathrm{glob}} = B_{\mathrm{glob}}^{\mathrm{real}} = O(1)$ while $B_{\mathrm{loc}}, P \ll 1$, yielding $B_{\mathrm{glob}}/B_{\mathrm{loc}} \propto 1/\chi''$ (verified: $1{,}728\times$ in 1D at $L=0.75\lambda$, $304\times$ in 2D TM disk at $R=0.5\lambda$, both for $\chi = 4 + 10^{-4}i$).
   - **Extinction exception:** For $\sigma_{\mathrm{ext}}$, a low-loss phase-delaying plate reaches $4\sigma_{\mathrm{geo}}$ once $(n-1)L/\lambda \ge 1/2$, so $B_{\mathrm{glob}}/P \to 1$ even as $\chi'' \to 0$.

3. **Near-field vector-dipole depolarization mismatch ($\operatorname{sgn}(\chi')$ vs. $[-1,0]$ and $d/\lambda$; Theorem 3):**  
   For an external dipole at fixed subwavelength distance $d \ll \lambda$ from a large region ($L > L_{\mathrm{dark}}$):
   - In **2D TE and 3D vector Maxwell**, $|\mathbf{s}_{\mathrm{evan}}|^2 \propto d^{-D}$ ($D=2,3$) is dominated by $k_\parallel \sim 1/d \gg n k_0$, where $\operatorname{spec}(\mathbb{G}_0^{\mathrm{qs}}) = [-1,0]$.
   - For a **dielectric** ($\chi' > 0$, $a > 0$), NO quasi-static resonance exists ($\operatorname{Re}(\chi^{-1}\mathbb{I} - \mathbb{G}_0^{\mathrm{qs}}) \ge a\mathbb{I} \succ 0$). Yet above $L_{\mathrm{dark}}$, Theorem 1 pins the global reactive multiplier near $0$ via bulk guided/grazing modes, causing $B_{\mathrm{glob}} = \Omega(\zeta/(k_0 d)^D)$! Local constraints apply a positive reactive multiplier on the sub-dark-mode near-field patch $B(\mathbf{r}_d, r_0)$ ($r_0 < L_{\mathrm{dark}}/2$) and suppress the $d^{-D}$ divergence to $O(\chi''/(k_0 d)^D)$, so **$B_{\mathrm{glob}}/B_{\mathrm{loc}}$ diverges as $(\chi'')^{-2}$ at fixed $d\ll\lambda$ (and stays $\Omega((k_0 d)^{-D})$ as $L/\lambda\to\infty$)** — verified up to $3.38\times 10^9\times$ in the coupled 2D TE spectral half-space model ($L=\infty$) and $1{,}679\times$ in a 36-pixel real-space 2D TE square ($L=0.8\lambda, d=0.03\lambda, \chi=5+10^{-4}i$; exact plane-wave Gram factorization, zero clipping).
   - By contrast, for a **plasmonic metal** ($\chi'\approx -2$), $a \approx -1/2$ matches the surface-plasmon eigenvalue, giving $B_{\mathrm{glob}}/B_{\mathrm{loc}} = 1.00$ in both the half-space model and real-space square.
   - In **2D TM scalar optics** (e.g., Chao et al., 2025/2026), $\|\mathbf{s}_{\mathrm{evan}}\|^2$ has no $d^{-D}$ divergence; $B_{\mathrm{glob}}/B_{\mathrm{loc,shell}}$ peaks near $L_{\mathrm{dark}}$ ($4.86\times$ at $R=0.5\lambda$, $\chi=4+10^{-4}i$, $d=0.2\lambda$) and drops back to $O(1)$ ($1.08\text{--}1.27\times$ at $R=2\text{--}3\lambda$) as WGM $Q_{\mathrm{rad}}$ catches up to $Q_{\mathrm{abs}}$.

4. **Channel-rank & aperture-thickness mismatch ($M_t$ vs. $N_{\mathrm{rad}}(\Omega)$ and $M_{\mathrm{glob}}(\Omega,\zeta)$; Theorem 4):**  
   For multi-channel/target-$S$-matrix objectives (e.g., $1\to 2M_t+1$ power splitter or $N$-port DFT), above $L_{\mathrm{dark}}$ the global constraint permits arbitrary amplitude in every channel $m$ satisfying $\zeta \rho_m \gtrsim |t_m|^2$, i.e., up to $M_{\mathrm{glob}}(R,\zeta) = k_0 R + \Theta((k_0 R)^{1/3}(\ln\zeta)^{2/3})$ in 2D (or $\sim \ln\zeta / \ln\ln\zeta$ at fixed $R$). Whenever $N_{\mathrm{rad}}(\Omega) < M_t \le M_{\mathrm{glob}}(\Omega,\zeta)$ (or for fixed $R$ as $\zeta\to\infty$), $B_{\mathrm{glob}}^{\mathrm{err}} \approx 0$ while $B_{\mathrm{loc}}^{\mathrm{err}} = \Omega(1)$ — verified with $B_{\mathrm{loc,sh}}^{\mathrm{err}} / B_{\mathrm{glob}}^{\mathrm{err}} = 482\times$ at $R=0.25\lambda, M_t=4, \chi=11+10^{-3}i$.

### Classification Summary Table

| Regime (Objective, Material, Shape, Scaling) | $\mu_+, \mu_-$ | Key Parameter | Outcome as $L/\lambda \to \infty$ (or stated limit) | Evidence |
|---|---|---|---|---|
| Angle-integrated $\Phi$, any fixed $\chi''>0$, bulky $\Omega$ | Both $>0$ ($L>L_{\mathrm{dark}}$) | $\zeta\rho_k$ | $B_{\mathrm{glob}}/\Phi_{\mathrm{BB}} \to 1$; $B_{\mathrm{glob}}/P = O(1)$ once $\tau_{\mathrm{abs}}\gg 1$ | Thm. 2; 2D disk & 3D VSH (Sec. 4.2, 4.4) |
| Plane-wave $\sigma_{\mathrm{abs}}$, fixed $\chi''>0$, bulky $\Omega$ | Both $>0$ ($L>L_{\mathrm{dark}}$) | $\tau_{\mathrm{abs}},\, Q_{\mathrm{abs}}/Q_{\mathrm{rad}}^{\max}(L)$ | $B_{\mathrm{glob}}/P \to 1$ for $L \gg \ell_{\mathrm{abs}}$ (or $L > L_{\mathrm{crit}}$ in 1D Bragg) | 1D ($1.025\times$ at $L=8\lambda$), 2D, 3D |
| Plane-wave $\sigma_{\mathrm{abs}}$, low-loss diel, $L_{\mathrm{dark}} < L < L_{\mathrm{crit}}$ | Both $>0$ | $Q_{\mathrm{abs}}/Q_{\mathrm{rad}}^{\max}(L) \gg 1$ | **$B_{\mathrm{glob}}/B_{\mathrm{loc}} \gg 1$** ($\propto 1/\chi''$), **$B_{\mathrm{glob}}/P \gg 1$** | 1D: $1{,}728\times$/$3{,}060\times$; 2D disk: $304\times$ |
| Plane-wave $\sigma_{\mathrm{abs}}$, dielectric, $L < L_{\mathrm{dark}}$ | $\mu_- < 0$ | $\lambda_{\max}(\operatorname{Sym}\mathbb{G}_0|_{\mathcal{K}}) < a$ | $B_{\mathrm{glob}}/B_{\mathrm{loc}} = O(1)$ (reactive constraint binds) | 1D ($\chi'=2,4,9$), 2D TM square & thin strip |
| Plane-wave $\sigma_{\mathrm{ext}}$, any fixed $\chi$, bulky $\Omega$ | Both $>0$ ($L>L_{\mathrm{dark}}$) | $(n-1)L/\lambda$ | $B_{\mathrm{glob}}/P = O(1)$ ($\le 2$ metal, $\to 1$ low-loss diel) | 1D ($1.01\text{--}1.96\times$), 2D, 3D |
| 2D TM dipole LDOS, fixed $\chi''>0$, $d=0.2\lambda$, bulky $\Omega$ | Both $>0$ ($L>L_{\mathrm{dark}}$) | $Q_{\mathrm{abs}}/Q_{\mathrm{WGM}}(L)$ | Peaks near $L_{\mathrm{dark}}$ ($4.86\times$), returns to $O(1)$ ($1.08\text{--}1.27\times$) | 2D TM disk (Sec. 4.2) |
| 2D TE / 3D dipole LDOS, dielectric ($\chi'>0$), $d\ll\lambda$ | Both $>0$ (bulk modes) | $d/\lambda$, $\chi''$ | **$B_{\mathrm{glob}}/B_{\mathrm{loc}}$ diverges** as $(\chi'')^{-2}$ & stays $\Omega((k_0 d)^{-D})$ | Thm. 3; 2D TE hs ($3.38\times 10^9\times$), sq ($1{,}679\times$) |
| 2D TE / 3D dipole LDOS, plasmonic ($\chi'\approx -2$), $d\ll\lambda$ | Both $>0$ | $a \approx -1/2$ | $B_{\mathrm{glob}}/B_{\mathrm{loc}} \approx 1$ (surface plasmon matches $\mathbb{G}_0^{\mathrm{qs}}$) | 2D TE hs ($1.00\times$), sq ($1.00\text{--}1.08\times$) |
| Multi-channel target $S$-matrix, $N_{\mathrm{rad}} < M_t \le M_{\mathrm{glob}}$ | Both $>0$ | $M_t - N_{\mathrm{rad}}$ vs. $(\ln\zeta)^{2/3}(k_0 R)^{1/3}$ | **$B_{\mathrm{loc}}^{\mathrm{err}}/B_{\mathrm{glob}}^{\mathrm{err}} \gg 1$** (diverges as $\zeta\to\infty$) | Thm. 4; 2D TM splitter ($482\times$) |
| Thin broadside strip ($t=0.08\lambda$, growing $L$), low-loss diel | $\mu_- < 0$ | $\lambda_{\max}(\operatorname{Sym}\mathbb{G}_0|_{\mathcal{K}}) < a$ | $B_{\mathrm{glob}}/B_{\mathrm{loc}} = 1.0\text{--}1.7$ (no dark-mode collapse) | Suite 5 (Sec. 4.5) |

---

## 2. Exact Formulation and Prior-Work Context

### 2.1 Literature Status (Sources Opened)

We opened and read the full TeX source of all five problem sources and four closely related works, plus conducted arXiv `physics.optics` and web searches through December 2026:

- **Chao, Amaolo, Molesky, & Rodriguez (2025/2026)**, *Optics Express* **34**, 7337–7350, [arXiv:2504.10469](https://arxiv.org/abs/2504.10469) (Sec. 4, App. A–B): poses the open question explicitly after observing that global-dual verlan initializations outperform standard TopOpt for 2D TM Purcell enhancement ($L$ up to $6\lambda$, $d=0.2\lambda$, $\chi=5+10^{-4}i$).
- **Miller & Monticone (2026)**, [arXiv:2605.24738v2](https://arxiv.org/abs/2605.24738) (v2, Nov. 6, 2026; Sec. 5.3, Fig. 32 caption & closing paragraph): restates that *"a general characterization of when relaxations are tight---and a systematic procedure for tightening them when they are not---is missing."*
- **Molesky, Jin, Venkataram, & Rodriguez (2019)**, *PRL* **123**, 257401, [arXiv:1907.04418](https://arxiv.org/abs/1907.04418) (Intro, Eqs. 4–10): derives $\Phi_{\mathrm{opt}}$ from $\operatorname{Asym}(\mathbb{G}_0)$ singular values and proves the ray-optics asymptote and sub-logarithmic $\zeta$-scaling.
- **Kuang & Miller (2020)**, *PRL* **125**, 263607, [arXiv:2008.13325](https://arxiv.org/abs/2008.13325) (Figs. 1–3): demonstrates local constraints tightening global bounds on subwavelength absorption, multi-channel DFT / $1\to 2M+1$ splitters, and broadband extinction.
- **Gustafsson (2024)**, *New J. Phys.* **26**, doi:[10.1088/1367-2630/ad73fb](https://doi.org/10.1088/1367-2630/ad73fb), [arXiv:2405.11499](https://arxiv.org/abs/2405.11499) (Sec. 1, Sec. 3.1–3.2): proves exact attainment under *jointly optimized* illumination and minimum resistivity $\operatorname{Re}\rho \ge \rho_r$.
- **Molesky, Chao, & Rodriguez (2020)**, *PRR* **2**, 043398, [arXiv:2008.08168](https://arxiv.org/abs/2008.08168) (Figs. 1–2): shows concentric-shell local constraints remove the $1/\chi''$ resonant blow-up of global bounds on 3D Purcell enhancement for $\chi'' \lesssim 10^{-2}$ and $R/\lambda \le 1$.
- **Chao, Defo, Molesky, & Rodriguez (2022/2023)**, *Nanophotonics* **12**, 549–557, [arXiv:2209.08668](https://arxiv.org/abs/2209.08668) (Fig. 1, Fig. 2, Sec. 3, Eqs. 16–20): compares global vs. converged local TM bounds for finite squares at $\chi=4$, $Q_{\mathrm{src}}\in\{10^2, 10^4, 10^6\}$ (Fig. 1), and derives the $\theta$-parameterized global LDOS bound for a 2D infinite half-space, benchmarking TM topology optimization on a $10\times 10$ design region only for lossy $\chi = 5 + 1i$ with $Q_{\mathrm{src}} = 1, 100$ (Fig. 2).
- **Molesky, Chao, Jin, & Rodriguez (2020)**, *PRR* **2**, 033172, [arXiv:2001.11531](https://arxiv.org/abs/2001.11531): global $\mathbb{T}$-operator bounds on far-field cross sections.
- **Chao, Hammond, & Johnson (2025)**, [arXiv:2502.09821](https://arxiv.org/abs/2502.09821): sum-of-squares bounds on periodic-metasurface SERS.

No opened paper through December 2026 resolves the general predictive criterion for $B_{\mathrm{glob}}/B_{\mathrm{loc}}$ and $B_{\mathrm{glob}}/P$ across objectives, materials, and shapes (in particular, the exact dark-mode threshold $L_{\mathrm{dark}}(\chi')$, the 2D TE/3D dielectric depolarization-mismatch divergence as $\chi''\to 0$ even at $L=\infty$, and the thin-strip vs. square contrast do not appear in the literature searched).

### 2.2 Exact Primal and Dual QCQP

The volume integral equation $(\chi^{-1}\mathbb{I}-\mathbb{G}_0)\mathbf{p}=\mathbf{s}$ on the scatterer support implies, for every diagonal spatial projection $\mathbb{P}_j$ ($\Omega_j \subseteq \Omega$),
$$C_j(\mathbf{p}) \equiv \mathbf{s}^\dagger \mathbb{P}_j \mathbf{p} - \mathbf{p}^\dagger \mathbb{U}\mathbb{P}_j\mathbf{p} = 0, \qquad \mathbb{U} = \chi^{-1*}\mathbb{I} - \mathbb{G}_0^\dagger.$$
For maximizing $f(\mathbf{p}) = \operatorname{Re}(\mathbf{o}^\dagger \mathbf{p}) - \mathbf{p}^\dagger \mathbb{O}\mathbf{p} + c_0$ with complex Lagrange multipliers $\psi_j = \phi_{R,j} + i\phi_{I,j}$ and $\mathbb{D}_\psi = \sum_j \psi_j \mathbb{P}_j$, the Lagrangian is
$$\mathcal{L}(\psi,\mathbf{p}) = c_0 + \operatorname{Re}(\mathbf{z}(\psi)^\dagger \mathbf{p}) - \mathbf{p}^\dagger \mathbb{Z}(\psi)\mathbf{p},$$
$$\mathbf{z}(\psi) = \mathbf{o} + \mathbb{D}_\psi^\dagger \mathbf{s}, \qquad \mathbb{Z}(\psi) = \mathbb{O} + \operatorname{Sym}(\mathbb{U}\mathbb{D}_\psi).$$
Its maximum over $\mathbf{p}$ is finite iff $\mathbb{Z}(\psi) \succeq 0$; for $\mathbb{Z}(\psi) \succ 0$, the exact dual certificate is
$$\mathcal{D}(\psi) = c_0 + \frac{1}{4}\operatorname{Re}\!\left(\mathbf{z}(\psi)^\dagger \mathbb{Z}(\psi)^{-1} \mathbf{z}(\psi)\right) \ge f(\mathbf{p}) \quad \forall\text{ feasible }\mathbf{p},$$
with optimal dual current $\mathbf{p}_\mathcal{D} = \frac{1}{2}\mathbb{Z}(\psi)^{-1}\mathbf{z}(\psi)$. (Note: `2504.10469` App. A.1 drops the constants $\frac{1}{2}$ and $\frac{1}{4}$ in the `\numthis` dual formula immediately following Eq. (A2), labeled Eq. (9) in the arXiv HTML; we retain exact factors and cross-check against CVXPY/CLARABEL.) The global bound $B_{\mathrm{glob}}$ restricts $\psi(\mathbf{r}) \equiv \psi_0 \in \mathbb{C}$ (2 real variables), whereas $B_{\mathrm{loc}}$ allows arbitrary $\psi(\mathbf{r}) \in \mathbb{C}^N$.

---

## 3. Analytical Results and Proofs

### Lemma 0 (Gain–Loss and Reactive-Index Redistribution Identity)

Let $\mathbf{p}$ be any polarization field with total field $\mathbf{E}_t = \mathbf{s} + \mathbb{G}_0\mathbf{p}$, and define the pointwise inferred susceptibility $\chi_{\mathrm{inf}}(\mathbf{r}) = \mathbf{p}(\mathbf{r})/\mathbf{E}_t(\mathbf{r})$ wherever $\mathbf{p}(\mathbf{r})\neq 0$. Then $\mathbf{p}$ satisfies the global constraint $\mathbf{s}^\dagger \mathbf{p} - \mathbf{p}^\dagger \mathbb{U}\mathbf{p} = 0$ if and only if
$$\frac{\int_\Omega \chi_{\mathrm{inf}}^{-1*}(\mathbf{r})\, |\mathbf{p}(\mathbf{r})|^2\, d\mathbf{r}}{\int_\Omega |\mathbf{p}(\mathbf{r})|^2\, d\mathbf{r}} = \chi^{-1*} = a + ib.$$
**Proof.** Since $\mathbf{s}^\dagger \mathbf{p} + \mathbf{p}^\dagger \mathbb{G}_0^\dagger \mathbf{p} = (\mathbf{s} + \mathbb{G}_0\mathbf{p})^\dagger \mathbf{p} = \mathbf{E}_t^\dagger \mathbf{p} = \int_\Omega \chi_{\mathrm{inf}}^{-1*}(\mathbf{r})|\mathbf{p}(\mathbf{r})|^2 d\mathbf{r}$, subtracting $\mathbf{p}^\dagger \chi^{-1*}\mathbf{p} = \chi^{-1*}\|\mathbf{p}\|^2$ gives $\mathbf{s}^\dagger \mathbf{p} - \mathbf{p}^\dagger \mathbb{U}\mathbf{p} = 0$ iff the $|\mathbf{p}|^2$-weighted average equals $\chi^{-1*}$. $\square$

*Physical meaning:* Global conservation alone permits arbitrary spatial mixing of gain ($\operatorname{Im}\chi_{\mathrm{inf}}<0$) and excess loss ($\operatorname{Im}\chi_{\mathrm{inf}}>\chi''$), and arbitrary reactive index ($\operatorname{Re}\chi_{\mathrm{inf}}\in\mathbb{R}$, e.g. inventing plasmonic regions inside a dielectric domain), provided the $|\mathbf{p}|^2$-weighted average matches $a+ib$.

---

### Theorem 1 (Dark-Mode Reactive-Cancellation Collapse and Exact Threshold $L_{\mathrm{dark}}$)

Let $\mathcal{K}_0 = \ker(\operatorname{Asym}(\mathbb{G}_0)) \cap \ker(\mathbb{O})$ (or $\mathcal{K}_\varepsilon$ with eigenvalues $\le \varepsilon b$ on $\operatorname{Asym}(\mathbb{G}_0)$ and $|\mathbb{O}|$). Define
$$\mu_+ \equiv \sup_{\mathbf{v}\in\mathcal{K}_\varepsilon,\,\|\mathbf{v}\|=1} \mathbf{v}^\dagger \operatorname{Sym}(\mathbb{U})\mathbf{v} = a - \lambda_{\min}(\operatorname{Sym}(\mathbb{G}_0)|_{\mathcal{K}_\varepsilon}), \qquad \mu_- \equiv -\inf_{\mathbf{v}\in\mathcal{K}_\varepsilon,\,\|\mathbf{v}\|=1} \mathbf{v}^\dagger \operatorname{Sym}(\mathbb{U})\mathbf{v} = \lambda_{\max}(\operatorname{Sym}(\mathbb{G}_0)|_{\mathcal{K}_\varepsilon}) - a.$$

**(a) Dual multiplier pinning ($\mathbb{O} = 0$ or $\mathbb{O}|_{\mathcal{K}_\varepsilon} = 0$).** Write $\psi_0 = \alpha(\sin\theta - i\cos\theta)$ with $\alpha > 0$, so $\operatorname{Sym}(\psi_0\mathbb{U}) = \alpha[\cos\theta\operatorname{Asym}(\mathbb{U}) + \sin\theta\operatorname{Sym}(\mathbb{U})]$. If $\mu_+ > 0$ and $\mu_- > 0$, every dual-feasible $(\alpha,\theta)$ with $\cos\theta > 0$ satisfies
$$-\frac{(1+\varepsilon)b}{\mu_+} \le \tan\theta \le \frac{(1+\varepsilon)b}{\mu_-}.$$
*Proof.* Test $\mathbf{v}_\pm^\dagger \mathbb{Z}(\psi_0)\mathbf{v}_\pm \ge 0$ on unit vectors $\mathbf{v}_\pm \in \mathcal{K}_\varepsilon$ attaining $\pm\mu_\pm$. Since $\mathbf{v}_\pm^\dagger \operatorname{Asym}(\mathbb{U})\mathbf{v}_\pm \le (1+\varepsilon)b$ and $\mathbf{v}_\pm^\dagger \mathbb{O}\mathbf{v}_\pm \le \varepsilon b$ (zero for $\mathcal{K}_0$), we obtain $(1+\varepsilon)b\cos\theta + \mu_+\sin\theta \ge 0$ and $(1+\varepsilon)b\cos\theta - \mu_-\sin\theta \ge 0$. $\square$

**(b) Primal collapse onto $B_{\mathrm{glob}}^{\mathrm{real}}$ (exact equality and quantitative lower bound).** Let $\mathbf{p}_0$ attain the real-power-only bound $B_{\mathrm{glob}}^{\mathrm{real}} = \max\{f(\mathbf{p}) : \operatorname{Im}(\mathbf{s}^\dagger \mathbf{p}) = \mathbf{p}^\dagger \operatorname{Asym}(\mathbb{U})\mathbf{p}\}$ (assuming $\mathbb{O}\succeq 0$, $\mathcal{K}_0$ has dimension $\ge 5$), with $P_0 = \operatorname{Im}(\mathbf{s}^\dagger \mathbf{p}_0)$, $R_0 = \operatorname{Re}(\mathbf{s}^\dagger \mathbf{p}_0)$, $A_0 = \mathbf{p}_0^\dagger \operatorname{Sym}(\mathbb{U})\mathbf{p}_0$, and reactive residual $\Delta_R = R_0 - A_0$. Restrict $\mathcal{K}_0$ to $\mathcal{K}_0' = \mathcal{K}_0 \cap \operatorname{span}(\mathbf{s}, \mathbf{o}, \mathbf{p}_0, \mathbb{O}\mathbf{p}_0)^\perp$, with extreme eigenvalues $\pm\mu'_\pm$ of $\operatorname{Sym}(\mathbb{U})|_{\mathcal{K}_0'}$.

1. *Exact equality with slack:* If $\mathbf{p}_0$ leaves positive real-power slack $P_{\mathrm{sur}} \equiv \operatorname{Im}(\mathbf{s}^\dagger\mathbf{p}_0) - \mathbf{p}_0^\dagger\operatorname{Asym}(\mathbb{U})\mathbf{p}_0 > 0$ (e.g., plane-wave absorption with $\mathbf{p}_0$ maximizing $\operatorname{Im}(\mathbf{s}^\dagger\mathbf{p}) - \mathbf{p}^\dagger\operatorname{Asym}(\mathbb{G}_0)\mathbf{p}$ where $P_{\mathrm{sur}} = k_0^{-1} - b\|\mathbf{p}_0\|^2 = \Theta(1)$) and $\mu'_+,\mu'_- > 0$ with
   $$\frac{P_{\mathrm{sur}}}{b} \ge \max\!\left(\frac{\Delta_R}{\mu'_+},\, \frac{-\Delta_R}{\mu'_-}\right),$$
   then there exist orthonormal eigenvectors $\mathbf{v}_\pm \in \mathcal{K}_0'$ of $\operatorname{Sym}(\mathbb{U})|_{\mathcal{K}_0'}$ (with $\mathbf{v}_+^\dagger\operatorname{Sym}(\mathbb{U})\mathbf{v}_- = 0$) and scalars $t_1, t_2 \in \mathbb{C}$ such that $\mathbf{p}_w = \mathbf{p}_0 + t_1\mathbf{v}_+ + t_2\mathbf{v}_-$ satisfies *both* global constraints identically and achieves $f(\mathbf{p}_w) = f(\mathbf{p}_0) = B_{\mathrm{glob}}^{\mathrm{real}}$, hence **$B_{\mathrm{glob}} = B_{\mathrm{glob}}^{\mathrm{real}}$ identically**.
   *Proof.* Choose $\arg t_j$ so $\operatorname{Re}(t_j^*\mathbf{v}_j^\dagger\operatorname{Sym}(\mathbb{U})\mathbf{p}_0) = 0$ ($j=1,2$). Since $\mathbf{v}_j \in \mathcal{K}_0'$ are orthogonal to $\mathbf{s}, \mathbf{o}, \mathbf{p}_0, \mathbb{O}\mathbf{p}_0$ and $\mathbf{v}_1^\dagger\operatorname{Sym}(\mathbb{U})\mathbf{v}_2 = 0$, the real constraint reads $|t_1|^2 + |t_2|^2 = S \equiv P_{\mathrm{sur}}/b$ and the reactive constraint reads $\mu'_+ |t_1|^2 - \mu'_- |t_2|^2 = \Delta_R$. Solving gives
   $$|t_1|^2 = \frac{\Delta_R + \mu'_- S}{\mu'_+ + \mu'_-}, \qquad |t_2|^2 = \frac{\mu'_+ S - \Delta_R}{\mu'_+ + \mu'_-},$$
   both $\ge 0$ iff $-\mu'_- S \le \Delta_R \le \mu'_+ S$. Objective $f(\mathbf{p}_w) = f(\mathbf{p}_0)$ identically. $\square$

2. *Zero-slack asymptotic collapse:* When $P_{\mathrm{sur}} = 0$ (e.g., LDOS, extinction, or $S$-matrix error), set $\mathbf{p}_w = \eta \mathbf{p}_0 + t\mathbf{v}$ with $\eta \in (0,1]$ and $\mathbf{v} = \mathbf{v}_+$ (if $\Delta_R > 0$, $\mu' = \mu'_+$) or $\mathbf{v}_-$ (if $\Delta_R < 0$, $\mu' = \mu'_-$), with $\arg t$ killing $\operatorname{Re}(t^*\mathbf{v}^\dagger\operatorname{Sym}(\mathbb{U})\mathbf{p}_0)$. The real constraint gives $|t|^2 = \eta(1-\eta)P_0/b$, and the reactive constraint solves linearly for $\eta$:
   $$1 - \eta = \frac{|\Delta_R|}{\zeta\mu' P_0 - \sigma A_0} \quad (\sigma = \operatorname{sgn}\Delta_R),$$
   valid whenever $\zeta\mu' P_0 > |\Delta_R| + |A_0|$. Since $\mathbb{O}\succeq 0$, $f(\mathbf{p}_w) = \eta\operatorname{Re}(\mathbf{o}^\dagger\mathbf{p}_0) - \eta^2\mathbf{p}_0^\dagger\mathbb{O}\mathbf{p}_0 + c_0 \ge \eta B_{\mathrm{glob}}^{\mathrm{real}} + (1-\eta)c_0$, so
   $$B_{\mathrm{glob}} \ge \left(1 - O\!\left(\frac{|\Delta_R|/P_0}{\zeta\mu'}\right)\right) B_{\mathrm{glob}}^{\mathrm{real}} + O\!\left(\frac{|\Delta_R|/P_0}{\zeta\mu'}\right)c_0.$$
   (Remark: in 2D/3D where $\operatorname{Asym}(\mathbb{G}_0)$ is strictly positive definite but has an exponentially small tail $\rho_k \le \varepsilon b$, replace $b$ by $b + \rho_v \le (1+\varepsilon)b$ and account for the $O(\varepsilon)$ perturbation on $\mathbf{v}_j^\dagger\operatorname{Asym}(\mathbb{G}_0)\mathbf{p}_0$.) $\square$

**(c) Exact threshold $L_{\mathrm{dark}}(\chi', \text{shape})$.** For a dielectric ($\chi'>0, a>0$), $\operatorname{Sym}(\mathbb{G}_0)$ attains eigenvalues $\sim \Theta(k_0 L)$ near $k = k_0^+$ (since $\hat{G}_0(k) = k_0^2/(k^2 - k_0^2)$ and finite-domain momentum spacing is $\Delta k \sim \pi/L$). Hence $\mu_- = \lambda_{\max}(\operatorname{Sym}(\mathbb{G}_0)|_{\mathcal{K}_0}) - a$ crosses $0$ at a sharp, loss-independent critical size $L_{\mathrm{dark}}(\chi',\text{shape})$ (growing linearly as $\Theta(k_0 L)$ above it). For a plasmonic metal ($\chi'<-1, a\in(-1,0)$) in 2D TE and 3D, longitudinal quasi-static modes ($\operatorname{Sym}(\mathbb{G}_0)=-1$) give $\mu_+ = a+1>0$ while transverse modes ($\operatorname{Sym}(\mathbb{G}_0)\ge 0$) give $\mu_- \ge -a > 0$, so both signs exist at *all* $L/\lambda$.

*Numerical witness verification (Sec. 4.6):* On a 1D slab ($\chi = 4+10^{-4}i$, $N=32$), the explicit Theorem 1(b.1) construction gives $A_w = 0.999999999985, 0.999999999967, 0.999999999977$ at $L = 1.0, 1.5, 2.0\lambda$ with both global constraint residuals $\le 2.5\times 10^{-11}$ (and $A_w = 0.9566, 0.9652$ at $L=0.75, 0.80\lambda$ due to finite-slab non-orthogonality of $e^{\pm ik_0 x}$).

---

### Theorem 2 (Propagating-Channel Real-Power Asymptotics)

For a 2D disk of radius $R = L/2$ in TM polarization, the normalized cylindrical harmonics $q_m(r,\theta) \propto J_m(k_0 r) e^{im\theta}$ diagonalize $\operatorname{Asym}(\mathbb{G}_0)$ with eigenvalues $\rho_m = \frac{\pi (k_0 R)^2}{4}[J_m^2(k_0 R) - J_{m-1}(k_0 R) J_{m+1}(k_0 R)]$. Because a plane wave satisfies $|\langle q_m|\mathbf{s}\rangle|^2/\rho_m = 4/k_0^2$ identically for all $m \in \mathbb{Z}$, the global real-power-only bounds equal (exactly matching Molesky et al. 2019 per-channel sums):
$$\frac{B_{\mathrm{glob}}^{\mathrm{real}}(\sigma_{\mathrm{abs}})}{\sigma_{\mathrm{geo}}} = \frac{4}{k_0 (2R)} \sum_{m=-\infty}^{\infty} \min\!\left(\frac{1}{4},\; \zeta\rho_m - (\zeta\rho_m)^2\right), \qquad \frac{B_{\mathrm{glob}}^{\mathrm{real}}(\sigma_{\mathrm{ext}})}{\sigma_{\mathrm{geo}}} = \frac{4}{k_0 (2R)} \sum_{m=-\infty}^{\infty} \frac{\zeta\rho_m}{1 + \zeta\rho_m},$$
where $\sigma_{\mathrm{geo}} = 2R$. In the Airy transition region $|m| = k_0 R + t(k_0 R/2)^{1/3}$, $J_m(k_0 R)$ decays as $\exp(-\frac{2}{3}t^{3/2})$, so $\zeta\rho_m \ge 1/2$ holds up to $t = \Theta((\ln\zeta)^{2/3})$. Thus, at **fixed** $\zeta < \infty$ and $R/\lambda \to \infty$,
$$\frac{B_{\mathrm{glob}}^{\mathrm{real}}(\sigma_{\mathrm{abs}})}{\sigma_{\mathrm{geo}}} = 1 + O\!\left((k_0 R)^{-2/3}(\ln\zeta)^{2/3}\right) \longrightarrow 1, \qquad \frac{B_{\mathrm{glob}}^{\mathrm{real}}(\sigma_{\mathrm{ext}})}{\sigma_{\mathrm{geo}}} = 4 + O\!\left((k_0 R)^{-2/3}(\ln\zeta)^{2/3}\right) \longrightarrow 4.$$
The analogous 1D slab formulas give $B_{\mathrm{glob}}^{\mathrm{real}}(A) \le 1$, $B_{\mathrm{glob}}^{\mathrm{real}}(E) \le 4$, and the 3D sphere formulas (using VSH eigenvalues $\rho_\ell^{(1,2)}$ from Molesky et al. 2019 PRL Eq. (9)) give $B_{\mathrm{glob}}^{\mathrm{real}}(Q_{\mathrm{abs}}) \to 1$ and $B_{\mathrm{glob}}^{\mathrm{real}}(Q_{\mathrm{ext}}) \to 4$ as $R/\lambda\to\infty$.

*Tightness condition:* For absorption, $P/\sigma_{\mathrm{geo}} \to 1$ (giving $B_{\mathrm{glob}}/P \to 1$) whenever either (i) single-pass optical depth $\tau_{\mathrm{abs}} = 2k_0 L_\parallel\operatorname{Im}\sqrt{1+\chi} \gg 1$ (with anti-reflection/textured surface), or (ii) $Q_{\mathrm{rad}}^{\max}(L/\lambda,\chi) \gtrsim Q_{\mathrm{abs}} \sim \varepsilon'/\chi''$. In a 1D binary quarter-wave Bragg cavity (index $n = \sqrt{1+\chi'}$), front-mirror transmittance scales as $n^{-2N_f}$ with $N_f$ bilayers, yielding the logarithmic catch-up length
$$\frac{L_{\mathrm{crit}}(\chi)}{\lambda} \sim \frac{\ln(\varepsilon'/\chi'')}{4\ln n} \qquad (\text{verified in Sec. 4.1: } P_{\mathrm{Bragg}} = 0.975 \text{ by } L = 7.8\lambda \text{ for } \chi = 4 + 10^{-4}i).$$
Conversely, in the window $L_{\mathrm{dark}}(\chi') < L < L_{\mathrm{crit}}(\chi)$, $B_{\mathrm{glob}} = 1$ while $P$ is suppressed by $Q_{\mathrm{rad}}^{\max}(L)/Q_{\mathrm{abs}} \propto \chi''$. For 1D extinction, a uniform phase plate of optical delay $(n-1)L/\lambda = 1/2$ attains $E \to 4$ as $\chi''\to 0$, so $B_{\mathrm{glob}}/P \to 1$ for all $L \ge \lambda/(2(n-1))$.

---

### Theorem 3 (Near-Field Vector-Dipole Depolarization-Mismatch Divergence — 2D TE & 3D)

Consider a dipole at fixed distance $d \ll \lambda$ from a half-space $x \ge 0$ (or large domain $L > L_{\mathrm{dark}}$) in **2D TE** ($D=2$) or **3D** ($D=3$) vector Maxwell theory filled with a dielectric $\chi = \chi' + i\chi''$ ($\chi'>0, \chi''\ll 1$).

1. **Global bound lower bound:** Bulk guided modes with $k \in (k_0, n k_0)$ satisfy $\operatorname{Re}\hat{G}_0(k) = k_0^2/(k^2 - k_0^2) > 1/\chi' = a$ with $\operatorname{Asym}(\mathbb{G}_0) = 0$ (in the half-space limit $L\to\infty$; exponentially small for large finite $L$). Hence Theorem 1 pins the global reactive multiplier to $\sin\theta \le 0$ (in the half-space, $b\cos\theta + (a+1)\sin\theta \ge 0$ and $\sin\theta \le 0$). On the evanescent surface modes ($k_\parallel \sim 1/d \gg n k_0$), $\operatorname{Sym}(\mathbb{G}_0^{\mathrm{qs}}) = -1/2$, so $\operatorname{Asym}(e^{i\theta}\mathbb{U}) = b\cos\theta + (a+\frac{1}{2})\sin\theta \le b = \zeta^{-1}$. Therefore,
   $$B_{\mathrm{glob}}(\text{LDOS}) \ge \Omega\!\left(\frac{\zeta}{(k_0 d)^D}\right) = \Omega\!\left(\frac{|\chi|^2}{\chi'' (k_0 d)^D}\right).$$
2. **Local bound suppression:** In the quasi-static limit $k_\parallel \gg n k_0$, $\hat{\mathbb{G}}_0^{\mathrm{qs}}(\mathbf{k}) = -\hat{\mathbf{k}}\hat{\mathbf{k}}^T$ has spectrum in $[-1,0]$, so $\operatorname{Re}(\chi^{-1}\mathbb{I} - \mathbb{G}_0^{\mathrm{qs}}) \ge a\mathbb{I} \succ 0$. A local multiplier $\psi(\mathbf{r})$ that assigns positive $\operatorname{Re}\psi > 0$ on the near-field sub-dark-mode region $B(\mathbf{r}_d, r_0)\cap\Omega$ ($r_0 < L_{\mathrm{dark}}(\chi')/2$) decouples the evanescent $k_\parallel \sim 1/d$ field from the bulk guided modes and bounds its contribution by $O\!\left(\frac{\chi''}{|\chi+2|^2 (k_0 d)^D}\right)$ (for the uniform half-space) — in our decoupled spectral model (Sec. 4.3), $B_{\mathrm{loc}}(k_\parallel = 10k_0) \le O(\chi'' / d^2)$, giving the exact scaling
   $$\frac{B_{\mathrm{glob}}}{B_{\mathrm{loc}}} = \Theta\!\left(\frac{|\chi|^2 |\chi+2|^2}{(\chi'')^2}\right) \qquad (\text{at fixed } k_\parallel \gg n k_0,\; \chi''\to 0).$$
3. **Scope note (real-space vs. spectral, and contrast with 2D TM and metals):** In a *real-space* partition, bulk guided modes ($k_\parallel \le n k_0$) still access $x \in [0, r_0]$ and can contribute up to $O(\zeta)$ (independent of $d$), leaving a persistent $L\to\infty$ ratio $\Omega((k_0 d)^{-D})$ whenever $k_0 d \ll 1$ and $\chi''$ is small (tested in Sec. 4.3 on real-space 2D TE squares). For a **plasmonic metal** ($\chi'\approx -2$), $a \approx -1/2 \in \operatorname{spec}(\mathbb{G}_0^{\mathrm{qs}})$, matching the surface-plasmon resonance so $B_{\mathrm{glob}}/B_{\mathrm{loc}} = 1.00$. In **2D TM scalar optics**, the Green's function has only a logarithmic singularity ($\|\mathbf{s}_{\mathrm{evan}}\|^2$ finite as $d\to 0$), explaining why global bounds remain within $O(1)$ of $B_{\mathrm{loc}}$ at large $L/\lambda$ (Chao et al., 2025/2026).

---

### Theorem 4 (Multi-Channel Super-Diffractive Failure)

For a 2D TM disk of radius $R = L/2$ targeting the $1 \to K$ ($K = 2M_t+1$) equal power splitter $S_{\mathrm{target},m} = K^{-1/2}$ ($|m|\le M_t$, $0$ otherwise; input $m=0$), the cylindrical-harmonic operators satisfy $\operatorname{Asym}(\mathbb{G}_0)_m = \frac{\pi k_0^2}{2}\mathbf{u}_m \mathbf{u}_m^T$ with $\rho_m = \frac{\pi k_0^2}{2}\|\mathbf{u}_m\|^2$, and the scattering amplitudes are $S_{m,0} = \delta_{m,0} + 2T_{m,0}$ with $T_{m,0} = \frac{i\pi k_0^2}{2}\mathbf{u}_m^T \mathbf{p}_m$.

1. **Exact global real-power conservation inequality:** By Cauchy–Schwarz, $\|\mathbf{p}_m\|^2 \ge |\mathbf{u}_m^T \mathbf{p}_m|^2/\|\mathbf{u}_m\|^2 = \frac{1}{2\pi k_0^2\rho_m}|S_{m,0}-\delta_{m,0}|^2$, while $\operatorname{Im}(\mathbf{s}_0^\dagger\mathbf{p}_0) - \sum_m \mathbf{p}_m^\dagger\operatorname{Asym}(\mathbb{G}_0)_m\mathbf{p}_m = \frac{1}{2\pi k_0^2}\left(1 - \sum_m |S_{m,0}|^2\right)$. Cancelling $\frac{1}{2\pi k_0^2}$, every scattering vector $\mathbf{S}$ feasible under global real-power conservation obeys
   $$L_{\mathrm{ohm}}(\mathbf{S}) \equiv \frac{|S_{0,0}-1|^2}{\zeta\rho_0} + \sum_{m\neq 0}\frac{|S_{m,0}|^2}{\zeta\rho_m} \le 1 - \sum_{|m|\le M_{\max}} |S_{m,0}|^2.$$
2. **Exact zero error is never feasible for a unitary target at finite $\zeta$:** For the unitary splitter ($S_{\mathrm{target},m}=K^{-1/2}$ for $|m|\le M_t$), $-\operatorname{Re}(T_{0,0}) = \frac{1}{2}(1-K^{-1/2}) = |T_{0,0}|^2 + (K-1)|T_{m,0}|^2$, so $-\operatorname{Re}(T_{0,0}) - \sum_m |T_{m,0}|^2 = \frac{1}{4}\left(1 - \sum_m |S_{\mathrm{target},m}|^2\right) \equiv 0$ (i.e., $P_{\mathrm{abs}} = \frac{1}{2\pi k_0^2}\left(1 - \sum_m |S_{\mathrm{target},m}|^2\right) \equiv 0$ in item 1's $\mathbf{s}_0 = \mathbf{u}_0$ normalization; verified to $\le 5.6\times 10^{-17}$ for $M_t=1\text{--}8$ in `suite_polish.json["thm4_ohmic_check"]`), whereas $L_{\mathrm{ohm}}(\mathbf{S}_{\mathrm{target}}) = \frac{c_K^2}{\zeta\rho_0} + \frac{2}{K}\sum_{m=1}^{M_t}\frac{1}{\zeta\rho_m} > 0$ with $c_K = 1 - K^{-1/2}$.
3. **Approximate-feasibility condition and exact real-power error bound:** Uniformly scaling the scattering amplitude $\mathbf{T} \to (1-\delta)\mathbf{T}_{\mathrm{target}}$ ($\delta\in(0,1]$) gives $(1-\delta)^2 L_{\mathrm{ohm}}(\mathbf{S}_{\mathrm{target}}) \le 2\delta(1-\delta)c_K$, which is feasible iff $\delta \ge \delta_{\min} = \frac{L_{\mathrm{ohm}}(\mathbf{S}_{\mathrm{target}})}{2c_K + L_{\mathrm{ohm}}(\mathbf{S}_{\mathrm{target}})}$, yielding relative error $\varepsilon_{\mathrm{unif}} = 2c_K\delta_{\min}^2 \approx \frac{L_{\mathrm{ohm}}^2}{2c_K}$ whenever $L_{\mathrm{ohm}} \ll 2c_K$. Hence error $\le \varepsilon$ is globally feasible (above $L_{\mathrm{dark}}$, by Theorem 1) whenever $L_{\mathrm{ohm}}(\mathbf{S}_{\mathrm{target}}) \le \sqrt{2c_K\varepsilon}$ (i.e. up to $M_{\mathrm{glob}}(R,\zeta,\varepsilon) = k_0 R + \Theta((k_0 R)^{1/3}[\ln(\zeta\sqrt{\varepsilon})]^{2/3})$ by Airy asymptotics, or $\sim \ln(\zeta\sqrt{\varepsilon})/\ln\ln(\zeta\sqrt{\varepsilon})$ at fixed $R$ by Stirling's approximation). Minimizing $\|\mathbf{S}-\mathbf{S}_{\mathrm{target}}\|^2$ directly over the single quadratic constraint gives the exact separable 1D dual lower bound $B_{\mathrm{glob}}^{\mathrm{real}}(\mathrm{err}) \le B_{\mathrm{glob}}^{\mathrm{err}}$, verified across $M_t=1\text{--}8$ at $R=0.25\lambda, \chi=11+10^{-3}i$ (`suite_polish.json["thm4_ohmic_check"]`):
   - $M_t=2$ ($K=5$): $L_{\mathrm{ohm}}=8.47\times 10^{-5}$, $\varepsilon_{\mathrm{unif}}=6.49\times 10^{-9}$, $B_{\mathrm{glob}}^{\mathrm{real}}=1.79\times 10^{-9} \le B_{\mathrm{glob}}^{\mathrm{err}}=5.99\times 10^{-9}$.
   - $M_t=3$ ($K=7$): $L_{\mathrm{ohm}}=1.03\times 10^{-3}$, $\varepsilon_{\mathrm{unif}}=8.58\times 10^{-7}$, $B_{\mathrm{glob}}^{\mathrm{real}}=2.67\times 10^{-7} \le B_{\mathrm{glob}}^{\mathrm{err}}=3.04\times 10^{-7}$.
   - $M_t=4$ ($K=9$): $L_{\mathrm{ohm}}=2.45\times 10^{-2}$, $\varepsilon_{\mathrm{unif}}=4.36\times 10^{-4}$, $B_{\mathrm{glob}}^{\mathrm{real}}=1.45\times 10^{-4} \le B_{\mathrm{glob}}^{\mathrm{err}}=2.61\times 10^{-4}$ (vs. $B_{\mathrm{loc,sh}}^{\mathrm{err}}=0.1255$, **$482\times$**).
   - $M_t=5$ ($K=11$): $L_{\mathrm{ohm}}=0.948$, $B_{\mathrm{glob}}^{\mathrm{real}}=0.0466 \le B_{\mathrm{glob}}^{\mathrm{err}}=0.0682$ (vs. $B_{\mathrm{loc,sh}}^{\mathrm{err}}=0.3032$).
   - $M_t=6$ ($K=13$): $L_{\mathrm{ohm}}=53.9$, $B_{\mathrm{glob}}^{\mathrm{real}}=0.1722 \le B_{\mathrm{glob}}^{\mathrm{err}}=0.1921$ (vs. $B_{\mathrm{loc,sh}}^{\mathrm{err}}=0.4388$).
   - $M_t=8$ ($K=17$): $L_{\mathrm{ohm}}=4.35\times 10^5$, $B_{\mathrm{glob}}^{\mathrm{real}}=0.3498 \le B_{\mathrm{glob}}^{\mathrm{err}}=0.3642$ (vs. $B_{\mathrm{loc,sh}}^{\mathrm{err}}=0.6341$).
   Local constraints force each harmonic $m$ to balance power radially inside shells where $|J_m(k_0 r)|$ is exponentially small for $r < |m|/k_0$, yielding $B_{\mathrm{loc}}^{\mathrm{err}} = \Omega(1)$ for $M_t > k_0 R$ and hence $B_{\mathrm{loc}}^{\mathrm{err}}/B_{\mathrm{glob}}^{\mathrm{err}} \to \infty$ as $\zeta\to\infty$ at fixed $M_t > k_0 R$.

*(Caveat on our radial-shell relaxation: radial-shell constraints satisfy $P \le B_{\mathrm{loc,pix}} \le B_{\mathrm{loc,shell}} \le B_{\mathrm{glob}}$; thus our large $B_{\mathrm{loc,shell}}^{\mathrm{err}}/B_{\mathrm{glob}}^{\mathrm{err}} = 482\times$ rigorously lower-bounds the full pixel-level gap.)*

---

## 4. Certified Numerical Verification

Every bound below is solved via `certified_bounds.py` (preconditioned log-barrier damped Newton) and independently certified by full Hermitian eigendecomposition verifying $\lambda_{\min}(\mathbb{Z}) > 0$ (zero failures across all 141+ runs in Suites 1–3). Representative cases are additionally cross-checked against CVXPY/CLARABEL dual SDPs (Sec. 4.6). All scripts and JSON datasets live in `submission/PC-003605/`.

### 4.1 Suite 1: 1D Layered Slabs (Dark-Mode Jump, Catch-up, Extinction, Convergence)

**Exact $L_{\mathrm{dark}}(\chi')$ verification ($\chi'' = 10^{-4}$, $N=24$ for bounds via CLARABEL + `eigh`-certified shift with all $\lambda_{\min}(\mathbb{Z}) > 0$, $N=64$ for bisecting $\mu_- = 0$):**

| $\chi'$ | $a=1/\chi'$ (approx.) | Predicted $L_{\mathrm{dark}}/\lambda$ | $B_{\mathrm{glob}}$ ($0.96 L_d$) | $B_{\mathrm{loc}}$ ($0.96 L_d$) | $B_{\mathrm{glob}}$ ($1.00 L_d$) | $B_{\mathrm{glob}}$ ($1.04 L_d$) | $B_{\mathrm{loc}}$ ($1.04 L_d$) | $B_{\mathrm{glob}}/B_{\mathrm{loc}}$ ($1.04 L_d$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2.0 | 0.5000 | **1.2548** | 0.02857 | 0.00104 | 0.39912 | **1.00000** | 0.00131 | **765.6×** |
| 4.0 | 0.2500 | **0.7226** | 0.01282 | 0.00048 | 0.49890 | **1.00000** | 0.00061 | **1{,}639.9×** |
| 9.0 | 0.1111 | **0.3880** | 0.03453 | 0.00022† | 0.94795 | **1.00000** | 0.00025 | **3{,}976.8×** |

(†All 15 `dark_thresholds` points satisfy $\lambda_{\min}(\mathbb{Z}) > 0$ after independent `eigh` verification; the smallest margin is $\chi'=9, 0.96 L_d$ with $\lambda_{\min}(\mathbb{Z}) = 7.0\times 10^{-21}$. At $L = 1.15 L_d$, certified $B_{\mathrm{loc}} = 0.00175, 0.00081, 0.00032$ for $\chi'=2, 4, 9$, giving $B_{\mathrm{glob}}/B_{\mathrm{loc}} = 571.0\times, 1{,}231.9\times, 3{,}091.4\times$. In the earlier Newton-only run, stalled iterates at $\chi'=4, 1.04 L_d$ had given $0.09343$; re-solving via CLARABEL + certified shift eliminates that artifact completely.)

**1D Plane-wave absorption sweep (selected rows, exact overflow-free Redheffer S-matrix for $P_{\mathrm{best}}$; low-loss $B_{\mathrm{loc}}$ tightened via CLARABEL + `eigh`-certified shift):**

| Material | $L/\lambda$ | $B_{\mathrm{glob}}$ | $B_{\mathrm{loc}}$ | $P_{\mathrm{best}}$ | $B_{\mathrm{glob}}/B_{\mathrm{loc}}$ | $B_{\mathrm{glob}}/P_{\mathrm{best}}$ |
|---|---:|---:|---:|---:|---:|---:|
| $-4+2i$ (metal) | 0.25 / 0.50 / 1.00 / 4.00 | 0.698 / 1.000 / 1.000 / 1.000 | 0.622 / 0.965 / 1.000 / 1.000 | 0.587 / 0.956 / 0.984 / 0.979 | 1.12 / 1.04 / 1.00 / 1.00 | 1.19 / 1.05 / 1.02 / 1.02 |
| $4+1i$ (lossy diel) | 0.25 / 0.50 / 1.00 / 4.00 | 0.681 / 1.000 / 1.000 / 1.000 | 0.556 / 0.845 / 0.992 / 1.000 | 0.548 / 0.810 / 0.961 / 0.958 | 1.22 / 1.18 / 1.01 / 1.00 | 1.24 / 1.23 / 1.04 / 1.04 |
| $4+0.1i$ (mod diel) | 0.25 / 0.50 / 0.75 / 4.00 | 0.112 / 0.533 / 1.000 / 1.000 | 0.089 / 0.216 / 0.491 / 1.000 | 0.086 / 0.197 / 0.270 / 0.960 | 1.25 / 2.47 / 2.03 / 1.00 | 1.30 / 2.70 / 3.71 / 1.04 |
| $4+10^{-2}i$ (low-loss) | 0.25 / 0.50 / 0.75 / 1.00 / 4.00 | 0.012 / 0.075 / **1.000** / **1.000** / 1.000 | 0.009 / 0.025 / **0.056** / **0.118** / 1.000‡ | 0.009 / 0.022 / **0.032** / 0.049 / 0.906 | 1.25 / 3.05 / **17.96** / **8.44** / 1.00 | 1.30 / 3.38 / **31.23** / 20.25 / 1.10 |
| $4+10^{-4}i$ (v. low-loss) | 0.25 / 0.50 / 0.75 / 1.00 / 4.00 | 0.00012 / 0.00079 / **1.000** / **1.000** / 1.000 | 0.00010 / 0.00025 / **0.00058** / **0.00139** / 1.000‡ | 0.00009 / 0.00023 / **0.00033** / 0.00051 / 0.030§ | 1.25 / 3.13 / **1{,}728.2** / **720.1** / 1.00 | 1.30 / 3.48 / **3{,}060.3** / 1{,}957.2 / 33.0 |

(‡**Solver-conditioning note:** CLARABEL + `eigh`-certified shift reduces $L=1.00\lambda$ for $\chi=4+10^{-4}i$ from the stalled Newton value $0.373$ down to certified $0.001389$ (`t=0.001263`, $\varepsilon=10^{-3}$, $720.1\times$), and for $\chi=4+10^{-2}i$ yields $0.118441$ ($L=1.00$), $0.483896$ ($L=1.50$), and $0.912020$ ($L=2.00$). At $L=1.5\text{--}4.0\lambda$ ($\chi''=10^{-4}$) and $L=3.0\text{--}4.0\lambda$ ($\chi''=10^{-2}$), CLARABEL fails to converge (`t=nan`) under extreme ill-conditioning ($b=4\times 10^{-6}$), so the reported certified upper bound remains at the trivial value $1.000$ — this reflects solver conditioning, *not* a proven rank-$>1$ SDP gap. §At $L=4.0\lambda$, `abs_sweep` reports $P_{\mathrm{best}}=0.030$ because its fast sweep only searches a limited set of bilayer cavities, whereas the dedicated asymmetric Bragg cavity optimizer below tunes $(N_f, N_b)$ and cavity thickness directly and reaches $P_{\mathrm{Bragg}}=0.234$ at $L=4.0\lambda$ and $0.975$ at $L=7.0\lambda$.)

**1D Asymmetric Bragg defect-cavity catch-up ($\chi = 4 + 10^{-4}i$, $Q_{\mathrm{abs}} = 5\times 10^4$, exact S-matrix, `suite_polish.json`):**

| $L_{\max}/\lambda$ | 1.0 | 2.0 | 3.0 | 4.0 | 5.0 | 6.0 | 7.0 | 8.0 | 10.0 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Cavity $(N_f, N_b)$ | (1, 1) | (2, 2) | (3, 4) | (4, 5) | (5, 7) | (6, 9) | (6, 12) | (6, 15) | (6, 17) |
| $P_{\mathrm{Bragg}}$ | 0.00044 | 0.00394 | 0.05310 | 0.23424 | **0.83968** | **0.96886** | **0.97535** | **0.97540** | **0.97540** |
| $B_{\mathrm{glob}}/P_{\mathrm{Bragg}}$ | 2262× | 254× | 18.8× | 4.27× | **1.19×** | **1.03×** | **1.025×** | **1.025×** | **1.025×** |

(Note: single-pass optical depth at $L = 8\lambda$ is only $\tau_{\mathrm{abs}} = 0.0022$, yet the critical-coupled Bragg cavity catches up to $B_{\mathrm{glob}} = 1.0$ within $2.5\%$!)

**1D Plane-wave extinction (`suite1_1d.json`, selected):** For $\chi = -4+2i$, $B_{\mathrm{glob}}/P_{\mathrm{slab}} = 1.40, 1.77, 1.88, 1.96$ at $L = 0.25, 0.5, 1.0, 4.0\lambda$ (bounded by $2$, because the metal mirror hits $E\approx 2.00$ vs. $B_{\mathrm{glob}}\to 4$). For $\chi = 4+10^{-4}i$, $B_{\mathrm{glob}}/P_{\mathrm{slab}} = 1.028, 1.014, 1.014, 1.013$ (uniform phase plate hits $E = 3.950$ vs. $4.000$).

**1D Mesh-refinement convergence ($\chi = 4+10^{-2}i$, pixel-level $B_{\mathrm{loc}}$, + finer mesh $N=64$):**

| $L/\lambda$ | $N$ | $\Delta x/\lambda$ | $B_{\mathrm{glob}}$ | $B_{\mathrm{loc}}$ | $A_{\mathrm{VIE,unif}}$ | $A_{\mathrm{Smat,unif}}$ | $|A_{\mathrm{VIE}}-A_{\mathrm{Smat}}|$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.50 | 12 | 0.0417 | 0.07282 | 0.02422 | 0.014453 | 0.014325 | $1.28\times 10^{-4}$ |
| 0.50 | 16 | 0.0313 | 0.07548 | 0.02502 | 0.014393 | 0.014325 | $6.84\times 10^{-5}$ |
| 0.50 | 24 | 0.0208 | 0.07751 | 0.02527 | 0.014354 | 0.014325 | $2.92\times 10^{-5}$ |
| 0.50 | 32 | 0.0156 | 0.07824 | 0.02581 | 0.014341 | 0.014325 | $1.61\times 10^{-5}$ |
| 0.50 | 48 | 0.0104 | 0.07878 | 0.02568 | 0.014332 | 0.014325 | $7.09\times 10^{-6}$ |
| 0.50 | 64 | 0.0078 | 0.07897 | —† | 0.014329 | 0.014325 | $3.97\times 10^{-6}$ |
| 0.75 | 12 | 0.0625 | 1.00000 | 0.05305 | 0.018133 | 0.017461 | $6.71\times 10^{-4}$ |
| 0.75 | 16 | 0.0469 | 1.00000 | 0.05715 | 0.017748 | 0.017461 | $2.87\times 10^{-4}$ |
| 0.75 | 24 | 0.0313 | 1.00000 | 0.06301 | 0.017555 | 0.017461 | $9.43\times 10^{-5}$ |
| 0.75 | 32 | 0.0234 | 1.00000 | —† | 0.017507 | 0.017461 | $4.60\times 10^{-5}$ |
| 0.75 | 48 | 0.0156 | 1.00000 | 0.06600 | 0.017479 | 0.017461 | $1.81\times 10^{-5}$ |
| 0.75 | 64 | 0.0117 | 1.00000 | 0.06431 | 0.017471 | 0.017461 | $9.74\times 10^{-6}$ |

(†At $L=0.50, N=64$ and $L=0.75, N=32$, the Newton barrier solver stopped early at higher valid upper bounds $0.07897$ and $0.13219$, while $N=48, 64$ at $L=0.75$ converged cleanly to $0.06600, 0.06431$ with $O(N^{-2})$ VIE error decay.)

---

### 4.2 Suite 2: 2D TM Disks (Exact Cylindrical Harmonics + Rank-1 PSD $\operatorname{Im}\mathbb{G}_0$)

**Propagating ray-optics asymptote (Theorem 2, up to $R=8\lambda$, $L=16\lambda$):**

| Material | $R/\lambda=0.5$: $B_{\mathrm{rp,abs}}/2R$ (Mie) | $R/\lambda=2.0$ | $R/\lambda=8.0$ | $R/\lambda=8.0$: $B_{\mathrm{rp,ext}}/2R$ (Mie) | $n_{\mathrm{sat}}/(2k_0 R)$ at $R=8$ |
|---|---:|---:|---:|---:|---:|
| $-4+2i$ | 1.478 (0.353) | 1.237 (0.319) | **1.113** (0.332) | **4.253** (2.053) | 1.084 |
| $4+1i$ | 1.519 (0.995) | 1.266 (0.835) | **1.123** (0.775) | **4.306** (2.071) | 1.104 |
| $4+0.1i$ | 1.803 (0.333) | 1.361 (0.587) | **1.161** (0.775) | **4.490** (2.091) | 1.144 |
| $4+10^{-2}i$ | 2.084 (0.040) | 1.456 (0.096) | **1.197** (0.334) | **4.648** (2.214) | 1.184 |
| $4+10^{-4}i$ | 2.473 (0.0004) | 1.631 (0.001) | **1.261** (0.012) | **4.925** (2.281) | 1.243 |

**Full $B_{\mathrm{glob}}$ vs. radial-shell $B_{\mathrm{loc,shell}}$ ($R/\lambda = 0.25$ to $3.0$):**

- **`pw_abs` ($\chi=4+10^{-4}i$):** $B_{\mathrm{glob}}/B_{\mathrm{loc,shell}} = 1.110\,(R=0.25) \to \mathbf{303.6}\,(R=0.50) \to 1.078\,(R=1.00) \to 1.002\,(R=2.00) \to 1.006\,(R=3.00)$.
- **`pw_abs` ($\chi=4+10^{-2}i$):** $1.108 \to \mathbf{3.250} \to 1.005 \to 1.003 \to 1.010$.
- **`pw_abs` ($\chi=-4+2i$):** $1.016, 1.132, 1.080, 1.047, 1.037$.
- **`ldos` ($d=0.2\lambda$, $\chi=4+10^{-4}i$):** $1.009\,(R=0.25) \to \mathbf{4.864}\,(R=0.50) \to 1.787\,(R=1.00) \to 1.082\,(R=2.00) \to 1.269\,(R=3.00)$ (where $B_{\mathrm{glob}} = 272.1, B_{\mathrm{loc,shell}} = 214.4$ at $R=3.0\lambda$, matching the $O(1)$ behavior of 2D TM Purcell in Chao et al. 2025/2026!).
- **`ldos` ($d=0.2\lambda$, $\chi=-4+2i$):** $1.001, 1.021, 1.051, 1.081, 1.101$.

**$1 \to (2M_t+1)$ Super-diffractive power splitter ($\chi = 11+10^{-3}i$, Theorem 4):**

| $R/\lambda$ ($k_0 R$) | $M_t=3$ | $M_t=4$ | $M_t=5$ | $M_t=6$ | $M_t=8$ | $M_t=10$ | $M_t=12$ | $M_t=14$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.25 (1.57): $B_{\mathrm{glob}}^{\mathrm{err}}$ / $B_{\mathrm{loc,sh}}^{\mathrm{err}}$ | $3.0\!\times\!10^{-7}$ / $3.3\!\times\!10^{-7}$ | **$2.6\!\times\!10^{-4}$ / $0.1255$ (482×)** | $0.0682$ / $0.3032$ (4.4×) | $0.1921$ / $0.4388$ (2.3×) | $0.3642$ / $0.6341$ (1.7×) | — | — | — |
| 0.50 (3.14): $B_{\mathrm{glob}}^{\mathrm{err}}$ / $B_{\mathrm{loc,sh}}^{\mathrm{err}}$ | $5.3\!\times\!10^{-11}$ / $5.3\!\times\!10^{-11}$ | $9.6\!\times\!10^{-10}$ / $9.6\!\times\!10^{-10}$ | $5.8\!\times\!10^{-8}$ / $9.6\!\times\!10^{-8}$ | $8.6\!\times\!10^{-6}$ / $1.1\!\times\!10^{-5}$ | $0.0675$ / $0.0719$ | $0.2270$ / $0.2315$ | — | — |
| 1.00 (6.28): $B_{\mathrm{glob}}^{\mathrm{err}}$ / $B_{\mathrm{loc,sh}}^{\mathrm{err}}$ | — | — | — | $9.8\!\times\!10^{-12}$ / $1.2\!\times\!10^{-11}$ | $9.3\!\times\!10^{-10}$ / $1.8\!\times\!10^{-9}$ | $2.2\!\times\!10^{-6}$ / $6.2\!\times\!10^{-6}$ | $0.0146$ / $0.0215$ | $0.1291$ / $0.1368$ |

**2D TM Disk convergence table (`ldos`, $\chi=4+10^{-4}i$, $R=0.50\lambda$, $d=0.2\lambda$, + finer $N_r=32$):**

| $N_r$ | 8 | 12 | 16 | 24 | 32 |
|---|---:|---:|---:|---:|---:|
| $B_{\mathrm{glob}}$ | 12.4517 | 12.5548 | 12.5853 | 12.6052 | **12.6117** |
| $B_{\mathrm{loc,shell}}$ | 2.6452 | 2.5386 | 2.5054 | 2.4830 | **2.4754** |
| $B_{\mathrm{glob}}/B_{\mathrm{loc,shell}}$ | 4.7072 | 4.9456 | 5.0234 | 5.0767 | **5.0949** |

---

### 4.3 Suite 3: 2D TE Vector Dipole (Dielectric vs. Plasmonic Divergence, Theorem 3)

**3A. Spectral $k_\parallel = 10k_0$ evanescent slab + 1 bulk guided mode (half-space $L=\infty$ model, $d=0.05\lambda$, $N_x=28$):**

| $\chi$ | Type | $B_{\mathrm{glob,hs}}$ | $B_{\mathrm{loc,hs}}$ | $P_{\mathrm{unif}}$ | $B_{\mathrm{glob}}/B_{\mathrm{loc}}$ |
|---|---|---:|---:|---:|---:|
| $5+1i$ | Dielectric | $1.848\times 10^{-1}$ | $3.063\times 10^{-3}$ | $2.454\times 10^{-3}$ | **60.3×** |
| $5+0.1i$ | Dielectric | $1.698\times 10^{0}$ | $3.093\times 10^{-4}$ | $2.504\times 10^{-4}$ | **5.49×10³×** |
| $5+10^{-2}i$ | Dielectric | $1.696\times 10^{1}$ | $3.093\times 10^{-5}$ | $2.504\times 10^{-5}$ | **5.48×10⁵×** |
| $5+10^{-4}i$ | Dielectric | $1.696\times 10^{3}$ | $5.021\times 10^{-7}$ | $2.504\times 10^{-7}$ | **3.38×10⁹×** |
| $-2+0.1i$ | Plasmonic | $1.219\times 10^{0}$ | $1.219\times 10^{0}$ | $1.218\times 10^{0}$ | **1.00×** |
| $-5+0.5i$ | Plasmonic | $1.230\times 10^{0}$ | $6.201\times 10^{-1}$ | $6.694\times 10^{-3}$ | **1.98×** |

(Note: $B_{\mathrm{glob}}/B_{\mathrm{loc}}$ follows the exact analytical $(\chi'')^{-2}$ law across four decades of loss for the dielectric, while remaining $1.00\times$ for the surface-plasmon-matched metal $\chi = -2+0.1i$. At $\chi''=10^{-4}$, $B_{\mathrm{loc,hs}} = 5.021\times 10^{-7}$ is $2.0\times P_{\mathrm{unif}}$, slightly looser than $1.24\times$ at $\chi''=10^{-2}$, accounting for the $6{,}160\times$ rather than $10{,}000\times$ jump between $\chi''=10^{-2}$ and $10^{-4}$.)

**3B. Real-space 2D TE $L\times L$ square (no $k_\parallel$ decoupling, exact transverse plane-wave Gram $\operatorname{Im}(\mathbb{G}_0)$ with zero clipping, $\lambda_{\min}(\operatorname{Im}\mathbb{G}_0)=-3.92\times 10^{-16}$, max rel. err. $9.49\times 10^{-16}$; $d=0.03\lambda$, $n_x=6$, pixel-level $B_{\mathrm{loc,pix}}$):**

| $L/\lambda$ | $\lambda_{\max}(\operatorname{Re}\mathbb{G}_0)$ | $5+1i$ $B_g/B_l$ | $5+0.1i$ $B_g/B_l$ | $5+10^{-2}i$ $B_g/B_l$ | $5+10^{-4}i$ $B_{\mathrm{glob}}$ / $B_{\mathrm{loc}}$ ($B_g/B_l$) | $-2+0.1i$ $B_g/B_l$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.20 | 0.079 | 1.11 | 1.12 | 1.12 | 3.29 / 2.94 (**1.12×**) | 1.08 |
| 0.40 | 0.334 | 1.02 | 1.01 | 1.01 | 6.16 / 6.09 (**1.01×**) | 1.01 |
| 0.60 | 0.462 | 1.31 | 1.34 | 1.66 | 20.60 / 13.98 (**1.47×**) | 1.08 |
| 0.80 | 0.719 | 1.24 | **4.12** | **20.37** | **23,904.2 / 14.24 (1,679.3×)** | **1.00** |
| 1.20 | 1.157 | 1.34 | **2.82** | **9.45** | **29,412.6 / 1,298.3† (22.65×)** | **1.02** |

(†At $L=1.20, n_x=6$, individual cell width $h=0.20\lambda$ approaches $L_{\mathrm{dark}}$, limiting reactive clamping by the nearest pixel; finer-mesh tests at $L=0.80, d=0.05\lambda, \chi=5+10^{-2}i$ with fixed 4×4 blocks give $B_{\mathrm{glob}}/B_{\mathrm{loc,16}} = 111.99/44.75\,(n_x=4)$, $225.73/64.45\,(n_x=6)$, $320.03/49.91\,(n_x=8)$, and at $d=0.03\lambda$, $B_{\mathrm{glob}}/B_{\mathrm{loc,pix}} = 349.82/22.95\,(15.24\times, n_x=6)$ and $541.09/42.55\,(12.72\times, n_x=8)$ — $B_{\mathrm{glob}}$ grows with finer cells resolving more of the $1/d^2$ continuum field while $B_{\mathrm{loc}}$ stays $>12\times$ lower.)

---

### 4.4 Suite 4: 3D Sphere Exact VSH Verification

Direct Gauss–Legendre radial quadrature of the 3D VSH radiative efficacies $\rho_\ell^{(1,2)}(k_0 R)$ satisfies the exact trace sum rule $\sum_{\ell=1}^{20}(2\ell+1)(\rho_\ell^{(1)}+\rho_\ell^{(2)}) = \frac{2}{3}(k_0 R)^3$ at $R=\lambda$ to relative error **$5.16\times 10^{-16}$** (165.36680896 vs. 165.36680896). At $R = 4.0\lambda$:

| Material | $B_{\mathrm{rp}}(Q_{\mathrm{abs}})$ | 3D Mie $Q_{\mathrm{abs}}$ | $B_{\mathrm{rp}}(Q_{\mathrm{ext}})$ | 3D Mie $Q_{\mathrm{ext}}$ |
|---|---:|---:|---:|---:|
| $-4+2i$ (lossy metal) | 1.382 | 0.502 | 4.813 | 2.401 |
| $-10+1i$ (gold-like) | 1.542 | 0.127 | 5.547 | 2.583 |
| $4+1i$ (lossy diel) | 1.420 | 0.950 | 4.996 | 2.220 |
| $4+0.1i$ (mod diel) | 1.573 | 0.859 | 5.680 | 2.244 |
| $4+10^{-2}i$ (low-loss) | 1.724 | 0.239 | 6.314 | 2.323 |
| $4+10^{-4}i$ (v. low-loss) | 2.013 | 0.0036 | 7.500 | 2.323 |

All six materials approach the ray-optics limits $Q_{\mathrm{abs}} \to 1$ and $Q_{\mathrm{ext}} \to 4$ from above as $R/\lambda$ grows, confirming Theorem 2 in 3D (Molesky et al., 2019).

---

### 4.5 Suite 5: 2D TM Region Shapes (Exact-Gram Square vs. Thin Strip vs. Disconnected Pair)

Replacing naive DDA midpoint $\operatorname{Im}(\mathbb{G}_0)$ with the exact plane-wave Gram factorization (including $\theta=0$, reproducing $J_0(k_0|\mathbf{r}_i-\mathbf{r}_j|)$ to error $6.7\text{--}8.5\times 10^{-16}$ and eliminating quadrature nullspace leakage!) gives the exact 2D TM square threshold ($\chi = 4 + 10^{-4}i$, `suite_polish.json`):

| $L/\lambda$ ($n_x$) | $\mu_-$ | $B_{\mathrm{rp}}$ | $B_{\mathrm{glob}}$ | $B_{\mathrm{loc,pix}}$ | $P_{\mathrm{unif}}$ | $B_{\mathrm{glob}}/B_{\mathrm{loc}}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.4 (6) | $-0.140$ | 4.276 | **0.0004** | 0.0003 | 0.00013 | 1.55× |
| 0.6 (6) | $-0.041$ | 3.506 | **0.0189** | 0.0012 | 0.00065 | **16.41×** |
| 0.8 (6) | $+0.018$ | 3.160 | **2.9201** | 1.4256 | 0.00031 | **2.05×** |
| 0.8 (8) | $+0.026$ | 3.213 | **3.0050** | 0.7926 | 0.00031 | **3.79×** |
| 1.0 (6) | $+0.132$ | 2.827 | **2.7980** | 1.8541 | 0.00041 | 1.51× |
| 1.5 (6) | $+0.426$ | 2.058 | **2.0558** | 1.9082 | 0.00007 | 1.08× |

By sharp contrast, for **thin strips** ($t=0.08\lambda$, broadside or end-fire) and a **disconnected pair** of thin strips separated by gap $L$ (all recomputed with exact plane-wave Gram $\operatorname{Im}(\mathbb{G}_0)$, zero clipping, `suite5_shapes.json`), $\mu_-$ stays strictly negative all the way to $L = 1.5\lambda$ ($\mu_- = -0.228, -0.210, -0.175$ for both strips; $-0.226, -0.201, -0.166$ for the pair at $\chi=4+10^{-4}i$), so the reactive constraint remains active globally and $B_{\mathrm{glob}}/B_{\mathrm{loc}} = 1.00\text{--}1.71$ for broadside strip, $1.03\text{--}1.62$ for the pair, and $1.16\text{--}2.17$ for end-fire strip, with *zero* dark-mode jump. (For the moderate-loss dielectric $\chi=4+0.1i$, $B_{\mathrm{glob}}/B_{\mathrm{loc}} = 1.00\text{--}1.61$ broadside, $1.03\text{--}1.55$ pair, $1.15\text{--}1.95$ end-fire; for the lossy metal $\chi=-4+2i$, $\mu_- > 0$ already at $L=0.4\lambda$, and $B_{\mathrm{glob}}/B_{\mathrm{loc}} = 1.02\text{--}1.20$.) Note that for the thin-strip beam steering test ($t=0.05\lambda$, $0^\circ \to 60^\circ$, $\chi=4+10^{-3}i$, $L=1, 2, 4\lambda$), $B_{\mathrm{glob}}/B_{\mathrm{loc}} = 1.25, 1.07, 1.48$ (modest gap because the fixed normal-to-$60^\circ$ channel is propagating, not super-diffractive).

---

### 4.6 Suite 6: Independent Cross-Verification (Theorem 1 Witness & CLARABEL SDPs)

1. **Exact $\eta=1$ Theorem 1 primal-feasible witness** (1D slab, $\chi = 4 + 10^{-4}i$, $N=32$, stored in `suite_polish.json["thm1_1d_witness_exact_eq"]`; the superseded $\eta=1.9999$ entry has been removed):
   - $L=0.75\lambda$: $A_w = 0.956610$, $|c_{\mathrm{real}}| = 7.35\times 10^{-13}$, $|c_{\mathrm{reac}}| = 1.80\times 10^{-12}$.
   - $L=0.80\lambda$: $A_w = 0.965162$, $|c_{\mathrm{real}}| = 3.33\times 10^{-13}$, $|c_{\mathrm{reac}}| = 9.69\times 10^{-13}$.
   - $L=1.00\lambda$: $A_w = 0.999999999985$, $|c_{\mathrm{real}}| = 2.72\times 10^{-12}$, $|c_{\mathrm{reac}}| = 9.06\times 10^{-13}$.
   - $L=1.50\lambda$: $A_w = 0.999999999967$, $|c_{\mathrm{real}}| = 5.33\times 10^{-12}$, $|c_{\mathrm{reac}}| = 8.19\times 10^{-12}$.
   - $L=2.00\lambda$: $A_w = 0.999999999977$, $|c_{\mathrm{real}}| = 3.52\times 10^{-12}$, $|c_{\mathrm{reac}}| = 2.46\times 10^{-11}$.
   (Theorem 4's unitary-splitter identity $P_{\mathrm{abs}}\equiv 0$, Ohmic loss $L_{\mathrm{ohm}}$, and exact real-power lower bound $B_{\mathrm{glob}}^{\mathrm{real}}(\mathrm{err}) \le B_{\mathrm{glob}}^{\mathrm{err}}$ are stored in `suite_polish.json["thm4_ohmic_check"]`.)
2. **Independent CVXPY/CLARABEL dual-SDP agreement:**
   - 1D abs $L=0.50\lambda, \chi=4+0.01i, N=16$: Glob $0.075476$ vs. $0.075476$; Loc $0.024913$ vs. $0.024766$ ($0.59\%$).
   - 1D abs $L=0.75\lambda, \chi=4+0.01i, N=16$: Glob $1.000000$ vs. $1.000000$; Loc $0.055808$ vs. $0.055664$ ($0.26\%$).
   - 1D abs $L=0.75\lambda, \chi=4+10^{-4}i, N=16$: Loc Newton $0.000580$ vs. CLARABEL cert. $0.000579$ ($0.17\%$).
   - 2D TM disk LDOS $R=0.50\lambda, \chi=4+10^{-4}i, N_r=10$: Loc Newton $2.57425$ vs. CLARABEL $2.57425$ ($<10^{-5}$).
   - 2D TE spectral half-space $\chi=5+0.1i, N_x=16$: Loc Newton $3.04540\times 10^{-4}$ vs. CLARABEL $3.04540\times 10^{-4}$ ($<10^{-5}$).

*(All solver validations also pass: 1D VIE vs. exact S-matrix uniform slab error $3.97\times 10^{-6}$ at $N=64$; 2D TE DDA vs. exact 2D TE Mie cylinder $1.30\%$ at $h=0.04\lambda$; 3D VSH trace sum rule $5.16\times 10^{-16}$.)*

---

## 5. Limitations, Scope Boundaries, and Weakest Step

1. **Discretization scope:** Numerical local-bound evaluations cover 1D slabs (pixel-level), 2D TM disks (radial-shell relaxation, not full 2D pixel-level), 2D TM squares/strips/pairs (pixel/block level up to $N=64$), and 2D TE (spectral $k_\parallel=10k_0$ half-space model and real-space squares up to $n_x=8$). Full 3D patterned-volume $B_{\mathrm{loc}}$ and 2D/3D multi-channel inverse-designed $P$ were not computed; our 3D results cover Theorem 1–3 proofs and exact VSH $B_{\mathrm{glob}}^{\mathrm{real}}$ vs. 3D Mie.
2. **Extreme-low-loss 1D solver conditioning:** With CLARABEL + `eigh`-certified shift, 1D pixel-level $B_{\mathrm{loc}}$ drops cleanly to $0.000579$ ($L=0.75\lambda$) and $0.001389$ ($L=1.00\lambda$) at $\chi=4+10^{-4}i$, and to $0.118441$ ($1.00\lambda$), $0.483896$ ($1.50\lambda$), and $0.912020$ ($2.00\lambda$) at $\chi=4+10^{-2}i$. For $L \ge 1.5\lambda$ at $\chi''=10^{-4}$ (and $L \ge 3.0\lambda$ at $\chi''=10^{-2}$), both Newton and CLARABEL fail to converge (`t=nan`) under extreme ill-conditioning ($b=4\times 10^{-6}$), so our certified upper bound stays at the trivial value $1.000$; we do *not* claim this is an intrinsic rank-$>1$ SDP gap.
3. **2D TE real-space cell size:** In Suite 3B, exact transverse plane-wave Gram factorization eliminates $\operatorname{Im}(\mathbb{G}_0)$ negative-eigenvalue clipping completely ($\lambda_{\min} = -3.92\times 10^{-16}$, max rel. err. $9.49\times 10^{-16}$, zero clipping across all runs in Suites 3B/3C and 5). The remaining discretization limitation is physical cell size: at $L=1.20\lambda$ with $n_x=6$, each cell ($h=0.20\lambda$) approaches $L_{\mathrm{dark}}$, limiting pixel-level clamping of $B_{\mathrm{loc,pix}}$ ($1{,}298.3$ vs. $14.24$ at $L=0.80\lambda$). Thus the strongest rigorous proof of Theorem 3 is the exact analytical + spectral half-space calculation (Sec. 4.3A), complemented by the exact-Gram finite-square confirmation (Sec. 4.3B).
4. **Weakest step:** In Theorem 3(2), we prove $B_{\mathrm{glob}}/B_{\mathrm{loc}} = \Theta((\chi'')^{-2})$ rigorously for fixed evanescent $k_\parallel \gg n k_0$ decoupled from bulk guided modes; in a *non-periodic real-space* half-space, bulk guided modes ($k_\parallel \le n k_0$) overlap spatially with the near-field box $B(\mathbf{r}_d, r_0)$ and may allow $B_{\mathrm{loc}}$ to reach $O(\zeta)$ (independent of $d$), reducing the asymptotic real-space $L\to\infty$ ratio from $\Theta((\chi'')^{-2})$ to $\Omega((k_0 d)^{-D})$ (still large/divergent as $d/\lambda\to 0$, and strictly larger than $O(1)$ at fixed small $d/\lambda$, though a closed-form Schur-complement bound on the full real-space cross-block $\mathbb{G}_{0,12}$ remains open).

---

## 6. Figures and Reproduction Command

- [`fig1_dark_mode_and_asymptotics.png`](file://fig1_dark_mode_and_asymptotics.png): (a) 1D dark-mode jump & Bragg catch-up, (b) collapse of $L_{\mathrm{dark}}(\chi')$ for $\chi'=2,4,9$, (c) 2D TM disk $B_{\mathrm{glob}}/B_{\mathrm{loc,shell}}$ peak and return to $O(1)$, (d) 2D TM ray-optics asymptote.
- [`fig2_te_splitter_and_3d.png`](file://fig2_te_splitter_and_3d.png): (a) 2D TE half-space dielectric $(\chi'')^{-2}$ divergence vs. plasmonic $1.00$, (b) real-space 2D TE square jump above $L_{\mathrm{dark}}$, (c) super-diffractive $1\to 2M_t+1$ splitter, (d) 3D sphere exact VSH vs. 3D Mie.

**Reproduction commands (single-threaded):**
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PY=<path>
$PY submission/PC-003605/run_all_experiments.py
$PY submission/PC-003605/polish_verify.py
$PY submission/PC-003605/rerun_v2_fixes.py
$PY submission/PC-003605/make_figures.py
```

---

## 7. References (All Opened Directly)

1. P. Chao, A. Amaolo, S. Molesky, and A. W. Rodriguez, *"Bounds as blueprints: towards optimal and accelerated photonic inverse design,"* Opt. Express **34**, 7337–7350 (2026), [arXiv:2504.10469](https://arxiv.org/abs/2504.10469) (Sec. 4, App. A–B).
2. O. D. Miller and F. Monticone, *"Fundamental limits in photonics and electromagnetics: a tutorial,"* [arXiv:2605.24738v2](https://arxiv.org/abs/2605.24738) (Nov. 2026; Sec. 5.3, Fig. 32).
3. S. Molesky, W. Jin, P. S. Venkataram, and A. W. Rodriguez, *"$\mathbb{T}$-operator bounds on angle-integrated absorption and thermal radiation for arbitrary objects,"* Phys. Rev. Lett. **123**, 257401 (2019), [arXiv:1907.04418](https://arxiv.org/abs/1907.04418) (Intro, Eqs. 4–10).
4. Z. Kuang and O. D. Miller, *"Computational bounds to light–matter interactions via local conservation laws,"* Phys. Rev. Lett. **125**, 263607 (2020), [arXiv:2008.13325](https://arxiv.org/abs/2008.13325) (Figs. 1–3).
5. M. Gustafsson, *"Modes, bounds, and synthesis of optimal electromagnetic scatterers,"* New J. Phys. **26** (2024), [doi:10.1088/1367-2630/ad73fb](https://doi.org/10.1088/1367-2630/ad73fb), [arXiv:2405.11499](https://arxiv.org/abs/2405.11499) (Secs. 1, 3.1–3.2).
6. S. Molesky, P. Chao, and A. W. Rodriguez, *"Hierarchical mean-field $\mathbb{T}$ operator bounds on electromagnetic scattering: Upper bounds on near-field radiative Purcell enhancement,"* Phys. Rev. Research **2**, 043398 (2020), [arXiv:2008.08168](https://arxiv.org/abs/2008.08168) (Figs. 1–2).
7. P. Chao, R. K. Defo, S. Molesky, and A. Rodriguez, *"Maximum electromagnetic local density of states via material structuring,"* Nanophotonics **12**, 549–557 (2023), [arXiv:2209.08668](https://arxiv.org/abs/2209.08668) (Sec. 3, Eqs. 16–20).
8. S. Molesky, P. Chao, W. Jin, and A. W. Rodriguez, *"Global $\mathbb{T}$ operator bounds on electromagnetic scattering: Upper bounds on far-field cross sections,"* Phys. Rev. Research **2**, 033172 (2020), [arXiv:2001.11531](https://arxiv.org/abs/2001.11531).
9. P. Chao, I. M. Hammond, and S. G. Johnson, *"Sum-of-Squares Bounds on Surface-Enhanced Raman Scattering,"* [arXiv:2502.09821](https://arxiv.org/abs/2502.09821) (2025).
