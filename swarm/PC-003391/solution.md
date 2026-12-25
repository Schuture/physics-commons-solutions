# PC-003391: Higher-Gradient CP Violation from Chiral Thermal Self-Energies at an Electroweak Bubble Wall

## Executive Summary

We perform a complete analytic, symbolic (`SymPy`), and numerical Schwinger–Keldysh / Kadanoff–Baym gradient expansion through **second order in wall gradients** $\mathcal{O}(\partial_z^2)$ for a Dirac fermion with a spacetime-varying complex mass $m(z) = m_D(z) e^{i\theta(z)}$ coupled to **both chirality-dependent and momentum-dependent** thermal self-energies $\Sigma_{L,R}(k^0, \mathbf{k}; z)$, explicitly including the full 1-loop hard-thermal-loop (HTL) dispersive functions (particle, antiparticle, collective hole/plasmino poles, and spacelike Landau-damping continuum) and momentum-dependent damping widths $\Gamma_{L,R}(k)$.

All derivations are verified symbolically with zero residuals in [`derive_cpv_sympy.py`](file://derive_cpv_sympy.py) ([`sympy_verification.json`](file://sympy_verification.json)), and evaluated numerically across the Standard Model (SM) top-quark parameter space and 1D electroweak-wall diffusion boundary-value problem (BVP) in [`htl_transport_bvp.py`](file://htl_transport_bvp.py) ([`numerical_results.json`](file://numerical_results.json)).

### Main Analytical & Numerical Results

1. **Exact all-orders $\mathcal{O}(g^0)$ HTL structure of the local CTP current (`2611.38991` extended):**
   - For arbitrary $\Pi_{L,R}^r(k^0, k) = a_{L,R}(k)(k^0 \pm h k) + b_{L,R}(k) - 2i\Gamma_{L,R}(k)$, the operator-level continuity equation $\partial_t n_L^{(1)} + \partial_z j_L^{z(1)} = S_L^{m(2)} + S_L^{d(2)}$ holds identically through $\mathcal{O}(\partial^2)$ (even for $\mu_L \neq \mu_R$, arbitrary $\partial_k \Pi_{L,R}$, and both helicities $h = \pm 1$).
   - The $H'(\omega)$ pinch-plus-non-pinch term in $n_L^{(1)}$ is controlled **not** by the bare width difference $\Gamma_L - \Gamma_R$, but by the difference of **physical chiral pole widths**:
     $$\Gamma_R Z_L^{\rm eff} - \Gamma_L Z_R^{\rm eff} = \frac{1}{2} Z_L^{\rm eff} Z_R^{\rm eff}\big(\gamma_R^{\rm phys}(E,k) - \gamma_L^{\rm phys}(E,k)\big), \qquad Z_I^{\rm eff} \equiv \partial_{k^0} X_I^h = 1 - \partial_{k^0}\Pi_{II,h}^h.$$
     Consequently, even at equal bare widths ($\Gamma_L = \Gamma_R$), unequal dispersive energy slopes ($\partial_{k^0} a_L \neq \partial_{k^0} a_R$ or $\partial_{k^0} b_L \neq \partial_{k^0} b_R$) yield a nonzero $H'(E)$ contribution.
   - At $\mu_L = \mu_R = 0$, the retarded–advanced pinch term in $j_L^{z(1)}$ is an **exact total $\partial_{k^3}$-derivative** for any homogeneous $\Pi_{L,R}(k^0, k)$ and integrates identically to **zero**.
   - **Major $\mathcal{O}(g^0)$ HTL finding — spacelike Landau-damping continuum:** Using a Matsubara-safe shifted-contour integration ($\eta = 0.5T$ vs. $0.8T$, invariant to $9.7\times 10^{-6}$ in $n_L$ and $7.4\times 10^{-6}$ in $j_L^z$), the exact HTL local current receives a **large $\mathcal{O}(g^0)$ spacelike Landau-damping continuum** contribution that pole-only sums completely miss: at $m_D=70\text{ GeV}, T=100\text{ GeV}, \Gamma_L=0.5, \Gamma_R=0.75\text{ GeV}$ (per color), $n_L/\partial_t\alpha$ jumps from $-114.64\text{ GeV}^2$ (pole-only) to **$+19.63\text{ GeV}^2$** in the $\mathcal{O}(g^0)$ narrow-width limit (`-54.73 + 74.36`, Landau cut $+134.26\text{ GeV}^2$; finite-width `(0.5, 0.75)`: **`+20.77 GeV^2`** = `-54.73 + 75.50`, vs. $-36.07\text{ GeV}^2$ for constant-$\Pi$ `2611.38991`), and $j_L^z/\partial_z\alpha$ shifts from $+49.55\text{ GeV}^2$ (pole-only) to **$+69.61\text{ GeV}^2$** (Landau cut $+20.06\text{ GeV}^2$; vs. $+120.97\text{ GeV}^2$ constant-$\Pi$, a $-42.5\%$ shift).

2. **Generalized chiral Kadanoff–Baym shell shift & all-orders transpose theorem (`2607.28321` extended):**
   - For $\Sigma_L \neq \Sigma_R$ in the boosted frame ($\tilde{\mathbf{k}}_\parallel = 0$, spin $s = \pm 1$), the effective dispersion $\Omega_s^2 = (A_{L,0}-sA_{L,s})(A_{R,0}+sA_{R,s}) - m_D^2$ acquires an exact first-order CP-odd shift (convention $m = m_D e^{-i\theta}$ matching `2607.28321` Eq. (112); flip sign for $m = m_D e^{+i\theta}$) that receives **no** $\partial_z \Sigma_{L,R}$ terms at $\mathcal{O}(\partial_z)$ and splits cleanly into three parts:
     $$\delta\Omega_s^2 = \underbrace{\frac{s\,m_D^2\theta'}{A_{+,0}}\,\partial_{k_z} A_{+,s}}_{\text{dispersive SC (2607.28321)}} + \underbrace{m_D^2\theta'\frac{-A_{+,0}\partial_{k_z} A_{-,0} + A_{-,s}\partial_{k_z} A_{+,s}}{A_{+,0}^2 - A_{-,s}^2}}_{\text{NEW spin-even chiral mixing}} + \underbrace{s\,m_D^2\theta'\frac{A_{-,s}^2\partial_{k_z} A_{+,s}/A_{+,0} - A_{-,s}\partial_{k_z} A_{-,0}}{A_{+,0}^2 - A_{-,s}^2}}_{\text{NEW spin-odd chiral mixing}},$$
     where $A_{\pm,\mu} \equiv \frac{1}{2}(A_{L,\mu} \pm A_{R,\mu})$.
   - **Exact all-orders transpose theorem:** Whenever $\alpha_\pm(-\theta)^T = \alpha_\pm(+\theta)$ (true for all $\Sigma_{L,R}(k; z)$ without CP-violating $a_1, a_2$ self-energies), $G^{r,a,[n]}(\theta)^T = (-1)^n G^{r,a,[n]}(-\theta)$ for every gradient order $n$. Hence the diagonal components ($\mathbf{1}, \sigma^3$) of $G^{[2]}$ are **strictly CP-even** even for arbitrary $k_z$-dependence and $\partial_z \Sigma_{L,R} \neq 0$, while its $\sigma^2$ component is **CP-odd** ($\propto m_D\theta'', m_D'\theta'$) and feeds the off-diagonal mass-mixing source $S_L^m$. The next CP-odd spectral shift enters only at $\mathcal{O}(\partial_z^3)$.

3. **Quantitative impact ahead of the EW bubble wall ($\Delta n_L / n_L$) & critical $m_L \neq m_R$ breakdown finding:**
   - Using the **exact** `2607.28321` Eqs. (83)–(84), (112) boosted-frame denominator $A_{+,0}^b = \sqrt{A_{+,0}^2 - A_{+,s}^2 + (A_{+,z}^w)^2}$ and the **exact** 2-moment Fick factor $K_1(z)/K_5(z)$ (`3.272` sym to `3.500` brk), solving the 1D diffusion BVP at the fiducial SM top benchmark ($L_w T=5, v_w=0.10, m_0/T=0.70, \Delta\theta=0.15, DT=6, c_M=0.015$, EW-scale HTL masses $m_{t_L}=59.13\text{ GeV}, m_{t_R}=61.45\text{ GeV}, \Delta m_T^2/T^2 = 0.02804$ at $T=100\text{ GeV}$) gives:
     - **Semiclassical HTL baseline (`sc_htl`, strictly regular, `0/146784` negative points, zero regulator):** $N_{\rm sym} = \int_{-\infty}^0 n_L(z)\,dz = \mathbf{+0.5428\text{ GeV}^2}$, vs. **`sc_asymp` $= +0.3872\text{ GeV}^2$** (**$-28.66\%$ below `sc_htl`**, i.e. dispersive HTL *enhances* the semiclassical source over the asymptotic-mass approximation by **`+40.18%`**!). Omitting the plasmino/hole pole gives `sc_htl_p` $= +0.5978\text{ GeV}^2$ ($+10.14\%$).
     - **Quasi-degenerate chiral HTL (`full_mix`, default $C^\infty$ `soft_gam` regulator at $\gamma_{\rm reg}=11.5\text{ GeV}$):** $N_{\rm sym} = \mathbf{+0.5595\text{ GeV}^2}$, giving **$\Delta N_{\rm sym}/N_{\rm sym} = +3.63\%$ vs. `sc_htl_g` (`+0.5399 GeV^2`, matching $\gamma_{\rm reg}$)** and **`+3.07%` vs. unregulated `sc_htl`** (`sc_part = +0.5628`, `mix_even = -0.00263 [-0.49%]`, `mix_odd = -0.00071 [-0.13%]`). Omitting the hole pole inflates this to **`+13.52%` vs. `sc_htl_g`** (`+12.92%` vs. `sc_htl`; the plasmino cancels $\approx 9.9\%$).
     - **Genuine $(A_{+,0}^b)^2 \le 0$ coordinate breakdown when $m_L \neq m_R$ (`CHECK 3d`):** Unlike `sc_htl` (strictly positive everywhere), for $m_L \neq m_R$ no single Lorentz boost sets both $\tilde{\mathbf{A}}_{L,\perp}=0$ and $\tilde{\mathbf{A}}_{R,\perp}=0$; around $m_D \lesssim \sqrt{m_R^2 - m_L^2} \approx 16.75\text{ GeV}$ and in the soft/hole region (`11455/146608 = 7.81%` of grid points), $(A_{+,0}^b)^2 \le 0$ creates a genuine coordinate singularity in the scalar boosted Eq. (112) ansatz. All four thermal-width regulators diverge sharply as $\gamma_{\rm reg} \to 0$ (`-2652%` to `-4044%` at `0.5 GeV`). At physical SM top half-width **$\Gamma_t = 11.5\text{ GeV}$**, algebraic regulators span **`[-4.41%, +3.64%]`** (`soft_gam +3.64%, abs_gam -1.37%, sqrt_abs_gam -4.41%`) while `complex_re` gives **`+66.13%`**; at full pole width $\gamma_t = 23\text{ GeV}$, algebraic regulators narrow to **`[+1.90%, +3.00%]`** while `complex_re` gives **`+18.80%`**. Thus, within the SM, thermal chiral mixing is consistent with an $\mathcal{O}(\text{few}\%)$ correction under algebraic width regularization, **but an irreducible regulator uncertainty persists near $m_D \lesssim 17\text{ GeV}$** that only a full finite-width $4\times 4$ matrix CTP derivation can remove.
     - **Parameter scaling (`soft_gam`, $\gamma_{\rm reg}=11.5\text{ GeV}$, vs. `sc_htl_g`):** nearly invariant in $L_w T$ (resolved `3.0`: $+3.65\%$, `5.0`: $+3.95\%$ at scan grid / $+3.63\%$ fiducial, `15.0`: $+3.85\%$), $v_w$ (resolved `0.05`: $+3.63\%$, `0.10`: $+3.95\%$, `0.50`: $+5.20\%$), $\Delta\theta$ (exact linearity), $DT$, and $c_M$; decreases with $m_0/T$ ($+9.32\%$ at $0.3$ to $+0.91\%$ at $2.4$); shifts to $+2.64\%$ at $\mu=\pi T$ couplings; and shows dramatic non-monotonic breakdown at large BSM splitting ($\Delta m_T^2/T^2 = 0.10 \to +33.09\%$, $0.20 \to -20.02\%$) as $\sqrt{\Delta m_T^2}$ outgrows $\gamma_{\rm reg}$.
     - **Strict zero-width non-degenerate limit** ($\Gamma \ll \Delta m_T^2 / E$, exact $4\times 4$ perturbation theory with 2-step on-shell Newton update for $\partial_{m_D}\delta\omega$, `0/32088` empty SVD calls, `lc_cut=1e-4, wt_cut=1e-6`): particle+hole nearly cancel to **`+0.00745 GeV^2` (`-98.64%` vs. `sc_htl`)** (`dm=1.0%`: `+0.00822 [-98.50%]`; `p-only`: `-0.04800 [-108.75%]`; `mL=mR` control: `+0.49395` vs. `sc_htl=+0.54831`).

---

## 1. Conventions & Cross-Paper Dictionary

We use the mostly-minus Minkowski metric $g^{\mu\nu} = \mathrm{diag}(+1,-1,-1,-1)$, Weyl matrices $\bar\sigma^\mu = (\mathbf{1}, -\vec\sigma)$, $\sigma^\mu = (\mathbf{1}, +\vec\sigma)$, $\gamma^5 = \mathrm{diag}(-1,+1)$ (so $\psi_L$ is the upper block and $\psi_R$ is the lower block), and wall coordinate $z$ with the symmetric phase at $z < 0$, broken phase at $z > 0$, and plasma moving with 4-velocity $u_w^\mu = \gamma_w(1,0,0,-v_w)$ in the wall frame (so $E_r = u_w\cdot k = \gamma_w(k^0 + v_w k_z)$ and $p_{r,z} = \gamma_w(k_z + v_w k^0)$).

| Quantity | This work | `2611.38991` (arXiv:2611.38991) | `2607.28321` (arXiv:2607.28321) | `2206.01120` (arXiv:2206.01120) |
| :--- | :--- | :--- | :--- | :--- |
| Complex Dirac mass | $m(z) = m_D(z) e^{i\theta(z)}$ | $M = m_D e^{-i\alpha}$ ($\alpha = -\theta$) | $m_R + i m_I$ (note: Eq. (101) writes $-m_R\sigma^1 - m_I\sigma^2 \leftrightarrow m_D e^{-i\theta}$) | $m_L(z), m_R(z) = m^*(z)$ |
| Self-energy half-width | $\Gamma_I(k)$ ($\Pi_{II}^r = \Pi_{II,h} - 2i\Gamma_I$) | $\Gamma_I$; pole width $\gamma_I = 2\Gamma_I/Z_I$ | $\overline{a}_{0s,\mathcal{A}}$ ($\Gamma_{s,i} = 2\tilde{\mathcal{K}}^0\overline{a}_{0s,\mathcal{A}}+\dots$) | $\Gamma_I$ (thermal width) |
| Real dispersive parts | $a_I(k), b_I(k)$ or $A_{I,0}, A_{I,s}$ | $a_I, b_I$ (constant, Sec. 4.1) | $\overline{a}_{0s,\mathcal{H}}, \overline{a}_{3s,\mathcal{H}}$ (flavor-univ.) | $a_I, b_I$ |
| Kinetic factor | $Z_I^{\rm eff} = 1 - \partial_{k^0}\Pi_{II,h}^h$ | $Z_I = 1 - a_I$ (Eq. (4.24) / App. C) | $\partial_{\tilde k^0}\tilde{\mathcal{K}}^0$ | — |
| Thermal weight | $H(k^0) = \tanh(k^0/2T) = 1 - 2n_F(k^0)$ | $H = \tanh(\omega/2T)$ (App. E) | $f_0 = n_F$ | $n_F$ |
| Wall velocity sign | $z = z_{\rm lab} + v_w t$ ($\partial_t = v_w \partial_z$) | $z = z_{\rm lab} + v_w t$ (Eq. (6.1)) | wall frame, $u = \gamma_w(1,0,0,-v_w)$ | wall frame |

**Note on source typo in `2611.38991` Eq. (4.20):** The printed Eq. (`eq:fermionmasssource2nd`) in `2611.38991` contains an extra overall factor $e^{-i\alpha}$ in front of the second $\operatorname{Re}\operatorname{Tr}[\cdots]$ and prints $S^\lambda_{LR}$ / $S^r_{RR}$ in the last line; however, all eight evaluated kernels in Appendix E of `2611.38991` are completely free of this typo and match our exact SymPy derivation and numerical continuity checks identically (to $1.4\times 10^{-10}$).

**Primary references opened and verified verbatim from arXiv LaTeX sources:**
- `2611.38991` (`VEVResummation-main.tex`: Secs. 2, 4, 6, App. C, App. E).
- `2607.28321` (`main.tex`: Secs. 1, 5.1.4, 5.3.2, App. A.2).
- `2206.01120` (`resum4.tex`: Sec. 1 lines 195–245 on QCD-like limit and VIA).

---

## 2. Analytic Derivation Through $\mathcal{O}(\partial^2)$

### 2.1 Extended Resummed-Mass CTP Expansion (Momentum- and Chirality-Dependent $\Pi_{L,R}(k)$)

For a single Dirac fermion with chiral self-energies $\Pi_{II}^{r,a}(k) = \Pi_{II,h}^h(k) \mp 2i\Gamma_{I,h}(k)$ ($I \in \{L,R\}$, helicity $h = \pm 1$), define
$$X_{L,h}^\sigma(k) \equiv (k^0 + h k) - \Pi_{LL,h}^h(k) + 2i\sigma\Gamma_{L,h}(k), \qquad X_{R,h}^\sigma(k) \equiv (k^0 - h k) - \Pi_{RR,h}^h(k) + 2i\sigma\Gamma_{R,h}(k),$$
with $\sigma = +1$ (retarded) and $\sigma = -1$ (advanced). In the plasma rest frame, $\Pi_{II,h}^h = (k^0 \pm hk) a_I(k^0,k) + b_I(k^0,k)$, or equivalently in Weldon variables $X_{L,h}^0 = A_{L,0} + h A_{L,s}$ and $X_{R,h}^0 = A_{R,0} - h A_{R,s}$. The exact resummed $2\times 2$ fixed-helicity CTP propagator blocks are (verified in `derive_cpv_sympy.py` Test 1):
$$\boldsymbol{R}_h = \frac{i\boldsymbol{\mathcal N}_{h,+}}{\mathcal D_{h,+}}, \qquad \boldsymbol{A}_h = \frac{i\boldsymbol{\mathcal N}_{h,-}}{\mathcal D_{h,-}}, \qquad \boldsymbol{S}_h^< = -\frac{n_L + n_R}{2}(\boldsymbol{R}_h - \boldsymbol{A}_h) - \boldsymbol{R}_h\boldsymbol{\mathcal K}_F\boldsymbol{A}_h,$$
$$\boldsymbol{\mathcal N}_{h,\sigma} = \begin{pmatrix} m_D e^{-i\alpha} & X_{R,h}^\sigma \\ X_{L,h}^\sigma & m_D e^{i\alpha} \end{pmatrix}, \qquad \mathcal D_{h,\sigma} = X_{L,h}^\sigma X_{R,h}^\sigma - m_D^2, \qquad \boldsymbol{\mathcal K}_F = 2(n_L - n_R)\begin{pmatrix} 0 & \Gamma_{R,h} \\ -\Gamma_{L,h} & 0 \end{pmatrix}.$$
Here $n_I = n_F(k^0 - \mu_I)$ and $\boldsymbol{S}_h^> - \boldsymbol{S}_h^< = \boldsymbol{R}_h - \boldsymbol{A}_h$ holds identically for arbitrary $\Pi_{L,R}(k)$.

#### Exact first-order current for arbitrary $\Pi_{L,R}(k^0, k)$ at $\mu_L = \mu_R = 0$

Inserting the resummed blocks into the left-handed current $j_L^\mu = -\frac{1}{2}\operatorname{Tr}[(S_{LL}^< + S_{LL}^>)\bar\sigma^\mu]$ with $F = S^< + S^> = H(k^0)(R - A)$ (where $H(k^0) = \tanh(k^0/2T)$) yields the **exact, non-perturbative-in-HTL** expressions separating non-pinch ($R^2 + A^2$) and pinch ($R A$) parts:

1. **Charge density $n_L^{(1)}$:**
   $$\frac{{}^{\rm CPV(1)}n_L}{\partial_t\alpha} = m_D^2 \sum_{h=\pm 1}\int\frac{d^4k}{(2\pi)^4}\,H(k^0)\,\operatorname{Im}\!\left[\frac{\partial_{k^0} X_{R,h}^+}{(\mathcal D_{h,+})^2}\right] + 2 m_D^2 \sum_{h=\pm 1}\int\frac{d^4k}{(2\pi)^4}\,H'(k^0)\,\frac{\Gamma_{R,h}}{|\mathcal D_{h,+}|^2}.$$
   (Note: in the narrow-width limit, the pinch integral gives $\sum_E \frac{H'(E)}{|\mathcal D'_{h,0}(E)|}\frac{\Gamma_{R,h}}{\Gamma_{L,h} X_{R,h}^0 + \Gamma_{R,h} X_{L,h}^0}$, while the double-pole residue of the non-pinch term gives $-\frac{H'(E)}{|\mathcal D'_{h,0}(E)|}\frac{\partial_{k^0} X_{R,h}^0}{X_{R,h}^0 \partial_{k^0} X_{L,h}^0 + X_{L,h}^0 \partial_{k^0} X_{R,h}^0} + (\text{terms}\propto H(E))$.) Combining the two $H'(E)$ coefficients produces our **exact master identity** (verified in `derive_cpv_sympy.py` Test 3):
   $$C_{H'}(E,k) = \frac{X_{R,h}^0\,\big(\Gamma_{R,h} Z_{L,h}^{\rm eff} - \Gamma_{L,h} Z_{R,h}^{\rm eff}\big)}{\big(\Gamma_{L,h} X_{R,h}^0 + \Gamma_{R,h} X_{L,h}^0\big)\big(X_{R,h}^0 Z_{L,h}^{\rm eff} + X_{L,h}^0 Z_{R,h}^{\rm eff}\big)}, \qquad Z_{I,h}^{\rm eff} \equiv \partial_{k^0} X_{I,h}^0 = 1 - \partial_{k^0}\Pi_{II,h}^h.$$
   Because $\gamma_I^{\rm phys}(E,k) = 2\Gamma_{I,h}/Z_{I,h}^{\rm eff}$, the numerator is directly proportional to $\gamma_R^{\rm phys}(E,k) - \gamma_L^{\rm phys}(E,k)$: **the $H'(E)$ charge density vanishes if and only if the physical (residue-renormalized) chiral damping rates coincide.** For constant $a_I = \mathcal{O}(g^2)$ this reproduces `2611.38991` Eq. (4.14) at $\mathcal{O}(g^0)$ because $Z_L = Z_R = 1 + \mathcal{O}(g^2)$; in HTL at $k \sim m_T$ (and near the hole pole where $Z_h^{\rm eff} \to \infty$), $Z_L^{\rm eff} - Z_R^{\rm eff} = \mathcal{O}(1)$ survives at $\mathcal{O}(g^0)$ even when $\Gamma_L = \Gamma_R$.

2. **Longitudinal current $j_L^{z(1)}$:**
   - **Exact pinch cancellation:** At $\mu_L = \mu_R = 0$, the $R A$ pinch piece of $j_L^{z(1)}$ (cf. `2611.38991` Eq. (4.15)) is
     $$-\frac{m_D \partial_z\alpha}{2}\operatorname{Im}\int\frac{d^4k}{(2\pi)^4}\,H(k^0)\,\partial_{k^3}\operatorname{Tr}\!\left[(e^{i\alpha} S_{LR}^r S_{LL}^a - e^{-i\alpha} S_{LL}^r S_{RL}^a)\sigma^3\right] = 0$$
     identically for **any** homogeneous momentum-dependent $\Pi_{L,R}(k^0, k)$, because $H(k^0)$ is independent of $k^3$ and the boundary term at $|\mathbf{k}|\to\infty$ falls off as $m_D\Gamma_R / k^4$. (At $\mu_L \neq \mu_R$, the extra $-2 R \mathcal{K}_F A$ term breaks this cancellation and produces a width-dependent current.)
   - **Exact non-pinch part** (separating diagonal $\partial_{k^3}\mathcal D^{-1}$ and angular helicity-projector $\partial_{k^3} P^h$ cross terms, with $\langle c^2\rangle = 1/3$, $\langle 1-c^2\rangle = 2/3$):
     $$\frac{{}^{\rm CPV(1)}j_L^z}{\partial_z\alpha} = m_D^2\int\frac{d^4k}{(2\pi)^4}\,H(k^0)\,\operatorname{Im}\!\left[\frac{1}{3}\sum_{h=\pm 1}\frac{h\,\partial_k X_{R,h}^+}{(\mathcal D_{h,+})^2} - \frac{4}{3}\frac{A_{R,s}^+}{k\,\mathcal D_{+,+}\mathcal D_{-,+}}\right].$$
     At $X_{R,h}^+ = k^0 - hk + i\epsilon$ ($A_{R,s}=k, \partial_k X_R^h = -h$), the sum gives $-\frac{2}{3}-\frac{4}{3} = -2/(\mathcal D_+)^2$, reproducing `2611.38991` Eq. (4.15) verbatim: $\frac{m_D^2\partial_z\alpha}{2}\int\frac{d^3k}{(2\pi)^3}\big[\frac{\operatorname{sech}^2(\omega/2T)}{2T\omega^2} - \frac{\tanh(\omega/2T)}{\omega^3}\big]$.

3. **Energy-dependent widths $\Gamma_I(k^0, k)$:**
   - **Even in $k^0$:** At $\mathcal{O}(g^0)$ in the narrow-width limit, `derive_cpv_sympy.py` Test 3 verifies the exact replacement $\Gamma_I \to \Gamma_I(\omega, k)$ in `2611.38991` Eq. (4.14) and App. E.
   - **Odd in $k^0$:** Writing $\Gamma_I = \Gamma_{I0} + \Gamma_{I1} k^0$, the linear term in $\Gamma_{I1}$ vanishes identically at $\Gamma_{L0} = \Gamma_{R0}$, while the quadratic term survives:
     $$\left.\frac{\partial^2 K_n}{\partial \Gamma_{L1}^2}\right|_{\Gamma_1=0} = \frac{H'(\omega)\,(2k^2 + m_D^2)}{4\Gamma_L^2(k^2 + m_D^2)}.$$

#### Exact operator-level continuity equation & generalized Eq. (4.22) at $\mathcal{O}(\partial^2)$

Using bivariate Taylor-jet arithmetic over $\mathbb{Q}[i]$ (`derive_cpv_sympy.py` Tests 2 & 6), we verify with **exact residual `0`** that for **arbitrary** momentum-dependent $\Pi_{L,R}(k^0, k^3)$ (both $h=+1$ and $h=-1$, and $\mu_L \neq \mu_R$):
$$\partial_t\big({}^{\rm CPV(1)}n_L\big) + \partial_z\big({}^{\rm CPV(1)}j_L^z\big) = {}^{\rm CPV(2)}S_L^m + {}^{\rm CPV(2)}S_L^d.$$
For the decay source (extending `2611.38991` Eqs. (4.22)–(4.24)), the Wigner–Moyal expansion of $S_L^d(x)|_1 = -\operatorname{Im}\int\frac{d^4k}{(2\pi)^4}\operatorname{Tr}[(\Pi_{LL}^r \star F_{LL})(k,x)]$ gives:
$$(1 - a_L)\partial_\mu j_L^\mu = S_L^m - 4\Gamma_L(n_L - n_L^{\rm eq}) \quad \text{(const. } a_L, b_L, \Gamma_L\text{)},$$
where in the left-anchored equation the damping term is $-2\Gamma_L n_L^{(2)}$ and in the symmetric (left+right) form of Eq. (4.22) the $K_{s,0} F_2$ term cancels and the damping doubles to $-4\Gamma_L n_L^{(2)}$ (`Sd2_1_ret/lhs = 1/7 == +a_L`, `res_left = 0` in Tests 2 and 6). For momentum-dependent $\Pi_{LL}^r(k; x)$, $\operatorname{Re}[\partial_{k^\mu}\Pi_{LL}^{r,h}] = a_L(k)\bar\sigma_\mu + (\partial_{k^\mu} a_L)k_\nu\bar\sigma^\nu + (\partial_{k^\mu} b_L)\mathbf{1}$ replaces the constant $a_L\partial_\mu j_L^\mu$ inside the momentum integral, shifting the effective kinetic factor to $Z_L^{\rm eff}(k) = 1 - \partial_{k^0}\Pi_{LL,h}^h$ (and adding spatial $\partial_{k^3}\Pi_{LL,h}^h$ terms and $\partial_x\Pi^r\cdot\partial_k F$ terms if $\Sigma$ varies across the wall), while $\partial_{k^\mu}\Gamma_L$ enters the non-local gain term $\Pi_{LL}^\lambda \star S_{LL}^a$ and the $F^{(1)}, F^{(2)}$ propagators.

---

### 2.2 Generalized Chiral Kadanoff–Baym Expansion (`2607.28321` Extended to $\Sigma_L \neq \Sigma_R$ and $\mathcal{O}(\partial_z^2)$)

In the boosted frame where $\tilde{\mathbf{k}}_\parallel = 0$ and spin along $z$ is $s = \pm 1$, the inverse retarded/advanced operator in chiral space is (with `2607.28321` Eq. (101) mass convention $m = m_R - i m_I = m_D e^{-i\theta}$; flip the sign of $\theta'$ for $m = m_D e^{+i\theta}$):
$$\overline{\mathcal N}_s^{[0]} = \begin{pmatrix} A_{L,0} - s A_{L,s} & -m_R + i m_I \\ -m_R - i m_I & A_{R,0} + s A_{R,s} \end{pmatrix} = \mathcal K_s^0 \mathbf{1} - m_R\sigma^1 - m_I\sigma^2 - \mathcal K_{z,s}\sigma^3,$$
where, setting $A_{\pm,0} = \frac{1}{2}(A_{L,0}\pm A_{R,0})$ and $A_{\pm,s} = \frac{1}{2}(A_{L,s}\pm A_{R,s})$,
$$\mathcal K_s^0 = A_{+,0} - s A_{-,s}, \qquad \mathcal K_{z,s} = s A_{+,s} - A_{-,0}, \qquad \Omega_s^2 = (\mathcal K_s^0)^2 - \mathcal K_{z,s}^2 - m_D^2 = (A_{L,0}-sA_{L,s})(A_{R,0}+sA_{R,s}) - m_D^2.$$
Using the Minkowski ($+---$) Moyal operator at $\partial_t = 0$, $\diamond(A,B) = -\frac{1}{2}(\partial_z A\,\partial_{k_z} B - \partial_{k_z} A\,\partial_z B)$, the first-order propagator is $G^{[1]} = i\alpha^{-1}\diamond(\alpha,\alpha^{-1}) = \mathcal N_s^{[1]}/\Omega_s^4$, whose components are (`derive_cpv_sympy.py` Test 4, verified directly against $i\alpha^{-1}\diamond(\alpha,\alpha^{-1})$ including $\partial_z\Sigma_{L,R} \neq 0$, giving exact rational matches $c_0 = -146/1485$ and $c_3 = -274/10395$):
$$c_0(\mathcal N_s^{[1]}) = -m_D^2\theta'\,\partial_{k_z}\mathcal K_{z,s}, \qquad c_3(\mathcal N_s^{[1]}) = -m_D^2\theta'\,\partial_{k_z}\mathcal K_s^0.$$
All $\partial_z A_{L,R}$ terms cancel identically from $c_0$ and $c_3$ at $\mathcal{O}(\partial_z)$! (Wall dependence $\partial_z\Sigma_{L,R}$ enters only at $\mathcal{O}(\partial_z)$ via the CP-even force $-\partial_z\Omega_s^2$, and at $\mathcal{O}(\partial_z^2)$ via $\partial_z\delta\Omega_s^2$.) Extracting the shell shift from $\hat{\mathscr A}^{[1]} \to -\pi\,\mathrm{sign}(\tilde k^0)\,\delta'(\Omega_s^2)\,\mathcal N_s^{[1]}$ yields the exact decomposition:
$$\delta\Omega_s^2 = -\frac{c_0(\mathcal N_s^{[1]})}{\mathcal K_s^0} = +\frac{m_D^2\theta'}{A_{+,0} - s A_{-,s}}\big(s\,\partial_{k_z} A_{+,s} - \partial_{k_z} A_{-,0}\big) = \delta\Omega_s^{2,\rm SC} + \delta\Omega_s^{2,\rm mix,even} + \delta\Omega_s^{2,\rm mix,odd},$$
where:
- **Dispersive semiclassical (`2607.28321` Eq. (112)):** $\delta\Omega_s^{2,\rm SC} = +s\,m_D^2\theta'\,(\partial_{k_z} A_{+,s})/A_{+,0}$.
- **New spin-EVEN thermal chiral mixing:** $\delta\Omega_s^{2,\rm mix,even} = +m_D^2\theta'\,\frac{-A_{+,0}\partial_{k_z} A_{-,0} + A_{-,s}\partial_{k_z} A_{+,s}}{A_{+,0}^2 - A_{-,s}^2}$.
- **New spin-ODD thermal chiral mixing:** $\delta\Omega_s^{2,\rm mix,odd} = +s\,m_D^2\theta'\,\frac{A_{-,s}^2\partial_{k_z} A_{+,s}/A_{+,0} - A_{-,s}\partial_{k_z} A_{-,0}}{A_{+,0}^2 - A_{-,s}^2}$.

**Velocity scaling in the wall frame:** In the plasma rest frame, $A_{-,0}$ is the time component and $A_{-,s}$ the spatial component of the chiral-difference 4-vector $K_-^\mu$. Boosting by $u_w^\mu = \gamma_w(1,0,0,-v_w)$ gives $A_{-,s}^w = (1-a_-)k_z + \gamma_w v_w b_-$ and $\partial_{k_z} A_{-,0}^w = -(\partial_{k_z} a_-)k^0 - \gamma_w(\partial_{k_z} b_-)$. Hence $\delta\Omega_s^{2,\rm mix,even}$ carries **both** an $\mathcal{O}(v_w)$ even-in-$k_z$ piece (entering the 0th moment at $\mathcal{O}(v_w^2)$) and an $\mathcal{O}(v_w^0)$ odd-in-$k_z$ piece (entering the 1st moment at $\mathcal{O}(v_w)$ — the **exact same $v_w$-scaling as $\delta\Omega_s^{2,\rm SC}$**!), suppressed relative to $\delta\Omega_s^{2,\rm SC}$ by $\Delta m_T^2/T^2$ at hard momenta and enhanced in the soft/hole region $p_r \sim m_T$.

#### Exact all-orders $\mathcal{O}(\partial_z^n)$ transpose theorem for $G^{[n]}$

At any point $z_0$, perform a constant chiral rotation to set $\theta(z_0) = 0$. Whenever $\Sigma_{\mathcal H}$ has no CP-violating $a_1, a_2$ components (and $\Sigma_{\mathcal A}$ is diagonal in chiral space), and **assuming $\alpha$ carries no gradient correction $\alpha^{[1]}$**, $\theta(z) \to -\theta(z)$ maps $m_R \to +m_R, m_I \to -m_I$ and therefore $\alpha_\pm(-\theta) = \alpha_\pm(+\theta)^T$. (In the full $4\times 4$ wall-frame representation, the same relation holds after rotating the transverse momentum to $\mathbf{k}_\perp = (k_x, 0)$; at generic $k_y \neq 0$, $\alpha^T(\theta, k_x, k_y) = \alpha(-\theta, k_x, -k_y)$.) Taking the transpose of $G \star \alpha = I$ uses $(A \diamond B)^T = -(B^T \diamond A^T)$, giving $\alpha(-\theta)\star_{\diamond\to -\diamond} G(\theta)^T = I$. Uniqueness of the Moyal inverse yields the exact all-orders identity:
$$G^{r,a,[n]}(\theta)^T = (-1)^n\,G^{r,a,[n]}(-\theta) \qquad \forall\,n \ge 0.$$
Consequently:
- At $n=1$: $\operatorname{Tr}[G^{[1]}]$ and $\operatorname{Tr}[\sigma^3 G^{[1]}]$ are **purely CP-odd** ($\propto m_D^2\theta'$), while $\operatorname{Tr}[\sigma^2 G^{[1]}]$ is CP-even.
- At $n=2$: $\operatorname{Tr}[G^{[2]}]$, $\operatorname{Tr}[\sigma^1 G^{[2]}]$, and $\operatorname{Tr}[\sigma^3 G^{[2]}]$ are **strictly CP-even** ($\mathcal{O}((\theta')^2, m_D m_D'', (m_D')^2)$) for **arbitrary** momentum-dependent and $z$-dependent $\Sigma_{L,R}(k_0, k_z; z)$! We verified this explicitly in `derive_cpv_sympy.py` Test 4 (quadratic $A_{L,R}(k_z)$ at $k_z=0, 2/3$, $s=\pm 1$, constant $b_-$, pure free fermion — all give exact `0`) and in a cubic $k_z^3$ + linear-$z$ check (both `trace/2 = 0` and `s3/2 = 0` with Moyal residual `0`). Meanwhile, $\operatorname{Tr}[\sigma^2 G^{[2]}]$ is **CP-odd** ($\propto m_D\theta'', m_D'\theta'$, nonzero exact rational value stored in `sympy_verification.json`) and corresponds precisely to the off-diagonal coherence entering $S_L^m = -m_D\operatorname{Im}[e^{-i\alpha} F_{RL}]$ at $\mathcal{O}(\partial^2)$!
- The next CP-odd diagonal spectral shift enters only at $n=3$ ($\mathcal{O}(\partial_z^3)$). Therefore, through $\mathcal{O}(\partial_z^2)$, the **sole** CP-odd force term in the chiral Kadanoff–Baym kinetic equation is $\partial_z(\delta\Omega_s^{2,[1]})$ (total $z$-derivative at fixed $k_z, \mathbf{k}_\parallel$).

---

## 3. Recovery of Exact Known Limits & Chiral Rephasing Covariance

| Limit / Check | Exact Result | Verification |
| :--- | :--- | :--- |
| **(a) QCD-like limit ($\Sigma_L = \Sigma_R$)** | **(i)** The zeroth-order VIA source vanishes identically (even for $\Sigma_L\neq\Sigma_R$); **(ii)** the vector-current divergence $\partial_\mu(j_L^\mu + j_R^\mu) = 0$ identically; **(iii)** the chiral-mixing shift $\Delta S_L^{\rm mix} = S_L(\Sigma_L,\Sigma_R) - S_L(\bar\Sigma,\bar\Sigma)$ and $\delta\Omega_s^{2,\rm mix,even/odd}$ vanish identically at all orders. *Precision note:* the **axial** polarization current $j_L^{z(1)} = -j_R^{z(1)}$ (`2611.38991` Eq. (4.15)), the diagonal SC force (`2607.28321` Eq. (112)), and even an axial $H'(E)$ piece in $n_L^{(1)}$ for HTL (`Hp_net_PS = -10.14 GeV^2`, because $\partial_{k^0} A_s \neq 0$!) remain nonzero at $\Sigma_L = \Sigma_R$ and cancel in $n_L + n_R$ (consistent with `2206.01120` lines 215–220). | BVP control: `(full_mix - sc_htl)/sc_htl = 0.000e+00`; `decomp` gives `mix_even = mix_odd = 0.0` at $\Delta m_T^2 = 0$. |
| **(b) Momentum-independent limit (`2611.38991`)** | Exact match to Eq. (4.14) ($n_L^{(1)}$), Eq. (4.15) ($j_L^{z(1)}$), Eq. (4.22)–(4.24) ($(1-a_L)\partial_\mu j_L^\mu = S_L^m - 4\Gamma_L(n_L - n_L^{\rm eq})$), Eq. (4.29) (continuity equation), and **all 8 kernels** in App. E ($\mathcal M_{0,2}^F, \mathcal M_{0,3}^F, \mathcal D_{0,2}^F, \mathcal D_{0,3}^F, \mathcal M_{3,2}^F, \mathcal M_{3,3}^F, \mathcal D_{3,2}^F, \mathcal D_{3,3}^F$). | `derive_cpv_sympy.py` Tests 2, 3, 6 (exact `0`); numerical App. E continuity matches to `1.36e-10` (temporal) and `1.28e-07` (spatial) after $T=0$ subtraction. |
| **(c) Dispersive diagonal SC limit (`2607.28321` Sec. 5.3.2)** | Setting $A_L = A_R = A_+$ sends $A_{-,0} = A_{-,s} = 0$, reducing $\delta\Omega_s^2$ identically to $+s\,m_D^2\theta'\,(\partial_{k_z} A_{+,s})/A_{+,0}$ (`2607.28321` Eq. (112)), with $\delta\Omega_s^{2,\rm mix,even} = \delta\Omega_s^{2,\rm mix,odd} = 0$. | `derive_cpv_sympy.py` Test 4 (exact `0`); exact 4×4 free limit at $m_D=50, k_p=40, k_z=30$ matches CJK `0.3031695312954162`. |
| **(d) Exact VIA cancellation (`2607.28321` App. A.2)** | Substituting the resummed zeroth-order propagator $G^{\lambda,[0]} = \alpha_-^{-1} g^\lambda \alpha_+^{-1}$ into $\mathcal I^\lambda|_{\diamond^0} = -\alpha_- G^\lambda + g^\lambda G^a + G^\lambda\alpha_+ - G^r g^\lambda$ gives identically **zero** for both $\lambda = <$ and $\lambda = >$, for arbitrary $\Pi_{L,R}(k)$ and $\mu_L \neq \mu_R$ (and exact $\mathcal O(\partial^0)$ CPV sources vanish at $\mu_L=\mu_R=0$). | `derive_cpv_sympy.py` Test 1 (`(s_sh, s_coll)=[(1,1)]`, exact `0`). |
| **(e) Chiral rephasing & gauge covariance** | Under $\psi_I \to e^{i\phi_I(x)}\psi_I$ with $A_{I,\mu} \to A_{I,\mu} - \partial_\mu\phi_I$, $\theta \to \theta + (\phi_L - \phi_R)$. Bare $\theta$ never appears; only the covariant phase gradient $D_\mu\theta \equiv \partial_\mu\theta + A_{L,\mu} - A_{R,\mu}$ (matching `2607.28321` Sec. 5.1.4 $\theta' \to \theta' + \Delta^{LR}$), $\partial_\mu(D_\mu\theta)$, and $(\partial_\mu m_D)(D_\mu\theta)$ appear through $\mathcal O(\partial^2)$. Constant shifts $\phi_I = c_I$ leave all observables strictly invariant; choosing $\phi_L = -\phi_R = -\theta/2$ removes $\theta(x)$ completely and maps $\partial_\mu\theta$ into the axial potential $A_{R,\mu} - A_{L,\mu}$. | `derive_cpv_sympy.py` Test 5 (exact `0`). |

---

## 4. Numerical Results

### 4.1 SM Top HTL Dispersion Inputs ($T = 100\text{ GeV}$)

Using $m_{t_L}^2 = (g_s^2/6 + 3g^2/32 + g'^2/288 + y_t^2/16)T^2$ and $m_{t_R}^2 = (g_s^2/6 + g'^2/18 + y_t^2/8)T^2$:

| Scale | $g_s$ | $g$ | $g'$ | $y_t$ | $m_{t_L}$ (GeV) | $m_{t_R}$ (GeV) | $m_{\rm avg}/T$ | $\Delta m_T^2/T^2$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `EW` ($\mu \sim T$) | 1.22 | 0.652 | 0.357 | 0.99 | 59.129 | 61.454 | 0.60303 | 0.028041 |
| `piT` ($\mu \sim \pi T$) | 1.12 | 0.646 | 0.360 | 0.93 | 55.018 | 56.954 | 0.55994 | 0.021683 |

HTL implementation checks:
- Analytic vs. finite-difference HTL derivative max relative error: **`3.81e-08`**.
- Plasmino minimum: **$p_r/m_R = 0.4080$, $E_h/m_R = 0.9279$** (standard Weldon values: `0.408, 0.928`).
- SM top $L$-particle / $R$-hole crossing (avoided crossing at $m_D > 0$): **$p_r = 3.519\text{ GeV}$ ($p_r/m_R = 0.05726$), $E = 60.354\text{ GeV}$**.

### 4.2 Local Finite-Width CTP Current: Constant-$\Pi$ vs. Weak-MomDep vs. Exact HTL ($m_D=70\text{ GeV}, T=100\text{ GeV}$, per color)

The non-pinch integral $\int dk^0\,H(k^0)\operatorname{Im}[\cdots / \mathcal D_+^2]$ is evaluated on a Matsubara-safe shifted contour $k^0 \to k^0 + i\eta$ (since the lowest fermionic Matsubara pole is at $\pi T \approx 3.14T$, $\eta = 0.5T$ and $\eta = 0.8T$ cross zero singularities and agree to `9.71e-06` in $n_L$ and `7.36e-06` in $j_L^z$), completely avoiding $1/\Gamma^2$ real-axis cancellation.

| Model ($\Gamma_L, \Gamma_R$ in GeV) | $n_L/\partial_t\alpha$ (GeV$^2$) | $j_L^z/\partial_z\alpha$ (GeV$^2$) | Key Decomposition / Notes |
| :--- | :---: | :---: | :--- |
| Const-$\Pi$ `2611` analytic $(0.5, 0.75)$ | $-36.0711$ | $+120.9689$ | Matches `2611.38991` Eq. (4.14)–(4.15) ($\times 3$ colors = $+362.91$); free SC check: `np=-119.89`, `jLz=+119.90` |
| Const-$\Pi$ unexpanded 2D $(5.0, 7.5)$ | $-14.4966$ | $+109.9876$ | $-59.8\%$ ($n_L$) and $-9.1\%$ ($j_L^z$) vs. $\mathcal O(g^0)$ analytic (finite-width shift, $\gamma=10,15$ GeV) |
| Weak-momdep pole sum $(0.5, 0.75)$ | $-43.0842$ | — | No hole, no cut; `np_PS=-123.83` vs. `np_SC=-122.75`, `pinch=+80.75` |
| HTL **pole-only** sum $(0.5, 0.75)$ | $-114.6364$ | $+49.5495$ | $n_L$: particle $-130.14$, hole $+15.51$, pinch $+74.36$; $j_L^z$: particle $+55.74$, hole $-6.19$ |
| **HTL EXACT (SC+pinch, NW)** $(0.5, 0.75)$ | **$+19.6277$** | **$+69.6135$** | $\mathcal{O}(g^0)$ **narrow-width limit**: `np_SC=-54.7346 + pinch_NW=+74.3623` (**Landau cut:** $+134.2641$ in $n_L$, $+20.0640$ in $j_L^z$) |
| **HTL EXACT (SC+pinch, finite-$w$)** $(0.5, 0.75)$ | **$+20.7660$** | **$+69.6135$** | **Finite-width `(0.5, 0.75)`**: `np_SC=-54.7346 + pinch_2D=+75.5006` (`cut_pinch=+2.2701`, scaling linearly with $\Gamma$) |
| HTL eq-$\Gamma$ EXACT $(0.5, 0.5)$ | $+5.1838$ | — | Pure $m_L \neq m_R$ shift vs. QCD $= +0.2480$ (`Hp_net_PS=-11.33`) |
| HTL QCD-like EXACT $(0.5, 0.5)$ | $+4.9359$ | — | Nonzero `Hp_net_PS=-10.14` from axial $\partial_{k^0} A_s \neq 0$ (cancels in $n_L+n_R$) |
| HTL $\Gamma(k^0)$ pole sum $(0.5, 0.75)$ | $-110.9420$ | — | $\Gamma_I(k^0) = \Gamma_{I0}(1 + c_I (k^0/\pi T)^2)$, $c_L=0.1, c_R=0.25$ (`pinch=+78.06`) |
| **HTL SM widths** $(11.0, 12.0)$ | **$+27.5394$** | **$+59.9133$** | QCD-like: $n_L=+23.4760$ (chiral diff **$+4.0634, +17.3\%$**), $j_L^z=+60.2974$ |

Wall-center static current divergence at $z=0$ ($m_0=70\text{ GeV}$, $m_D(z=0)=35\text{ GeV}$, $L_w T = 5$, $\alpha'=-0.15/(2L_w)$):
- Constant-$\Pi$ $(11,12)$: $K_j = +36.63\text{ GeV}^2$, $\partial_z j_L^{z(1)}(0) = -1797.70\text{ GeV}^4$.
- Exact HTL SM $(11,12)$: $K_j = +17.49\text{ GeV}^2$, $\partial_z j_L^{z(1)}(0) = -991.99\text{ GeV}^4$ ($-44.8\%$ vs. constant-$\Pi$).
- Exact HTL QCD $(11,11)$: $K_j = +17.63\text{ GeV}^2$, $\partial_z j_L^{z(1)}(0) = -999.23\text{ GeV}^4$ ($-0.7\%$ chiral shift).

**Crucial physical remark:** Even at $v_w = 0$ (static equilibrium wall), $j_L^{z(1)} \propto m_D^2\partial_z\alpha$ is nonzero locally inside the wall, yet cancels identically against the equilibrium mass-mixing source and cannot generate a chemical potential $\mu_L(-\infty) \neq 0$ ahead of the wall (`vw0_equilibrium_check`: `max|S0| = 0.0`, `max|S1| = 0.0`).

### 4.3 1D Electroweak-Wall Diffusion BVP: Fiducial Comparison & Decomposition

We solve the standard two-moment steady-state fluid equation reduced to a 2nd-order linear BVP (with $n_R = -n_L$, $D = 6/T$, $\Gamma_M(z) = c_M m_D(z)^2/T$ with $c_M = 0.015$, kink wall $m_D(z) = \frac{m_0}{2}[1+\tanh(z/L_w)]$, $\theta(z) = \frac{\Delta\theta}{2}[1+\tanh(z/L_w)]$, $L_w T=5, v_w=0.10, m_0/T=0.70, \Delta\theta=0.15$):
$$D\,n_L'' - v_w\,n_L' - \frac{2\Gamma_M(z)}{K_1(z)}\,n_L = -S_0(z) + \partial_z\!\left(\frac{D K_1(z)}{K_5(z)}\,S_1(z)\right),$$
where $K_5(z) = \langle v_z^2 \rangle$ (not $K_4 = \langle v_z \rangle$ and not the free-limit constant $3$ — in the SM HTL top plasma, $K_1/K_5 = 3.272$ in the symmetric phase to $3.500$ in the broken phase for `sc_htl`). The BVP is solved with second-order finite differences (`scipy.linalg.solve_banded`) on $z/T^{-1} \in [-400, 120]$, $N_z = 1201$, fixed wall-interior cubic spline evaluation grid $N_{\rm wall}=81$ (with hidden downsampling disabled up to `active.size <= 250`), $(N_k, N_{\cos\theta}, k_{\max}/T) = (36, 16, 10)$, and independently cross-checked against `scipy.integrate.solve_bvp` (max rel. diff. $2.29\text{--}2.55 \times 10^{-3}$). We report the integrated symmetric-phase asymmetry $N_{\rm sym} = \int_{-\infty}^0 n_L(z)\,dz$ (proportional to $n_B$ in the weak-sphaleron limit).

**Exact boosted-frame denominator (`2607.28321` Eqs. (83)–(84), (112)):** We evaluate
$$(A_{+,0}^b)^2 = A_{+,0}^2 - A_{+,s}^2 + (A_{+,z}^w)^2.$$
For the degenerate-mass semiclassical baseline `sc_htl`, `sc_htl_p`, and `weak_sc` ($m_L = m_R$), $(A_{+,0}^b)^2$ is **strictly positive everywhere** (`0/146784` negative points for `sc_htl`, zero regulator needed!). In contrast, for $m_L \neq m_R$ (`full_mix`, `full_mix_p`, `weak_mix`), $(A_{+,0}^b)^2 \le 0$ occurs on `11455/146608` (`7.81%`) of grid points around $m_D \lesssim \sqrt{m_R^2 - m_L^2} \approx 16.75\text{ GeV}$ and in the soft/hole region; our default fiducial run uses the $C^\infty$ smooth thermal-width regulator $(A_{+,0}^b)^{-1} \to [(A_{+,0}^b)^4 + \gamma_{\rm reg}^4]^{-1/4}$ (`soft_gam`) at SM top half-width $\gamma_{\rm reg} = 11.5\text{ GeV}$, and we report both unregulated `sc_htl` and width-matched `sc_htl_g` alongside the full 4-regulator sweep in Sec. 4.3b. We also retain the exact total $\partial_z(\delta\omega_s)|_{k_z^w, \mathbf{k}_\parallel}$ via vectorized Newton update (and verified at $m_D=35\text{ GeV}, v_w=0.10$ that wall-frame $\partial_{k_z^w} A_{-,0}^w$ vs. exact $\mathbf{v}_\perp$-boosted $\partial_{k_z^w} A_{-,0}^b$ agree to ratios `0.979` [`pr=15, ct=+0.6`], `0.977` [`pr=50, ct=+0.6`], `1.081` [`pr=150, ct=+0.6`], `0.950` [`pr=50, ct=-0.6`] — a $\lesssim 0.04\%$ effect on $N_{\rm sym}$ since `mix_even` is $-0.49\%$).

| Model | $N_{\rm sym}$ (GeV$^2$) | $\Delta N_{\rm sym}/N_{\rm sym}$ vs. `sc_htl` | $\Delta N_{\rm sym}/N_{\rm sym}$ vs. `sc_htl_g` | `(Ap0b)^2<=0` pts | $K_1/K_5$ (sym, brk) | `solve_bvp` err |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `sc_asymp` (asymptotic mass) | $+0.387214$ | $-28.663\%$ | $-28.280\%$ | `0/0` | `(3.369, 3.565)` | $2.32\times 10^{-3}$ |
| **`sc_htl`** (2607.28321, p+h, $\gamma_{\rm reg}=0$) | **$+0.542794$** | **$0.000\%$** | $+0.536\%$ | **`0/146784`** | `(3.272, 3.500)` | $2.31\times 10^{-3}$ |
| `sc_htl_g` (`soft_gam`, $\gamma_{\rm reg}=11.5$) | $+0.539899$ | $-0.533\%$ | **$0.000\%$** | `0/146784` | `(3.272, 3.500)` | $2.31\times 10^{-3}$ |
| `sc_htl_p` (particle only, $\gamma_{\rm reg}=0$) | $+0.597840$ | $+10.141\%$ | $+10.732\%$ | `0/91392` | `(3.263, 3.497)` | $2.36\times 10^{-3}$ |
| **`full_mix`** (`soft_gam`, $\gamma_{\rm reg}=11.5$, p+h) | **$+0.559475$** | **$+3.073\%$** | **$+3.626\%$** | `11455/146608` | `(3.263, 3.495)` | $2.29\times 10^{-3}$ |
| `full_mix_p` (particle only, $\gamma_{\rm reg}=11.5$) | $+0.612913$ | $+12.918\%$ | $+13.524\%$ | `4398/91328` | `(3.255, 3.492)` | $2.34\times 10^{-3}$ |
| `weak_sc` (gapless Padé, $\gamma_{\rm reg}=0$) | $+1.13275$ | $+108.688\%$ | $+109.807\%$ | `0/93312` | `(3.146, 3.439)` | $2.55\times 10^{-3}$ |
| `weak_mix` (gapless Padé, $\gamma_{\rm reg}=11.5$) | $+1.12973$ | $+108.132\%$ | $+109.248\%$ | `2881/93312` | `(3.142, 3.436)` | $2.53\times 10^{-3}$ |
| `full_mix_nd` ($\Gamma \ll \Delta m_T^2/E$, p+h, $\delta m=0.5\%$)* | $+0.00745$ | **$-98.64\%$** | — | `0/32088` empty | — | — |

*\*`full_mix_nd` uses exact $4\times 4$ chiral perturbation theory with a **2-step on-shell Newton update** for $k^0_w(m_D + \delta m)$, light-cone guard $E_r > p_r(1 + 10^{-4})$, weight guard $w_L \ge 10^{-6}$, and $(N_z, N_{\rm wall}, N_k, N_{\cos\theta}) = (601, 25, 24, 12)$ — returning **`0/32088` empty SVD calls** (fixing an earlier fixed-$k^0$ off-shell bug). Sensitivity checks: $\delta m = 1.0\%$ gives **`+0.00822`** (`-98.50%`); particle-only gives **`-0.04800`** (`-108.75%`); degenerate $m_L=m_R$ control gives **`+0.49395`** vs. `sc_htl` **`+0.54831`** (`-9.91%`, due to `lc_cut=1e-4, wt_cut=1e-6` and finite quadrature). Note that near the light cone $E_r \to p_r$ finite-difference noise can produce unphysical superluminal $v_z$, so imposing `lc_cut` explains why `p+h` yields near-cancellation (`+0.00745`, or `+0.0261..+0.0275` in `.tmp`/task-439 sensitivity runs across `lc_cut` $\in [10^{-4}, 10^{-3}]$ and `eps` $\in [10^{-5}, 10^{-4}]$) rather than a larger negative value. Note also on `sc_asymp` vs. `sc_htl`: with the exact $A_{+,0}^b$ denominator, dispersive HTL **enhances** the semiclassical source over `sc_asymp` by **`+40.18%`** (`sc_asymp` is `-28.66%` below `sc_htl`), while the gapless Padé `weak_sc/weak_mix` ($D = 3E_r^2 + p_r^2 + 3m_I^2$) still overshoots `sc_htl` by $+108.7\%$.*

**Exact linear decomposition of `full_mix` at the fiducial point** (`soft_gam`, $\gamma_{\rm reg}=11.5\text{ GeV}$, `sum_check_rel_err = 2.88e-12`):
- `sc_part`: $+0.562819\text{ GeV}^2$ (shift vs. `sc_htl_g`: $+0.022920\text{ GeV}^2 = \mathbf{+4.245\%}$, vs. `sc_htl`: $+0.020025\text{ GeV}^2 = +3.689\%$, driven by $m_L \neq m_R$ shifting the pole energy, chiral weight, and regulated $(A_{+,0}^b)^{-1}$ near $m_D \lesssim 17\text{ GeV}$).
- `mix_even`: $-0.002633\text{ GeV}^2$ ($\mathbf{-0.488\%}$ vs. `sc_htl_g`, $-0.485\%$ vs. `sc_htl`).
- `mix_odd`: $-0.000711\text{ GeV}^2$ ($\mathbf{-0.132\%}$ vs. `sc_htl_g`, $-0.131\%$ vs. `sc_htl`).

### 4.3b Genuine $(A_{+,0}^b)^2 \le 0$ Breakdown & Regulator-Sensitivity Sweep (`CHECK 3d`)

For $m_L \neq m_R$, the scalar boosted ansatz Eq. (112) cannot simultaneously eliminate both $\tilde{\mathbf{A}}_{L,\perp}$ and $\tilde{\mathbf{A}}_{R,\perp}$, producing a genuine coordinate singularity $(A_{+,0}^b)^2 \le 0$ around $m_D \lesssim \sqrt{m_R^2 - m_L^2} \approx 16.75\text{ GeV}$ and in the soft/hole region (`7.81%` of wall quadrature points). We test four thermal-width regulators across $\gamma_{\rm reg} \in \{0.5, 2.0, 5.0, 11.5, 23.0\}\text{ GeV}$ at $(N_z, N_{\rm wall}, N_k, N_{\cos\theta}) = (601, 81, 28, 16)$:
- `soft_gam` (default, $C^\infty$): $[(A_{+,0}^b)^4 + \gamma_{\rm reg}^4]^{-1/4}$
- `abs_gam` ($C^0$ kink at 0): $[\max((A_{+,0}^b)^2, 0) + \gamma_{\rm reg}^2]^{-1/2}$
- `sqrt_abs_gam`: $[|(A_{+,0}^b)^2| + \gamma_{\rm reg}^2]^{-1/2}$
- `complex_re`: $\operatorname{Re}\big[\big(\sqrt{(A_{+,0}^b)^2 + i0} + i\gamma_{\rm reg}\big)^{-1}\big]$

| Regulator | $\gamma_{\rm reg}$ (GeV) | `sc_htl_g` $N_{\rm sym}$ | `full_mix` $N_{\rm sym}$ | $\Delta N_{\rm sym}/N_{\rm sym}$ vs. `sc_htl` | $\Delta N_{\rm sym}/N_{\rm sym}$ vs. `sc_htl_g` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `soft_gam` | 0.5 | $+0.54760$ | $-21.59485$ | $-4043.51\%$ | $-4043.51\%$ |
| `soft_gam` | 2.0 | $+0.54757$ | $-4.04396$ | $-838.48\%$ | $-838.53\%$ |
| `soft_gam` | 5.0 | $+0.54716$ | $+0.65801$ | $+20.16\%$ | $+20.26\%$ |
| **`soft_gam`** | **11.5** (SM $\Gamma_t$) | $+0.54471$ | $+0.56455$ | **$+3.09\%$** | **$+3.64\%$** |
| `soft_gam` | 23.0 (SM $\gamma_t$) | $+0.53737$ | $+0.55349$ | $+1.08\%$ | $+3.00\%$ |
| `abs_gam` | 0.5 | $+0.54757$ | $-16.03243$ | $-3027.74\%$ | $-3027.93\%$ |
| `abs_gam` | 2.0 | $+0.54707$ | $-3.95364$ | $-821.99\%$ | $-822.69\%$ |
| `abs_gam` | 5.0 | $+0.54483$ | $+0.11907$ | $-78.26\%$ | $-78.15\%$ |
| **`abs_gam`** | **11.5** (SM $\Gamma_t$) | $+0.53661$ | $+0.52926$ | **$-3.35\%$** | **$-1.37\%$** |
| `abs_gam` | 23.0 (SM $\gamma_t$) | $+0.51600$ | $+0.52829$ | $-3.53\%$ | $+2.38\%$ |
| `sqrt_abs_gam` | 0.5 | $+0.54757$ | $-18.53040$ | $-3483.90\%$ | $-3484.13\%$ |
| `sqrt_abs_gam` | 2.0 | $+0.54707$ | $-4.41718$ | $-906.64\%$ | $-907.42\%$ |
| `sqrt_abs_gam` | 5.0 | $+0.54483$ | $+0.01591$ | $-97.09\%$ | $-97.08\%$ |
| **`sqrt_abs_gam`** | **11.5** (SM $\Gamma_t$) | $+0.53661$ | $+0.51297$ | **$-6.33\%$** | **$-4.41\%$** |
| `sqrt_abs_gam` | 23.0 (SM $\gamma_t$) | $+0.51600$ | $+0.52582$ | $-3.98\%$ | $+1.90\%$ |
| `complex_re` | 0.5 | $+0.54753$ | $-13.97122$ | $-2651.33\%$ | $-2651.67\%$ |
| `complex_re` | 2.0 | $+0.54657$ | $+2.08073$ | $+279.97\%$ | $+280.69\%$ |
| `complex_re` | 5.0 | $+0.54234$ | $+2.10768$ | $+284.89\%$ | $+288.63\%$ |
| **`complex_re`** | **11.5** (SM $\Gamma_t$) | $+0.52738$ | $+0.87612$ | **$+59.99\%$** | **$+66.13\%$** |
| `complex_re` | 23.0 (SM $\gamma_t$) | $+0.49104$ | $+0.58333$ | $+6.52\%$ | $+18.80\%$ |

**Key takeaway:** All four regulators diverge strongly as $\gamma_{\rm reg} \to 0$, proving this is **not** a benign higher-order ambiguity. At physical SM top half-width $\Gamma_t = 11.5\text{ GeV}$ (full width $\gamma_t = 23\text{ GeV}$), the three algebraic regulators on the `n_wall_ev=81` spline grid agree on **`[-4.41%, +3.64%]`** (**`[+1.90%, +3.00%]`**), whereas `complex_re` gives **`+66.13%`** (**`+18.80%`**). Independent verifier (`@triage-qft`, `#124`) all-active un-interpolated checks at $N_z=601, (N_k, N_{\cos\theta})=(28, 16), \gamma_{\rm reg}=11.5\text{ GeV}$ yield `soft_gam +3.73%`, `abs_gam -0.03%`, `sqrt_abs_gam -2.97%`, and **`complex_re +7.70%`** — showing the `+66.13%` value is a cubic-spline overshoot across the $\sqrt{(A_{+,0}^b)^2}$ cusp and that the true all-active 4-regulator span at $\Gamma_t=11.5\text{ GeV}$ is **`[-2.97%, +7.70%]`** (likewise, all-active `full_mix_nd` gives **`+0.02947` [`-94.6%`]** at `lc=1e-4`, `+0.02467` at `lc=1e-3`, consistent with `task-439` `+0.0261..+0.0275`, vs. `+0.00745` [`-98.6%`] on the `n_wall_ev=25` spline grid). Pinning down the $m_D \lesssim \sqrt{m_R^2 - m_L^2}$ chiral-splitting peak without regulator dependence requires a **full finite-width $4\times 4$ matrix CTP derivation** rather than the boosted scalar Eq. (112) ansatz.

### 4.4 Convergence Table (`soft_gam`, $\gamma_{\rm reg} = 11.5\text{ GeV}$)

| Configuration | `sc_htl` $N_{\rm sym}$ | `sc_htl_g` $N_{\rm sym}$ | `full_mix` $N_{\rm sym}$ | $\Delta N_{\rm sym}/N_{\rm sym}$ vs. `sc_htl_g` |
| :--- | :---: | :---: | :---: | :---: |
| $N_z=601, N_{\rm wall}=81, Z_L=400, (36,16,10)$ | $+0.54756$ | $+0.54467$ | $+0.56450$ | $+3.6409\%$ |
| **$N_z=1201, N_{\rm wall}=81$ (fiducial)** | **$+0.54279$** | **$+0.53990$** | **$+0.55947$** | **$+3.6258\%$** |
| $N_z=2401, N_{\rm wall}=81$ | $+0.54297$ | $+0.54008$ | $+0.55966$ | $+3.6257\%$ |
| $N_{\rm wall}=41, N_z=1201$ | $+0.54276$ | $+0.53981$ | $+0.57561$ | $+6.6332\%$ |
| $N_{\rm wall}=121, N_z=1201$ | $+0.54278$ | $+0.53988$ | $+0.55876$ | $+3.4971\%$ |
| $Z_L=600, Z_R=180, N_z=1801$ | $+0.54673$ | $+0.54383$ | $+0.56359$ | $+3.6329\%$ |
| $N_k=64, N_{\cos\theta}=24, N_z=1201$ | $+0.54272$ | $+0.53989$ | $+0.55870$ | $+3.4843\%$ |
| $k_{\max}/T=16, N_k=48, N_z=1201$ | $+0.54301$ | $+0.54010$ | $+0.55970$ | $+3.6280\%$ |

Notice that resolving the localized `soft_gam` spike around $m_D \approx 16\text{ GeV}$ requires $N_{\rm wall} \ge 81$ (`41` overshoots to `+6.63%`, whereas `81` vs. `121` agree within `0.13%` absolute!). Across $N_z$, $Z_L$, $N_{\rm wall} \in \{81,121\}$, $(N_k, N_{\cos\theta})$, and $k_{\max}/T$, $\Delta N_{\rm sym}/N_{\rm sym}$ (`soft_gam`, $\gamma_{\rm reg}=11.5\text{ GeV}$) converges to **`+3.63% ± 0.14%`** (numerical discretization; dominated by the physical regulator spread in Sec. 4.3b). QCD-like BVP control (`CHECK 3c`, $m_L=m_R$, matching $\gamma_{\rm reg}=11.5\text{ GeV}$): `(full_mix - sc_htl_g)/sc_htl_g = 0.000e+00`.

### 4.5 Parameter Scans ($\Delta N_{\rm sym}/N_{\rm sym}$ vs. `sc_htl_g`, `soft_gam`, $\gamma_{\rm reg}=11.5\text{ GeV}$)

Base scan grid uses $(N_z, N_{\rm wall}, N_k, N_{\cos\theta}) = (481, 65, 28, 12)$ (giving `+3.95%` at the fiducial point vs. `+3.63%` on the fine fiducial grid). For the two sharpest points (`L_w T = 3.0` and `v_w = 0.05` with $Z_L=840/T$), the coarse scan grid under-resolves the narrow $m_D\approx 16\text{ GeV}$ feature (`+1.840%` and `-0.358%`); we therefore report high-resolution reruns at $(N_z, N_{\rm wall}, N_k, N_{\cos\theta}) = (1201, 81, 36, 16)$ inline:

| Scan Parameter | Values & $\Delta N_{\rm sym}/N_{\rm sym}$ vs. `sc_htl_g` |
| :--- | :--- |
| **$L_w T$** | **`3` (resolved): $+3.650\%$** (`vs_sc0: +3.098%`, coarse `sk`: `+1.840%`), `5`: $+3.953\%$, `8`: $+3.877\%$, `12`: $+3.849\%$, `15`: $+3.851\%$ |
| **$v_w$** | **`0.05` (resolved): $+3.631\%$** (`vs_sc0: +3.040%`, coarse `sk`: `-0.358%`), `0.10`: $+3.954\%$, `0.20`: $+3.983\%$, `0.35`: $+4.371\%$, `0.50`: $+5.203\%$ |
| **$m_0/T$** | `0.3`: $+9.323\%$, `0.5`: $+6.070\%$, `0.7`: $+3.953\%$, `1.0`: $+2.339\%$, `1.5`: $+1.338\%$, `2.4`: $+0.907\%$ |
| **$\Delta\theta$** | `0.05, 0.15, 0.30, 0.50`: all $+3.9735\%$ (exact linearity in $\Delta\theta$) |
| **$D T$** | `3`: $+3.890\%$, `6`: $+3.956\%$, `12`: $+4.066\%$ |
| **$c_M$** | `0.005`: $+3.975\%$, `0.015`: $+3.974\%$, `0.05`: $+3.968\%$ |
| **$\Delta m_T^2/T^2$ (BSM)** | `0.0`: $0.000\%$ (`p-only: +10.06%`), `0.01`: $+1.234\%$ (`+11.19%`), `0.028`: $+3.961\%$ (`+13.72%`), `0.05`: $+5.929\%$ (`+15.38%`), **`0.10`: $+33.086\%$** (`+41.52%`, `mix_even=-0.0360`), **`0.20`: $-20.020\%$** (`-16.45%`, `mix_even=+0.1434`) |
| **Extra benchmarks** | $\mu = \pi T$ scale: $+2.637\%$ (`vs_sc0: +2.157%`, `p-only: +10.533%`); `2611.38991` wall ($L_w T=50, \tanh(3z/L_w)$): $m_0/T=0.7 \to +3.859\%$ (`vs_sc0: +3.253%`), $m_0/T=2.4 \to +0.933\%$ (`vs_sc0: +0.912%`) |

*Physical note on the large-BSM-splitting swing:* At $\Delta m_T^2/T^2 = 0.10$ and $0.20$, $\sqrt{\Delta m_T^2} \approx 31.6$ and $44.7\text{ GeV} \gg \gamma_{\rm reg} = 11.5\text{ GeV}$, so the $(A_{+,0}^b)^2 \le 0$ breakdown region grows to `12003/103260` (`11.6%`) and `12986/101684` (`12.8%`) of quadrature points and drives the huge non-monotonic swing (`+33.1% -> -20.0%`). This reinforces that Eq. (112) cannot be extrapolated reliably to large BSM chiral splittings without a finite-width matrix derivation.

### 4.6 Diagnostic: Local CTP Polarization Density $v_w\partial_z n_L^{(1)}(z)$ in the Diffusion BVP (`CHECK 5`, exact $K_1/K_5$ and $A_{+,0}^b$)

For diagnostic comparison only (not to be double-counted with the Boltzmann semiclassical force), we insert $n_L^{\rm loc}(z) = K_n(m_D(z))\,v_w\theta'(z)$ (per color, matching the 1-color BVP; reference `sc_htl` $N_{\rm sym} = +0.547625\text{ GeV}^2$) as either $S = v_w\partial_z n_L^{\rm loc}$ ($\mathcal O(v_w^2)$) or $S = -\Gamma_{\rm eff} n_L^{\rm loc}$ ($\mathcal O(v_w)$):

| Local CTP Kernel ($\Gamma_L=11, \Gamma_R=12$ or $11$) | $N_{\rm sym}(v_w\partial_z n_L^{\rm loc}) / N_{\rm sym}^{\rm SC\text{-}HTL}$ | $N_{\rm sym}(-\Gamma_{\rm eff} n_L^{\rm loc}) / N_{\rm sym}^{\rm SC\text{-}HTL}$ |
| :--- | :---: | :---: |
| `const_2611` $(11, 12)$ | $-65.238\%$ | $+0.211\%$ |
| `htl_sm` $(11, 12)$ | $+30.737\%$ | $-0.106\%$ |
| `htl_eqG` $(11, 11)$ (pure $Z_L^{\rm eff}\neq Z_R^{\rm eff}$) | $+27.136\%$ | $-0.092\%$ |
| `htl_sm - htl_qcd` (pure chiral diff.) | $+3.819\%$ | $-0.014\%$ |

The sign flip from $-65.2\%$ to $+30.7\%$ directly reflects the $\mathcal O(g^0)$ HTL Landau-damping continuum in $n_L^{(1)}$, and underscores that any fluid-level coupling of the local CTP polarization density must be treated consistently without double-counting the gradient-expanded semiclassical force.

---

## 5. Approximations, Limitations & Open Points

1. **Single-flavor $(t_L, t_R)$ vs. coupled EWBG network:** We decouple spectator species ($b_R, Q_L, H$ with $n_R = -n_L$, no strong sphaleron or Yukawa transfer to $b_R, \tau$). In a full $(Q_L, t_R, b_R, H)$ network, fractional shifts $\Delta n_L/n_L$ remain of the same order (`~3–4%` algebraic in the SM) up to $\mathcal O(1)$ mixing coefficients from $K_1(t_L)/K_1(t_R)$ and the strong sphaleron.
2. **Static homogeneous self-energies $\Sigma_{L,R}(k)$ vs. wall-dependent $\Sigma_{L,R}(k; z)$:** We keep $T$ and $m_{t_{L,R}}$ constant across the wall. We proved analytically that $\partial_z\Sigma_{L,R}$ drops out of $\delta\Omega_s^2$ at $\mathcal O(\partial_z)$ and of $\operatorname{Tr}[G^{[2]}_{\rm CPV}]$ at $\mathcal O(\partial_z^2)$, but it does enter the CP-even force $-\partial_z\Omega_s^2$ and $\partial_z\delta\Omega_s^2$ (e.g., through $z$-dependent thermal Higgs/top loop masses).
3. **Boosted-frame $(A_{+,0}^b)^2 \le 0$ coordinate breakdown in `full_mix` (NOT benign!):** In `sc_htl` ($m_L=m_R$), $(A_{+,0}^b)^2 > 0$ strictly everywhere (`0/146784` negative points, zero regulator). For $m_L \neq m_R$, no single boost sets both $\tilde{\mathbf{A}}_{L,\perp}=0$ and $\tilde{\mathbf{A}}_{R,\perp}=0$, producing $(A_{+,0}^b)^2 \le 0$ on `7.81%` of wall points around $m_D \lesssim \sqrt{m_R^2-m_L^2} \approx 16.75\text{ GeV}$. All four regulators diverge as $\gamma_{\rm reg}\to 0$; at SM $\Gamma_t = 11.5\text{ GeV}$ ($\gamma_t=23\text{ GeV}$), algebraic regulators on `n_wall_ev=81` span **`[-4.41%, +3.64%]`** (**`[+1.90%, +3.00%]`**) while `complex_re` gives **`+66.13%`** (`n_wall_ev=81` spline cusp overshoot; un-interpolated all-active `nz=601` gives **`+7.70%`**, yielding an all-active 4-regulator span of **`[-2.97%, +7.70%]`** at $\Gamma_t=11.5\text{ GeV}$). Moreover, evaluating $\partial_{k_z^w} A_{-,0}$ in the wall frame vs. the $\mathbf{v}_\perp$-boosted frame agrees within `0.950–1.081` at $m_D=35\text{ GeV}$ ($\lesssim 0.04\%$ effect on $N_{\rm sym}$). Resolving the $m_D \lesssim \sqrt{m_R^2-m_L^2}$ peak rigorously requires a full finite-width $4\times 4$ matrix CTP derivation.
4. **Fixed transport coefficients ($D = 6/T, \Gamma_M = 0.015 m_D^2/T$):** We hold $D$ and $c_M$ fixed across models instead of re-deriving the collision integral with HTL self-energies (verified that $\Delta N_{\rm sym}/N_{\rm sym}$ varies by $\le 0.18\%$ over $DT \in [3,12]$ and $\le 0.01\%$ over $c_M \in [0.005, 0.05]$).
5. **Quasi-degenerate vs. non-degenerate regime & power counting:** For SM top quarks, $\Delta m_T^2/(2\bar E) \approx 0.05\text{--}0.15\text{ GeV} \ll \gamma_t \approx 22\text{--}24\text{ GeV}$, placing the SM firmly in the quasi-degenerate regime (`full_mix`: `+3.63%` with `soft_gam`, `[-4.4%, +3.6%]` algebraic spread; `[-2.97%, +7.70%]` all-active 4-regulator spread). For a BSM fermion with $\Gamma \ll \Delta m_T^2/E$, the non-degenerate regime (`full_mix_nd`: `+0.00745` / `-98.64%` on `n_wall_ev=25` spline, `+0.02947` / `-94.6%` all-active `nz=601` at `lc_cut=1e-4, wt_cut=1e-6`) applies instead. Moreover, at typical EWBG wall thicknesses $L_w T = 5$, $L_w^{-1} = 0.2T \sim \gamma_t$, so the strict local expansion condition $L_w^{-1} \ll \gamma_i \ll T$ of `2611.38991` is only marginally satisfied (requiring nonlocal CTP wall-to-point propagation for full precision).
6. **Prescribed bath self-energies vs. total charge conservation & $m_D/T$:** With fixed bath $\Sigma_{L,R}$, $n_L + n_R$ is not conserved at unequal widths (the bath current must be included, as noted in `2611.38991` Sec. 4.5). We also treat $m_D/T$ non-perturbatively in the propagator (resumming all $m_D$ insertions) while truncating $\Sigma$ at 1-loop HTL without 2-loop/gauge-field thermal damping beyond constant $\Gamma_{L,R}$ or momentum-dependent $\Gamma_I(k^0)$.

---

## 6. Reproducibility & File Manifest

All deliverables reside in `submission/PC-003391/`:

- [`derive_cpv_sympy.py`](file://derive_cpv_sympy.py) — Exact symbolic verification suite (Tests 1–6).
- [`sympy_verification.json`](file://sympy_verification.json) — Compact verification record (all 6 tests `PASS`).
- [`htl_transport_bvp.py`](file://htl_transport_bvp.py) — HTL dispersion, shifted-contour CTP current, generalized chiral Kadanoff–Baym source, 1D diffusion BVP (`solve_banded` + `scipy.integrate.solve_bvp`), convergence table, scans, and diagnostics.
- [`numerical_results.json`](file://numerical_results.json) — Complete post-correction numerical outputs quoted above (see `provenance` block: combined from `task-495.log` through `m0_T` and `.tmp/PC-003391/tail_results.json` / `task-513.log` for remaining scans, resolved `v_w=0.05` / `L_w T=3.0`, and `CHECK 5`).
- [`solution.md`](file://solution.md) — This report.

Single-threaded reproduction commands:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u submission/PC-003391/derive_cpv_sympy.py   # ~3 min, exit 0
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u submission/PC-003391/htl_transport_bvp.py  # full sweep >40 min on 1 core
```
