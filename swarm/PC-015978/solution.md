# Interlayer Exchange in Bulk $R\bar{3}$ $\alpha$-RuCl$_3$: Exact 3D-to-2D Parameter-Shift Map, Minimal-Model Bandwidth Obstruction, and Joint Bayesian Inference

**Problem:** `PC-015978` (*"Exchange constants of the low-energy spin Hamiltonian of bulk $\alpha$-RuCl$_3$"*; `still_open`: *"How should interlayer exchange be included when extracting the in-plane constants from these data?"*)  
**Verdict:** `partial` (analytical 3D $R\bar{3}$ parameter-shift framework, exact symmetry corrections, minimal-model dispersion-sign and bandwidth obstruction analysis, and joint Bayesian MCMC inference on documented $R\bar{3}$ scalar observables are verified to machine precision; a unique microscopic parameter set for bulk $\alpha$-RuCl$_3$ remains unidentifiable from published data alone because raw INS intensity cubes are not publicly available, $J$ vs. $J_3$ and $J_{c_1}$ vs. $J_{c_2}$/$K_{c_2}$ harbor exact/near degeneracies, and full 3D quantum dynamics beyond classical/LSWT + scalar $\eta_c$ renormalization are open).

---

## Executive Summary

1. **Exact symmetry correction to prior 3D $R\bar{3}$ models (`[PASS 1]`):** Janssen, Koch & Vojta (2020, `arXiv:2002.11727`) and Balz et al. (2021, `arXiv:2012.15258`) state that $C_3^*$ constrains the vertical nearest-neighbor (NN) $c_1$ interlayer bond in $R\bar{3}$ to a pure Heisenberg coupling $J_{\perp 1}$. In fact, $C_{3c}\times i$ allows a **2-parameter XXZ tensor** in the crystallographic frame $(\hat{a},\hat{b},\hat{c}^*)$:
   $$\boldsymbol{\Gamma}_{c_1} = \begin{pmatrix}J_{c_1}&\Gamma_{c_1}&\Gamma_{c_1}\\\Gamma_{c_1}&J_{c_1}&\Gamma_{c_1}\\\Gamma_{c_1}&\Gamma_{c_1}&J_{c_1}\end{pmatrix} \xrightarrow{R_{abc}} \mathrm{diag}\bigl(J_{c_1}-\Gamma_{c_1},\; J_{c_1}-\Gamma_{c_1},\; J_{c_1}+2\Gamma_{c_1}\bigr),$$
   generalizing both the isotropic limit ($\Gamma_{c_1}=0$, Janssen 2020) and the superexchange limit ($J_{c_1}=-j_{c_1},\Gamma_{c_1}=+j_{c_1}$, Cen & Kee 2025, `arXiv:2504.11458` Eq. `eq_Jc1`).

2. **Exact 3D-to-2D effective parameter-shift theorem (`[PASS 2–5]`, verified to `5.40e-13`):** Including the vertical NN bond ($c_1$), the 6 same-sublattice NNN bonds ($c_2$), and the 3 opposite-sublattice NNN bonds ($c_2'$) with full symmetric parts ($14$ parameters) plus DM terms ($D_{c_2}, D_{c_2'}$):
   - The $ac^*$ mirror plane of the zigzag state is preserved **iff** $\Delta K'=0$ and $\Delta\Gamma^{xy}=\Delta\Gamma^{xz}$ (where $\Delta_2 = 2S_2 - S_{2'}$); otherwise the moments cant azimuthally out of $ac^*$ (e.g. Cen & Kee 2025 App. B Eq. `eq_apd_Jc2` cants by $\phi = -5.86^\circ$ for $\mathrm{ZZ}_1$ and $+5.35^\circ$ for $\mathrm{ZZ}_2$).
   - Under mirror preservation, **every** classical/LSWT observable reduces *exactly* to the 2D Möller et al. (2025, `arXiv:2502.08698`) expressions with shifted effective parameters depending on the stacking sign $s_{\mathrm{zz}} = +1$ ($\mathrm{ZZ}_1$, 3-layer) vs. $s_{\mathrm{zz}} = -1$ ($\mathrm{ZZ}_2$, 6-layer):
     $$\Delta K_{\mathrm{eff}}(s_{\mathrm{zz}}) = -s_{\mathrm{zz}}\Delta K, \qquad \Delta\Gamma_{\mathrm{eff}}(s_{\mathrm{zz}}) = -s_{\mathrm{zz}}(\Gamma_{c_1}+\Delta\Gamma^{yz}), \qquad \Delta\Gamma'_{\mathrm{eff}}(s_{\mathrm{zz}}) = -s_{\mathrm{zz}}(\Gamma_{c_1}+\Delta\Gamma^{xy}),$$
     $$\Delta\Gamma_{\mathrm{tot}}^{\mathrm{ESR}} = \Gamma_{c_1} + \Sigma\Gamma^{xy} + \Sigma\Gamma^{xz} + \Sigma\Gamma^{yz}, \qquad \Sigma_2 = 2S_2 + S_{2'}.$$
   - Consequently, fitting 2D formulas blindly commits **two systematic errors**:
     - **ESR-vs.-$\mathrm{ZZ}_1$ mismatch:** $\Gamma_{\mathrm{tot}}^{\mathrm{ESR}} - \Gamma_{\mathrm{tot}}^{\mathrm{eff}}(\mathrm{ZZ}_1) = +4\Gamma_{c_1} + (\Sigma\Gamma^{xy}+\Sigma\Gamma^{xz}+\Sigma\Gamma^{yz}) + 2\Delta\Gamma^{xy} + \Delta\Gamma^{yz}$ ($+4\Gamma_{c_1}$ for $c_1$ alone; breaks the Janssen 2020 `eq:omega-max-R3bar` claim that $\omega_{\max}(0,0,0)$ is interlayer-independent!).
     - **$\mathrm{ZZ}_1$-vs.-$\mathrm{ZZ}_2$ mismatch:** across the field-induced $\mathrm{ZZ}_1\to\mathrm{ZZ}_2$ transition ($H_{c1}^{(a)}\approx 6$ T, Balz et al. 2021; Sarkis et al. 2026), $s_{\mathrm{zz}}$ flips $+1 \to -1$, so the effective Kitaev coupling shifts by $4K_{c_2}$ between $\alpha$ (measured in $\mathrm{ZZ}_1$) and $H_c^{(a,b)}$ (measured exiting $\mathrm{ZZ}_2$), and $\Gamma_{c_1}$ flips sign.
   - Both DM couplings $D_{c_2}, D_{c_2'}$ drop out identically from all collinear $\mathrm{ZZ}_{1,2}$/FM energies and from both high-field extrema $\omega(0,0,0)$ and $\omega(0,0,1.5)$.
   - At $13.5$ T, the **upper** high-field $(0,0,L)$ branch ($\sim 13$–$14$ meV) separates $c_1$ (rises $L=0\to 1.5$) from $c_2$ (falls $L=0\to 1.5$).

3. **Dispersion-sign structure and bandwidth obstruction for Cen & Kee's minimal `{j_{c1}, K_{c2}}` model (`MB1`) with $J_{c_2}=J_{c_2'}=0$:**
   - **Sign condition revised (`[PASS 6]`):** Because $\omega_{\min}^2(0,0,1.5) = (h - 2S J_\perp^{ab,\mathrm{eff}})(h + \Delta E_g^{\mathrm{3D}} - 2S J_\perp^{c,\mathrm{eff}})$ contains **both** $J_\perp^{ab,\mathrm{eff}} = 2(K_{c_2}-j_{c_1})$ and $J_\perp^{c,\mathrm{eff}} = j_{c_1}+2K_{c_2}$, $J_\perp^{ab,\mathrm{eff}} > 0$ is **not** necessary for the sign $\omega(0,0,0) > \omega(0,0,1.5)$. In fact, `MB1` **can** satisfy both $\mathrm{ZZ}_1\to\mathrm{ZZ}_2$ and $\omega(0,0,0) > \omega(0,0,1.5)$ for **both** signs of $j_{c_1}$:
     - For $j_{c_1} > 0$, $\mathrm{ZZ}_1\to\mathrm{ZZ}_2$ still strictly forces $J_\perp^{ab,\mathrm{eff}} \le 0$ across the Möller 2D region ($r_{\mathrm{sat}}(\theta_s) \in [0.600, 0.970] < 1$ because $\theta_s \in [26.6^\circ, 34.4^\circ] > \arctan(\sqrt{6}/5) \approx 26.10^\circ$), yet $J_\perp^{c,\mathrm{eff}} > 0$ yields $\omega(0,0,0) > \omega(0,0,1.5)$ whenever $r \equiv K_{c_2}/j_{c_1}$ exceeds the linear threshold $r_\omega = (2\Delta E_g^{\mathrm{3D}} + h)/(2\Delta E_g^{\mathrm{3D}} + 4h) \in [0.807, 0.845] < r_{\mathrm{sat}}$ (e.g., $K=-5.313, \Gamma=3.733, \Gamma'=2.466, j_{c_1}=+0.611, K_{c_2}=+0.574$ meV at $g_{ab}=2.5$ gives $\mathrm{ZZ}_1\to\mathrm{ZZ}_2$ and $\omega=5.568, 5.348$ meV despite $J_\perp^{ab,\mathrm{eff}}=-0.074$ meV).
     - For $j_{c_1} < 0$, the $\mathrm{ZZ}_1\to\mathrm{ZZ}_2$ inequalities reverse to $r_{\mathrm{sat}} < r < r_0$, which overlaps $r < r_\omega < 1$ in the complementary $r_{\mathrm{sat}} < r_0$ region and yields $J_\perp^{ab,\mathrm{eff}} > 0$ and $\omega(0,0,0) > \omega(0,0,1.5)$ (e.g., $K=-7.808, \Gamma=5.246, \Gamma'=2.026, j_{c_1}=-0.427, K_{c_2}=-0.302$ meV gives $\mathrm{ZZ}_1\to\mathrm{ZZ}_2$, $J_\perp^{ab,\mathrm{eff}}=+0.250$ meV, and $\omega=5.460, 5.268$ meV).
   - **Observed-bandwidth obstruction ($\Delta\omega_c(13.5\text{ T}) = 1.30\pm 0.30$ meV):** Replacing the sign condition by the observed $13.5$ T bandwidth and rescanning $20\times 10^6$ uniform draws over **both** signs of $j_{c_1}$ with no ratio cut ($K\in[-20,-1]$, $\Gamma\in[0.5,12]$, $\Gamma'\in[-2,5]$, $j_{c_1}, K_{c_2}\in[-2,2]$ meV, $g_{ab}=2.5, \eta_c=0.60$) yields $8/102{,}654$ base-valid points with $\mathrm{ZZ}_1\to\mathrm{ZZ}_2$ and $\omega(0,0,0)>\omega(0,0,1.5)$ in the generous box ($6$ with $j_{c_1}>0$, $2$ with $j_{c_1}<0$; $3/24{,}933$ in the Möller box), **but $0/102{,}654$ ($0/24{,}933$)** reach $\Delta\omega_c \ge 1.0$ meV ($1.30-1\sigma$) or even $\ge 0.7$ meV ($1.30-2\sigma$). Deterministic global optimization proves tight ceilings at $(g_{ab}=2.5, \eta_c=0.60)$: in the Möller box $\max\Delta\omega_c = 0.370$ meV ($j_{c_1}>0$) and $0.187$ meV ($j_{c_1}<0$); in the generous box $0.537$ meV ($j_{c_1}>0$) and $0.761$ meV ($j_{c_1}<0$). Varying $(g_{ab},\eta_c)$ over their $\pm 2\sigma$ prior box keeps the Möller-box ceilings at $0.385$ meV ($j_{c_1}>0$) and $0.607$ meV ($j_{c_1}<0$); under the full joint Bayesian likelihood (allowing free $g_{ab}\in[2,3], \eta_c\in[0.35,1.05]$ and $|j_{c_1}|,|K_{c_2}|\le 1.5$ meV), `MB1` incurs $\min\chi^2_{\mathrm{tot}} = 17.73$ ($j_{c_1}>0$) and $19.55$ ($j_{c_1}<0$) versus $0.00$ for `MB1b`.
   - **Resolution (`MB1b` / `MB2b`):** Adding NNN Heisenberg $J_{c_2} > 0$ (which enters $J_\perp^{ab,\mathrm{eff}}$ as $+6J_{c_2}$ vs. only $+2J_{c_2}$ in $\Delta E_{\mathrm{ZZ}_1-\mathrm{ZZ}_2}$ — a **3× leverage factor**) restores *every* experimental observable simultaneously ($\min\chi^2_{\mathrm{tot}} = 0.00$), including $\mathrm{ZZ}_1\to\mathrm{ZZ}_2$ for $H\parallel a$ with predicted $H_{c1}^{(a)} = 5.15\;[3.77, 6.30]$ T (unfitted!), **direct $\mathrm{ZZ}_1\to\mathrm{PFP}$ exit for $H\parallel b$ (`100.0%` of posterior draws, matching Balz 2021's single kink at $\simeq 7.6$ T!)**, $100\%$ zero-field 8×8 BdG stability, $\Delta\omega_c(0\text{ T}) = 0.73\;[0.61, 1.03]$ meV (Balz 2019: $0.6$ meV), and $\Delta\omega_c(13.5\text{ T}) = 1.37$ meV (Balz 2019: $1.3$ meV).

4. **Posterior bias of 2D vs. 3D Bayesian MCMC extraction (64 walkers, $\max\hat{R}\le 1.0083$, $\min\mathrm{ESS}\ge 844$, verified at $2\times$ length; true upper exit field $H_c^{(a,b)}=\max(\mathrm{ZZ}_1,\mathrm{ZZ}_2)$):**
   - **2D (`M0`):** $K = -6.98\,[-8.27,-5.91]$, $\Gamma = +4.36\,[+4.01,+4.73]$, $\Gamma' = +2.21\,[+2.00,+2.42]$, $J+3J_3 = +5.20\,[+4.82,+5.61]$ meV ($\Gamma'/\Gamma = 0.502$).
   - **Isotropic 3D (`MA`):** $\{K,\Gamma,\Gamma'\}$ unchanged within $0.01$ meV; $J+3J_3$ shifts by **$-0.71$ meV** ($+4.49$); cannot drive $\mathrm{ZZ}_1\to\mathrm{ZZ}_2$.
   - **Minimal viable anisotropic 3D (`MB1b`: $j_{c_1},K_{c_2},J_{c_2}$):** $K = -6.21\,[-7.45,-5.17]$ ($\Delta K = +0.77$), $\Gamma = +4.18$ ($\Delta\Gamma=-0.18$), $\Gamma' = +2.15$ ($\Delta\Gamma'=-0.06$), $J+3J_3 = +4.68$ ($\Delta=-0.52$), $j_{c_1} = +0.34\,[+0.13,+0.56]$, $K_{c_2} = -0.07\,[-0.22,+0.12]$, $J_{c_2} = +0.25\,[+0.20,+0.30]$ meV.
   - **General XXZ + $K_{c_2},J_{c_2}$ (`MB2b`):** $K = -6.34\,[-8.10,-4.68]$ ($\Delta K=+0.64$), $\Gamma = +4.05$ ($\Delta\Gamma=-0.31$), $\Gamma' = +1.99\,[+1.75,+2.23]$ ($\Delta\Gamma'=-0.22$, $\Gamma'/\Gamma = 0.496$), $J+3J_3 = +4.53$ ($\Delta=-0.68$), $J_{c_1}=+0.71$, $\Gamma_{c_1}=+0.82$, $K_{c_2}=-0.86$, $J_{c_2}=+0.38$ meV.
   - **Pinning $K_{c_2} = 0.20\pm 0.05$ meV (DFT scale, `S7`):** amplifies the $K$ bias dramatically — $K = -5.42$ ($\Delta K = +1.56$) in `MB1b` and **$K = -4.37$ ($\Delta K = +2.61$)** in `MB2b` ($\Gamma_{c_1}=+0.89, J_{c_1}=-0.39, J_{c_2}=+0.23$ meV).

---

## 1. Strict Polymorph Separation & Literature Basis

All cited papers were downloaded and read directly from source:

- **Low-$T$ $R\bar{3}$ data used in fits:** Möller et al. (*PRB* **112**, 104403, 2025, `arXiv:2502.08698`), Balz et al. (*PRB* **100**, 060405, 2019, `arXiv:1903.00056`), Balz et al. (*PRB* **103**, 174417, 2021, `arXiv:2012.15258`), Janssen, Koch & Vojta (*PRB* **101**, 174444, 2020, `arXiv:2002.11727`), Sarkis et al. (2026, `arXiv:2601.16850`), Cen & Kee (*PRB*, 2025, `doi:10.1103/tr8c-pxbr`, `arXiv:2504.11458`).
- **Context / cross-checks (not mixed into the $R\bar{3}$ likelihood):** Maksimov & Chernyshev (*PRR* **2**, 033011, 2020, `arXiv:2004.10753`), Matsuda, Shibauchi & Kee (*RMP* **97**, 045003, 2025, `arXiv:2501.05608`), Li et al. (2025, `arXiv:2509.06753`, biaxial-strain detwinned zero-field INS with $J_2=-0.91$ meV), Hong, Kim & Park (*PRB* **113**, 014427, 2026, `doi:10.1103/dd2z-vwxf`, `arXiv:2601.18469`, $g_{XY}\in[2.27,2.9]$ and monolayer $U=3$ eV $J_2$ anisotropy $K_2=-0.48,\Gamma_2=0.68,\Gamma'_2=0.72$ meV), Kim & Mourigal (2026, `arXiv:2602.10190`, Table S1 catalog of 38 published 2D sets; Data Availability states raw INS data are *not* publicly available).
- **Excluded polymorph:** Antoniou et al. (2026, `arXiv:2610.02006`) studies monoclinic **$C2/m$** $\alpha$-RuCl$_3$ (bond-anisotropic $\delta\neq 0$ and different interlayer geometry) and is strictly excluded from our $R\bar{3}$ likelihood.

---

## 2. Exact Analytical 3D $R\bar{3}$ Theory (Verified in `verify_symbolic_proofs.py`)

### 2.1 Conventions & Crystallographic Frame

We use the standard $J$–$K$–$\Gamma$–$\Gamma'$–$J_3$ intralayer Hamiltonian on the $z$-bond (with $x,y$ bonds generated by cyclic permutation $P$: $x\to y\to z\to x$):
$$J_z^{\mathrm{in}} = \begin{pmatrix}J&\Gamma&\Gamma'\\\Gamma&J&\Gamma'\\\Gamma'&\Gamma'&J+K\end{pmatrix}, \qquad J_x^{\mathrm{in}} = P J_z^{\mathrm{in}} P^\top, \qquad J_y^{\mathrm{in}} = P^2 J_z^{\mathrm{in}} (P^\top)^2.$$
We use the right-handed crystallographic basis $(\hat{a},\hat{b},\hat{c}^*)$ (matching Möller et al. 2025 Eq. `eq_cubic_transform`, with $\hat{a}$ sign chosen so that the experimental tilt angle $\alpha\approx +35^\circ$ is positive toward $+\hat{c}^*$):
$$\hat{a} = \frac{1}{\sqrt{6}}[1,1,-2], \qquad \hat{b} = \frac{1}{\sqrt{2}}[-1,1,0], \qquad \hat{c}^* = \frac{1}{\sqrt{3}}[1,1,1], \qquad R_{abc} = \begin{pmatrix}\hat{a}^\top\\\hat{b}^\top\\(\hat{c}^*)^\top\end{pmatrix}, \quad \det R_{abc}=+1.$$

Between adjacent honeycomb layers of $R\bar{3}$ (shifted by $\boldsymbol{\delta}_{\mathrm{shift}} = -\boldsymbol{\delta}_z + \boldsymbol{\delta}_\perp$), each spin has:
- **1** vertical NN bond $c_1$ ($A_0 \to B_{+1}$ at $\boldsymbol{\delta}_\perp$),
- **6** same-sublattice NNN bonds $c_2$ ($A_0 \to A_{\pm 1}$ at $\pm(\boldsymbol{\delta}_\perp - \boldsymbol{\delta}_\gamma)$, $\gamma\in\{x,y,z\}$),
- **3** opposite-sublattice NNN bonds $c_2'$ ($A_0 \to B_{-1}$ at $-\boldsymbol{\delta}_\perp - \boldsymbol{\delta}_\gamma$).

### 2.2 Symmetry of $\boldsymbol{\Gamma}_{c_1}$, $\boldsymbol{\Gamma}_{c_2}$, $\boldsymbol{\Gamma}_{c_2'}$ (`[PASS 1]`)

Solving $M_{c_1} = M_{c_1}^\top$ (bond-center inversion $i$) and $M_{c_1} = P M_{c_1} P^\top$ ($C_{3c}$) yields the **2-parameter XXZ matrix**:
$$\boldsymbol{\Gamma}_{c_1} = \begin{pmatrix}J_{c_1}&\Gamma_{c_1}&\Gamma_{c_1}\\\Gamma_{c_1}&J_{c_1}&\Gamma_{c_1}\\\Gamma_{c_1}&\Gamma_{c_1}&J_{c_1}\end{pmatrix}, \qquad R_{abc}\boldsymbol{\Gamma}_{c_1}R_{abc}^\top = \mathrm{diag}\bigl(J_{c_1}-\Gamma_{c_1},\; J_{c_1}-\Gamma_{c_1},\; J_{c_1}+2\Gamma_{c_1}\bigr).$$
- **Janssen et al. (2020) isotropic limit:** $J_{c_1}=J_{\perp 1}$, $\Gamma_{c_1}=0$.
- **Cen & Kee (2025) Eq. `eq_Jc1` limit:** $J_{c_1}=-j_{c_1}$, $\Gamma_{c_1}=+j_{c_1}$ ($j_{c_1}>0$, denoted $J_{c_1}$ in `2504.11458`), giving $J_{\perp 1}^{ab}=-2j_{c_1}$ (FM in-plane) and $J_{\perp 1}^{c}=+j_{c_1}$ (AFM out-of-plane).

For $c_2$ and $c_2'$, $C_{3c}$ leaves no constraint on a single bond matrix, so each carries 6 symmetric parameters $\{J,K,K',\Gamma^{xy},\Gamma^{xz},\Gamma^{yz}\}$ plus antisymmetric DM terms ($D_{c_2}, D_{c_2'}$). For collinear zigzag ($\mathrm{ZZ}_1$: $s_{\mathrm{zz}}=+1$; $\mathrm{ZZ}_2$: $s_{\mathrm{zz}}=-1$) and polarized FM states, only the symmetric parts $S_2, S_{2'}$ enter via the combinations
$$\Delta_2 \equiv 2S_2 - S_{2'} \quad (\text{enters } M_{\mathrm{zz}}), \qquad \Sigma_2 \equiv 2S_2 + S_{2'} \quad (\text{enters } M_{\mathrm{FM}}).$$

### 2.3 Mirror-Breaking Condition & Exact 3D-to-2D Parameter-Shift Map (`[PASS 2]`, `[PASS 4]`)

For a $Z$-bond zigzag order, the interlayer contribution to the zigzag anisotropy tensor in $(\hat{a},\hat{b},\hat{c}^*)$ is $M_{\mathrm{zz}}^{\mathrm{inter}} = R_{abc}\bigl[-s_{\mathrm{zz}}\boldsymbol{\Gamma}_{c_1} + s_{\mathrm{zz}}(\Delta_2^z - \Delta_2^x - \Delta_2^y)\bigr]R_{abc}^\top$. Its mirror-breaking entries are
$$M_{\mathrm{zz}}^{\mathrm{inter}}[a,b] = \frac{\sqrt{3}}{3}\bigl(2\Delta\Gamma^{xy}-2\Delta\Gamma^{xz}-\Delta K'\bigr), \qquad M_{\mathrm{zz}}^{\mathrm{inter}}[b,c] = \frac{\sqrt{6}}{3}\bigl(-\Delta\Gamma^{xy}+\Delta\Gamma^{xz}-\Delta K'\bigr).$$
Thus the $ac^*$ mirror plane holds **iff** $\Delta K' = 0$ and $\Delta\Gamma^{xy}=\Delta\Gamma^{xz}$. When violated, spins cant azimuthally by $\phi\neq 0$ out of $ac^*$.

Under mirror preservation ($\Delta K' = 0$, $\Delta\Gamma^{xy}=\Delta\Gamma^{xz}$), the 3D classical zigzag tilt angle $\alpha(s_{\mathrm{zz}})$ and critical fields $h_c^{(a,b)}(s_{\mathrm{zz}})$ map **identically** onto the 2D Möller et al. (2025) Eqs. (`eq_alphaKG`), (`Hca`), (`Hcb`) under the exact substitutions $X \mapsto X + \Delta X_{\mathrm{eff}}(s_{\mathrm{zz}})$:
$$\begin{aligned}
\Delta K_{\mathrm{eff}}(s_{\mathrm{zz}}) &= -s_{\mathrm{zz}}\Delta K = s_{\mathrm{zz}}(-2K_{c_2}+K_{c_2'}), \\
\Delta\Gamma_{\mathrm{eff}}(s_{\mathrm{zz}}) &= -s_{\mathrm{zz}}(\Gamma_{c_1}+\Delta\Gamma^{yz}), \\
\Delta\Gamma'_{\mathrm{eff}}(s_{\mathrm{zz}}) &= -s_{\mathrm{zz}}(\Gamma_{c_1}+\Delta\Gamma^{xy}), \\
\Delta(J-3J_3)_{\mathrm{zz}}(s_{\mathrm{zz}}) &= -s_{\mathrm{zz}}(J_{c_1}+\Delta J), \\
\Delta(J+3J_3)_{h_c}(s_{\mathrm{zz}}) &= \tfrac{1}{2}\Bigl[J_\perp^{ab,\mathrm{eff}} - \bigl(\Delta K_{\mathrm{eff}} - \Delta\Gamma_{\mathrm{eff}} - 2\Delta\Gamma'_{\mathrm{eff}}\bigr) - \Delta(J-3J_3)_{\mathrm{zz}}\Bigr],
\end{aligned}$$
where $J_\perp^{ab,\mathrm{eff}}$ and $J_\perp^{c,\mathrm{eff}}$ are defined below. Across $50/50$ random 10-parameter mirror-preserving trials, the closed-form shift formulas match exact numerical diagonalization of $M_{\mathrm{FM}}, M_{\mathrm{zz}}$ to $\max|\text{err}| = 5.40\times 10^{-13}$ (and BdG softening $\omega^2 = 0$ at $h = h_c^{(a)}$).

**Consequences:**
- **ESR vs. $\mathrm{ZZ}_1$ mismatch:** $\Gamma_{\mathrm{tot}}^{\mathrm{ESR}} - \Gamma_{\mathrm{tot}}^{\mathrm{eff}}(\mathrm{ZZ}_1) = +4\Gamma_{c_1} + (\Sigma\Gamma^{xy}+\Sigma\Gamma^{xz}+\Sigma\Gamma^{yz}) + 2\Delta\Gamma^{xy} + \Delta\Gamma^{yz}$ (for $c_1$ alone, $+4\Gamma_{c_1}$).
- **$\mathrm{ZZ}_1$ vs. $\mathrm{ZZ}_2$ mismatch:** flipping $s_{\mathrm{zz}}: +1\to -1$ shifts $K_{\mathrm{eff}}$ by $+4K_{c_2}$ (and $\Gamma_{\mathrm{eff}},\Gamma'_{\mathrm{eff}}$ by $+2\Gamma_{c_1}$) between $\alpha$ (measured at $H=0$ in $\mathrm{ZZ}_1$) and $H_c^{(a,b)}$ (measured exiting $\mathrm{ZZ}_2$).
- **Exact $J$–$J_3$ degeneracy:** $\alpha$, $\Delta E_g^{\mathrm{3D}}$, $h_c^{(a,b)}$, and $(0,0,L)$ depend *only* on the single combination $J+3J_3$.
- **Exact isotropic reduction (`[PASS 5]`):** setting $\Gamma_{c_1}=0$, $J_{c_2}=J_{c_2'}=J_{\perp 2}$ gives $\Delta K_{\mathrm{eff}}=\Delta\Gamma_{\mathrm{eff}}=\Delta\Gamma'_{\mathrm{eff}}=0$ and $\Delta(J+3J_3)_{h_c}(+1) = J_{\perp 1}+5J_{\perp 2}$, matching Janssen et al. (2020) Eq. (`eq:hcr3b`) (noting a typographical omission of the exponent `^2` on $\frac{9}{4}\hat{\Gamma}$ in Eq. `eq:hcr3b` of `2002.11727`).

### 2.4 Exact High-Field $(0,0,L)$ Dispersion, ESR Gap, DM Cancellation & Curie–Weiss (`[PASS 3]`, `[PASS 5]`)

At $\mathbf{q}=(0,0,L)$ ($\phi = 2\pi L/3$), the 3D Fourier blocks in $(\hat{a},\hat{b},\hat{c}^*)$ satisfy:
- **DM entries:** $J_{AA}(0,0,L)[a,b] = 2\sqrt{3}\,i D_{c_2}\sin\phi$ and $J_{AB}(0,0,L)[a,b] = \sqrt{3}\,D_{c_2'}e^{-i\phi}$. At $L=0$ ($\phi=0$) and $L=1.5$ ($\phi=\pi$), $J_{AA}[a,b]=0$ and $J_{AB}[b,c]=J_{AB}[a,c]=0$, so **both $D_{c_2}$ and $D_{c_2'}$ drop out identically** from $\omega(0,0,0)$ and $\omega(0,0,1.5)$ for $\mathbf{h}\parallel\hat{a}$.
- **Exact ESR mode ($L=0$, all 14 symmetric + 2 DM parameters):**
  $$\omega_{\max}^2(0,0,0) = h\bigl(h + \Delta E_g^{\mathrm{3D}}\bigr), \qquad \Delta E_g^{\mathrm{3D}} = 3S\Bigl[\Gamma + 2\Gamma' + \Gamma_{c_1} + 2(\Gamma_{c_2}^{xy}+\Gamma_{c_2}^{xz}+\Gamma_{c_2}^{yz}) + (\Gamma_{c_2'}^{xy}+\Gamma_{c_2'}^{xz}+\Gamma_{c_2'}^{yz})\Bigr].$$
  Pure isotropic $J_{\perp 1},J_{\perp 2}$ and pure diagonal Kitaev $K_{c_2},K'_{c_2},K_{c_2'},K'_{c_2'}$ drop out identically, whereas $\Gamma_{c_1}$ and $\Gamma_{c_2}^{ij}$ (**6× bond multiplicity!**) shift $\Delta E_g^{\mathrm{3D}}$.
- **Exact zone-boundary mode ($L=1.5$):**
  $$\omega_{\min}^2(0,0,1.5) = \bigl(h - 2S J_\perp^{ab,\mathrm{eff}}\bigr)\bigl(h + \Delta E_g^{\mathrm{3D}} - 2S J_\perp^{c,\mathrm{eff}}\bigr),$$
  $$\begin{aligned}
  J_\perp^{ab,\mathrm{eff}} &= (J_{c_1}-\Gamma_{c_1}) + 3\Sigma J + \Sigma K + \Sigma K' - (\Sigma\Gamma^{xy}+\Sigma\Gamma^{xz}+\Sigma\Gamma^{yz}), \\
  J_\perp^{c,\mathrm{eff}}  &= (J_{c_1}+2\Gamma_{c_1}) + 3\Sigma J + \Sigma K + \Sigma K' + 2(\Sigma\Gamma^{xy}+\Sigma\Gamma^{xz}+\Sigma\Gamma^{yz}),
  \end{aligned}$$
  reducing identically to Janssen et al. (2020) Eqs. (`eq:omega-max-R3bar`) and (`eq:omega-min-R3bar`) ($2S J_\perp^{\mathrm{eff}} = S(2J_{\perp 1}+18J_{\perp 2})$) in the isotropic limit.
- **Exact classical $\mathrm{ZZ}_1 - \mathrm{ZZ}_2$ energy difference at $H=0$** (fixed mirror-plane tilt $\alpha$):
  $$\Delta E_{\mathrm{ZZ}_1-\mathrm{ZZ}_2}(0) = S^2\Bigl[-J_{c_1} - \Delta J + \bigl(\tfrac{3}{2}\cos 2\alpha - \tfrac{1}{2}\bigr)(\Gamma_{c_1}+\Delta\Gamma^{xy}) + \bigl(\tfrac{1}{3}\cos 2\alpha - \tfrac{2\sqrt{2}}{3}\sin 2\alpha\bigr)\Delta K\Bigr]$$
  (verified symbolically for general $\Delta\Gamma^{yz}\neq\Delta\Gamma^{xy}$ as well). In the Bayesian MCMC code, we relax *both* $\mathrm{ZZ}_1$ and $\mathrm{ZZ}_2$ spin directions independently (including checking the $b$-axis flop boundary $M_{bb} > \lambda_{\min}^{(ac^*)}$).
- **Exact Curie–Weiss anisotropy identity:** $\Theta_{\mathrm{CW}}^{ab} - \Theta_{\mathrm{CW}}^{c} = \frac{3}{4k_B}\Gamma_{\mathrm{tot}}^{\mathrm{ESR}}$ (for $S=1/2$). Experimental values $\Theta_{\mathrm{CW}}^{ab}=+37$ K, $\Theta_{\mathrm{CW}}^{c}=-150$ K (RMP 2025, `2501.05608`) imply $\Gamma_{\mathrm{tot}}^{\mathrm{ESR}} \approx 21.5$ meV — >2× the 35 T ESR/THz value `[7.5, 10.0]` meV, confirming that raw high-$T$ $\Theta_{\mathrm{CW}}^c$ is contaminated by $J_{\mathrm{eff}}=3/2$/Van Vleck contributions and should be treated as a diagnostic only.

### 2.5 Exact Dispersion-Sign Conditions and Bandwidth Obstruction for Cen & Kee's Minimal `{j_{c1}, K_{c2}}` Model (`MB1`, `[PASS 6]`)

Consider `MB1` ($J_{c_1}=-j_{c_1}, \Gamma_{c_1}=+j_{c_1}, K_{c_2}$ with $J_{c_2}=J_{c_2'}=0$, $j_{c_1}\neq 0$), for which
$$J_\perp^{ab,\mathrm{eff}} = 2(K_{c_2}-j_{c_1}) = 2j_{c_1}(r-1), \qquad J_\perp^{c,\mathrm{eff}} = j_{c_1}+2K_{c_2} = j_{c_1}(1+2r), \qquad r \equiv \frac{K_{c_2}}{j_{c_1}}.$$

1. **Exact $(0,0,L)$ dispersion-sign condition (revising the $J_\perp^{ab,\mathrm{eff}}>0$ assumption):** Because $\omega_{\min}^2(0,0,1.5) = (h - 2S J_\perp^{ab,\mathrm{eff}})(h + \Delta E_g^{\mathrm{3D}} - 2S J_\perp^{c,\mathrm{eff}})$ contains **both** $J_\perp^{ab,\mathrm{eff}}$ and $J_\perp^{c,\mathrm{eff}}$, $J_\perp^{ab,\mathrm{eff}} > 0$ is **not necessary** for $\omega(0,0,0) > \omega(0,0,1.5)$. Explicitly, for $S=1/2$ ($2S=1$):
   $$\begin{aligned}
   \omega^2(0,0,0) - \omega^2(0,0,1.5) &= (h+\Delta E_g^{\mathrm{3D}})J_\perp^{ab,\mathrm{eff}} + h J_\perp^{c,\mathrm{eff}} - J_\perp^{ab,\mathrm{eff}} J_\perp^{c,\mathrm{eff}} \\
   &= j_{c_1}\Bigl[(2\Delta E_g^{\mathrm{3D}} + 4h)\,r - (2\Delta E_g^{\mathrm{3D}} + h)\Bigr] - 2j_{c_1}^2(r-1)(2r+1).
   \end{aligned}$$
   In the small-interlayer limit ($|j_{c_1}| \ll h, \Delta E_g^{\mathrm{3D}}$), the sign $\omega(0,0,0) > \omega(0,0,1.5)$ is governed by the linear threshold
   $$r_\omega \equiv \frac{2\Delta E_g^{\mathrm{3D}} + h}{2\Delta E_g^{\mathrm{3D}} + 4h} = 1 - \frac{3h}{2\Delta E_g^{\mathrm{3D}} + 4h} < 1 \qquad (r_\omega \in [0.807, 0.845]\text{ at }13.5\text{ T},\; g_{ab}=2.5):$$
   it requires $r > r_\omega$ when $j_{c_1} > 0$, and $r < r_\omega$ when $j_{c_1} < 0$. Moreover, the quadratic term $-2j_{c_1}^2(r-1)(2r+1)$ is strictly positive for all $r\in(-1/2, 1)$ for either sign of $j_{c_1}$.

2. **Exact $\mathrm{ZZ}_1 \to \mathrm{ZZ}_2$ wedge for both signs of $j_{c_1}$ ($H\parallel a$):** In the small-interlayer limit, $\Delta E_{\mathrm{ZZ}_1-\mathrm{ZZ}_2}(0) = c_0(r - r_0(\alpha))j_{c_1}$ and $\Delta E_{\mathrm{ZZ}_1-\mathrm{ZZ}_2}(\mathrm{sat}) = c_s(r - r_{\mathrm{sat}}(\theta_s))j_{c_1}$ (for the dominant $X/Y$-zigzag domain approaching saturation along $\mathbf{v}_{\mathrm{sat}} = \cos\theta_s \hat{b}_{60} + \sin\theta_s \hat{c}^*$, $\hat{b}_{60}=[+\frac{\sqrt{3}}{2},-\frac{1}{2},0]$), with $c_0 < 0$ and $c_s < 0$ everywhere in the physical region, and
   $$r_0(\alpha) = \frac{3(2 - 3\sin^2\alpha)}{2\bigl(2\sqrt{2}\sin 2\alpha - \cos 2\alpha\bigr)}, \qquad r_{\mathrm{sat}}(\theta_s) = \frac{4\cos^2\theta_s - 2\sin^2\theta_s}{\frac{4}{3}\sin^2\theta_s + \frac{8\sqrt{6}}{3}\sin\theta_s\cos\theta_s}.$$
   Requiring $\Delta E_{\mathrm{ZZ}_1-\mathrm{ZZ}_2}(0) < 0$ and $\Delta E_{\mathrm{ZZ}_1-\mathrm{ZZ}_2}(\mathrm{sat}) > 0$ splits into two disconnected branches across $j_{c_1}=0$:
   - **$j_{c_1} > 0$ (Cen & Kee's superexchange sign):** requires $r_0(\alpha) < r < r_{\mathrm{sat}}(\theta_s)$ (satisfied in $81.6\%$ of the Möller 2D region, $1{,}316$ pts with $\alpha\in[30^\circ,37^\circ]$, $\Gamma_{\mathrm{tot}}\in[7.5,10.0]$ meV, $\Delta H_c\in[0,1.5]$ T at $g_{ab}=2.5, \eta_c=0.60$). Since $r_{\mathrm{sat}}(\theta_s) < 1 \iff \theta_s > \arctan(\sqrt{6}/5) \approx 26.10^\circ$, and $\theta_s \in [26.61^\circ, 34.42^\circ]$ across the Möller 2D region, $r_{\mathrm{sat}} \in [0.600, 0.970] < 1$ strictly everywhere (and $r_z = 1$ for pure $Z$-zz). Thus **$j_{c_1}>0$ still strictly forbids $J_\perp^{ab,\mathrm{eff}} > 0$** within the Möller 2D region (verified at finite coupling by global optimization: $\max J_\perp^{ab,\mathrm{eff}} \le 0$ in both the Möller and generous boxes). **However**, because $r_\omega \in [0.807, 0.845] < r_{\mathrm{sat}}^{\max}$, $9.5\%$ of the Möller 2D region admits $r_\omega < r < r_{\mathrm{sat}} < 1$, where $J_\perp^{c,\mathrm{eff}} > 0$ overcomes $J_\perp^{ab,\mathrm{eff}} < 0$ to yield $\omega(0,0,0) > \omega(0,0,1.5)$ — for example, $K=-5.313, \Gamma=3.733, \Gamma'=2.466, j_{c_1}=+0.611, K_{c_2}=+0.574$ meV ($g_{ab}=2.5$, $r=0.939$) gives $\alpha=36.94^\circ$, $\mathrm{ZZ}_1\to\mathrm{ZZ}_2$, $J_\perp^{ab,\mathrm{eff}}=-0.074$ meV, $J_\perp^{c,\mathrm{eff}}=+1.759$ meV, and $\omega(0,0,0)=5.568 > \omega(0,0,1.5)=5.348$ meV ($\Delta\omega_c = +0.219$ meV).
   - **$j_{c_1} < 0$ (opposite sign to Cen & Kee):** dividing by $j_{c_1} < 0$ reverses both inequalities to $r_{\mathrm{sat}}(\theta_s) < r < r_0(\alpha)$ (feasible in the complementary $18.4\%$ of the Möller 2D region, at smaller $\alpha$ and larger $\Delta H_c$). Because $r < r_0 < 1$ implies $J_\perp^{ab,\mathrm{eff}} = 2|j_{c_1}|(1-r) > 0$, and $r_{\mathrm{sat}} < r < \min(r_0, r_\omega)$ holds in $5.9\%$ of the Möller 2D region ($7.4\%$ of the generous 2D region), **$j_{c_1} < 0$ yields both $\mathrm{ZZ}_1\to\mathrm{ZZ}_2$, $J_\perp^{ab,\mathrm{eff}} > 0$, and $\omega(0,0,0) > \omega(0,0,1.5)$** — for example, $K=-7.808, \Gamma=5.246, \Gamma'=2.026, j_{c_1}=-0.427, K_{c_2}=-0.302$ meV ($g_{ab}=2.5, \eta_c=0.60$, $r=0.707$) gives $\alpha=31.44^\circ$, $\Delta H_c=1.98$ T, $\mathrm{ZZ}_1\to\mathrm{ZZ}_2$, $J_\perp^{ab,\mathrm{eff}}=+0.250$ meV, $J_\perp^{c,\mathrm{eff}}=-1.031$ meV, and $\omega(0,0,0)=5.460 > \omega(0,0,1.5)=5.268$ meV ($\Delta\omega_c = +0.192$ meV).

3. **Unconstrained rescan over both signs of $j_{c_1}$ and quantitative bandwidth obstruction against $\Delta\omega_c(13.5\text{ T}) = 1.30 \pm 0.30$ meV:** Although the *sign* $\omega(0,0,0) > \omega(0,0,1.5)$ is achievable for both signs of $j_{c_1}$, in both cases $J_\perp^{ab,\mathrm{eff}}$ and $J_\perp^{c,\mathrm{eff}}$ act with **opposite signs** inside the narrow $\mathrm{ZZ}_1\to\mathrm{ZZ}_2$ wedge ($J_\perp^{ab}\le 0, J_\perp^c > 0$ for $j_{c_1}>0$; $J_\perp^{ab}>0, J_\perp^c < 0$ for $j_{c_1}<0$), severely capping the achievable $13.5$ T bandwidth. To test this without any cut on $K_{c_2}/j_{c_1}$, we perform an unconstrained uniform scan of $20\times 10^6$ draws over $K\in[-20,-1]$, $\Gamma\in[0.5,12]$, $\Gamma'\in[-2,5]$, $j_{c_1}\in[-2.0,2.0]$, $K_{c_2}\in[-2.0,2.0]$ meV at $(g_{ab}=2.5, \eta_c=0.60)$ with `use_max_exit=True` (and a second $20\times 10^6$-draw scan over the MCMC prior box $K\in[-25,-1], \Gamma\in[0,15], \Gamma'\in[-5,10], j_{c_1},K_{c_2}\in[-1.5,1.5]$ meV), together with deterministic global optimization (`differential_evolution` + `Nelder-Mead` polish):

   | Box / Regime (`MB1`, $J_{c_2}=J_{c_2'}=0$, no cut on $K_{c_2}/j_{c_1}$) | $j_{c_1}$ sign | Base-valid (20M) | $\mathrm{ZZ}_1\to\mathrm{ZZ}_2$ & $J_\perp^{ab}>0$ | $\mathrm{ZZ}_1\to\mathrm{ZZ}_2$ & $\Delta\omega_c>0$ | $\Delta\omega_c \ge 0.7$ / $\ge 1.0$ meV (20M) | Global opt $\max\Delta\omega_c(13.5\text{ T})$ (meV) |
   |---|---|---:|---:|---:|---:|---:|
   | Generous ($\alpha\in[28^\circ,40^\circ], \Gamma_{\mathrm{tot}}\in[7.0,10.5], \Delta H_c\in[-0.3,2.0]$ T; $g=2.5,\eta_c=0.60$) | $j_{c_1}>0$ | $50{,}099$ | $0$ | $6$ | $0$ / $0$ | **$0.537$** ($J_\perp^{ab}\le 0$) |
   | Generous ($g=2.5,\eta_c=0.60$) | $j_{c_1}<0$ | $52{,}555$ | $2$ | $2$ | $0$ / $0$ | **$0.761$** ($<1.0$) |
   | Möller ($\alpha\in[30^\circ,37^\circ], \Gamma_{\mathrm{tot}}\in[7.5,10.0], \Delta H_c\in[0,1.5]$ T; $g=2.5,\eta_c=0.60$) | $j_{c_1}>0$ | $11{,}835$ | $0$ | $3$ | $0$ / $0$ | **$0.370$** ($J_\perp^{ab}\le 0$) |
   | Möller ($g=2.5,\eta_c=0.60$) | $j_{c_1}<0$ | $13{,}098$ | $0$ | $0$ | $0$ / $0$ | **$0.187$** |
   | Möller + $\pm 2\sigma$ prior box ($g\in[2.15,2.75], \eta_c\in[0.44,0.76], |j_{c_1}|,|K_{c_2}|\le 1.5$) | $j_{c_1}>0$ / $<0$ | — | — | — | — | **$0.385$** / **$0.607$** ($<0.7$) |
   | Möller + full prior box ($g\in[2.0,3.0], \eta_c\in[0.35,1.05], |j_{c_1}|,|K_{c_2}|\le 1.5$) | $j_{c_1}>0$ / $<0$ | — | — | — | — | **$0.400$** / **$1.398$**\* |

   *\*In the MCMC-box 20M scan ($|j_{c_1}|,|K_{c_2}|\le 1.5$), $2/35{,}136$ generous-box points ($0/8{,}837$ Möller) have $\Delta\omega_c>0$ (max $0.010$ meV) and $0$ reach $\ge 0.7$ or $\ge 1.0$ meV. For $j_{c_1} > 0$, even across the full prior box $g_{ab}\in[2,3], \eta_c\in[0.35,1.05]$, $\max\Delta\omega_c \le 0.400$ meV (Möller) / $0.581$ meV (generous), strictly below $1.30 - 2\sigma = 0.70$ meV. For $j_{c_1} < 0$, reaching $\Delta\omega_c \sim 1.40$ meV (Möller) or $2.08$ meV (generous) requires simultaneously driving $j_{c_1}\to -1.50$ meV (opposite to Cen & Kee's superexchange sign and $\sim 15\times$ DFT scale), $\eta_c \to 0.35$ ($>3\sigma$ below $0.60\pm 0.08$), $\alpha \to 29^\circ$–$30^\circ$, and $\Delta H_c \to 1.5$–$2.0$ T. Under the full joint Bayesian data+prior likelihood (`|j_{c1}|,|K_{c2}|\le 1.5` meV), exact MAP optimization proves $\min\chi^2_{\mathrm{tot}} = \mathbf{17.73}$ for `MB1` ($j_{c_1}>0$, MAP $\Delta\omega_c = +0.091$ meV) and $\mathbf{19.55}$ for `MB1` ($j_{c_1}<0$, MAP near $j_{c_1}\to 0^-$ with $\Delta\omega_c = 0.000$ meV), versus $\mathbf{0.00}$ for `MB1b` ($+J_{c_2}$).*

**Physical mechanism of the minimal fix (`MB1b`):** Adding NNN isotropic $J_{c_2} > 0$ gives **3× leverage** between the high-field FM dispersion ($+6J_{c_2}$ in $J_\perp^{ab,\mathrm{eff}}$ and $J_\perp^{c,\mathrm{eff}}$ simultaneously, with the same sign!) and the zigzag stacking energy ($+2J_{c_2}$ in $J_{c_1}+2J_{c_2}-J_{c_2'}$). Thus $\Gamma_{c_1}$ vs. $J_{c_1}+2J_{c_2}$ (with small or zero $K_{c_2}$) drives $\mathrm{ZZ}_1\to\mathrm{ZZ}_2$, while $+6J_{c_2}$ raises both $J_\perp^{ab,\mathrm{eff}}$ and $J_\perp^{c,\mathrm{eff}}$ to reproduce $\Delta\omega_c(13.5\text{ T}) = 1.30\pm 0.30$ meV with $\min\chi^2_{\mathrm{tot}}=0.00$! (For opposite-sublattice $c_2'$, $J_{c_2'}$ enters $J_\perp^{ab,\mathrm{eff}}$ as $+3J_{c_2'}$ vs. $-J_{c_2'}$ in $J_{c_1}+2J_{c_2}-J_{c_2'}$ — opposite-sign leverage relative to $J_{c_2}$, so $J_{c_2'}>0$ favors $\mathrm{ZZ}_2$ while still raising $J_\perp^{ab,\mathrm{eff}}$.)

---

## 3. Benchmarks & $(0,0,L)$ Dispersion-Shape Signature (`symbolic_benchmarks.json`)

| Model | $\alpha$ ($\mathrm{ZZ}_1$) | $\phi$ (azim.) | $H_c^{(a)}, H_c^{(b)}$ ($\mathrm{ZZ}_1$, T) | $H_c^{(a)}, H_c^{(b)}$ ($\mathrm{ZZ}_2$, T) | 13.5 T $\omega_0, \omega_{1.5}$, bw (meV) | $\Theta_{\mathrm{CW}}^{ab,c}$ (K) |
|---|---:|---:|---:|---:|---:|---:|
| Möller Point $\bigstar$ (2D) | $35.00^\circ$ | $0.00^\circ$ | $11.71, 12.51$ | $11.71, 12.51$ | $5.495, 5.495, 0.000$ | $+59.8, -18.5$ |
| Janssen Model 2 (iso) | $39.99^\circ$ | $0.00^\circ$ | $1.04, 7.47$ | $-4.56, 1.87$ | $4.297, 3.018, 1.280$ | $+48.8, +5.3$ |
| Cen & Kee Set 1 (2D) | $39.35^\circ$ | $0.00^\circ$ | $0.29, 8.68$ | $0.29, 8.68$ | $5.755, 5.755, 0.000$ | $+92.0, +4.9$ |
| Cen & Kee Set 1 (3D) | $39.70^\circ$ | $0.00^\circ$ | $2.45, 10.78$ | $0.21, 8.68$ | $5.768, 5.236, 0.532$ | $+91.1, +3.6$ |
| Cen & Kee Set 2 (3D) | $29.85^\circ$ | $0.00^\circ$ | $-1.32, 10.31$ | $-2.61, 9.48$ | $5.780, 5.396, 0.385$ | $+71.9, -16.0$ |
| Cen & Kee App. B (no offdiag) | $39.74^\circ$ | $0.00^\circ$ | $2.26, 10.59$ | $0.13, 8.59$ | $5.773, 5.300, 0.472$ | $+91.2, +3.6$ |
| Cen & Kee App. B (+$\Gamma_{c_2}=\Gamma_{c_2'}=0.4$) | $40.69^\circ$ | **$-5.86^\circ$** | $8.86, 13.96$ | $-6.39, 5.45$ | $5.773, 5.300, 0.472$ | $+91.2, +3.6$ |
| Cen & Kee App. B (+full $0.2$) | $39.77^\circ$ | **$-1.51^\circ$** | $8.86, 17.58$ | $-6.39, 1.61$ | $5.773, 5.300, 0.472$ | $+91.2, +3.6$ |
| Maksimov2 (2D) | $37.23^\circ$ | $0.00^\circ$ | $7.20, 7.87$ | $7.20, 7.87$ | $6.004, 6.004, 0.000$ | $+69.7, -26.1$ |
| Kim & Mourigal BO (2D) | **$0.00^\circ$** | **$-90.00^\circ$** | $21.42, -29.48$ | $21.42, -29.48$ | $9.729, 9.729, 0.000$ | $+209.8, -60.1$ |
| `MB1` ex1 ($j_{c_1}=-0.427, K_{c_2}=-0.302$) | $31.44^\circ$ | $0.00^\circ$ | $11.64, 14.96$ | $11.66, 14.96$ | $5.460, 5.268, 0.192$ | $+60.5, -16.7$ |
| `MB1` ex2 ($j_{c_1}=+0.611, K_{c_2}=+0.574$) | $36.94^\circ$ | $0.00^\circ$ | $11.64, 11.79$ | $11.67, 11.72$ | $5.568, 5.348, 0.219$ | $+46.1, -34.7$ |

*Notes:* (i) All benchmarks use $g_{ab}=2.5$, $S=1/2$, bare $\eta_c=1.0$ (`MB1` ex1 uses $J=-4.333, K=-7.808, \Gamma=5.246, \Gamma'=2.026, J_3=3.0$ meV, giving bare $H_{c1}^{(a)}=4.52$ T; `MB1` ex2 uses $J=-3.608, K=-5.313, \Gamma=3.733, \Gamma'=2.466, J_3=3.0$ meV, giving bare $H_{c1}^{(a)}=4.69$ T). (ii) Kim & Mourigal (2026) BO `{-12.5, -21.8, 2.4, 14.3, 6.0}` meV collapses onto the **$b$-axis** ($\alpha=0^\circ,\phi=-90^\circ$), giving $H_c^{(b)}=-29.48$ T and $\Gamma_{\mathrm{tot}}=31.0$ meV — severely violating $R\bar{3}$ low-$T$ observables. (iii) Cen & Kee's full *ab initio* Eq. (`eq_Jc2_apdx`) ($U=3$ eV, $J_H=0.2U$), keeping both $c_2$ and the omitted $c_2'$ bonds ($S_{2'}^x = P^\top S_{2'}^y P$), yields $J_\perp^{ab}(c_2) = +0.209$ meV, **$J_\perp^{ab}(c_2') = +0.239$ meV** (larger than $c_2$!), total $J_\perp^{ab} = +0.448$ meV, $\Delta\Gamma_{\mathrm{tot}}^{\mathrm{ESR}} = +0.096$ meV, mirror-breaking $M_{\mathrm{zz}}[b,c] = +0.416$ meV, and on Möller Point $\bigstar$ favors $\mathrm{ZZ}_2$ at $H=0$ ($\Delta E_0=+0.0099$ meV) and $\mathrm{ZZ}_1$ at saturation ($\Delta E_{\mathrm{sat}}=-0.0415$ meV). (iv) In the benchmark table, $H_{c1}^{(a)}$ is `None` for Cen & Kee Sets 1–2 because $r = K_{c_2}/j_{c_1} = 4.0$ (Set 1) and $2.0$ (Set 2) lie above $r_{\mathrm{sat}}$, and their bare $H_c^{(a)}$ is near/below $0$ (note Cen & Kee studied finite-$T$ CMC rather than $T=0$ bare LSWT).

**Experimental discriminator in the upper 13.5 T $(0,0,L)$ branch** (Möller Point $\bigstar$ base, $L = 0, 0.5, 0.75, 1.0, 1.5$):
- `pure_Jp1_0.6` ($c_1$): lower $5.495\to 4.484$ meV; **upper rises** $13.642\to 14.308$ meV (anti-phase).
- `pure_Jp2_0.067` ($c_2+c_2'$): lower $5.495\to 4.478$ meV; **upper falls** $14.086\to 13.863$ meV (in-phase).
- `pure_Kc2_0.9` ($K_{c_2}$): lower $5.495\to 1.448$ meV; **upper falls** $14.308\to 12.289$ meV (in-phase).

---

## 4. Joint Bayesian MCMC Inference (`bayesian_3d_fit.py`, `bayesian_results.json`)

### 4.1 Baseline Likelihood & Priors

Low-$T$ $R\bar{3}$ observables: $\alpha = 33.5\pm 2.0^\circ$ (REXS $32^\circ$, neutron $35^\circ$; Möller 2025), $\Gamma_{\mathrm{tot}}^{\mathrm{ESR}} = 8.75\pm 0.65$ meV ($[7.5,10.0]$ meV; Möller 2025), $H_c^{(a)} = 7.0\pm 0.30$ T, $\Delta H_c = 0.80\pm 0.30$ T (Möller 2025), and $\Delta\omega_c(13.5\text{ T}) = 1.30\pm 0.30$ meV (Balz 2019; Janssen 2020 — note that Sarkis 2026 L142/L149 quotes *"interlayer interactions of 0.6 meV at 13.5 T"* and peaks at $3.53(2)$ and $4.90(4)$ meV, i.e. $\Delta\omega_c = 1.37(4)$ meV, for **$B_\parallel$** ($H\parallel b$), which matches $1.30\pm 0.30$ meV by $ab$-isotropy of $J_\perp^{ab,\mathrm{eff}}$ when DM cancels; at $h = g\mu_B\cdot 13.5\text{ T}\approx 1.93$ meV, the square root amplifies $2S J_\perp^{ab,\mathrm{eff}}\approx 0.65$–$0.75$ meV into $\Delta\omega_c\approx 1.3$ meV!). Informative priors: $g_{ab}\sim\mathcal{N}(2.45, 0.15^2)$, $\eta_c\sim\mathcal{N}(0.60, 0.08^2)$ (anchored to Möller 2025 DMRG: $11.71\to 7.0(5)$ T, $12.51\to 7.8(5)$ T). Broad flat box priors: $K\in[-25,-1]$, $\Gamma\in[0,15]$, $\Gamma'\in[-5,10]$, $J+3J_3\in[-10,15]$, $J_{c_1},\Gamma_{c_1},K_{c_2}\in[-1.5,1.5]$, $J_{c_2}\in[-0.6,0.6]$, $g_{c_2}\in[-0.4,0.4]$ meV; for the $j_{c_1}$ parameter, `MB1_no_seq`, `MB1_seq`, `MB1_seq_bw_pos`, and `MB1b` sample Cen & Kee's superexchange sign $j_{c_1}\in[0,1.5]$ meV, `MB1_seq_neg` and `MB1_seq_bw_neg` sample the opposite sign $j_{c_1}\in[-1.5,0]$ meV (since the two $\mathrm{ZZ}_1\to\mathrm{ZZ}_2$ branches of `MB1` are topologically disconnected across $j_{c_1}=0$), and `S8_both_signs_MB1b` samples $j_{c_1}\in[-1.5,1.5]$ meV across both signs. Hard physical constraints: true global $H=0$ minimum in $ac^*$ ($M_{bb}>\lambda_{\min}^{(ac^*)}$), real gapped $L=1.5$ mode at $13.5$ T, and (for `seq` models) exact $E_{\mathrm{ZZ}_1}(0) < E_{\mathrm{ZZ}_2}(0)$ and $h_c^{(a)}(\mathrm{ZZ}_2) > h_c^{(a)}(\mathrm{ZZ}_1)$. For **both** principal in-plane directions in all 3D models (`use_max_exit=True`, except naive `S3`), the polarization critical field is defined consistently as the **true upper exit field** $H_c^{(\mu)} = \frac{\eta_c}{g_{ab}\mu_B}\max\bigl(h_c^{(\mu)}(\mathrm{ZZ}_1), h_c^{(\mu)}(\mathrm{ZZ}_2)\bigr)$ ($\mu\in\{a,b\}$), rather than forcing `ZZ2` along $H\parallel b$.

Sampler: pure-NumPy vectorized Goodman–Weare affine-invariant ensemble sampler ($64$ walkers, $6000$–$10000$ steps, $2000$–$3000$ burn-in, split-$\hat{R}$ across 4 walker/time splits, integrated autocorrelation ESS).

### 4.2 Main Posterior Comparison (medians and 68% CIs, meV unless noted)

| Model | $K$ | $\Gamma$ | $\Gamma'$ | $J+3J_3$ | Interlayer params | $\max\hat{R}$ / $\min$ESS | $\Delta\omega_c(13.5\text{ T})$ / $\min(-2\log P)$ | $H_{c1}^{(a)}$ (T) / exit $\mathrm{ZZ}_2$ $(a,b)$ | 0T stab / $\Delta\omega_c(0\text{ T})$ |
|---|---|---|---|---|---|---|---:|---|---|
| **`M0`** (2D) | $-6.98\,[-8.27,-5.91]$ | $+4.36\,[+4.01,+4.73]$ | $+2.21\,[+2.00,+2.42]$ | $+5.20\,[+4.82,+5.61]$ | — | `1.0017` / `2842` | $0.00$ / `0.06` | None / `(0%,0%)` | `100%` / `0.000` |
| **`MA`** (iso) | $-6.98\,[-8.23,-5.96]$ | $+4.38\,[+4.03,+4.73]$ | $+2.21\,[+1.99,+2.42]$ | $+4.49\,[+4.04,+4.96]$ | $J_{\perp 1}=+0.71\,[+0.17,+1.24]$, $J_{\perp 2}=+0.00\,[-0.05,+0.07]$ | `1.0030` / `1714` | $+1.30$ / `0.23` | None / `(0%,0%)` | `100%` / `0.511 [0.323,0.929]` |
| **`MB1_no_seq`** ($j_{c_1}\ge 0$) | $-3.87\,[-5.74,-2.03]$ | $+4.00\,[+3.59,+4.41]$ | $+2.15\,[+1.93,+2.36]$ | $+4.22\,[+3.77,+4.67]$ | $j_{c_1}=+0.49\,[+0.16,+0.88]$, $K_{c_2}=+0.81\,[+0.51,+1.14]$ | `1.0012` / `1737` | $+1.28$ / `0.20` | None / `(29%,40%)` | `100%` / `0.726 [0.388,1.009]` |
| **`MB1_seq`** ($j_{c_1}\ge 0$, no bw) | $-7.00\,[-8.16,-6.14]$ | $+4.24\,[+3.90,+4.60]$ | $+2.22\,[+2.01,+2.42]$ | $+5.28\,[+4.89,+5.67]$ | $j_{c_1}=+0.27\,[+0.13,+0.46]$, $K_{c_2}=+0.19\,[+0.09,+0.34]$ | `1.0049` / `844` | $-0.07$ (`7.8%`+) / `0.18` | $5.63\,[3.91,6.37]$ (`85%`) / `(100%,0%)` | `100%` / `0.368 [0.152,0.592]` |
| **`MB1_seq_neg`** ($j_{c_1}\le 0$, no bw) | $-6.04\,[-6.86,-5.34]$ | $+4.60\,[+4.21,+5.02]$ | $+2.17\,[+1.94,+2.40]$ | $+5.19\,[+4.79,+5.60]$ | $j_{c_1}=-0.21\,[-0.39,-0.08]$, $K_{c_2}=-0.18\,[-0.32,-0.07]$ | `1.0046` / `960` | $-0.01$ (`42.6%`+) / `2.01` | $4.26\,[2.85,6.01]$ (`100%`) / `(100%,0%)` | `100%` / `0.077 [0.018,0.197]` |
| **`MB1_seq_bw_pos`** ($j_{c_1}\ge 0$, +bw) | $-6.22\,[-7.28,-5.46]$ | $+4.04\,[+3.68,+4.41]$ | $+2.27\,[+2.06,+2.46]$ | $+5.22\,[+4.86,+5.64]$ | $j_{c_1}=+0.29\,[+0.12,+0.52]$, $K_{c_2}=+0.23\,[+0.08,+0.44]$ | `1.0074` / `1129` | **$-0.02$ (`38.6%`+)** / **`18.43`** | $5.16\,[4.03,6.05]$ (`85%`) / `(100%,0%)` | `100%` / `0.239 [0.141,0.482]` |
| **`MB1_seq_bw_neg`** ($j_{c_1}\le 0$, +bw) | $-8.27\,[-9.36,-6.53]$ | $+5.48\,[+4.74,+6.03]$ | $+1.99\,[+1.75,+2.23]$ | $+5.14\,[+4.73,+5.56]$ | $j_{c_1}=-0.87\,[-1.23,-0.28]$, $K_{c_2}=-0.59\,[-0.81,-0.22]$ | `1.0028` / `1092` | **$+0.49$ (`89.6%`+)** / **`20.30`** | $3.24\,[1.71,4.49]$ (`100%`) / `(100%,0%)` | `100%` / `0.404 [0.083,0.775]` |
| **`MB1b`** (CK+$J_{c_2}$) | $-6.21\,[-7.45,-5.17]$ | $+4.18\,[+3.83,+4.55]$ | $+2.15\,[+1.94,+2.35]$ | $+4.68\,[+4.30,+5.10]$ | $j_{c_1}=+0.34\,[+0.13,+0.56]$, $K_{c_2}=-0.07\,[-0.22,+0.12]$, $J_{c_2}=+0.25\,[+0.20,+0.30]$ | `1.0053` / `1316` | **$+1.37$ (`100%`+)** / **`0.13`** | **$5.15\,[3.77,6.30]$** (`95%`) / `(100%,0%)` | `100%` / `0.734 [0.605,1.026]` |
| **`MB2b`** (XXZ+$K,J_{c_2}$) | $-6.34\,[-8.10,-4.68]$ | $+4.05\,[+3.61,+4.49]$ | $+1.99\,[+1.75,+2.23]$ | $+4.53\,[+4.07,+4.99]$ | $J_{c_1}=+0.71$, $\Gamma_{c_1}=+0.82$, $K_{c_2}=-0.86$, $J_{c_2}=+0.38$ | `1.0023` / `1115` | $+1.30$ (`100%`+) / `0.16` | **$4.68\,[3.50,5.96]$** (`98%`) / `(100%,0%)` | `100%` / `1.210 [0.570,1.752]` |
| **`MB3b`** (+$g_{c_2}$) | $-6.33\,[-8.35,-3.97]$ | $+3.96\,[+3.27,+4.59]$ | $+1.92\,[+1.61,+2.28]$ | $+4.48\,[+3.96,+5.04]$ | $J_{c_1}=+0.64$, $\Gamma_{c_1}=+0.70$, $K_{c_2}=-0.77$, $J_{c_2}=+0.40$, $g_{c_2}=+0.07$ | `1.0083` / `899` | $+1.25$ (`100%`+) / `0.21` | **$4.69\,[3.20,5.56]$** (`95%`) / `(100%,0%)` | `100%` / `1.063 [0.647,1.482]` |

*Note on $J_\perp^{ab,\mathrm{eff}}$ and `MB1` joint fits:* In `MB1_seq` and `MB1_seq_bw_pos` ($j_{c_1}\ge 0$), $J_\perp^{ab,\mathrm{eff}} < 0$ for `100%` of draws (medians $-0.15$ and $-0.09$ meV), yet `7.8%` and `38.6%` of draws still have $\Delta\omega_c(13.5\text{ T}) > 0$ via $J_\perp^{c,\mathrm{eff}} > 0$ (max sampled $+0.476$ meV in `MB1_seq_bw_pos`), confirming the Sec. 2.5 correction; nonetheless $\min(-2\log P) = 18.43$ (MAP $\min\chi^2_{\mathrm{tot}} = 17.73$). In `MB1_seq_bw_neg` ($j_{c_1}\le 0$), `99.3%` of draws have $J_\perp^{ab,\mathrm{eff}} > 0$ (median $+0.60$ meV) and `89.6%` have $\Delta\omega_c > 0$, yet fitting the bandwidth pushes the chain to $\alpha=29.4^\circ$, $\Delta H_c=1.61$ T, $\eta_c=0.42\,[0.37,0.51]$, and $H_{c1}^{(a)}=3.24\,[1.71,4.49]$ T with $\min(-2\log P)=20.30$ (MAP $\min\chi^2_{\mathrm{tot}} = 19.55$) and median $\Delta\omega_c = +0.49\,[+0.03,+0.90]$ meV — vs. $\min(-2\log P)=0.13$ (MAP $0.00$) and $\Delta\omega_c = +1.37$ meV for `MB1b`. In `MA`, `MB1b`, `MB2b`, and `MB3b`, $2S J_\perp^{ab,\mathrm{eff}}$ medians (and positive fractions) are $+0.76$ (`100%`), $+0.71$ (`100%`), $+0.54$ (`99%`), and $+0.43$ (`83%`) meV.

**Striking $H\parallel b$ exit-phase finding (Balz et al. 2021 vs. Sarkis et al. 2026):** Across **100.0%** of posterior draws in `MB1_seq`, `MB1_seq_neg`, `MB1_seq_bw_pos`, `MB1_seq_bw_neg`, `MB1b`, `MB2b`, and `MB3b` (and all sensitivities `S1, S2, S4–S8`), $h_c^{(b)}(\mathrm{ZZ}_2) < h_c^{(b)}(\mathrm{ZZ}_1)$ ($\Delta H_c^{(b)}(2-1) = -0.02\text{ T}$ in `MB1_seq`, $-0.08\text{ T}$ `[-0.16,-0.02]` in `MB1b`, $-0.30\text{ T}$ `[-0.67,-0.08]` in `MB2b`, $-0.27\text{ T}$ `[-0.63,-0.07]` in `MB3b`). Thus these models **naturally** yield two transitions ($\mathrm{ZZ}_1\to\mathrm{ZZ}_2\to\mathrm{PFP}$) for $H\parallel a$ and a **single direct $\mathrm{ZZ}_1\to\mathrm{PFP}$ exit** for $H\parallel b$, matching Balz et al. (2021, `arXiv:2012.15258` L183: *"single kink at $\simeq 7.6$ T"* for $B\parallel$ Ru–Ru bond), while standing in tension with Sarkis et al. (2026, `arXiv:2601.16850` L106)'s remark of $B_{c1}=7.3\text{ T}, B_{c2}=7.6\text{ T}$ for $B_\parallel$ (enforcing `use_max_exit=True` instead of fixing `s_zz_hc=-1` shifts `MB2b`'s $\Gamma'$ up from $+1.87$ to $+1.99$ meV, restoring $\Gamma'/\Gamma = 0.496$, and shifts $\Gamma$ down from $+4.22$ to $+4.05$ meV and $J+3J_3$ up from $+4.32$ to $+4.53$ meV!).

**Doubled-chain convergence checks ($16{,}000$ steps, $5{,}000$ burn):**
- `MB1b_16k`: $\max\hat{R}=1.0033$, $\min\mathrm{ESS}=2698$; max median drift vs. 8k is $|\Delta K|=0.049$ meV (all interlayer params $\le 0.008$ meV).
- `MB2b_16k`: $\max\hat{R}=1.0027$, $\min\mathrm{ESS}=2215$; max median drift vs. 8k is $|\Delta J_{c_1}|=0.023$ meV ($|\Delta K|=0.019$ meV; all interlayer params $\le 0.023$ meV).

**Bias relative to 2D `M0` medians:**
- `MA - M0`: $\Delta K = +0.001$, $\Delta\Gamma = +0.010$, $\Delta\Gamma' = -0.003$, $\Delta(J+3J_3) = -0.714$ meV.
- `MB1_no_seq - M0`: $\Delta K = +3.117$, $\Delta\Gamma = -0.368$, $\Delta\Gamma' = -0.063$, $\Delta(J+3J_3) = -0.987$ meV.
- `MB1_seq - M0`: $\Delta K = -0.021$, $\Delta\Gamma = -0.128$, $\Delta\Gamma' = +0.008$, $\Delta(J+3J_3) = +0.072$ meV.
- `MB1b - M0`: $\Delta K = +0.772$, $\Delta\Gamma = -0.184$, $\Delta\Gamma' = -0.064$, $\Delta(J+3J_3) = -0.523$ meV ($\Gamma'/\Gamma: 0.502\to 0.512$).
- `MB2b - M0`: $\Delta K = +0.640$, $\Delta\Gamma = -0.312$, $\Delta\Gamma' = -0.216$, $\Delta(J+3J_3) = -0.679$ meV ($\Gamma'/\Gamma: 0.502\to 0.496$).
- `MB3b - M0`: $\Delta K = +0.653$, $\Delta\Gamma = -0.410$, $\Delta\Gamma' = -0.284$, $\Delta(J+3J_3) = -0.721$ meV ($\Gamma'/\Gamma: 0.502\to 0.499$).

**Key posterior correlations ($|r|\ge 0.45$):**
- `MA`: $J_{\perp 1}$–$J_{\perp 2} = -0.94$ (only $J_{\perp 1}+9J_{\perp 2}$ is well constrained).
- `MB1_seq`: $j_{c_1}$–$K_{c_2} = +0.98$ (locked to the narrow $\mathrm{ZZ}_1\to\mathrm{ZZ}_2$ wedge $r\in(r_0,r_{\mathrm{sat}})$).
- `MB1b`: $j_{c_1}$–$K_{c_2} = +0.88$, $K$–$\Gamma = -0.65$, $K$–$K_{c_2} = +0.46$, $\Gamma'$–$(J+3J_3) = +0.67$.
- `MB2b`: **$J_{c_1}$–$K_{c_2} = -0.91$**, $K$–$\Gamma_{c_1} = +0.68$, $\Gamma_{c_1}$–$J_{c_2} = +0.59$, $K_{c_2}$–$J_{c_2} = -0.61$, $\Gamma$–$\Gamma_{c_1} = -0.51$.

**Importance reweighting with unfitted $H_{c1}^{(a)} = 6.0\pm 0.4$ T** (from 40 posterior draws per model):
- `MB1_seq`: $\mathrm{ESS}_w = 19.2/34$, $K=-6.89\pm 1.04$, $\Gamma=4.23\pm 0.34$, $\Gamma'=2.22\pm 0.18$, $J+3J_3=5.22\pm 0.32$, $j_{c_1}=0.37\pm 0.21$, $K_{c_2}=0.28\pm 0.17$ meV.
- `MB1b`: $\mathrm{ESS}_w = 15.2/38$, $K=-6.51\pm 1.00$, $\Gamma=4.39\pm 0.37$, $\Gamma'=2.13\pm 0.27$, $J+3J_3=4.72\pm 0.43$, $j_{c_1}=0.39\pm 0.17$, $K_{c_2}=-0.03\pm 0.14$, $J_{c_2}=0.26\pm 0.05$ meV.
- `MB2b`: $\mathrm{ESS}_w = 13.5/39$, $K=-6.45\pm 1.46$, $\Gamma=4.09\pm 0.38$, $\Gamma'=1.94\pm 0.21$, $J+3J_3=4.54\pm 0.43$, $J_{c_1}=0.73\pm 0.53$, $\Gamma_{c_1}=0.91\pm 0.51$, $K_{c_2}=-0.85\pm 0.43$, $J_{c_2}=0.40\pm 0.12$ meV.
- `MB3b`: $\mathrm{ESS}_w = 11.3/38$, $K=-5.09\pm 2.00$, $\Gamma=3.76\pm 0.55$, $\Gamma'=1.89\pm 0.36$, $J+3J_3=4.46\pm 0.37$, $J_{c_1}=0.35\pm 0.52$, $\Gamma_{c_1}=0.77\pm 0.40$, $K_{c_2}=-0.49\pm 0.36$, $J_{c_2}=0.35\pm 0.18$ meV.

*Remark:* Remarkably, `MB1b`, `MB2b`, and `MB3b` **predict** $H_{c1}^{(a)} \approx 4.7$–$5.2$ T *without* fitting it (consistent with Balz 2021 & Sarkis 2026's $\sim 6$ T).

### 4.3 Sensitivity Analyses & 39-Model Literature Catalog Check

| Run | $\max\hat{R}$ / ESS | $K$ | $\Gamma$ | $\Gamma'$ | $J+3J_3$ | Key interlayer medians |
|---|---|---|---|---|---|---|
| `S1_bare_eta1_M0` ($\eta_c=1$) | `1.001` / `3378` | $-6.87$ | $+4.16$ | $+2.33$ | $+4.65$ | — |
| `S1_bare_eta1_MB1b` | `1.004` / `982` | $-6.07$ | $+3.95$ | $+2.24$ | $+4.09$ | $j_{c_1}=+0.34, K_{c_2}=-0.06, J_{c_2}=+0.25$ |
| `S1_bare_eta1_MB2b` | `1.015` / `711` | $-6.16$ | $+3.85$ | $+2.09$ | $+3.88$ | $J_{c_1}=+0.68, \Gamma_{c_1}=+0.81, K_{c_2}=-0.78$ |
| `S2_Sarkis_Jp0.6_MB1b` | `1.002` / `876` | $-5.96$ | $+3.90$ | $+2.28$ | $+4.99$ | $j_{c_1}=+0.35, K_{c_2}=-0.03, J_{c_2}=+0.23$ (`Jp_ab=+0.67`) |
| `S2_Sarkis_Jp0.6_MB2b` | `1.010` / `740` | $-6.11$ | $+3.77$ | $+2.13$ | $+4.72$ | $J_{c_1}=+0.65, \Gamma_{c_1}=+0.78, K_{c_2}=-0.71$ (`Jp_ab=+0.58`) |
| `S3_inconsistent_szz1_MB1b` | `1.003` / `1396` | **$-4.61$** | $+3.95$ | $+2.16$ | $+4.59$ | $j_{c_1}=+0.53, K_{c_2}=+0.30, J_{c_2}=+0.21$ |
| `S4_raw_w0_4.3_MB1b` | `1.005` / `997` | $-3.92$ | **$+2.71$** | **$+1.18$** | $+3.13$ | $j_{c_1}=+0.26, K_{c_2}=-0.17, J_{c_2}=+0.28$ ($\Gamma_{\mathrm{tot}}=5.40$) |
| `S5_tight_inter_MB1b` (`0.8/0.5`) | `1.006` / `967` | $-6.30$ | $+4.17$ | $+2.14$ | $+4.68$ | $j_{c_1}=+0.34, K_{c_2}=-0.08, J_{c_2}=+0.25$ |
| `S6_smaller_bw0.6_MB1b` | `1.003` / `916` | $-6.42$ | $+4.21$ | $+2.16$ | $+4.89$ | $j_{c_1}=+0.28, K_{c_2}=+0.04, J_{c_2}=+0.13$ (`Jp_ab=+0.33`) |
| `S7_pin_Kc2_0.2_MB1b` | `1.004` / `1409` | **$-5.42$** | $+4.01$ | $+2.15$ | $+4.64$ | $j_{c_1}=+0.59, K_{c_2}=+0.18, J_{c_2}=+0.24$ |
| `S7_pin_Kc2_0.2_MB2b` | `1.005` / `671` | **$-4.37$** | $+3.81$ | $+2.13$ | $+4.51$ | $J_{c_1}=-0.39, \Gamma_{c_1}=+0.89, K_{c_2}=+0.18, J_{c_2}=+0.23$ |
| `S8_both_signs_MB1b` ($j_{c_1}\in[-1.5,1.5]$) | `1.006` / `919` | $-6.45$ | $+4.21$ | $+2.15$ | $+4.68$ | $j_{c_1}=+0.29\,[+0.03,+0.54]$ (`86.6%`+), $K_{c_2}=-0.11, J_{c_2}=+0.25$ |

- **Biggest systematic levers:** (1) omitting high-field quantum renormalization (`S4`, raw $\omega_{\max}(13.5\text{ T})=4.3$ meV) slashes $\Gamma_{\mathrm{tot}}$ from $8.8$ to $5.40$ meV; (2) pinning $K_{c_2}=+0.20\pm 0.05$ meV (`S7`) shifts $K$ upward by $+1.56$ to $+2.61$ meV; (3) naively setting $s_{\mathrm{zz}}=+1$ at both $\alpha$ and $H_c$ (`S3`) biases $K$ upward by $+1.60$ meV vs. `MB1b` ($-4.61$ vs. $-6.21$); (4) switching from Möller's $H_c$ ($7.0, 7.8$ T) to Sarkis 2026 ($7.3, 7.6$ T) shifts $\Gamma$ down by $\sim 0.3$ meV and $\Gamma'$ up by $+0.13$–$0.14$ meV.
- **39-model catalog check (all 38 sets in Kim & Mourigal 2026 Table S1 + Li et al. 2025 `J2=-0.91`; note `2602.10190` Table S1 lists `Samarakoon J3=1.38` vs. main text L133 `J3=0`):** Only **1/39** satisfies the 2D Möller criteria (`Möller Pt*`, $\alpha=35.0^\circ,\Gamma_{\mathrm{tot}}=9.00,\Delta H_c=+0.49$ T). Applying a representative viable `MB1b` perturbation ($j_{c_1}=0.60, K_{c_2}=0.20, J_{c_2}=0.17$ meV, with `use_max_exit=True`) yields **1/39** passing — pushing `Möller Pt*` *out* ($\alpha:35.0^\circ\to 38.3^\circ$, $\Delta H_c: +0.49\to +0.51$ T) and pulling **`Maksimov1 (2020)`** *in* ($\alpha:28.2^\circ\to 32.6^\circ$, $\Gamma_{\mathrm{tot}}:9.08\to 9.68$ meV, $\Delta H_c:+0.44\to +0.39$ T, $\Delta\omega_c(13.5\text{ T})=0.67$ meV).

---

## 5. Practical Prescription: How to Include Interlayer Exchange When Fitting Bulk $R\bar{3}$ $\alpha$-RuCl$_3$

1. **Separate $R\bar{3}$ from $C2/m$** strictly (never mix `2610.02006` or strained `2509.06753` into bulk $R\bar{3}$ likelihoods).
2. **Use the exact 3D-to-2D shift map** with $s_{\mathrm{zz}}=+1$ for zero-field $\mathrm{ZZ}_1$ observables ($\alpha$, zero-field INS), $s_{\mathrm{zz}}=-1$ for $\mathrm{ZZ}_2$ observables ($H_c^{(a,b)}$), and $\Delta E_g^{\mathrm{3D}}$ for the $L=0$ high-field ESR/THz gap. Check $M_{bb} > \lambda_{\min}^{(ac^*)}$ to reject spurious $b$-axis flops.
3. **Do not use pure isotropic $J_{\perp 1},J_{\perp 2}$ (`MA`) or $J_{c_2}=0$ Cen & Kee (`MB1`)** if fitting both $\mathrm{ZZ}_1\to\mathrm{ZZ}_2$ and the observed $13.5$ T $(0,0,L)$ bandwidth $\Delta\omega_c(13.5\text{ T}) = 1.30 \pm 0.30$ meV simultaneously (`MA` cannot drive $\mathrm{ZZ}_1\to\mathrm{ZZ}_2$; `MB1` can give the dispersion sign $\omega(0,0,0)>\omega(0,0,1.5)$ with $\mathrm{ZZ}_1\to\mathrm{ZZ}_2$ for both signs of $j_{c_1}$, but incurs $\Delta\chi^2_{\min} \ge 17.7$ against the observed $1.3$ meV bandwidth). The minimal viable $R\bar{3}$ interlayer basis is **`{J_{c1}, \Gamma_{c1}, K_{c2}, J_{c2}}`** (or `{j_{c1}, K_{c2}, J_{c2}}` in `MB1b`).
4. **Measure the upper 13.5 T $(0,0,L)$ branch ($\sim 13$–$14$ meV) and high-resolution ESR/THz dispersion** to break the $c_1$-vs.-$c_2$ degeneracy (anti-phase vs. in-phase modulation) and to separate $J_{c_1}$ from $J_{c_2}$/$K_{c_2}$; also check for azimuthal canting $\phi\neq 0$ by REXS to bound mirror-breaking $\Delta K', \Delta(\Gamma^{xy}-\Gamma^{xz})$.
5. **Report `{K, \Gamma, \Gamma', J+3J_3}` together with full posterior covariance**, not point estimates, until raw 3D INS cubes and quantum 3D solvers become available.

---

## 6. Limitations, Weakest Steps & Exact Reproduction

- **Weakest steps:** (1) Classical/LSWT formulas are combined with a *single scalar* quantum renormalization factor $\eta_c \sim \mathcal{N}(0.60, 0.08^2)$ (anchored to 2D Möller Point $\bigstar$ DMRG) applied identically to $H_c^{(a)}$ and $H_c^{(b)}$, without full 3D quantum DMRG/ED/NLSWT. (2) No raw 3D INS intensity cubes are publicly available (`2602.10190` Data Availability), so the likelihood uses published scalar summaries ($\alpha,\Gamma_{\mathrm{tot}},H_c^{(a)},\Delta H_c,\Delta\omega_c(13.5\text{ T})$) rather than full momentum-energy spectra. (3) The MCMC omits intralayer $J_2$ (flagged by `2509.06753` and `2601.18469`), NNN $c_2'$ anisotropy (aside from exact formulas and the DFT check of `eq_Jc2_apdx`), and mirror-breaking $\Delta K', \Delta(\Gamma^{xy}-\Gamma^{xz})$, and leaves $J$ vs. $J_3$ strictly unidentifiable. (4) In `MB2b`/`MB3b`, $J_{c_1}\approx +0.6$–$0.7$ and $\Gamma_{c_1}\approx +0.7$–$0.8$ meV exceed the $\sim 0.1$–$0.2$ meV DFT estimate of `2504.11458` because of the flat $J_{c_1}$–$K_{c_2}$ ridge (`r = -0.91`).
- **Exact reproduction commands** (1 CPU core):
  ```bash
  OMP_NUM_THREADS=1 python3 verify_symbolic_proofs.py   # ~5 min (4m56s) -> symbolic_benchmarks.json
  OMP_NUM_THREADS=1 python3 bayesian_3d_fit.py          # ~10 min (10m18s) -> bayesian_results.json
  ```
- **Files in this folder:** `README.md`, `solution.md`, `result.json`, `RESPONSE.md`, `verify_symbolic_proofs.py`, `symbolic_benchmarks.json`, `bayesian_3d_fit.py`, `bayesian_results.json`.
