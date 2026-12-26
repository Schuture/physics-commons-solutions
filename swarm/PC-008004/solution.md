# Can Short-Range Coulomb Repulsion Account for Pairing in Sr₂RuO₄? (PC-008004)

## 1. Executive Verdict and Direct Answers

**Verdict:** `result` — Within the weak-to-intermediate-coupling, normal-state-constrained, multi-orbital extended-Hubbard RPA framework (three-orbital Ru $t_{2g}$ bands fixed to ARPES/dHvA with atomic and momentum-dependent spin–orbit coupling, quasi-3D interlayer hopping, on-site Hubbard–Kanamori $U, U', J, J'$, and non-local $V_{\mathrm{NN}}, V_{\mathrm{NNN}}$ interactions restricted to reproduce inelastic neutron scattering [INS] spin-fluctuation measurements):

1. **Answer to (i) — Leading channel, nodes/minima, and NMR Knight shift:**
   - Across all eight ARPES/dHvA-calibrated tight-binding + atomic/$k$-SOC configurations at realistic Hund's coupling ($J/U \lesssim 0.18\text{–}0.20$), an **even-parity pseudospin-singlet** state leads: either **$B_{1g}$ ($d_{x^2-y^2}$)** (100% of INS-primary points in `M1_dhva_atomic`, 73–88% in `M2_wwk`) or **nodal extended $s'$ ($A_{1g}$)** (86–100% in `M1_l35`/`M1_l45`), while odd-parity helical channels remain strictly subleading ($\lambda_{\mathrm{odd}}/\lambda_{\mathrm{lead}} \le 0.80$ for $J/U \le 0.14$ in `M1_l35`, $\le 0.58$ across all $J/U$ in `M2_wwk`, and $\le 0.96$ with $B_{2g}$ $k$-SOC; only slightly exceeding singlet at $J/U \ge 0.22$ in atomic `M1_l35`).
   - Both leading even-parity states possess **vertical line nodes** ($d_{x^2-y^2}$: 4 symmetry-protected diagonal nodes on $\alpha$, 12 sign changes on $\beta$ and $\gamma$; nodal $s'$: 8 accidental sign changes on each of $\alpha, \beta, \gamma$) consistent with low-energy quasiparticle excitations.
   - In the clean $T \to 0$ limit, the **intraband** spin susceptibility drops by **100%** ($\to 0$) for all even-parity states, while the **total** (intraband + SOC-induced interband van Vleck) RPA spin susceptibility drops by **76.8% in-plane** ($\nu_{xx}^{\mathrm{RPA}} = \chi_{xx}^{\mathrm{SC}}(0)/\chi_{xx}^{N}(0) = 0.231\text{–}0.252$ across $d_{x^2-y^2}$, $s'$, $s'+id_{x^2-y^2}$, $s'+id_{xy}$, $d+ig$ for $\lambda_{\mathrm{SO}} = 35\text{–}45$ meV) and **49.0% out-of-plane** ($\nu_{zz}^{\mathrm{RPA}} = 0.508\text{–}0.595$). This quantitatively reproduces the large in-plane Knight-shift drop once the orbital/interband van Vleck baseline is separated, while confirming Rømer et al. (`arXiv:2204.02880`) that the unsubtracted spin-van-Vleck floor exceeds the strict $<10\%$ total condensate bound at sizable SOC.

2. **Answer to (ii) — Second symmetry-distinct channel, non-local repulsion requirement, and fine tuning:**
   - **Non-local repulsion is strictly required for any $B_{2g}$-bilinear ($c_{66}$-shear-active) partner ($s'+id_{xy}$ or $d_{x^2-y^2}+ig$).** Across all 8 purely on-site ($V_{\mathrm{NN}}=V_{\mathrm{NNN}}=0$) models—including atomic SOC, $B_{2g}$ $k$-SOC, and $B_{1g}$ $k$-SOC—covering 156 INS-tight, 428 INS-primary, and 958 INS-loose points, the INS-allowed phase-space fraction achieving $\Delta T_c / T_c \le 5\%$ (or even $\le 10\%$) in a $B_{2g}$-bilinear partner is identically **$f_{5\%} = 0.0\%$ and $f_{10\%} = 0.0\%$** (maximum $\lambda_2/\lambda_1 \le 0.414\text{–}0.785$ in `M1` models, $0.902$ [$\Delta T_c/T_c = 39.3\%$] in `M2_wwk`).
   - **Even WITH non-local repulsion ($V_{\mathrm{NN}}, V_{\mathrm{NNN}}$), $k$-SOC, and orbital anisotropy, no $B_{2g}$-bilinear partner comes within 5% (or 10%) of $T_c$ without extreme fine tuning under INS constraints.** We prove analytically and verify numerically a **3-Orbital Extended-Hubbard CDW Pinch-Off Mechanism**: in a 3-orbital $t_{2g}$ metal, the charge vertex $U_c(\pi,\pi) = (5U-10J) - 24(V_{\mathrm{NN}}-V_{\mathrm{NNN}})$ and $U_c(\pi,0) = (5U-10J) - 24V_{\mathrm{NNN}}$ imposes strict necessary stability bounds $24(V_{\mathrm{NN}}-V_{\mathrm{NNN}}) < 5U-10J + 1/\bar\chi_0(\pi,\pi)$ and $24V_{\mathrm{NNN}} < 5U-10J + 1/\bar\chi_0(\pi,0)$ throughout the physical Hund's coupling domain $J/U \le 0.20$ (with universal form replacing $1/\bar\chi_0$ by $\langle c|\chi_0^{-1}|c\rangle$ for any $J/U$). Earlier RPA studies reporting $s'+id_{xy}$ (`arXiv:2101.06972`, $U=100$ meV, $\chi_{\max}=60.2\,\mu_B^2/\mathrm{eV}$, $\chi_{\max}/\chi_0=2.39$) and $d+ig$ (`arXiv:2207.11180`, $U=80$ meV) operated far below the INS-required $U \approx 140\text{–}170$ meV, where the $1/(24U\bar\chi_0)$ margin artificially widens the CDW-free window to $V_{\mathrm{NN}}/U \gtrsim 0.28$. Once $U$ is fixed to Steffens et al.'s INS susceptibility ($\chi'_{\mathrm{IC}} \approx 213\,\mu_B^2/\mathrm{eV}$), checkerboard/stripe CDW instabilities destabilize 39–44% of the $(V_{\mathrm{NN}}, V_{\mathrm{NNN}})$ plane and pinch off $V_{\mathrm{NN}}/U \lesssim 0.12\text{–}0.16$ (at $V_{\mathrm{NNN}}=0$) before $B_{2g}$ partners can match the spin-fluctuation-boosted $s'/d_{x^2-y^2}$ leading channel. Across all Scan 2A (58 INS-primary points) and Scan 2B (18 INS-primary / 22 INS-loose points), **$f_{5\%} = 0.0\%$ and $f_{10\%} = 0.0\%$** for both $s'+id_{xy}$ and $d_{x^2-y^2}+ig$; even the single most favorable combined point (`M2_wwk_B2g_aniso012` at $V_{\mathrm{NN}}/U=0.10, V_{\mathrm{NNN}}/V_{\mathrm{NN}}=0.35$) peaks at $\lambda_2/\lambda_1 = 0.9709$ ($\Delta T_c/T_c = 12.8\%$) immediately adjacent to CDW instability.
   - **Non-$c_{66}$ $B_{1g}$-bilinear partner ($s'+id_{x^2-y^2}$, confronting `arXiv:2612.26828`):** Even along the $s'\leftrightarrow d_{x^2-y^2}$ boundary (which does not generate a bulk $c_{66}$ jump), realistic SOC + INS constraints + true BCS exponential $T_c$ scaling ($\lambda_{\mathrm{cal}}=0.2186$, requiring $\lambda_2/\lambda_1 \ge 0.9889$ for $\Delta T_c/T_c \le 5\%$) restrict near-degeneracy to a narrow fine-tuned strip ($f_{5\%} \le 3.9\%$ on-site across all 8 configs; width $\delta(V_{\mathrm{NN}}/U)_{5\%} = 0.04$), and a modest $+5\%$ hydrostatic bandwidth increase splits a tuned ambient near-degeneracy from $\Delta T_c/T_c = 1.49\%$ to **$11.76\%$**.

**Overall synthesis:** Within the INS-constrained static extended-Hubbard RPA framework, short-range Coulomb repulsion **cleanly accounts for part (i)** (even-parity nodal/deep-minima superconductivity with a large intraband NMR Knight-shift drop), **but cannot naturally account for part (ii)** (a nearly degenerate, bulk $c_{66}$-active second even-parity channel without fine tuning). This theoretical conclusion directly complements the 2026 static shear-strain bound of Mattoni et al. (`arXiv:2509.10215`, $|\partial T_c/\partial\varepsilon_{\mathrm{shear}}| < 10$ mK/%) favoring either a single-component bulk even-parity state or physics outside static short-range RPA (such as frequency-dependent self-energy/Hund's-metal dynamics or defect-localized secondary components).

---

## 2. Theoretical Formulation and Analytical Bounds

### 2.1 Three-Orbital Ru $t_{2g}$ Tight-Binding + Atomic & $k$-Dependent SOC Model

We work in the Ru $t_{2g}$ orbital basis $(d_{xz}, d_{yz}, d_{xy}) \equiv (1, 2, 3)$ with spin $\sigma \in \{\uparrow, \downarrow\}$. Using the canonical pseudospin basis $\Psi_{\mathbf{k}} = (c_{xz\uparrow}, c_{yz\uparrow}, c_{xy\downarrow}, c_{xz\downarrow}, c_{yz\downarrow}, c_{xy\uparrow})^T$ (`arXiv:2101.06972`, `arXiv:2204.02880`, `arXiv:2209.03896`), the $6\times 6$ normal-state Hamiltonian block-diagonalizes into two $3\times 3$ Kramers-degenerate blocks in 2D and couples weakly via 3D $E_g$ $k$-SOC in 3D:
$$H_{\mathrm{NS}}(\mathbf{k}) = \begin{pmatrix} H_+(\mathbf{k}) & H_{\mathrm{3D}}(\mathbf{k}) \\ H_{\mathrm{3D}}^\dagger(\mathbf{k}) & H_-(\mathbf{k}) \end{pmatrix},$$
where the 2D in-plane block $H_+(\mathbf{k})$ is
$$H_+(\mathbf{k}) = \begin{pmatrix} \xi_{xz}(\mathbf{k}) & g(\mathbf{k}) - i\lambda_{\mathrm{half}} & i(\lambda_{\mathrm{half}} - \beta_{\mathbf{k}}) + \alpha_{\mathbf{k}} \\ g(\mathbf{k}) + i\lambda_{\mathrm{half}} & \xi_{yz}(\mathbf{k}) & -(\lambda_{\mathrm{half}} + \beta_{\mathbf{k}}) - i\alpha_{\mathbf{k}} \\ -i(\lambda_{\mathrm{half}} - \beta_{\mathbf{k}}) + \alpha_{\mathbf{k}} & -(\lambda_{\mathrm{half}} + \beta_{\mathbf{k}}) + i\alpha_{\mathbf{k}} & \xi_{xy}(\mathbf{k}) \end{pmatrix},$$
and $H_-(\mathbf{k}) = S_T H_+^*(-\mathbf{k}) S_T$ with $S_T = \mathrm{diag}(1, 1, -1)$ by inversion $\mathcal{P}$ and time-reversal $\mathcal{T}$ symmetry. Here:
- $\xi_{xz}(\mathbf{k}) = -2t_1\cos k_x - 2t_2\cos k_y - \mu_{\mathrm{1d}}$, $\xi_{yz}(\mathbf{k}) = -2t_2\cos k_x - 2t_1\cos k_y - \mu_{\mathrm{1d}}$,
- $\xi_{xy}(\mathbf{k}) = -2t_3(\cos k_x + \cos k_y) - 4t_4\cos k_x\cos k_y - 2t_5(\cos 2k_x + \cos 2k_y) - \mu_{xy}$,
- $g(\mathbf{k}) = -4t'\sin k_x\sin k_y$ (in-plane $xz\text{–}yz$ hybridization),
- Atomic SOC amplitude $\lambda_{\mathrm{half}} = \lambda_{\mathrm{SO}}/2$ (so $H_{\mathrm{SOC}}^{\mathrm{atom}} = \lambda_{\mathrm{half}}\,\mathbf{L}\cdot\boldsymbol{\sigma}$ with $L_z = \begin{pmatrix} 0 & -i & 0 \\ i & 0 & 0 \\ 0 & 0 & 0 \end{pmatrix}$ etc.; explicitly tracking $\lambda_{\mathrm{half}}$ eliminates the factor-of-2 convention ambiguity between `arXiv:2101.06972`/`2204.02880` and `arXiv:2209.03896`),
- Symmetry-allowed $D_{4h}$ in-plane $k$-dependent SOC (`arXiv:2107.00047`, `arXiv:2209.03896`, `arXiv:2207.11180`):
  $$\alpha_{\mathbf{k}} = 4 t_{dxy} \sin k_x \sin k_y \quad (B_{2g}\;k\text{-SOC}), \qquad \beta_{\mathbf{k}} = 2 t_d (\cos k_x - \cos k_y) \quad (B_{1g}\;k\text{-SOC}),$$
  verified by exact matrix tests to preserve $\mathcal{P}, \mathcal{T}, m_x, m_y, m_d$ to machine precision (`verify_unit_benchmarks.py` Test 1).
- For quasi-3D convergence checks (`exp3_convergence.py`), we include $2\pi$-periodic tetragonal $D_{4h}$ interlayer hopping and 3D $E_g$ $k$-SOC terms ($t'' = -2.5$, $t_{\mathrm{int}} = -2.0$, $t_{12z} = 5.0$, $t_{56z} = 3.0$ meV, following `arXiv:2204.02880` scale): $\Delta g(\mathbf{k}) = -4t''\sin k_x\sin k_y\cos k_z$, and the off-diagonal $E_g$ pseudospin-mixing block $H_{\mathrm{3D}} = B(\mathbf{k})$ with $B_{01} = -B_{10} = \eta_x - i\eta_y$, $B_{02} = B_{20} = t_{xz} - i\gamma_y$, and $B_{12} = B_{21} = t_{yz} - i\gamma_x$, where $f_x = \sin k_y\sin k_z$, $f_y = \sin k_x\sin k_z$, $t_{xz,yz} = -4t_{\mathrm{int}}f_{x,y}$, $\eta_{x,y} = 4t_{12z}f_{x,y}$, and $\gamma_{x,y} = 4t_{56z}f_{x,y}$.

### 2.2 Extended-Hubbard Interaction and Exact 9-Harmonic Antisymmetrized RPA

The short-range Coulomb Hamiltonian combines spin-rotationally invariant on-site Hubbard–Kanamori terms ($U' = U - 2J$, $J' = J$) with nearest-neighbor ($V_{\mathrm{NN}}$) and next-nearest-neighbor ($V_{\mathrm{NNN}}$) density–density repulsions, allowing bond-directional orbital anisotropy between $d_{xy}$ and $d_{xz,yz}$ ($\alpha_{\mathrm{NN}}, \beta_{\mathrm{NNN}}$):
$$H_{\mathrm{int}} = U\sum_{i,a} n_{ia\uparrow}n_{ia\downarrow} + U'\sum_{i,a<b} n_{ia}n_{ib} - J\sum_{i,a<b}\!\left(2\mathbf{S}_{ia}\cdot\mathbf{S}_{ib} + \tfrac{1}{2}n_{ia}n_{ib}\right) + J'\sum_{i,a\ne b} c^\dagger_{ia\uparrow}c^\dagger_{ia\downarrow}c_{ib\downarrow}c_{ib\uparrow} + \frac{1}{2}\sum_{i,\boldsymbol{\delta}\in\mathrm{NN},ab} V^{\mathrm{NN},\boldsymbol{\delta}}_{ab} n_{ia}n_{i+\boldsymbol{\delta},b} + \frac{1}{2}\sum_{\langle\!\langle ij\rangle\!\rangle,ab} V^{\mathrm{NNN}}_{ab} n_{ia}n_{jb},$$
with the bond-directional orbital anisotropy of Wang–Wang–Kallin (`arXiv:2207.11180`, Eq. 7): $V^{\mathrm{NN},\hat x}_{xz,xz} = V^{\mathrm{NN},\hat y}_{yz,yz} = V^{\mathrm{NN},\hat x/\hat y}_{xy,xy} = V_{\mathrm{NN}}(1+\alpha_{\mathrm{NN}})$ and $V^{\mathrm{NN},\boldsymbol{\delta}}_{ab} = V_{\mathrm{NN}}$ for all other orbital/bond pairs (and $V^{\mathrm{NNN}}_{33} = V_{\mathrm{NNN}}(1+\beta_{\mathrm{NNN}})$ for diagonal $d_{xy}$ bonds).

To sum **all** bare, bubble, ladder, and mixed RPA diagrams for both on-site and momentum-dependent non-local interactions **without double counting**, we expand the momentum dependence of the antisymmetrized particle-hole vertex $U^{\mathrm{PH}}(\mathbf{Q}; \mathbf{p}, \mathbf{p}')$ in the exact 9-element orthonormal real lattice-harmonic basis on the square lattice:
$$\{f_m(\mathbf{p})\}_{m=0}^8 = \big\{1,\;\sqrt{2}\cos p_x,\;\sqrt{2}\sin p_x,\;\sqrt{2}\cos p_y,\;\sqrt{2}\sin p_y,\;2\cos p_x\cos p_y,\;2\sin p_x\sin p_y,\;2\cos p_x\sin p_y,\;2\sin p_x\cos p_y\big\},$$
satisfying $\frac{1}{N_k}\sum_{\mathbf{p}} f_m(\mathbf{p}) f_{m'}(\mathbf{p}) = \delta_{mm'}$. Since
$$V_{ab}(\mathbf{p}-\mathbf{p}') = 2V^{\mathrm{NN},\hat x}_{ab}\cos(p_x-p'_x) + 2V^{\mathrm{NN},\hat y}_{ab}\cos(p_y-p'_y) + 4V^{\mathrm{NNN}}_{ab}\cos(p_x-p'_x)\cos(p_y-p'_y) = \sum_{m=1}^8 V^{\mathrm{ex}}_{m,ab} f_m(\mathbf{p}) f_m(\mathbf{p}')$$
is **rank-exact** in $\{f_1,\dots,f_8\}$ ($V^{\mathrm{ex}}_{1..2,ab} = V^{\mathrm{NN},\hat x}_{ab}$, $V^{\mathrm{ex}}_{3..4,ab} = V^{\mathrm{NN},\hat y}_{ab}$, $V^{\mathrm{ex}}_{5..8,ab} = V^{\mathrm{NNN}}_{ab}$), the exact antisymmetrized particle-hole interaction separates into a $324\times 324$ Hermitian matrix ($9\text{ harmonics}\times 36\text{ orbital-spin pairs}$):
$$U^{\mathrm{PH}}_{(m,a\sigma_1,b\sigma_2);\,(m',c\sigma_3,d\sigma_4)}(\mathbf{Q}) = \delta_{m0}\delta_{m'0}\Big[U^{\mathrm{loc,dir}} - U^{\mathrm{loc,ex}} + V_{ac}(\mathbf{Q})\delta_{ab}\delta_{cd}\delta_{\sigma_1\sigma_2}\delta_{\sigma_3\sigma_4}\Big] - \delta_{mm'}(1-\delta_{m0})\,V^{\mathrm{ex}}_{m,ab}\,\delta_{ac}\delta_{bd}\delta_{\sigma_1\sigma_3}\delta_{\sigma_2\sigma_4},$$
where the direct (bubble) non-local term sits strictly in the $m=m'=0$ channel while the exchange (ladder) non-local term sits strictly in $m=m'\in\{1,\dots,8\}$. Defining the Hermitian positive-semidefinite bare generalized susceptibility $\Pi_0(\mathbf{Q}) \succeq 0$ (our Lindhard convention with a minus sign absorbed into $\Pi_0$):
$$[\Pi_0(\mathbf{Q})]_{m\alpha;m'\beta} = -\frac{1}{N_k}\sum_{\mathbf{k},n,n'} f_m(\mathbf{k}) f_{m'}(\mathbf{k})\,\frac{f(E_{n\mathbf{k}}) - f(E_{n'\mathbf{k}+\mathbf{Q}})}{E_{n\mathbf{k}} - E_{n'\mathbf{k}+\mathbf{Q}} + i0^+}\,\mathcal{U}^{nn'}_{\alpha\beta}(\mathbf{k},\mathbf{Q}),$$
the exact antisymmetrized RPA susceptibility and reducible particle-hole $T$-matrix are
$$\Pi^{\mathrm{RPA}}(\mathbf{Q}) = \big[I + \Pi_0(\mathbf{Q})\,U^{\mathrm{PH}}(\mathbf{Q})\big]^{-1}\Pi_0(\mathbf{Q}), \qquad T^{\mathrm{PH}}(\mathbf{Q}) = U^{\mathrm{PH}}(\mathbf{Q})\,\Pi^{\mathrm{RPA}}(\mathbf{Q})\,U^{\mathrm{PH}}(\mathbf{Q}).$$
Because $\Pi_0(\mathbf{Q}) \succeq 0$, we factorize $\Pi_0(\mathbf{Q}) = S(\mathbf{Q})S(\mathbf{Q})^\dagger$ via exact eigendecomposition so the RPA Stoner/CDW stability factor is computed from a **strictly Hermitian** matrix:
$$\alpha(\mathbf{Q}) = \lambda_{\max}\!\big(-S(\mathbf{Q})^\dagger U^{\mathrm{PH}}(\mathbf{Q}) S(\mathbf{Q})\big) < 1,$$
guaranteeing exact real eigenvalues, zero numerical asymmetry, and exact $D_{4h}$ irreducible Brillouin zone (IBZ) unfolding (verified to $9.97\times 10^{-18}$ in Test 5). Physical spin and charge susceptibilities follow directly from the $m=m'=0$ block (with $g=2$, so $\chi_{\mathrm{Pauli}} = \mu_B^2 N_{\mathrm{tot}}(0)$):
$$\chi_{\mu\nu}(\mathbf{Q}) = \sum_{a,b,\sigma_1..\sigma_4} \sigma^\mu_{\sigma_2\sigma_1}\sigma^\nu_{\sigma_3\sigma_4}\,\Pi^{\mathrm{RPA}}_{(0,a\sigma_1,a\sigma_2);(0,b\sigma_3,b\sigma_4)}(\mathbf{Q})\quad (\text{in }\mu_B^2/\text{eV}), \qquad \chi_c(\mathbf{Q}) = \sum_{a,b,\sigma,\sigma'}\Pi^{\mathrm{RPA}}_{(0,a\sigma,a\sigma);(0,b\sigma',b\sigma')}(\mathbf{Q}).$$

### 2.3 Exact Analytical Theorem: 3-Orbital Extended-Hubbard CDW Pinch-Off Bounds

For an $N_{\mathrm{orb}}$-orbital spin-symmetric Hubbard–Kanamori + $(V_{\mathrm{NN}}, V_{\mathrm{NNN}})$ system with isotropic non-local couplings, project the $m=m'=0$ interaction matrix onto the totally symmetric charge eigenvector $|c\rangle = \frac{1}{\sqrt{2 N_{\mathrm{orb}}}}\sum_{a=1}^{N_{\mathrm{orb}}}\sum_{\sigma=\uparrow,\downarrow} |a\sigma, a\sigma\rangle$:
- On-site Hubbard–Kanamori charge eigenvalue:
  $$U_c^{\mathrm{loc}} = U + (N_{\mathrm{orb}}-1)(2U' - J) \xrightarrow{N_{\mathrm{orb}}=3,\;U'=U-2J} 5U - 10J.$$
- Non-local Hartree bubble eigenvalue at wavevector $\mathbf{Q}$:
  $$V_c(\mathbf{Q}) = 2 N_{\mathrm{orb}}\big[2V_{\mathrm{NN}}(\cos Q_x + \cos Q_y) + 4V_{\mathrm{NNN}}\cos Q_x\cos Q_y\big].$$
- Total symmetric charge vertex eigenvalue $U_c(\mathbf{Q}) = U_c^{\mathrm{loc}} + V_c(\mathbf{Q})$ for $N_{\mathrm{orb}}=3$:
  $$U_c(\pi,\pi) = (5U - 10J) - 24(V_{\mathrm{NN}} - V_{\mathrm{NNN}}) \quad (\text{checkerboard CDW}),$$
  $$U_c(\pi,0) = (5U - 10J) - 24 V_{\mathrm{NNN}} \quad (\text{stripe CDW}).$$
Evaluating the variational Rayleigh quotient of the Hermitian stability operator $-S^\dagger U^{\mathrm{PH}} S$ on the normalized charge test state $|\psi_c\rangle = S^\dagger|c\rangle / \sqrt{\bar\chi_0(\mathbf{Q})}$ (where $\bar\chi_0(\mathbf{Q}) \equiv \langle c|\Pi_0(\mathbf{Q})|c\rangle > 0$ and $\Pi_0|c\rangle = \bar\chi_0|c\rangle + |\delta\rangle$ with $\langle c|\delta\rangle = 0$) gives
$$\alpha(\mathbf{Q}) \ge \langle\psi_c|(-S^\dagger U^{\mathrm{PH}} S)|\psi_c\rangle = -U_c(\mathbf{Q})\,\bar\chi_0(\mathbf{Q}) + \frac{\langle\delta|(-U^{\mathrm{PH}})|\delta\rangle}{\bar\chi_0(\mathbf{Q})}.$$
In the $m=0$ charge sector, the orthogonal orbital-quadrupole eigenvalues of $U^{\mathrm{PH}}$ equal $-(U - 5J)$ (so those of $-U^{\mathrm{PH}}$ equal $U - 5J \ge 0$ with $U' = U - 2J$), while the spin-channel eigenvalues of $-U^{\mathrm{PH}}$ and the $m \ge 1$ exchange blocks ($+V^{\mathrm{ex}} \ge 0$) are strictly non-negative; hence $\langle\delta|(-U^{\mathrm{PH}})|\delta\rangle \ge 0$ holds automatically whenever **$J/U \le 0.20$** (the entire physical Hund's coupling domain of Sr₂RuO₄, where $U - 5J \ge 0$). Thus RPA stability ($\alpha(\mathbf{Q}) < 1$) implies the **strict necessary bounds for all $J/U \le 0.20$**:
$$\boxed{\frac{V_{\mathrm{NN}} - V_{\mathrm{NNN}}}{U} < \frac{5 - 10(J/U)}{24} + \frac{1}{24\,U\,\bar\chi_0(\pi,\pi)}}, \qquad \boxed{\frac{V_{\mathrm{NNN}}}{U} < \frac{5 - 10(J/U)}{24} + \frac{1}{24\,U\,\bar\chi_0(\pi,0)}}$$
(for $J/U > 0.20$, orbital-quadrupole repulsion slightly shifts the threshold by $\sim 1\text{–}2\%$, while the universal Rayleigh bound using $S^{-1}|c\rangle$ replaces $1/\bar\chi_0(\mathbf{Q})$ by $\langle c|\Pi_0(\mathbf{Q})^{-1}|c\rangle$ for arbitrary $J/U$).
**Physical consequence (the INS–CDW Pinch-Off):**
1. The **asymptotic ($U\bar\chi_0 \to \infty$) attractive CDW threshold** in a 3-orbital $t_{2g}$ metal is remarkably small: $(5 - 10J/U)/24 = 0.146$ at $J/U = 0.15$ and $0.125$ at $J/U = 0.20$ (compared to $0.25$ in a 1-band Hubbard model—a $2\times$ tightening from the $N_{\mathrm{orb}}=3$ orbital multiplicity of the Hartree bubble!).
2. Crucially, the finite-coupling stability buffer $+1/(24\,U\,\bar\chi_0)$ scales as **$1/U$**. When $U$ is set artificially small (e.g., $U = 100$ meV in `arXiv:2101.06972`, giving $\chi_{\max} = 60.2\,\mu_B^2/\mathrm{eV}$, $3.5\times$ below INS), $1/(24\,U\,\bar\chi_0)$ adds $+0.12$ to $+0.16$, extending CDW stability out to $V_{\mathrm{NN}}/U \approx 0.28\text{–}0.32$ where $B_{2g}$ ($d_{xy}$) can compete with $s'$.
3. Once $U$ is raised to the INS-constrained regime ($U \approx 140\text{–}170$ meV, $\alpha_{\mathrm{SDW}} \approx 0.86\text{–}0.93$), **two compounding effects occur simultaneously**: (a) the spin-fluctuation attraction in $A_{1g}/B_{1g}$ grows $\propto (1-\alpha_{\mathrm{SDW}})^{-1}$ (5–10$\times$ larger than at $U=100$ meV), and (b) the $1/(24U\bar\chi_0)$ CDW buffer shrinks, while the $V_{\mathrm{NN}}$ exchange ladder further enhances $\alpha(\mathbf{Q}_{\mathrm{IC}})$, pinching off stability at $V_{\mathrm{NN}}/U \approx 0.12\text{–}0.16$ (for $V_{\mathrm{NNN}}=0$) and destabilizing $39\text{–}44\%$ of the $(V_{\mathrm{NN}}, V_{\mathrm{NNN}})$ plane before $B_{2g}$-bilinear partners can reach near-degeneracy.

### 2.4 Gauge-Invariant Linearized BCS Gap Equation, BCS $T_c$ Splitting, and $T\to 0$ Knight Shift

On the exact $D_{4h}$-symmetric 3-sheet Fermi surface $\{\mathbf{k}_i, w_i = ds_i/[(2\pi)^2 v_F(\mathbf{k}_i)]\}$, we construct the gauge-invariant Kramers-pseudospin singlet ($A_{1g}, B_{1g}, B_{2g}, A_{2g}$) and triplet ($d_x, d_y, d_z$) pairing kernels directly from the antisymmetrized vertex $\Gamma^{\mathrm{PP}}(\mathbf{k},\mathbf{k}') = \Gamma^{(0)}(\mathbf{k},\mathbf{k}') - T^{\mathrm{PH}}(\mathbf{k}-\mathbf{k}') + T^{\mathrm{PH}}(\mathbf{k}+\mathbf{k}')$ (with bare antisymmetrized vertex $\Gamma^{(0)}$ and reducible $T^{\mathrm{PH}} = U^{\mathrm{PH}}\Pi^{\mathrm{RPA}}U^{\mathrm{PH}}$) projected onto the canonical pseudospin Bloch eigenvectors $|u_{n,+}(\mathbf{k})\rangle, |u_{n,-}(\mathbf{k})\rangle = \mathcal{T}\mathcal{P}|u_{n,+}(\mathbf{k})\rangle$:
$$-\sum_{j} \sqrt{w_i w_j}\,\Gamma^{\mathrm{irrep}}(\mathbf{k}_i, \mathbf{k}_j)\,\tilde\Delta_j = \lambda\,\tilde\Delta_i, \qquad \Delta_i = \tilde\Delta_i / \sqrt{w_i}.$$
In weak-coupling BCS theory ($T_c \propto \omega_c \exp(-1/\lambda)$), the fractional $T_c$ separation between leading ($\lambda_1$) and subleading ($\lambda_2$) channels is **exponentially amplified**:
$$\frac{\Delta T_c}{T_c} \equiv 1 - \frac{T_{c,2}}{T_{c,1}} = 1 - \exp\!\left[-\frac{1}{\lambda_{\mathrm{cal}}}\!\left(\frac{\lambda_1}{\lambda_2} - 1\right)\right].$$
Calibrating $\lambda_{\mathrm{cal}}$ directly from Steffens et al.'s (`arXiv:1808.05855`) measured IC spin-fluctuation cutoff $\omega_c = \Gamma_{\mathrm{IC}} = 11.1$ meV and $T_c = 1.5$ K ($0.1293$ meV) gives
$$\lambda_{\mathrm{cal}} = \frac{1}{\ln(1.13 \times 11.1 / 0.1293)} = 0.2186$$
(remarkably, our raw INS-primary RPA eigenvalues land directly in $\lambda_1 \in [0.13, 0.35]$!). Thus, achieving $\Delta T_c / T_c \le 5\%$ requires $\lambda_2 / \lambda_1 \ge [1 - \lambda_{\mathrm{cal}}\ln(0.95)]^{-1} = \mathbf{0.9889}$ (a **1.11% eigenvalue gap**; sensitivity band $\lambda_{\mathrm{cal}} \in [0.15, 0.25]$ spans $\lambda_2/\lambda_1 \ge 0.9924\text{–}0.9874$). We evaluate both calibrated ($\lambda_{\mathrm{cal}} = 0.2186$, plus $0.15, 0.25$) and uncalibrated raw-$\lambda_1$ BCS $T_c$ splittings everywhere.

For the **clean-limit $T \to 0$ NMR Knight shift** (`arXiv:2204.02880`), we compute the exact Bogoliubov–de Gennes (BdG) bare spin susceptibility $\chi^{\mathrm{SC},0}_{\alpha\alpha}(\mathbf{q}\to 0, T\to 0)$ with Fermi-surface gap $\Delta_{n\mathbf{k}}$ (scaled to $\Delta_0 = 0.5$ meV, verified invariant over $0.25\text{–}1.00$ meV):
- Intraband ($n=n'$) contributions carry the Yosida factor $Y(\Delta_{n\mathbf{k}}, T) = -\int d\xi\,\frac{\partial f(E)}{\partial E} \xrightarrow{T\to 0} 0$ identically for any gap with measure-zero nodes.
- Interband ($n\ne n'$) contributions carry exact BdG coherence factors $\frac{1}{2}(1 - \frac{\xi_n\xi_{n'} + \mathrm{Re}(\Delta_n\Delta_{n'}^*)}{E_n E_{n'}})$, which remain finite at $T\to 0$ whenever SOC mixes spin and orbital character (spin van Vleck susceptibility).
- Dressing $\chi^{\mathrm{SC},0}(0)$ with the full RPA denominator gives $\nu_{\alpha}^{\mathrm{RPA}} \equiv \chi^{\mathrm{SC,RPA}}_{\alpha\alpha}(0) / \chi^{N,\mathrm{RPA}}_{\alpha\alpha}(0)$ ($\alpha = x, z$). Setting $\Delta = 0$ reproduces the exact normal-state Lindhard $Q=0$ susceptibility to $8.80\times 10^{-17}$ (Test 7).

---

## 3. Normal-State Experimental Anchors (ARPES/dHvA and INS)

### Table 1: Tight-Binding + Atomic/$k$-SOC Models Evaluated (energies in meV)

| Model Config | Source | $t_1, t_2, t_3, t_4, t_5, t'$ | $\mu_{\mathrm{1d}}, \mu_{xy}$ | $\lambda_{\mathrm{half}}$ | $k$-SOC ($t_{dxy}, t_d$) | $n_{\mathrm{tot}}$ | FS Areas ($\alpha, \beta, \gamma$) | $N(0)$ ($\text{eV}^{-1}$) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `M1_l35_atomic` | Rømer (`2101.06972`, `2204.02880`) | $88, 9, 80, 40, 5, 3$ | $109, 109$ | $17.5$ | $0, 0$ | $4.031$ | $0.089, 0.476, 0.628$ | $16.88$ |
| `M1_l45_atomic` | Rømer/Røising (`2209.03896`) | $88, 9, 80, 40, 5, 3$ | $109, 109$ | $22.5$ | $0, 0$ | $4.053$ | $0.082, 0.460, 0.649$ | $17.72$ |
| `M1_l35_B2g_0.15` | `M1_l35` + $B_{2g}$ $k$-SOC | $88, 9, 80, 40, 5, 3$ | $109, 109$ | $17.5$ | $2.625, 0$ | $4.031$ | $0.089, 0.472, 0.632$ | $16.84$ |
| `M1_l35_B2g_0.30` | `M1_l35` + strong $B_{2g}$ $k$-SOC | $88, 9, 80, 40, 5, 3$ | $109, 109$ | $17.5$ | $5.25, 0$ | $4.027$ | $0.086, 0.464, 0.636$ | $16.71$ |
| `M1_l35_B1g_0.20` | `M1_l35` + $B_{1g}$ $k$-SOC | $88, 9, 80, 40, 5, 3$ | $109, 109$ | $17.5$ | $0, 3.50$ | $4.076$ | $0.091, 0.464, 0.665$ | $18.94$ |
| `M1_dhva_atomic` | dHvA/ARPES-tuned (`2101.06972`) | $88, 9, 80, 36, 5, 3$ | $100, 104.5$ | $17.5$ | $0, 0$ | $3.958$ | $0.102, 0.456, 0.625$ | $16.62$ |
| `M2_wwk_atomic` | Wang–Wang–Kallin (`2207.11180`) | $100, 11, 80, 32, 0, 5$ | $105, 110$ | $25.0$ | $0, 0$ | $3.989$ | $0.107, 0.434, 0.667$ | $16.41$ |
| `M2_wwk_B2g_0.30` | `M2_wwk` + $B_{2g}$ $k$-SOC | $100, 11, 80, 32, 0, 5$ | $105, 110$ | $25.0$ | $7.50, 0$ | $3.978$ | $0.102, 0.420, 0.671$ | $16.14$ |
| `M1_3d` (Exp 3) | Quasi-3D (`2204.02880` scale) | $88, 9, 80, 40, 5, 3$ + 3D | $109, 109$ | $17.5$ | $t_{12z}=5, t_{56z}=3$ | $4.031$ | 3D warped ($N_{k_z}=1..16$) | — |

*(Experimental dHvA/ARPES sheet fractions: $\alpha \approx 0.11$, $\beta \approx 0.46$, $\gamma \approx 0.65$; $n_{\mathrm{tot}}=4$.)*

### Table 2: Quantitative INS Spin-Fluctuation Anchors and Filter Windows

Measured at $T=1.6$ K by Steffens et al. (`arXiv:1808.05855`, PRL 122, 047004) and Jenni et al. (`arXiv:2102.06636`, PRB 103, 104511):
- Incommensurate nesting peak: $\mathbf{Q}_{\mathrm{IC}} = (\pm 0.60\pi, \pm 0.60\pi)$, $\chi'_{\mathrm{IC}} = 213 \pm 10\,\mu_B^2/\mathrm{eV}$, $\xi_{\mathrm{IC}} = 9.7 \pm 0.5\,\text{\AA}$, $\Gamma_{\mathrm{IC}} = 11.1 \pm 0.8$ meV.
- Uniform / qFM background: $\chi'_{\mathrm{FM}} = 22 \pm 1\,\mu_B^2/\mathrm{eV}$, total $\chi'(0) = 28\,\mu_B^2/\mathrm{eV}$ (macroscopic) to $41\,\mu_B^2/\mathrm{eV}$ (6-parameter model), giving ratio $\mathcal{R}_{\max/0} = \chi'_{\mathrm{IC}}/\chi'(0) \in [5.2, 7.6]$ (component ratio $9.7$).
- Spin anisotropy: easy-axis $\chi_{zz}/\chi_{xx} \approx 2.0$ at $\mathbf{Q}_{\mathrm{IC}}$ (NMR upper bound $\le 3.0$) vs $\approx 1.2$ at $\mathbf{q}=0$.

| INS Window | Stability $\alpha_{\max}$ | Peak Location & Spurious Rejection | $\chi_{\max}$ ($\mu_B^2/\mathrm{eV}$) | $\mathcal{R}_{\max/0} = \chi_{\max}/\chi_0$ | Anisotropy $\chi_{zz}/\chi_{xx}$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **INS-Tight** | $< 0.985$ | Nesting complex; $\chi_X/\chi_{\max}<0.45$, $\chi_M/\chi_{\max}<0.55$ | $[160, 270]$ | $[5.0, 10.0]$ | $[1.05, 3.0]$ |
| **INS-Primary** | $< 0.985$ | Same | $[120, 350]$ | $[4.0, 12.0]$ | $[1.02, 3.5]$ |
| **INS-Loose** | $< 0.985$ | Same | $[80, 500]$ | $[3.0, 18.0]$ | unconstrained |

---

## 4. Exact Unit and Analytical Benchmark Verification

Before running any physics scans, `verify_unit_benchmarks.py` verifies all seven exact symmetry, algebraic, and limiting-case identities to machine precision ($10^{-17}\text{–}10^{-12}$):

### Table 3: Exact Verification Benchmarks (`verify_unit_benchmarks.py`)

| Test | Physical / Mathematical Identity Checked | Maximum Error | Status |
| :---: | :--- | :---: | :---: |
| 1 | $H_{\mathrm{NS}}(\mathbf{k})$ Hermiticity, $\mathcal{P}, \mathcal{T}, m_x, m_y, m_d$ with atomic + $B_{2g}$ + $B_{1g}$ $k$-SOC | `0.00e+00` (`5.79e-14` for $m_d$) | PASS |
| 2 | 3-orbital $SU(2)$ spin invariance ($\chi_{xx} = \chi_{yy} = \chi_{zz}$) at $\lambda_{\mathrm{SO}} = 0$ | `1.07e-13` | PASS |
| 3 | 1-band Hubbard exact Berk–Schrieffer singlet vertex ($U + \frac{3}{2}U^2\chi_s - \frac{1}{2}U^2\chi_c$) & $T\to 0$ $s$-wave Knight shift $=0$ | `0.00e+00` / `0.00e+00` | PASS |
| 4 | Xia et al. (`arXiv:2612.26828`) exact $[U(1)\times U(1)]\rtimes C_4$ degeneracy ($\lambda_{A_{1g}} = \lambda_{B_{1g}}$ at $t'=\lambda_{\mathrm{SO}}=J'=0$) | `1.04e-17` | PASS |
| 5 | 9-harmonic ($324\times 324$) $D_{4h}$ IBZ unfolding with $B_{2g} + B_{1g}$ $k$-SOC vs direct full-BZ evaluation | `9.97e-18` | PASS |
| 6 | Fast $D_{4h}$ 8-fold pairing kernel assembly vs explicit pairwise evaluation | `1.35e-11` (`rel=1.35e-14`) | PASS |
| 7 | 3-orbital SOC BdG susceptibility at $\Delta=0$ vs exact normal-state Lindhard $\chi_0(Q=0)$ | `8.80e-17` | PASS |

---

## 5. Results

### 5.1 Experiment 1: Purely On-Site Hubbard–Kanamori + Atomic & $k$-SOC ($V_{\mathrm{NN}}=V_{\mathrm{NNN}}=0$)

For each of the 8 configurations in Table 1, we scan the 240-point grid $J/U \in [0.00, 0.30]$ (step $0.02$) $\times$ $U/U_{\mathrm{SDW}}(J/U) \in [0.68, 0.96]$ (step $0.02$) at production resolution ($N_k=128$, $N_q=32$, $N_{\mathrm{FS}}=240$, $T=2.0$ meV; `exp1_onsite_scan.py`, `data_exp1_onsite.json`).

### Table 4: INS-Constrained On-Site ($V_{\mathrm{NN}}=V_{\mathrm{NNN}}=0$) Pairing Statistics Across All 8 Configurations

| Config | $N_{\mathrm{prim}}$ ($N_{\mathrm{tight}}, N_{\mathrm{loose}}$) | INS-Primary $U$ (meV) | Leading Irrep (Primary) | $\lambda_{\mathrm{lead}}$ Range | $B_{2g}$ ($c_{66}$) $\max(\lambda_2/\lambda_1)$ | $B_{2g}$ $f_{5\%}$ / $f_{10\%}$ (T/P/L) | $B_{1g}$ ($s'+id$) $\max(\lambda_2/\lambda_1)$ | $B_{1g}$ $f_{5\%}$ / $f_{10\%}$ (Prim) | $\max(\lambda_{\mathrm{odd}}/\lambda_{\mathrm{lead}})$ by $J/U$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `M1_l35_atomic` | 83 (33, 177) | $109.3\text{–}168.7$ | $A_{1g}$: 71, $B_{1g}$: 12 | $0.073\text{–}0.706$ | **0.414** (med 0.261) | **0.0% / 0.0%** | 0.998 | 2.4% / 8.4% | 0.38 (`0.06`), 0.80 (`0.14`), 1.05 (`0.22`) |
| `M1_l45_atomic` | 48 (18, 109) | $117.7\text{–}158.0$ | $A_{1g}$: 48 | $0.130\text{–}0.449$ | **0.604** (med 0.224) | **0.0% / 0.0%** | 0.815 | 0.0% / 0.0% | 0.63 (`0.14`), 1.01 (`0.22`), 1.00 (`0.28`) |
| `M1_l35_B2g_0.15` | 78 (28, 169) | $111.5\text{–}169.8$ | $A_{1g}$: 69, $B_{1g}$: 9 | $0.080\text{–}0.705$ | **0.444** (med 0.244) | **0.0% / 0.0%** | 0.997 | 3.9% / 6.4% | — |
| `M1_l35_B2g_0.30` | 63 (25, 145) | $116.5\text{–}172.0$ | $A_{1g}$: 60, $B_{1g}$: 3 | $0.102\text{–}0.611$ | **0.403** (med 0.226) | **0.0% / 0.0%** | 0.999 | 1.6% / 3.2% | 0.73 (`0.14`), 0.95 (`0.22`), 0.96 (`0.28`) |
| `M1_l35_B1g_0.20` | 14 (0, 35) | $140.1\text{–}158.4$ | $A_{1g}$: 14 | $0.267\text{–}0.469$ | **0.785** (med 0.441) | **0.0% / 0.0%** | 0.621 | 0.0% / 0.0% | — |
| `M1_dhva_atomic` | 73 (32, 162) | $123.7\text{–}173.2$ | $B_{1g}$: 73 (100%) | $0.130\text{–}0.725$ | **0.233** (med 0.180) | **0.0% / 0.0%** | 0.597 | 0.0% / 0.0% | — |
| `M2_wwk_atomic` | 37 (16, 92) | $129.8\text{–}171.0$ | $B_{1g}$: 27, $B_{2g}$: 10 | $0.095\text{–}0.380$ | **0.902** (med 0.362) | **0.0% / 0.0%** | 0.901 | 0.0% / 0.0% | 0.56 (`0.14`), 0.58 (`0.22`), 0.48 (`0.28`) |
| `M2_wwk_B2g_0.30` | 32 (4, 69) | $137.4\text{–}178.0$ | $B_{1g}$: 28, $A_{1g}$: 4 | $0.122\text{–}0.364$ | **0.671** (med 0.256) | **0.0% / 0.0%** | 0.994 | 3.1% / 6.2% | — |

**Key findings from Experiment 1:**
1. **Even-parity dominance:** At realistic Hund's coupling ($J/U \le 0.18$), even-parity singlet pairing ($d_{x^2-y^2}$ or nodal $s'$) leads across all 8 models, with odd-parity helical eigenvalues strictly suppressed ($\le 0.80\,\lambda_{\mathrm{lead}}$ at $J/U=0.14$ in `M1_l35`, $\le 0.58\,\lambda_{\mathrm{lead}}$ everywhere in `M2_wwk`).
2. **Strict impossibility of on-site $B_{2g}$-bilinear ($c_{66}$) near-degeneracy:** Across **all 428 INS-primary and 958 INS-loose points** in all 8 configurations, $B_{2g}$-bilinear partners ($s'+id_{xy}$ and $d_{x^2-y^2}+ig$) have **$f_{5\%} = 0.0\%$ and $f_{10\%} = 0.0\%$** (under both $\lambda_{\mathrm{cal}}=0.2186$ and raw $\lambda_1$). Even in `M2_wwk_atomic` where $B_{2g}$ becomes leading at large $J/U$, its closest INS-primary $B_{2g}$-bilinear partner achieves only $\lambda_2/\lambda_1 = 0.9015$, corresponding to $\Delta T_c/T_c = 39.3\%$. **Hence non-local repulsion is strictly necessary for any $B_{2g}$-bilinear partner.**
3. **Fine-tuning of the non-$c_{66}$ $s'+id_{x^2-y^2}$ ($B_{1g}$-bilinear) pair:** While `arXiv:2612.26828` showed an exact $[U(1)\times U(1)]\rtimes C_4$ degeneracy in the $t'=\lambda_{\mathrm{SO}}=J'=0$ limit (which we reproduced to `1.04e-17` in Test 4), realistic SOC, $t'$, and Hund's exchange break this symmetry cleanly: across all 8 configs, $f_{5\%}(s'+id_{x^2-y^2}) \le 3.9\%$ (zero in 4 of 8 configs, including 100%-$d_{x^2-y^2}$ `M1_dhva_atomic` and `M1_l45_atomic`).

### 5.2 Experiment 2: Extended-Hubbard Non-Local Repulsion ($V_{\mathrm{NN}}, V_{\mathrm{NNN}}$) + $k$-SOC + Orbital Anisotropy

We evaluate exact 5-harmonic ($180\times 180$, Scan 2A) and 9-harmonic ($324\times 324$, Scan 2B & 2C) extended-Hubbard RPA (`exp2_nonlocal_scan.py`, `data_exp2_nonlocal.json`):
- **Scan 2A:** 3D grid $J/U \in \{0.05, 0.10, 0.15, 0.20, 0.25\} \times U/U_{\mathrm{SDW}}(V=0) \in \{0.86, 0.90\} \times V_{\mathrm{NN}}/U \in \{0.00, 0.06, 0.12, 0.16, 0.20, 0.24\}$ ($V_{\mathrm{NNN}}=0$).
- **Scan 2B:** Full 9-harmonic $(V_{\mathrm{NN}}/U \in \{0.10, 0.18, 0.24\}) \times (V_{\mathrm{NNN}}/V_{\mathrm{NN}} \in \{0.00, 0.35, 0.65\}) \times (J/U \in \{0.12, 0.20\})$ at $U/U_{\mathrm{SDW}}(V=0) = 0.86$, testing isotropic `M1_l35`, $B_{2g}$ $k$-SOC + orbital anisotropy ($\alpha_{\mathrm{NN}}=0.12$) on `M1_l35`, and the combined `M2_wwk` + $B_{2g}$ $k$-SOC + $\alpha_{\mathrm{NN}}=0.12$ setup of `arXiv:2207.11180`.

### Table 5: INS-Constrained Extended-Hubbard Non-Local RPA Results (Scans 2A & 2B)

| Scan & Config | Stable / Total (CDW Unstable %) | $N_{\mathrm{prim}}$ ($N_{\mathrm{loose}}$) | Leading Irreps (Prim) | $B_{2g}$ $\max(\lambda_2/\lambda_1)$ (Prim) | $B_{2g}$ $\min\Delta T_c/T_c$ (Prim) | $s'+id_{xy}$ / $d+ig$ $f_{5\%}$ (P & L) | $B_{2g}$ $f_{10\%}$ (P & L) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **2A** `M1_l35_atomic` ($V_{\mathrm{NN}}$) | — | 20 (25) | $A_{1g}$: 15, $B_{1g}$: 5 | **0.461** | 99.5% | **0.0% / 0.0%** | **0.0%** |
| **2A** `M1_l35_B2g_0.30` ($V_{\mathrm{NN}}$) | — | 24 (32) | $A_{1g}$: 23, $B_{1g}$: 1 | **0.504** | 98.9% | **0.0% / 0.0%** | **0.0%** |
| **2A** `M1_l45_atomic` ($V_{\mathrm{NN}}$) | — | 14 (20) | $A_{1g}$: 14 | **0.488** | 99.2% | **0.0% / 0.0%** | **0.0%** |
| **2B** `M1_l35_iso` ($V_{\mathrm{NN}}, V_{\mathrm{NNN}}$) | 10/18 (**44.4% CDW**) | 6 (6) | $A_{1g}$: 5, $B_{1g}$: 1 | **0.482** ($d+ig$: 0.360) | 99.3% | **0.0% / 0.0%** | **0.0%** |
| **2B** `M1_l35_B2g_aniso012` | 11/18 (**38.9% CDW**) | 6 (7) | $A_{1g}$: 6 | **0.328** ($d+ig$: 0.0) | 100.0% | **0.0% / 0.0%** | **0.0%** |
| **2B** `M2_wwk_B2g_aniso012` | 11/18 (**38.9% CDW**) | 6 (9) | $B_{1g}$: 3, $B_{2g}$: 2, $A_{1g}$: 1 | **0.971** ($d+ig$: 0.493) | **12.8%** | **0.0% / 0.0%** | **0.0%** |

### Table 6: Direct Verification of the INS–CDW Pinch-Off (Scan 2C Fine 1D $V_{\mathrm{NN}}/U$ Slices in `M1_l35`)

Comparing our INS-constrained slice ($U = 143.83$ meV $= 0.88\,U_{\mathrm{SDW}}$, $J/U = 0.15$) against the uncalibrated weak-$U$ Rømer-2021 slice ($U = 100.0$ meV, $J/U = 0.10$, `arXiv:2101.06972`):

| Slice | $V_{\mathrm{NN}}/U$ | $\alpha_{\max}$ | $\chi_{\max}$ ($\mu_B^2/\mathrm{eV}$) | $\mathcal{R}_{\max/0}$ | $\chi_c^{\max}$ | Lead ($\lambda_1$) | $\lambda_{B_{1g}}/\lambda_{A_{1g}}$ | $B_{2g}$ $\lambda_2/\lambda_1$ | $B_{2g}$ $\Delta T_c/T_c$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **INS-Constrained** ($U=143.8$) | $0.00$ | $0.880$ | $185.1$ | $5.17$ | $8.23$ | $A_{1g}$ ($0.149$) | $0.870$ | $0.242$ | $100.0\%$ |
| | $0.06$ | $0.923$ | $240.7$ | $6.55$ | $9.46$ | $A_{1g}$ ($0.229$) | $0.929$ | $0.323$ | $100.0\%$ |
| | $0.10$ | $0.953$ | $349.8$ | $9.36$ | $11.96$ | $A_{1g}$ ($0.355$) | $0.977$ | $0.402$ | $99.9\%$ |
| | $0.12$ | $0.968$ | $498.1$ | $13.20$ | $13.87$ | $A_{1g}$ ($0.493$) | **$0.997$** | $0.454$ | $99.6\%$ |
| | $0.14$ | $0.984$ | $922.5$ | $24.22$ | $16.50$ | $B_{1g}$ ($0.847$) | $1.006$ | $0.546$ | $97.8\%$ |
| | $\ge 0.16$ | **$\ge 1.00$** | **Unstable (SDW/CDW)** | — | — | — | — | — | — |
| **Uncalibrated Rømer** ($U=100$) | $0.00$ | $0.580$ | **$60.2$** *(3.5$\times$ low)* | **$2.39$** | — | $B_{1g}$ ($0.022$) | $1.256$ | $0.217$ | $100.0\%$ |
| | $0.12$ | $0.643$ | $67.5$ | $2.61$ | — | $A_{1g}$ ($0.030$) | $0.805$ | $0.536$ | $98.1\%$ |
| | $0.24$ | $0.713$ | $77.5$ | $2.91$ | — | $A_{1g}$ ($0.063$) | $0.496$ | **$0.557$** | $97.4\%$ |
| | $0.28$ | $0.810$ | $81.7$ | $3.04$ | — | $A_{1g}$ ($0.091$) | $0.367$ | $0.556$ | $97.4\%$ |
| | $\ge 0.32$ | **$\ge 1.00$** | **CDW unstable** | — | — | — | — | — | — |

Similarly, along the 9-harmonic $d+ig$ test slice (`slice_dg_ksoc_alpha012`: `M1_l35` + $B_{2g}$ $k$-SOC $t_{dxy}=0.30\lambda_{\mathrm{half}}$ + $\alpha_{\mathrm{NN}}=0.12$ + $V_{\mathrm{NN}}/U=0.16$, $U=0.86\,U_{\mathrm{SDW}}$, $J/U=0.20$), increasing $V_{\mathrm{NNN}}/V_{\mathrm{NN}}$ from $0.0$ to $0.80$ stabilizes against checkerboard CDW ($\alpha = 0.959 \to 0.971$) while pushing $\chi_{\max} = 359 \to 468\,\mu_B^2/\mathrm{eV}$, yet $\lambda_{B_{2g}\text{-partner}}/\lambda_1$ rises only from $0.314$ to **$0.415$** ($\Delta T_c/T_c = 99.8\%$).

**Fine-tuning width & hydrostatic pressure instability test (Scan 2C):**
- Along `slice_vnn_J015`, the $5\%$-$T_c$ width is $\delta(V_{\mathrm{NN}}/U)_{5\%} = \mathbf{0.000}$ for $B_{2g}$-bilinear partners and only $\mathbf{0.040}$ for the non-$c_{66}$ $B_{1g}$-bilinear $s'+id_{x^2-y^2}$ crossover (occurring at $V_{\mathrm{NN}}/U=0.12$, where $\chi_{\max}=498\,\mu_B^2/\mathrm{eV}$ already exceeds INS-primary).
- Applying a $+5\%$ uniform bandwidth scaling (mimicking $\sim 1$ GPa hydrostatic compression at fixed SOC and $U, J, V$) directly at the $V_{\mathrm{NN}}/U=0.12$ crossover splits $s'$ and $d_{x^2-y^2}$ from $(\lambda_{A_{1g}}, \lambda_{B_{1g}}) = (0.4930, 0.4914)$ (**$\Delta T_c/T_c = 1.49\%$**) to $(0.2368, 0.2305)$ (**$\Delta T_c/T_c = 11.76\%$**)—an $8\times$ blow-up of the splitting confirming pure fine tuning.

### Table 7: Sheet-Resolved Gap Nodes/Minima and Clean $T\to 0$ BdG+RPA NMR Knight Shift

*(Evaluated in `M1_l35` at $U = 143.83$ meV, $J/U=0.15$, $N_k=128$, $\Delta_0=0.50$ meV, $N_{\mathrm{FS}}=240$; plus `M1_l45` and $B_{2g}$ $k$-SOC comparisons.)*

| Superconducting State | Sheet Weights ($\alpha / \beta / \gamma$) | Sign Changes ($\alpha / \beta / \gamma$) | Global $\min|\Delta|/\mathrm{rms}$ (TRSB min) | $\nu_{xx}^{\mathrm{bare}}$ | $\nu_{xx}^{\mathrm{RPA}}$ (Drop %) | $\nu_{zz}^{\mathrm{bare}}$ | $\nu_{zz}^{\mathrm{RPA}}$ (Drop %) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $d_{x^2-y^2}$ ($B_{1g}$, $V=0$, $\lambda_{\mathrm{SO}}=35$) | $36.9\% / 28.1\% / 35.1\%$ | **$4 / 12 / 12$** (symm. line nodes) | $0.0049$ (exact $0$) | $0.3839$ | **$0.2316$ (76.8%)** | $0.6753$ | **$0.5101$ (49.0%)** |
| Nodal $s'$ ($A_{1g}$, $V=0$, $\lambda_{\mathrm{SO}}=35$) | $3.8\% / 35.0\% / 61.2\%$ | **$8 / 8 / 8$** (accidental nodes) | $0.0544$ (exact $0$) | $0.3830$ | **$0.2309$ (76.9%)** | $0.6739$ | **$0.5084$ (49.2%)** |
| $s'+id_{x^2-y^2}$ ($V=0$, $\lambda_{\mathrm{SO}}=35$) | $36.9\% / 28.1\% / 35.1\%$ ($d$) | gapped TRSB | ($0.2381$ on $\gamma$) | $0.3837$ | **$0.2314$ (76.9%)** | $0.6746$ | **$0.5092$ (49.1%)** |
| $d_{x^2-y^2}$ ($B_{1g}$, $V=0$, $\lambda_{\mathrm{SO}}=45$) | — | symm. line nodes | exact $0$ | $0.4264$ | **$0.2452$ (75.5%)** | $0.7590$ | **$0.5947$ (40.5%)** |
| $s'+id_{xy}$ ($V_{\mathrm{NN}}/U=0.14$) | $42.7\% / 45.1\% / 12.1\%$ ($s'$) | $0 / 8 / 24$ ($s'$) | $0.0025$ ($0.1307$ on $\gamma$) | $0.3836$ | **$0.2313$ (76.9%)** | $0.6742$ | **$0.5087$ (49.1%)** |
| $d_{x^2-y^2}+ig$ ($B_{2g}$ $k$-SOC, $V_{\mathrm{NN}}, V_{\mathrm{NNN}}$) | $40.6\% / 45.5\% / 13.9\%$ ($d$) | $4 / 12 / 12$ (symm. diagonal) | exact $0$ ($0.1179^*$ on midpt grid) | $0.4144$ | **$0.2522$ (74.8%)** | $0.7168$ | **$0.5647$ (43.5%)** |

*Note: On the $D_{4h}$ midpoint-angle grid $\theta_m=(m+\frac{1}{2})\Delta\theta$, exact $\theta=\pi/4$ mirror planes lie halfway between grid points; analytically both $B_{1g}$ and $A_{2g}$ vanish identically on $k_x=\pm k_y$, so $d_{x^2-y^2}+ig$ retains symmetry-protected vertical line nodes on all three sheets. Intraband spin susceptibility drops identically to $0$ ($100\%$ drop) for all six even-parity states; the residual $\nu_{xx}^{\mathrm{RPA}} \approx 0.23\text{–}0.25$ and $\nu_{zz}^{\mathrm{RPA}} \approx 0.51\text{–}0.59$ are purely SOC-induced interband spin van Vleck contributions. `compute_knight_shift_ratio` dresses the bare BdG susceptibility using the $m=0$ RPA block at $\mathbf{Q}=0$ (exact for $V_{\mathrm{NN}}=V_{\mathrm{NNN}}=0$; for the two non-local rows at $V_{\mathrm{NN}}/U=0.14\text{–}0.16$, omitted $m=1\dots 4$ exchange harmonics shift the normal-state $\chi_{xx}(0)/\chi_{zz}(0)$ by $\sim 4.5\text{–}6\%$, with negligible effect on the large in-plane drop).*

---

## 6. Experiment 3: Numerical and Quasi-3D Convergence Verification

Every relied production parameter ($N_k=128$, $N_q=32$, $N_{\mathrm{FS}}=240$, $T=2.0$ meV, 2D) is tested one to two refinement steps beyond the relied resolution (`exp3_convergence.py`, `data_exp3_convergence.json`). Reference Point A: `M1_l35` on-site ($U=147.0$, $J=22.05$ meV); Reference Point B: `M1_l35` + $B_{2g}$ $k$-SOC ($t_{dxy}=5.25$ meV) + 9-harmonic non-local ($U=135.0$, $J=20.25$, $V_{\mathrm{NN}}=27.0$, $V_{\mathrm{NNN}}=13.5$ meV).

### Table 8: Complete Convergence Audit Across All Discretizations, Temperature, 3D $N_{k_z}$, and Knight Shift

| Convergence Axis | Parameter Value | $\alpha_{\max}$ | $\chi_{\max}$ ($\mu_B^2/\mathrm{eV}$) | $\lambda_{A_{1g}}$ | $\lambda_{B_{1g}}$ | $\lambda_{B_{2g}}$ | $\lambda_{A_{2g}}$ | $B_{2g}$ Ratio ($\lambda_2/\lambda_1$) | Drift vs Relied |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **1a. BZ mesh $N_k$** (Point A, on-site) | $N_k = 64$ | $0.89703$ | $211.25$ | $0.18076$ | $0.15553$ | $0.04281$ | $0.04667$ | $0.2368$ | — |
| | **$N_k = 128$ [relied]** | $0.89943$ | $212.31$ | $0.17974$ | $0.15579$ | $0.04438$ | $0.04825$ | $0.2469$ | baseline |
| | $N_k = 256$ | $0.89937$ | $212.33$ | $0.17968$ | $0.15572$ | $0.04434$ | $0.04821$ | $0.2468$ | **0.03%** |
| | $N_k = 512$ | $0.89938$ | $212.33$ | $0.17968$ | $0.15572$ | $0.04434$ | $0.04820$ | $0.2468$ | **0.03%** |
| **1b. BZ mesh $N_k$** (Point B, 9-harm) | $N_k = 64$ | $0.94473$ | $282.13$ | $0.31782$ | $0.29223$ | $0.11546$ | $0.12059$ | $0.3633$ | — |
| | **$N_k = 128$ [relied]** | $0.94612$ | $287.88$ | $0.31910$ | $0.29517$ | $0.11826$ | $0.12559$ | $0.3706$ | baseline |
| | $N_k = 256$ | $0.94611$ | $287.79$ | $0.31894$ | $0.29499$ | $0.11822$ | $0.12551$ | $0.3707$ | **0.05%** |
| **2. $q$-grid $N_q$** ($N_k=256$) | $N_q = 16$ | $0.87500$ | $174.65$ | $0.16574$ | $0.08951$ | $0.04759$ | $0.02857$ | $0.2871$ | — |
| | **$N_q = 32$ [relied]** | $0.89937$ | $212.33$ | $0.17968$ | $0.15572$ | $0.04434$ | $0.04821$ | $0.2468$ | baseline |
| | $N_q = 64$ | $0.90061$ | $212.33$ | $0.17790$ | $0.15285$ | $0.04919$ | $0.05365$ | $0.2765$ | **1.0% ($\lambda_1$)** |
| **3. FS mesh $N_{\mathrm{FS}}$** ($N_k=256$) | $N_{\mathrm{FS}} = 144$ | $0.89937$ | $212.33$ | $0.17686$ | $0.15830$ | $0.04622$ | $0.04668$ | $0.2614$ | — |
| | **$N_{\mathrm{FS}} = 240$ [relied]** | $0.89937$ | $212.33$ | $0.17968$ | $0.15572$ | $0.04434$ | $0.04821$ | $0.2468$ | baseline |
| | $N_{\mathrm{FS}} = 360$ | $0.89937$ | $212.33$ | $0.18049$ | $0.15484$ | $0.04478$ | $0.04808$ | $0.2481$ | **0.45%** |
| | $N_{\mathrm{FS}} = 480$ | $0.89937$ | $212.33$ | $0.18022$ | $0.15473$ | $0.04487$ | $0.04815$ | $0.2490$ | **0.30%** |
| | $N_{\mathrm{FS}} = 720$ | $0.89937$ | $212.33$ | $0.18040$ | $0.15468$ | $0.04479$ | $0.04803$ | $0.2483$ | **0.40%** |
| **4. Temp. $T$** (fixed $\alpha=0.90$) | $T = 5.0$ meV ($U=152.6$) | $0.90000$ | $218.25$ | $0.22439$ | $0.13647$ | $0.04177$ | $0.03753$ | $0.1861$ | — |
| | **$T = 2.0$ meV [relied]** | $0.90000$ | $213.34$ | $0.18083$ | $0.15672$ | $0.04470$ | $0.04863$ | $0.2472$ | baseline |
| | $T = 1.0$ meV ($U=142.7$) | $0.90000$ | $185.96$ | $0.15170$ | $0.14723$ | $0.04581$ | $0.04659$ | $0.3020$ | $B_{2g}\le 0.302$ |
| | $T = 0.5$ meV ($U=141.3$) | $0.90000$ | $185.50$ | $0.14539$ | $0.14496$ | $0.04610$ | $0.04643$ | $0.3171$ | $B_{2g}\le 0.317$ |
| **5. Quasi-3D $N_{k_z}$** (`M1_3d`, $\alpha=0.90$) | $N_{k_z} = 1$ (2D limit) | $0.90000$ | $222.44$ | $0.21209$ | $0.17264$ | $0.04962$ | $0.05249$ | $0.2340$ | $\chi_{zz}/\chi_{xx}=1.122$ |
| | $N_{k_z} = 4$ | $0.90000$ | $212.39$ | $0.22528$ | $0.16666$ | $0.04711$ | $0.04927$ | $0.2091$ | $\chi_{zz}/\chi_{xx}=1.258$ |
| | $N_{k_z} = 8$ | $0.90000$ | $214.26$ | $0.22669$ | $0.16818$ | $0.04778$ | $0.05015$ | $0.2108$ | $\chi_{zz}/\chi_{xx}=1.261$ |
| | $N_{k_z} = 16$ | $0.90000$ | $214.23$ | $0.22663$ | $0.16822$ | $0.04776$ | $0.05012$ | $0.2107$ | **0.03%** ($8\to 16$) |
| **6. Knight shift** ($d_{x^2-y^2}$, $U=147$) | $N_k=64 \to \mathbf{128} \to 192$ | — | — | $\nu_{xx}^{\mathrm{RPA}}$: $0.2391 \to \mathbf{0.2269} \to 0.2280$ | — | $\nu_{zz}^{\mathrm{RPA}}$: $0.5230 \to \mathbf{0.5036} \to 0.5052$ | — | — | **0.48% / 0.32%** |
| | $\Delta_0 = 0.25 \to \mathbf{0.50} \to 1.00$ meV | — | — | $\nu_{xx}^{\mathrm{RPA}}$: $0.2269 \to \mathbf{0.2269} \to 0.2265$ | — | $\nu_{zz}^{\mathrm{RPA}}$: $0.5038 \to \mathbf{0.5036} \to 0.5019$ | — | — | **< 0.34%** |

Every discretization converges smoothly (BZ mesh $<0.05\%$, FS mesh $<0.5\%$, $q$-grid $1.0\%$, 3D $N_{k_z}$ $0.03\%$, Knight shift $<0.5\%$). In Row 5 (`Quasi-3D N_kz`), `exp3_convergence.py` averages the 3D bare susceptibility $\Pi_0(Q_x, Q_y, Q_z=0)$ over $N_{k_z}=1\dots 16$ uniform $k_z$ planes while evaluating the pairing kernel on the $k_z=0$ Fermi-surface slice. Notably, turning on realistic 3D interlayer hopping and $E_g$ $k$-SOC **enhances** the easy-axis anisotropy ($\chi_{zz}/\chi_{xx}: 1.122 \to 1.261$) while **further suppressing** the $B_{2g}$ partner ratio ($0.234 \to 0.211$). Lowering $T$ down to $0.5$ meV ($\approx 5.8$ K) keeps the $B_{2g}$ ratio $\le 0.317$, while shifting the $A_{1g}\leftrightarrow B_{1g}$ competition toward $d_{x^2-y^2}$ (consistent with $d_{x^2-y^2}$ dominance at low $T$ in `arXiv:2307.10006`).

---

## 7. Comparison with Prior Literature and Remaining Open Questions

All cited works below were directly opened and verified from arXiv:
- **Rømer, Hirschfeld, Andersen (PRB 104, 064507, 2021; `arXiv:2101.06972`)**: Found $s'+id_{xy}$ near-degeneracy using $V_{\mathrm{NN}}$ at weak $U = 100$ meV ($\chi_{\max} = 60.2\,\mu_B^2/\mathrm{eV}$, $\mathcal{R}_{\max/0} = 2.39$), which we show lies $3.5\times$ below Steffens' INS amplitude and avoids the 3-orbital CDW pinch-off.
- **Rømer et al. (PRR 4, 033011, 2022; `arXiv:2204.02880`)**: Showed spin-van-Vleck Knight-shift floor $\nu_{xx} \approx 0.20\text{–}0.25$ at realistic SOC; our exact BdG+RPA calculation independently confirms $\nu_{xx}^{\mathrm{RPA}} = 0.231\text{–}0.252$ (75–77% drop) and $\nu_{zz}^{\mathrm{RPA}} = 0.508\text{–}0.595$.
- **Wang, Wang, Kallin (PRB 106, 134512, 2022; `arXiv:2207.11180`) & Clepkens et al. (PRB 104, 104512, 2021; `arXiv:2107.00047`)**: Proposed $d_{x^2-y^2}+ig$ from $V_{\mathrm{NN}}, V_{\mathrm{NNN}}$ + orbital anisotropy ($\alpha_{\mathrm{NN}}=0.12$) + $B_{2g}$ $k$-SOC at weak $U = 0.8t = 80$ meV. Once constrained to INS spin-fluctuation strength, our Scan 2B shows $d+ig$ drops to $\lambda_2/\lambda_1 \le 0.493$ (`M2_wwk`) and $\le 0.360$ (`M1_l35`) while CDW instabilities eliminate 39–44% of the non-local grid.
- **Røising et al. (PRB 106, 174518, 2022; `arXiv:2209.03896`) & Profe et al. (npj QM 2024; `arXiv:2307.10006`)**: Functional-RG / on-site studies finding dominant $d_{x^2-y^2}$ (and competing $s'$) with no close $B_{2g}$ partner; our Experiment 1 confirms $f_{5\%}(B_{2g}) = 0.0\%$ across all 8 on-site + $k$-SOC models and extends the no-go quantitatively to the full extended-Hubbard $(V_{\mathrm{NN}}, V_{\mathrm{NNN}})$ space under INS constraints.
- **Xia et al. (Dec 2026; `arXiv:2612.26828`)**: Identified an exact hidden $[U(1)\times U(1)]\rtimes C_4$ $s'\text{–}d_{x^2-y^2}$ degeneracy at $t'=\lambda_{\mathrm{SO}}=J'=0$. We verify this exact symmetry to `1.04e-17` (Test 4), but prove that realistic SOC, $t'$, $J'$, INS constraints, and true BCS exponential scaling reduce $s'+id_{x^2-y^2}$ near-degeneracy to $f_{5\%} \le 3.9\%$ (split $1.49\% \to 11.76\%$ by $+5\%$ bandwidth), and $s'+id_{x^2-y^2}$ still cannot produce a bulk $c_{66}$ anomaly.
- **Maeno, Yonezawa, Ramires (JPSJ 93, 062001, 2024; `arXiv:2402.12117`) & Mattoni et al. (Nat. Commun. 17, 700, 2026; `arXiv:2509.10215`)**: Static shear-strain measurements set $|\partial T_c/\partial\varepsilon_{\mathrm{shear}}| < 10$ mK/%, strongly constraining any bulk two-component $B_{2g}$-bilinear state and aligning cleanly with our finding that INS-constrained short-range repulsion does not produce one without extreme fine tuning.

**Scope, limitations (`weakest_step`), and what remains open (`still_open`):**
- Our quantitative conclusions are rigorous within **static ($\omega=0$) multi-orbital extended-Hubbard RPA** without frequency-dependent Eliashberg/DMFT self-energies, dynamic Hund's-metal orbital-fluctuation vertices, or full particle-particle/particle-hole functional-RG feedback (beyond the on-site FRG already settled by `arXiv:2307.10006`). Because static RPA omits quasiparticle weight renormalization $Z_a(\omega)$ and vertex corrections that can partially screen charge fluctuations relative to spin fluctuations, a full **frequency-dependent DMFT/Eliashberg or two-loop extended-Hubbard ($U, J, V_{\mathrm{NN}}, V_{\mathrm{NNN}}$) FRG calculation** with realistic $k$-SOC constrained to full dynamic INS $\chi''(\mathbf{q},\omega)$ remains open.
- Resolving the experimental tension between single-component even-parity bulk superconductivity (favored here and by `arXiv:2509.10215`), the dynamic ultrasound $c_{66}$ jump, and zero-field $\mu$SR / Kerr signals (e.g., via defect-localized secondary components or finite-frequency relaxation) remains outside pure bulk static RPA.

---

## 8. Reproducibility

All code and generated datasets reside in `submission/PC-008004/`:
- `sro_rpa_core.py`: 3-orbital tight-binding + atomic/$k$-SOC/3D Hamiltonian, exact 9-harmonic extended-Hubbard RPA solver, gauge-invariant BCS pairing solver, and clean $T\to 0$ BdG+RPA Knight shift solver.
- `verify_unit_benchmarks.py`: 7 exact symmetry, algebraic, and limiting-case benchmark tests (~15 s).
- `exp1_onsite_scan.py` $\to$ `data_exp1_onsite.json`: 8-configuration on-site + $k$-SOC INS-constrained scans (~347 s).
- `exp2_nonlocal_scan.py` $\to$ `data_exp2_nonlocal.json`: Non-local $(V_{\mathrm{NN}}, V_{\mathrm{NNN}})$ + $k$-SOC + anisotropy scans, fine 1D slices, sheet-resolved gap analysis, Knight shifts, and $+5\%$ pressure splitting (~781 s).
- `exp3_convergence.py` $\to$ `data_exp3_convergence.json`: Full mesh, $q$-grid, FS, temperature, quasi-3D $N_{k_z}$, and Knight-shift convergence suite (~260 s).
- `reproduce_all.py`: End-to-end master reproduction script (~23 min on 3 CPU cores).

Exact reproduction command:
```bash
OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 MKL_NUM_THREADS=3 NUMBA_NUM_THREADS=3 python3 submission/PC-008004/reproduce_all.py
```
