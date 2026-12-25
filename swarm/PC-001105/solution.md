# PC-001105: Interacting Charge-Conserving Topological Crystalline Insulators in 3D

## Scope and Summary

We determine the exact abelian stacking group $\mathrm{TP}_4(\mathcal{H}_G)$, Atiyah–Hirzebruch spectral sequence (AHSS) $E^2$ page, exact differential $d_3 = Q_1$ rank, $E^\infty$ page, generators and relations, distinguishing stabilizer-pullback invariants $\Phi$, and filling-enforcement quantum $q_{\min}$ for **42 of the 230** ordinary 3D crystallographic space groups:

- **Triclinic (2/2):** $P1$ (No. 1), $P\bar{1}$ (No. 2)
- **Monoclinic (13/13):** $P2$ (No. 3, entry point), $P2_1$ (4), $C2$ (5), $Pm$ (6), $Pc$ (7), $Cm$ (8), $Cc$ (9), $P2/m$ (10), $P2_1/m$ (11), $C2/m$ (12), $P2/c$ (13), $P2_1/c$ (14), $C2/c$ (15)
- **Orthorhombic Sohncke, $P=D_2$ (9/9):** $P222$ (16), $P222_1$ (17), $P2_12_12$ (18), $P2_12_12_1$ (19), $C222_1$ (20), $C222$ (21), $F222$ (22), $I222$ (23), $I2_12_12_1$ (24)
- **Orthorhombic non-orientable Bieberbach (2/2):** $Pca2_1$ (29), $Pna2_1$ (33) — completing all **13/13** torsion-free Bieberbach 3D space groups (9 orientable + 4 non-orientable)
- **Tetragonal cyclic Sohncke, $P=C_4$ (6/6):** $P4$ (75), $P4_1$ (76), $P4_2$ (77), $P4_3$ (78), $I4$ (79), $I4_1$ (80)
- **Trigonal cyclic Sohncke, $P=C_3$ (4/4):** $P3$ (143), $P3_1$ (144), $P3_2$ (145), $R3$ (146)
- **Hexagonal cyclic Sohncke, $P=C_6$ (6/6):** $P6$ (168), $P6_1$ (169), $P6_5$ (170), $P6_2$ (171), $P6_4$ (172), $P6_3$ (173)

**Entry point result ($P2$, SG No. 3):**
$$\mathrm{TP}_4(\mathcal{H}_{P2}) \cong \mathbb{Z}^3 \oplus \mathbb{Z}_4^3 \oplus \mathbb{Z}_2, \qquad q_{\min} = 1, \qquad \mathrm{TP}_4(\mathcal{H}_{P2})/\langle G_{\mathrm{gen}}\rangle \cong \mathbb{Z}^2 \oplus \mathbb{Z}_4^4.$$

The remaining **188 / 230** space groups (36 Sohncke groups with $P \in \{D_3, D_4, D_6, T, O\}$ and 152 non-Sohncke groups outside triclinic, monoclinic, and $\{Pca2_1, Pna2_1\}$) remain **open** in this work.

All cellular/group cohomology, Smith normal forms (SNF), Wyckoff strata, incidence graphs, $SU(2)$ double-group commutators, chain-map lifts into $W_2(G)$, and stabilizer-pullback proofs are verified reproducibly by 9 Python/`sympy` scripts executed via `OMP_NUM_THREADS=1 python3 submission/PC-001105/run_all.py`.

---

## 1. Symmetry Group, Fermionic CEP, and Conventions

### 1.1 Physical symmetry $G^f$ and tangential structure $\mathcal{H}_G$

For spin-1/2 lattice electrons with unitary spatial space group $G \subset \mathrm{Isom}(\mathbb{R}^3)$ and conserved $U(1)^f$ electric charge (no time reversal or extra internal symmetry), the symmetry extension is
$$1 \longrightarrow U(1)^f \longrightarrow G^f \longrightarrow G \longrightarrow 1,$$
with central $2\pi$ spin rotation equal to $(-1)^F = e^{i\pi Q} \in U(1)^f$.

On the fermion-parity quotient $G_b = G$, spin-1/2 elements in $O(3)$ lift to $\mathrm{Pin}^-(3)$: spatial rotations $R$ satisfy $R^2 = (-1)^F$, spatial reflections $M$ satisfy $M^2 = (-1)^F$, and spatial inversion $I = M R_\pi$ satisfies $I^2 = +1$. Thus the physical fermionic twist data are
$$s_1 = 0, \qquad \omega_2 = w_2(\rho) + w_1(\rho)^2 \in H^2(BG, \mathbb{Z}_2),$$
where $\rho: G \to O(3)$ is the orthogonal point-group representation and $w_i(\rho) = \rho^*(w_i)$.

Under the fermionic crystalline equivalence principle (CEP), Eqs. (12)–(13) of Ning et al. (`arXiv:2512.25069`), an effective purely internal symmetry $(G_b, \omega_2^{\mathrm{eff}}, s_1^{\mathrm{eff}})$ has
$$s_1^{\mathrm{eff}} = s_1 + w_1 = w_1, \qquad \omega_2^{\mathrm{eff}} = \omega_2 + w_2 + w_1 \cup (s_1 + w_1) = (w_2 + w_1^2) + w_2 + w_1^2 = 0.$$
Crucially, physical reflection $M$ is unitary and preserves electric charge $Q$, so the Euclidean background $U(1)$ gauge field transforms as $M^* A = +A$ (untwisted 1-form). Under fermionic CEP, $M_{\mathrm{eff}}$ is anti-unitary and acts as $\mathcal{CT}$ ($i \mapsto -i$, $Q \mapsto -Q$), so $M_{\mathrm{eff}}$ **commutes** with $U(1)^f$ rather than acting by complex conjugation preserving $Q$. (This corrects the preliminary note in `.tmp/triage/PC-001105.md`.)

Accordingly, the effective internal symmetry structure is a twisted $\mathrm{Pin}^c$-type tangential structure $\mathcal{H}_G$: a map $f: X \to BG$ together with a $\mathrm{Spin}^c$ structure on $TX \oplus f^*(\det\rho)$, whose Thom spectrum is $M\mathrm{Spin}^c \wedge M(\det\rho)$ (shifted in degree by $-1$). Invertible 3+1D phases are classified by the Freed–Hopkins / Anderson-dual abelian group
$$\mathrm{TP}_4(\mathcal{H}_G) \cong \mathrm{Ext}^1\!\left(\Omega_4^{\mathcal{H}_G}, \mathbb{Z}\right) \oplus \mathrm{Hom}\!\left(\Omega_5^{\mathcal{H}_G}, \mathbb{Z}\right) \cong \mathrm{Tors}\!\left(\tilde{\Omega}_5^{\mathrm{Spin}^c}(M(\det\rho))\right)^\vee \oplus \mathrm{Free}\!\left(\tilde{\Omega}_6^{\mathrm{Spin}^c}(M(\det\rho))\right)^\vee.$$
Here $M(\det\rho)$ reduces to $BG_+$ when $G$ is orientation-preserving (Sohncke, $w_1 = 0$), recovering $\mathrm{TP}_4(\mathrm{Spin}^c \times BG)$.

### 1.2 Invertible-phase and atomic-product conventions

1. **Invertible phases (including $E_8$):** Following the problem statement ("gapped invertible phases") and Zhang et al. (`arXiv:2204.13558v2`, Table II), we include gravitational Chern–Simons / Kitaev $E_8$ layers alongside $U(1)^f$-charged layers (e.g., $\mathrm{TP}_4(\mathcal{H}_{C_s}) = \mathrm{TP}_4(\mathcal{H}_{C_i}) = \mathbb{Z}_8 \oplus \mathbb{Z}_2$, where the $\mathbb{Z}_2$ is a monolayer $E_8$ state).
2. **Stabilization by trivial atomic states:** Following the standard Freed–Hopkins, `arXiv:2204.13558v2`, and `arXiv:2512.25069` (Sec. V.B) convention, stable equivalence adds decoupled neutral trivial atomic states $|0\rangle$. Consequently, the uniform $U(1)^f$ charge filling per unit cell $\nu \in H^3(BG, \mathbb{Z}^T)_{\mathrm{free}} \cong \mathbb{Z}$ (with minimal quantum $q_{\min}$) is retained as a free $\mathbb{Z}$ summand (analogous to complex fermion parity per unit cell being retained for $P1$ in `2512.25069` Sec. V.B, and odd charge on $\mu$ being retained for $C_i$ in `2204.13558v2` Table II). For completeness, Section 3.2 also lists the quotient $\mathrm{TP}_4(\mathcal{H}_G)/\langle G_{\mathrm{gen}}\rangle$ by a generic-orbit atomic product state $G_{\mathrm{gen}}$ for 11 representative space groups.
3. **Orientation-twisted coefficients and setting:** $\mathbb{Z}^T$ denotes the $\mathbb{Z}[G]$-module $\mathbb{Z}$ with $g \in G$ acting as $\det\rho(g) = (-1)^{w_1(g)}$. All 13 monoclinic groups (Nos. 3–15) are presented in the **$c$-unique setting** (unique 2-fold axis along $\hat{z}$, mirror/glide plane parallel to $xy$); in this setting the glide vectors of $Pc, Cc, P2/c, P2_1/c, C2/c$ lie in the $xy$ plane (isomorphic by relabeling $(a,b,c)$ to the standard $b$-unique International Tables setting), and the surviving weak Chern and weak $E_8$ pseudovector axes are always along $\hat{z}$ ($C_z, e_z$).

---

## 2. AHSS Machinery and Exact Building Blocks

### 2.1 Anderson–Brown–Peterson splitting and differentials

In the relevant range of degrees ($\le 7$), the 2-local connective $\mathrm{Spin}^c$ Thom spectrum splits as
$$M\mathrm{Spin}^c_{(2)} \simeq_7 \mathrm{ku}_{(2)} \vee \Sigma^4 \mathrm{ku}_{(2)},$$
while at every odd prime $p$, $\tilde{\Omega}_4^{\mathrm{Spin}^c}(BG)_{(p)} \cong \tilde{\mathrm{ku}}_4(BG)_{(p)}$ (the lowest odd-primary Postnikov $k$-invariant $\beta\mathcal{P}^1$ shifts degree by $2p-1 \ge 5$ and cannot hit total degree $4$). In particular, for $C_s = C_i = \mathbb{Z}_2$ with $w_1 \neq 0$,
$$\Omega_4^{\mathrm{Pin}^c} \cong \tilde{\Omega}_5^{\mathrm{Spin}^c}(\mathbb{RP}^\infty) \cong \tilde{\mathrm{ku}}_5(\mathbb{RP}^\infty) \oplus \tilde{\mathrm{ku}}_1(\mathbb{RP}^\infty) \cong \mathbb{Z}_8 \oplus \mathbb{Z}_2.$$
Using $\mathrm{TP}_4(\mathcal{H}_G) = [M(\det\rho), \Sigma^5 I_{\mathbb{Z}} M\mathrm{Spin}^c]$, the cohomological AHSS for the $\mathrm{ku}$ summand has $E_2^{p,-k} = H^p(BG, \mathbb{Z}^T)$ for $k \in \{0, 2, 4, \dots\}$, and the $\Sigma^4 \mathrm{ku}$ summand contributes $H^1(BG, \mathbb{Z}^T)$ (weak $E_8$) and $H_0(BG, \mathbb{Z}^T)_{\mathrm{tors}}$ (strong $E_8$, dual to $H^1(BG, \mathbb{Z}^T)_{\mathrm{tors}}$). Specifically, in total degree $5$:

- **Free part:** $\mathbb{Z}^{2 b_1^T(G) + 1}$, where $b_1^T(G) = \mathrm{rk}\,H_1(BG, \mathbb{Z}^T) = \mathrm{rk}\,H^1(BG, \mathbb{Z}^T)$ ($b_1^T = 3$ for $P1, P\bar{1}$; $1$ for all 13 monoclinic and all 16 non-triclinic cyclic Sohncke groups; $0$ for all 9 $D_2$ groups and $Pca2_1, Pna2_1$). The generators are $b_1^T$ weak Chern numbers, $b_1^T$ weak $E_8$ layers, and uniform charge filling $\nu$ (quantum $q_{\min}$).
- **Torsion $E^2$ terms** (using $H^k(BG, \mathbb{Z}^T)_{\mathrm{tors}} \cong \mathrm{Ext}^1(H_{k-1}(BG, \mathbb{Z}^T), \mathbb{Z})$):
  $$E^2_{1,4} = H^1(BG, \mathbb{Z}^T)_{\mathrm{tors}} \oplus H^1(BG, \mathbb{Z}^T)_{\mathrm{tors}}, \qquad E^2_{3,2} = H^3(BG, \mathbb{Z}^T)_{\mathrm{tors}}, \qquad E^2_{5,0} = H^5(BG, \mathbb{Z}^T)_{\mathrm{tors}}.$$
  (Note that $U(1)^f$ eliminates 1D Kitaev chains, so there is no $E^2_{2,3}$ or $E^2_{4,1}$ layer.)
- **Only possible differential:** $d_3$, dual to the twisted Milnor primitive $Q_1 = \beta^T \mathrm{Sq}^2_U$ on the Thom class $U$ of $\det\rho$. Since $\mathrm{Sq}^1(U) = w_1 U$ and $\mathrm{Sq}^2(U) = 0$ (as $\det\rho$ is a real line bundle), the Cartan formula yields
  $$\mathrm{Sq}^1_U(\alpha U) = (\mathrm{Sq}^1\alpha + w_1\alpha)U, \qquad \mathrm{Sq}^2_U(\alpha U) = (\mathrm{Sq}^2\alpha + w_1\mathrm{Sq}^1\alpha)U,$$
  $$Q_1(\alpha U) = (\mathrm{Sq}^1\mathrm{Sq}^2\alpha + w_1\mathrm{Sq}^2\alpha)U \pmod 2.$$
  For the torsion groups relevant to $\mathrm{TP}_4(\mathcal{H}_G)$, the two possibly nontrivial differentials are:
  $$Q_1: H^2(BG, \mathbb{Z}^T) \longrightarrow H^5(BG, \mathbb{Z}^T), \qquad Q_1: H^3(BG, \mathbb{Z}^T) \longrightarrow H^6(BG, \mathbb{Z}^T).$$
  (At odd primes, $d_3$ vanishes identically because $Q_1$ is 2-torsion, and the first odd-primary differential $d_{2p-1} = \beta\mathcal{P}^1$ shifts degree by $2p-1 \ge 5$, so it cannot hit or leave the relevant degrees in $\mathrm{TP}_4$ except possibly $H^1 \to H^6$ for $p=3$, which vanishes on all free $H^1(G, \mathbb{Z})$ generators as shown below.)
- **Vanishing of $d_3$ (and higher $d_r$) on all free $\mathbb{Z}$ generators:** Every free generator—weak Chern planes, weak $E_8$ planes, and uniform charge filling at $q = q_{\min}$—is explicitly realized by a gapped invertible lattice state: stacked $C=1$ Chern layers (per primitive or screw-reduced period along $\hat{z}$), stacked monolayer $E_8$ states along the same planes, and a single atomic insulator at a minimal-multiplicity Wyckoff orbit of total charge $q_{\min}$ per primitive unit cell. Thus all differentials vanish on the free generators in all 42 space groups.

For each space group, $H_k(G, \mathbb{Z}^T)$, $H^k(G, \mathbb{Z}^T)$, $H_k(G, \mathbb{Z})$, $H^k(G, \mathbb{Z})$, and $H^k(G, \mathbb{Z}_2)$ for $k = 0,\dots,6$ are computed by constructing an explicit **Wall $\mathbb{Z}[G]$-free resolution** $W_*(G)$ (combining the Koszul resolution of $\mathbb{Z}^3$ with the minimal resolution of $P \in \{1, C_m, \mathbb{Z}_2^2\}$), verifying $D_{n-1} D_n = 0$ **identically in $\mathbb{Z}[G]$**, and diagonalizing via `sympy` SNF (`monoclinic_cohom.py`, `verify_wyckoff_and_cyclic.py`, `solve_d2_and_bieberbach.py`).

### 2.2 Exact building-block groups and local pullback maps

Let $A$ be a candidate abelian group presented by real-space generators (0D Wyckoff charges $g_\alpha$, 0D neutral spin/symmetry-flip modes $s_\alpha$, 2D Chern/mirror-Chern/$E_8$ layers $C_i, \nu_i, e_i$, and 3D bubbles $B$) subject to exact adiabatic-move and fusion relations. To prove $A \cong \mathrm{TP}_4(\mathcal{H}_G)$ without missing hidden extensions or hidden relations:
1. We check $|A_{\mathrm{tors}}| \le |E^\infty_{\mathrm{tors}}| = |E^2_{\mathrm{tors}}| / 2^{\mathrm{rk}\,Q_1}$ (using proven lower bounds on $\mathrm{rk}\,Q_1$).
2. We construct a **well-defined stabilizer/subgroup pullback homomorphism** $\Phi: \mathrm{TP}_4(\mathcal{H}_G) \to \prod_\alpha \mathcal{T}_\alpha$ into known bordism groups, verify that every defining relation maps to $0$ under $\Phi$, and compute $\mathrm{im}\,\Phi|_{\ker(Q, C, E)}$ by `sympy` SNF. Whenever $|\mathrm{im}\,\Phi|_{\ker(Q,C,E)}| = |E^2_{\mathrm{tors}}| / 2^{\mathrm{rk}\,Q_1}$, both the exact rank of $Q_1$ and the exact abelian group structure of $\mathrm{TP}_4(\mathcal{H}_G)$ follow simultaneously!

The building-block targets $\mathcal{T}_\alpha$ (verified in `solve_20_cyclic.py` and `verify_extras.py`) are:

| Subgroup $H$ | Exact group $\mathcal{T}_H$ | Generators & relations |
|---|---|---|
| $C_1$ | $\mathrm{TP}_4(\mathrm{Spin}^c) = \mathbb{Z}^2$ | $(C, e)$; forgetful map to $\Omega_4^{\mathrm{Pin}^c}$: $(1,0)\mapsto (4,0)$, $(0,1)\mapsto(0,1)$ |
| $C_s, C_i$ | $\mathrm{TP}_4(\mathcal{H}_{C_s}) = \mathrm{TP}_4(\mathcal{H}_{C_i}) = \mathbb{Z}_8 \oplus \mathbb{Z}_2$ | $C_0 \mapsto (1,0)$, $\nu_0 \mapsto (2,0)$, $e_0 \mapsto (0,1)$; $2C_0 = \nu_0 + B$, $4\nu_0 = 0$, $2e_0 = B_e$ |
| $C_{2h}$ | $\mathrm{TP}_4(\mathcal{H}_{C_{2h}}) = \mathbb{Z}_8 \oplus \mathbb{Z}_4 \oplus \mathbb{Z}_2$ | $C_0 \mapsto (1,0,0)$, $\nu_0 \mapsto (2,0,0)$, $g \mapsto (0,1,0)$, $s_M, s_C \mapsto (0,2,0)$, $e_0 \mapsto (0,0,1)$ |
| $C_2$ (1D axis) | $\widetilde{\mathrm{TP}}_3(\mathrm{Spin}^c \times BC_2) = \mathbb{Z}_4$ | $g \mapsto 1$, $s \mapsto 2$; $2g + s = G_0$, $2s = 0$ |
| $C_3$ (1D axis) | $\widetilde{\mathrm{TP}}_3(\mathrm{Spin}^c \times BC_3) = \mathbb{Z}_3^2$ | $g \mapsto (1,0)$, $s \mapsto (0,1)$; $3g = G_0$, $3s = 0$ |
| $C_4$ (1D axis) | $\widetilde{\mathrm{TP}}_3(\mathrm{Spin}^c \times BC_4) = \mathbb{Z}_8 \oplus \mathbb{Z}_2$ | $g \mapsto (1,0)$, $s \mapsto (2,1)$; $4g + 2s = G_0$, $4s = 0$ |
| $C_6$ (1D axis) | $\widetilde{\mathrm{TP}}_3(\mathrm{Spin}^c \times BC_6) = \mathbb{Z}_4 \oplus \mathbb{Z}_3^2 \cong \mathbb{Z}_{12} \oplus \mathbb{Z}_3$ | $g \mapsto (1,1,0)$, $s \mapsto (2,0,1)$; $6g + 3s = G_0$, $6s = 0$ |
| $D_2$ | $\widetilde{\mathrm{TP}}_4(\mathrm{Spin}^c \times BD_2) = \mathbb{Z}_2^2$ | $s_x \mapsto (1,0)$, $s_y \mapsto (0,1)$, $s_z = s_x + s_y$; $2s_x = 2s_y = 0$ |

**Proof for $C_{2h} = \mathbb{Z}_2^M \times \mathbb{Z}_2^{C_2}$:** Change basis from $\langle M, I\rangle$ to $\langle M, C_2\rangle$, where $H^*(BC_{2h}, \mathbb{Z}_2) = \mathbb{F}_2[m, c]$ ($\deg m = \deg c = 1$), $w_1(M) = 1$, $w_1(C_2) = 0$, so $w_1 = m$ and $\det_{C_{2h}} = \sigma_M \boxtimes \underline{\mathbb{R}}$. Using the stable splitting $(BC_2)_+ \simeq S^0 \vee BC_2$, the Thom spectrum splits stably as
$$M(\det_{C_{2h}}) = M(\sigma_M) \wedge (BC_2)_+ \simeq M(\sigma_M) \vee \bigl(M(\sigma_M) \wedge BC_2\bigr).$$
- The first summand $M(\sigma_M)$ contributes $\tilde{\mathrm{ku}}_5(M(\sigma_M)) \oplus \tilde{\mathrm{ku}}_1(M(\sigma_M)) \cong \mathbb{Z}_8 \oplus \mathbb{Z}_2$, pulled back from $C_{2h} \to \mathbb{Z}_2^M$ and detected by $\iota_{C_s}^*$ (while $\iota_{C_i}^* - \iota_{C_s}^*$ vanishes on $e_0$).
- The second summand $M(\sigma_M) \wedge BC_2$ has Thom-shifted mod-2 cohomology $(c)\mathbb{F}_2[m, c] U$ with $\mathrm{Sq}^1_U(\alpha U) = (\mathrm{Sq}^1\alpha + m\alpha)U$. Checking degrees $p = 1,\dots,6$ (note $\dim\ker(\mathrm{Sq}^1_U)_p = \dim\mathrm{im}(\mathrm{Sq}^1_U)_{p-1}$ in every degree, so all torsion is simple $2$-torsion) gives $H^1(\mathbb{Z}^T) = 0$ (hence $\tilde{\mathrm{ku}}_1 = 0$), $H^2(\mathbb{Z}^T) = \mathbb{Z}_2\langle (mc+c^2)U\rangle$, $H^3(\mathbb{Z}^T) = \mathbb{Z}_2\langle mc^2 U\rangle$, $H^5(\mathbb{Z}^T) = \mathbb{Z}_2^2\langle m^3c^2 U, mc^4 U\rangle$, and $H^6(\mathbb{Z}^T) = \mathbb{Z}_2^3$. On $H^2(\mathbb{Z}^T)$, $\mathrm{Sq}^2(mc+c^2) = m^2c^2 + c^4$ and $\mathrm{Sq}^1(m^2c^2+c^4)=0$, so
  $$Q_1\bigl((mc+c^2)U\bigr) = (m^3c^2 + mc^4)U \neq 0 \in H^5(\mathbb{Z}^T),$$
  while $Q_1(mc^2 U) = (\mathrm{Sq}^1(mc^4) + m^2c^4)U = 0$. Therefore $|E^\infty_{\mathrm{tors}}| = 2 \cdot 4 / 2 = 4$, i.e., $|\tilde{\mathrm{ku}}_5(M(\sigma_M) \wedge BC_2)| = 4$. (Dictionary to the dual basis $(m', x)$ of $\mathbb{Z}_2^M \times \mathbb{Z}_2^I$ used in §4.3: $m' = m + c$, $x = c$, $w_1 = m' + x = m$, so $m' x = (m + c)c = mc + c^2$ and $(m'^3 x^2 + m'^2 x^3)U = (m^3 c^2 + m c^4)U$ identically.)

For a spin-1/2 electron at a $C_{2h}$ site, $M_z = -i\sigma_z$ and $C_{2z} = -i\sigma_z$ commute in $\mathrm{Pin}^-(3)$, giving 1D irreps $(M, C_2, I) = (\pm i, \pm i, \mp 1), (\pm i, \mp i, \pm 1)$. Setting $g = (+i,+i,-1)$, $s_M = (+i,+i,-1)-(-i,+i,+1)$ (so $(M,C_2,I)=(-1,+1,-1)$), and $s_C = (+i,+i,-1)-(+i,-i,+1)$ (so $(M,C_2,I)=(+1,-1,-1)$), the trivial pairs $G_z$ (at $(0,0,\pm z)$, $(+1,-1,-1)$) and $G_{xy}$ (at $(\pm x,\pm y,0)$, $(-1,+1,-1)$) enforce $2g + s_M = 0$ and $2g + s_C = 0$, together with $2s_M = 2s_C = 0$. Hence $s_M = s_C = 2g \neq 0$ and $4g = 0$, uniquely fixing the order-$4$ summand to be $\mathbb{Z}_4\langle g\rangle$ and yielding $\mathrm{TP}_4(\mathcal{H}_{C_{2h}}) = \mathbb{Z}_8 \oplus \mathbb{Z}_4 \oplus \mathbb{Z}_2$ (matching `2204.13558v2` Table II).

**Proof for $D_2$ ($\mathbb{Z}_2^2$, not $\mathbb{Z}_2^3$) and binary double-group commutator lemma:** In `verify_all_42_master.py`, we compute $[2G, 2G]$ in $SU(2)$ for all 10 chiral point groups $C_2, C_3, C_4, C_6, D_2, D_3, D_4, D_6, T, O$ and verify exact symbolic commutator witnesses $[a, b]^k = -I_2$ proving $-I_2 \in [2G, 2G]$ for:
- $2D_2 = Q_8$ ($k=1$, $a = R_x(\pi), b = R_y(\pi)$), $|[2D_2, 2D_2]| = 2$, $|\mathrm{Ab}(2D_2)| = 4$,
- $2D_4$ ($k=2$, $a = R_z(\pi/2), b = R_x(\pi)$), $|[2D_4, 2D_4]| = 4$, $|\mathrm{Ab}(2D_4)| = 4$,
- $2D_6$ ($k=3$, $a = R_z(\pi/3), b = R_x(\pi)$), $|[2D_6, 2D_6]| = 6$, $|\mathrm{Ab}(2D_6)| = 4$,
- $2T$ ($k=1$), $|[2T, 2T]| = 8$, $|\mathrm{Ab}(2T)| = 3$,
- $2O$ ($k=1$), $|[2O, 2O]| = 24$, $|\mathrm{Ab}(2O)| = 2$.

Any nondegenerate 0D invertible state (1D irrep of $2G$) must represent $[2G, 2G]$ trivially; whenever $-I_2 \in [2G, 2G]$, it acts as $+1$, forcing $(-1)^F = +1$ and therefore **$Q$ even**. Thus no 0D odd-$Q$ invertible state exists for spin-1/2 $D_2, D_4, D_6, T, O$. For $D_2$, moreover, $K^1(BD_2) = 0$ and $H^*(D_2, \mathbb{Z}_2) = \mathbb{F}_2[x,y]$ gives $H^3(D_2, \mathbb{Z}) = \mathbb{Z}_2\langle \beta(xy)\rangle$ with $Q_1(\beta(xy)) = \beta(x^4 y + x y^4) \neq 0$ in $H^6(D_2, \mathbb{Z}) = \mathbb{Z}_2^4$, killing $E^2_{3,2}$ completely and leaving $\widetilde{\mathrm{TP}}_4(\mathrm{Spin}^c \times BD_2) = \mathrm{Hom}(D_2, U(1)) = \mathbb{Z}_2^2$. (By contrast, $2C_2, 2C_3, 2C_4, 2C_6, 2D_3$ all have $-I_2 \notin [2G, 2G]$, so odd $Q$ is allowed on those sites/axes.)

**Exact $\mathbb{Z}_4$ subgroup homomorphisms $f_0$ for monoclinic space groups:** For $Pm = \mathbb{Z}^2 \times D_\infty$ (with $D_\infty = C_s * C_s$ generated by mirrors $M_0$ at $z=0$ and $M_1$ at $z=\frac12$), the line bundle $\det_{Pm}$ pulls back from $D_\infty$, so the stable splitting $T^2_+ \simeq S^0 \vee S^1 \vee S^1 \vee S^2$ gives an exact direct sum
$$\mathrm{TP}_4(\mathcal{H}_{Pm}) \cong \mathrm{TP}_4(\mathcal{H}_{D_\infty}) \oplus \mathrm{TP}_3(\mathcal{H}_{D_\infty})^2 \oplus \mathrm{TP}_2(\mathcal{H}_{D_\infty}) = (\mathbb{Z}^2 \oplus \mathbb{Z}_8 \oplus \mathbb{Z}_4 \oplus \mathbb{Z}_2) \oplus 0 \oplus (\mathbb{Z} \oplus \mathbb{Z}_4 \oplus \mathbb{Z}_2).$$
In $\mathrm{TP}_2(\mathcal{H}_{D_\infty})$, the generators $g_0, g_1, s_{M0}, s_{M1}, G_{Pm}$ satisfy $2s_{M0} = 2s_{M1} = 0$ and $G_{Pm} = 2g_0 + s_{M0} = 2g_1 + s_{M1}$. The map $f_0(g_0) = 1$, $f_0(s_{M0}) = 2$, $f_0(g_1) = f_0(s_{M1}) = f_0(G_{Pm}) = 0$ (and $0$ on all 2D layers) vanishes on every defining relation modulo $4$ (`verify_extras.py`), yielding a global homomorphism $\mathrm{TP}_4(\mathcal{H}_{Pm}) \to \mathbb{Z}_4$ (physically, the $M_0$-symmetry-fractionalized charge modulo $4$ on mirror plane $0$). Identical verified $\mathbb{Z}_4$ homomorphisms $f_0$ exist on $Cm$, $P2$ (selecting one $C_2$ axis), and $C2$ (selecting one $C_2$ axis), and are used to detect the torsion of $P2/m, P2_1/m, C2/m, P2/c, C2/c$.

**Sign rule for cyclic orbits ($C_m$):** On a $C_m$-orbit of $m$ spin-1/2 electrons, $C_m(c_1^\dagger \cdots c_m^\dagger) = (-1)^m c_1^\dagger \cdots c_m^\dagger$ (combining $C_m^m = -1$ with the $(m-1)$-transposition sign $(-1)^{m-1}$). Using the charge-shifted rotation $\tilde{C}_m = e^{-i\pi Q/m} C_m$ (which satisfies $\tilde{C}_m^m = +1$), the generic orbit carries $\tilde{C}_m = e^{-i\pi}(-1)^m = (-1)^{m-1}$, i.e., $s^{m/2}$ for $m$ even and $s^0$ for $m$ odd. Thus
$$G_0 = \begin{cases} m g_a + \frac{m}{2} s_a & (m \text{ even}), \\ m g_a & (m \text{ odd}), \end{cases}$$
which maps to $0$ identically in every $\widetilde{\mathrm{TP}}_3(\mathrm{Spin}^c \times BC_m)$ target above (verified in `solve_20_cyclic.py`).

---

## 3. Master Classification Table (42 / 230 Space Groups)

### 3.1 Exact stacking groups $\mathrm{TP}_4(\mathcal{H}_G)$

All values below are reproduced verbatim by `OMP_NUM_THREADS=1 python3 submission/PC-001105/run_all.py`. Here $b_1^T = \mathrm{rk}\,H^1(G, \mathbb{Z}^T)$, $|E^2_{\mathrm{tors}}|$ is the order of the torsion subgroup of the AHSS $E^2$ page, $\mathrm{rk}\,Q_1$ is the exact $\mathbb{F}_2$-rank of $d_3 = Q_1$ killing torsion (all non-zero differentials are highlighted in **bold**), and $q_{\min}$ is the minimal charge per primitive unit cell of a gapped invertible state.

| No. | SG | $b_1^T$ | $\|E^2_{\mathrm{tors}}\|$ | $\mathrm{rk}\,Q_1$ | $\|E^\infty_{\mathrm{tors}}\|$ | Exact $\mathrm{TP}_4(\mathcal{H}_G)$ | $q_{\min}$ | Key Wyckoff / notes |
|---:|---|---:|---:|---:|---:|---|---:|---|
| 1 | $P1$ | 3 | $1$ | 0 | $1$ | $\mathbb{Z}^7$ | 1 | Torsion-free Bieberbach $G_1$ |
| 2 | $P\bar{1}$ | 3 | $2^{17}$ | 0 | $2^{17}$ | $\mathbb{Z}^7 \oplus \mathbb{Z}_8 \oplus \mathbb{Z}_4^6 \oplus \mathbb{Z}_2^2$ | 1 | 8 $C_i$ sites |
| **3** | **$P2$** | 1 | $2^7$ | 0 | $2^7$ | **$\mathbb{Z}^3 \oplus \mathbb{Z}_4^3 \oplus \mathbb{Z}_2$** | 1 | **Entry point**; 4 $C_2$ axes |
| 4 | $P2_1$ | 1 | $1$ | 0 | $1$ | $\mathbb{Z}^3$ | 2 | Bieberbach $G_2$ |
| 5 | $C2$ | 1 | $2^3$ | 0 | $2^3$ | $\mathbb{Z}^3 \oplus \mathbb{Z}_4 \oplus \mathbb{Z}_2$ | 1 | 2 $C_2$ axes |
| 6 | $Pm$ | 1 | $2^9$ | 0 | $2^9$ | $\mathbb{Z}^3 \oplus \mathbb{Z}_8 \oplus \mathbb{Z}_4^2 \oplus \mathbb{Z}_2^2$ | 1 | 2 $C_s$ mirrors; $T^2 \times BD_\infty$ |
| 7 | $Pc$ | 1 | $2^2$ | 0 | $2^2$ | $\mathbb{Z}^3 \oplus \mathbb{Z}_2^2$ | 2 | Bieberbach $B_1 = \mathrm{Kl} \times S^1$ |
| 8 | $Cm$ | 1 | $2^5$ | 0 | $2^5$ | $\mathbb{Z}^3 \oplus \mathbb{Z}_8 \oplus \mathbb{Z}_2^2$ | 1 | 1 $C_s$ mirror; $c1m1 \times \mathbb{Z}$ |
| 9 | $Cc$ | 1 | $2^2$ | 0 | $2^2$ | $\mathbb{Z}^3 \oplus \mathbb{Z}_2^2$ | 2 | Bieberbach $B_2$ |
| 10 | $P2/m$ | 1 | $2^{29}$ | **3** | $2^{26}$ | $\mathbb{Z}^3 \oplus \mathbb{Z}_8 \oplus \mathbb{Z}_4^8 \oplus \mathbb{Z}_2^7$ | 1 | 8 $C_{2h}$, 4 $C_2$, 2 $C_s$; $p2 \times D_\infty$ |
| 11 | $P2_1/m$ | 1 | $2^{13}$ | 0 | $2^{13}$ | $\mathbb{Z}^3 \oplus \mathbb{Z}_8 \oplus \mathbb{Z}_4^4 \oplus \mathbb{Z}_2^2$ | 2 | 4 $C_i$, 1 $C_s$ |
| 12 | $C2/m$ | 1 | $2^{19}$ | **2** | $2^{17}$ | $\mathbb{Z}^3 \oplus \mathbb{Z}_8 \oplus \mathbb{Z}_4^5 \oplus \mathbb{Z}_2^4$ | 1 | 4 $C_{2h}$, 2 $C_i$, 2 $C_2$, 1 $C_s$ |
| 13 | $P2/c$ | 1 | $2^{13}$ | 0 | $2^{13}$ | $\mathbb{Z}^3 \oplus \mathbb{Z}_8 \oplus \mathbb{Z}_4^4 \oplus \mathbb{Z}_2^2$ | 2 | 4 $C_i$, 2 $C_2$ |
| 14 | $P2_1/c$ | 1 | $2^9$ | 0 | $2^9$ | $\mathbb{Z}^3 \oplus \mathbb{Z}_8 \oplus \mathbb{Z}_4^2 \oplus \mathbb{Z}_2^2$ | 2 | 4 $C_i$ |
| 15 | $C2/c$ | 1 | $2^{11}$ | 0 | $2^{11}$ | $\mathbb{Z}^3 \oplus \mathbb{Z}_8 \oplus \mathbb{Z}_4^3 \oplus \mathbb{Z}_2^2$ | 2 | 4 $C_i$, 1 $C_2$ |
| 16 | $P222$ | 0 | $2^{23}$ | **7** | $2^{16}$ | $\mathbb{Z} \oplus \mathbb{Z}_2^{16}$ | 2 | 8 $D_2$, 12 $C_2$ (1 comp.) |
| 17 | $P222_1$ | 0 | $2^7$ | 0 | $2^7$ | $\mathbb{Z} \oplus \mathbb{Z}_4^3 \oplus \mathbb{Z}_2$ | 2 | 4 $C_2$ axes |
| 18 | $P2_12_12$ | 0 | $2^3$ | 0 | $2^3$ | $\mathbb{Z} \oplus \mathbb{Z}_4 \oplus \mathbb{Z}_2$ | 2 | 2 $C_2$ axes |
| 19 | $P2_12_12_1$ | 0 | $1$ | 0 | $1$ | $\mathbb{Z}$ | 4 | Bieberbach $G_6$ |
| 20 | $C222_1$ | 0 | $2^3$ | 0 | $2^3$ | $\mathbb{Z} \oplus \mathbb{Z}_4 \oplus \mathbb{Z}_2$ | 2 | 2 $C_2$ axes |
| 21 | $C222$ | 0 | $2^{13}$ | **3** | $2^{10}$ | $\mathbb{Z} \oplus \mathbb{Z}_4 \oplus \mathbb{Z}_2^8$ | 2 | 4 $D_2$ (1 comp.) + free $C_{2z}$ axis `4k` |
| 22 | $F222$ | 0 | $2^{12}$ | **3** | $2^9$ | $\mathbb{Z} \oplus \mathbb{Z}_2^9$ | 2 | 4 $D_2$ (2 comps.); $E^\infty_{3,2} = \mathbb{Z}_2$ |
| 23 | $I222$ | 0 | $2^{11}$ | **3** | $2^8$ | $\mathbb{Z} \oplus \mathbb{Z}_2^8$ | 2 | 4 $D_2$ (1 comp.) |
| 24 | $I2_12_12_1$ | 0 | $2^5$ | 0 | $2^5$ | $\mathbb{Z} \oplus \mathbb{Z}_4^2 \oplus \mathbb{Z}_2$ | 2 | 3 $C_2$ axes |
| 29 | $Pca2_1$ | 0 | $2^2$ | 0 | $2^2$ | $\mathbb{Z} \oplus \mathbb{Z}_2^2$ | 4 | Bieberbach $B_3$ |
| 33 | $Pna2_1$ | 0 | $2^2$ | 0 | $2^2$ | $\mathbb{Z} \oplus \mathbb{Z}_2^2$ | 4 | Bieberbach $B_4$ |
| 75 | $P4$ | 1 | $256$ | 0 | $256$ | $\mathbb{Z}^3 \oplus \mathbb{Z}_8 \oplus \mathbb{Z}_4^2 \oplus \mathbb{Z}_2$ | 1 | Axes $[4,4,2]$ |
| 76 | $P4_1$ | 1 | $1$ | 0 | $1$ | $\mathbb{Z}^3$ | 4 | Bieberbach $G_4$ |
| 77 | $P4_2$ | 1 | $32$ | 0 | $32$ | $\mathbb{Z}^3 \oplus \mathbb{Z}_4^2 \oplus \mathbb{Z}_2$ | 2 | Axes $[2,2,2]$ |
| 78 | $P4_3$ | 1 | $1$ | 0 | $1$ | $\mathbb{Z}^3$ | 4 | Bieberbach $G_4$ |
| 79 | $I4$ | 1 | $16$ | 0 | $16$ | $\mathbb{Z}^3 \oplus \mathbb{Z}_4^2$ | 1 | Axes $[4,2]$ |
| 80 | $I4_1$ | 1 | $2$ | 0 | $2$ | $\mathbb{Z}^3 \oplus \mathbb{Z}_2$ | 2 | Axes $[2]$ |
| 143 | $P3$ | 1 | $243$ | 0 | $243$ | $\mathbb{Z}^3 \oplus \mathbb{Z}_3^5$ | 1 | Axes $[3,3,3]$ |
| 144 | $P3_1$ | 1 | $1$ | 0 | $1$ | $\mathbb{Z}^3$ | 3 | Bieberbach $G_3$ |
| 145 | $P3_2$ | 1 | $1$ | 0 | $1$ | $\mathbb{Z}^3$ | 3 | Bieberbach $G_3$ |
| 146 | $R3$ | 1 | $3$ | 0 | $3$ | $\mathbb{Z}^3 \oplus \mathbb{Z}_3$ | 1 | Axes $[3]$ |
| 168 | $P6$ | 1 | $216$ | 0 | $216$ | $\mathbb{Z}^3 \oplus \mathbb{Z}_4 \oplus \mathbb{Z}_2 \oplus \mathbb{Z}_3^3 \cong \mathbb{Z}^3 \oplus \mathbb{Z}_{12} \oplus \mathbb{Z}_6 \oplus \mathbb{Z}_3$ | 1 | Axes $[6,3,2]$ |
| 169 | $P6_1$ | 1 | $1$ | 0 | $1$ | $\mathbb{Z}^3$ | 6 | Bieberbach $G_5$ |
| 170 | $P6_5$ | 1 | $1$ | 0 | $1$ | $\mathbb{Z}^3$ | 6 | Bieberbach $G_5$ |
| 171 | $P6_2$ | 1 | $8$ | 0 | $8$ | $\mathbb{Z}^3 \oplus \mathbb{Z}_4 \oplus \mathbb{Z}_2$ | 3 | Axes $[2,2]$ |
| 172 | $P6_4$ | 1 | $8$ | 0 | $8$ | $\mathbb{Z}^3 \oplus \mathbb{Z}_4 \oplus \mathbb{Z}_2$ | 3 | Axes $[2,2]$ |
| 173 | $P6_3$ | 1 | $27$ | 0 | $27$ | $\mathbb{Z}^3 \oplus \mathbb{Z}_3^3$ | 2 | Axes $[3,3]$ |

### 3.2 Generic-orbit atomic quotients $\mathrm{TP}_4(\mathcal{H}_G)/\langle G_{\mathrm{gen}}\rangle$

If one instead quotients by a generic-orbit atomic insulator $G_{\mathrm{gen}}$ (charge $|P|$ per unit cell), the resulting groups for 11 representative space groups (verified in `verify_extras.py`) are:

| SG | $\mathrm{TP}_4(\mathcal{H}_G)/\langle G_{\mathrm{gen}}\rangle$ | SG | $\mathrm{TP}_4(\mathcal{H}_G)/\langle G_{\mathrm{gen}}\rangle$ | SG | $\mathrm{TP}_4(\mathcal{H}_G)/\langle G_{\mathrm{gen}}\rangle$ |
|---|---|---|---|---|---|
| $P2$ (3) | $\mathbb{Z}^2 \oplus \mathbb{Z}_4^4$ | $P4$ (75) | $\mathbb{Z}^2 \oplus \mathbb{Z}_8^2 \oplus \mathbb{Z}_4 \oplus \mathbb{Z}_2^2$ | $P222$ (16) | $\mathbb{Z}_2^{17}$ |
| $C2$ (5) | $\mathbb{Z}^2 \oplus \mathbb{Z}_4^2$ | $P3$ (143) | $\mathbb{Z}^2 \oplus \mathbb{Z}_3^6$ | $C222$ (21) | $\mathbb{Z}_4 \oplus \mathbb{Z}_2^9$ |
| $P\bar{1}$ (2) | $\mathbb{Z}^6 \oplus \mathbb{Z}_8 \oplus \mathbb{Z}_4^7 \oplus \mathbb{Z}_2$ | $P6$ (168) | $\mathbb{Z}^2 \oplus \mathbb{Z}_4^2 \oplus \mathbb{Z}_3^4$ | $F222$ (22) | $\mathbb{Z}_2^{10}$ |
| $P2_12_12_1$ (19) | $\mathbb{Z}_4$ | $I222$ (23) | $\mathbb{Z}_2^9$ | | |

---

## 4. Detailed Proofs by Family

### 4.1 Entry point: $P2$ (SG No. 3)

1. **Symmetry & splitting:** $P2 = p2 \times \mathbb{Z}$, so $H^2(C_2, U(1)) = 0$ (the central extension splits as a group over $U(1)^f$ only up to $\omega_2(C_2) = w_2(C_2) \neq 0$, i.e. $C_2^2 = (-1)^F$, which becomes $\tilde{C}_2^2 = +1$ upon redefining $\tilde{C}_2 = e^{-i\pi Q/2} C_2$!). There are 4 inequivalent $C_2$ rotation axes at $(x, y) \in \{0, \frac12\}^2$ (labeled $a, b, c, d$) and no 0D or 2D special strata.
2. **AHSS $E^2$ page** (`monoclinic_cohom.py`): $H^1 = \mathbb{Z}$, $H^3 = \mathbb{Z} \oplus \mathbb{Z}_2^3$, $H^5 = \mathbb{Z}_2^4$, $H^6 = \mathbb{Z}_2^4$, so the free part is $\mathbb{Z}^3$ ($C_z, e_z, \nu$) and $|E^2_{\mathrm{tors}}| = 2^3 \cdot 2^4 = 2^7$.
3. **Real-space presentation & exact extension:** Generators are weak Chern $C_z$, weak $E_8$ $e_z$, and on each axis $\alpha \in \{a,b,c,d\}$ a 1D-slidable spin-1/2 charge $g_\alpha$ ($Q=1, \tilde{C}_2 = +1$) and neutral $C_2$-flip $s_\alpha$ ($Q=0, \tilde{C}_2 = -1$), plus the generic orbit $G_{\mathrm{gen}}$ ($Q=2, \tilde{C}_2 = -1$). Relations are
   $$2 s_\alpha = 0, \qquad 2 g_\alpha + s_\alpha = G_{\mathrm{gen}} \qquad (\alpha \in \{a,b,c,d\}).$$
   Eliminating $G_{\mathrm{gen}} = 2 g_a + s_a$ and setting $h_\beta = g_\beta - g_a$ ($\beta \in \{b,c,d\}$) gives $2 h_\beta = s_a - s_\beta$, hence $4 h_\beta = 0$ with $2 h_\beta \neq 0$, and $s_\beta = s_a - 2 h_\beta$. Therefore
   $$\mathrm{TP}_4(\mathcal{H}_{P2}) = \mathbb{Z}\langle C_z\rangle \oplus \mathbb{Z}\langle e_z\rangle \oplus \mathbb{Z}\langle g_a\rangle \oplus \mathbb{Z}_4\langle h_b\rangle \oplus \mathbb{Z}_4\langle h_c\rangle \oplus \mathbb{Z}_4\langle h_d\rangle \oplus \mathbb{Z}_2\langle s_a\rangle \cong \mathbb{Z}^3 \oplus \mathbb{Z}_4^3 \oplus \mathbb{Z}_2.$$
   (Remark: for a free-fermion QWZ model with $C_z = 1$, $C_z$ sits in the independent free $\mathbb{Z}$ factor; the nontrivial extensions live purely in the 1D $C_2$-axis sector, where stacking two odd-charge axis-$\beta$ minus axis-$a$ states yields the neutral $C_2$-eigenvalue swap $s_a - s_\beta \in E^2_{5,0} = \mathbb{Z}_2^4$!)
4. **Pullback proof $\Phi$** (`full_check_1_to_15.py`): Compactifying along $z$ gives $\Phi: \mathrm{TP}_4(\mathcal{H}_{P2}) \to \prod_{\alpha=a}^d \widetilde{\mathrm{TP}}_3(\mathrm{Spin}^c \times BC_2) = \mathbb{Z}_4^4$, sending $g_\alpha \mapsto e_\alpha$, $s_\alpha \mapsto 2 e_\alpha$, and $G_{\mathrm{gen}}, C_z, e_z \mapsto 0$. All defining relations map to $0 \bmod 4$, and $\Phi|_{\ker(Q, C_z, e_z)}$ has image $\mathbb{Z}_4^3 \oplus \mathbb{Z}_2$ (order $2^7 = |E^2_{\mathrm{tors}}|$), proving simultaneously $d_3 = Q_1 = 0$ and the exact abelian group structure.

### 4.2 Triclinic: $P1$ (No. 1) and $P\bar{1}$ (No. 2)

- **$P1$ (No. 1):** $BT^3 = T^3$, $H^k(T^3, \mathbb{Z}) = \mathbb{Z}, \mathbb{Z}^3, \mathbb{Z}^3, \mathbb{Z}, 0, 0, 0$. No torsion exists, giving $\mathrm{TP}_4(\mathcal{H}_{P1}) = \mathbb{Z}^7$ generated by $C_x, C_y, C_z, e_x, e_y, e_z, \nu$ ($q_{\min} = 1$).
- **$P\bar{1}$ (No. 2):** 8 inversion centers $i \in \{0,1\}^3$ with stabilizer $C_i$ ($\mathrm{TP}_4(\mathcal{H}_{C_i}) = \mathbb{Z}_8 \oplus \mathbb{Z}_2$). Wall resolution gives $H^1(\mathbb{Z}^T) = \mathbb{Z}^3 \oplus \mathbb{Z}_2$, $H^3(\mathbb{Z}^T) = \mathbb{Z} \oplus \mathbb{Z}_2^7$, $H^5(\mathbb{Z}^T) = \mathbb{Z}_2^8$, $H^6(\mathbb{Z}^T) = 0$, so $b_1^T = 3$ and $|E^2_{\mathrm{tors}}| = 2^{1+1+7+8} = 2^{17}$. (Here $E^2_{1,4} = H_0(\mathbb{Z}^T)_{\mathrm{tors}}^2 = \mathbb{Z}_2^2$ supplies the strong $\mathbb{Z}_2$ $E_8$ parity and strong $\mathbb{Z}_2$ Chern/$\theta$-term parity!) The full 35-generator presentation including all three pairs of weak Chern and $E_8$ planes $(C_{x0,1}, C_{y0,1}, C_{z0,1}, e_{x0,1}, e_{y0,1}, e_{z0,1})$, with exact compatibility relations
  $$(C_{z0} - C_{z1}) - (C_{y0} - C_{y1}) = g_2 + g_3 - g_4 - g_5, \qquad (C_{z0} - C_{z1}) - (C_{x0} - C_{x1}) = g_1 + g_3 - g_4 - g_6,$$
  $$(e_{z0} - e_{z1}) = (e_{y0} - e_{y1}) = (e_{x0} - e_{x1}),$$
  and $2 C_{z0} = \sum_{i\in z_0} g_i - 2 G_{\mathrm{gen}} + B_z$, $2 C_{z1} = \sum_{i\in z_1} g_i - 2 G_{\mathrm{gen}} + B_z$, $2 e_{z0} = 2 e_{z1} = B_{ze}$, $2 s_{I,i} = 0$, $2 g_i + s_{I,i} = G_{\mathrm{gen}}$, evaluates by SNF (`full_check_1_to_15.py`) to
  $$\mathrm{TP}_4(\mathcal{H}_{P\bar{1}}) \cong \mathbb{Z}^7 \oplus \mathbb{Z}_8 \oplus \mathbb{Z}_4^6 \oplus \mathbb{Z}_2^2, \qquad q_{\min} = 1.$$
  Pullback $\Phi$ to $\prod_{i=0}^7 \mathrm{TP}_4(\mathcal{H}_{C_i}) = (\mathbb{Z}_8 \oplus \mathbb{Z}_2)^8$ maps $\ker(Q, C, E)$ onto $\mathbb{Z}_8 \oplus \mathbb{Z}_4^6 \oplus \mathbb{Z}_2^2$ (order $2^{17} = |E^2_{\mathrm{tors}}|$), proving $Q_1 = 0$ and the exact extensions. (Note: the $\mathbb{Z}_8$ is generated by $C_{z0} - C_{z1}$, whose 4-fold multiple is the $\theta = \pi$ axion / strong TI class, matching the $\mathbb{Z}_8$ of $C_i$!)

### 4.3 Remaining monoclinic space groups (Nos. 4–15)

All 13 monoclinic groups have $b_1^T = 1$ (weak Chern $C_z$ and weak $E_8$ $e_z$ along the unique $c$-axis). All Wyckoff strata are programmatically verified in `verify_wyckoff_and_cyclic.py`, and all SNF + $\Phi$ proofs are verified in `full_check_1_to_15.py`:

- **$P2_1$ (4):** Torsion-free Bieberbach $G_2$; $H^k(\mathbb{Z})$ torsion-free in degrees $\ge 3$, $\mathrm{TP}_4 = \mathbb{Z}^3$, $q_{\min} = 2$.
- **$C2$ (5):** 2 $C_2$ axes; $|E^2_{\mathrm{tors}}| = 2 \cdot 4 = 2^3$, $\Phi$ into $\mathbb{Z}_4^2$ hits $\mathbb{Z}_4 \oplus \mathbb{Z}_2$ ($2^3$), so $\mathrm{TP}_4 = \mathbb{Z}^3 \oplus \mathbb{Z}_4 \oplus \mathbb{Z}_2$, $q_{\min} = 1$.
- **$Pm$ (6):** Exact product $T^2 \times D_\infty$ with 2 $C_s$ mirrors $z=0, \frac12$. From Section 2.2, $\mathrm{TP}_4(\mathcal{H}_{Pm}) = \mathrm{TP}_4(\mathcal{H}_{D_\infty}) \oplus \mathrm{TP}_2(\mathcal{H}_{D_\infty}) = \mathbb{Z}^3 \oplus \mathbb{Z}_8 \oplus \mathbb{Z}_4^2 \oplus \mathbb{Z}_2^2$. Note the $E^2$ count: $H_0(\mathbb{Z}^T)_{\mathrm{tors}}^2 = \mathbb{Z}_2^2$, $H^3(\mathbb{Z}^T)_{\mathrm{tors}} = \mathbb{Z}_2^3$, $H^5(\mathbb{Z}^T) = \mathbb{Z}_2^4$, total $2^9$. The pullback $\Phi$ into $\mathrm{TP}_4(\mathcal{H}_{C_s})^2 \times \mathbb{Z}_4^2$ (the two $\mathbb{Z}_4$ maps $f_0, f_1$ from $Pm$) hits $\mathbb{Z}_8 \oplus \mathbb{Z}_4^2 \oplus \mathbb{Z}_2^2$ (order $2^9$), proving $Q_1 = 0$ and the exact extensions ($q_{\min} = 1$).
- **$Cm$ (8):** Exact product $c1m1 \times \mathbb{Z}$ with 1 $C_s$ mirror; $|E^2_{\mathrm{tors}}| = 2^2 \cdot 2 \cdot 2^2 = 2^5$, $\Phi$ into $\mathrm{TP}_4(\mathcal{H}_{C_s}) \times \mathbb{Z}_4$ hits $\mathbb{Z}_8 \oplus \mathbb{Z}_2^2$ ($2^5$), $q_{\min} = 1$.
- **$P2/m$ (10) — exact $\mathrm{rk}\,Q_1 = 3$:** Exact product $p2 \times D_\infty$ with 8 $C_{2h}$ sites, 4 $C_2$ axes, and 2 $C_s$ mirrors. The cohomology ring is $H^*(P2/m, \mathbb{Z}_2) = H^*(Bp2, \mathbb{Z}_2) \otimes H^*(BD_\infty, \mathbb{Z}_2)$, with $w_1 = x_0 + x_1$ from $H^*(BD_\infty, \mathbb{Z}_2) = \mathbb{F}_2[x_0, x_1]/(x_0 x_1)$. Computing $\mathrm{Sq}^1_U$ and $Q_1 = \mathrm{Sq}^1_U \mathrm{Sq}^2_U$ exactly over $\mathbb{F}_2$ (`analyze_nonsoh.py`) gives:
  $$\mathrm{rk}\!\left(Q_1: H^2(P2/m, \mathbb{Z}^T) \to H^5(P2/m, \mathbb{Z}^T)\right) = 3, \qquad \mathrm{rk}\!\left(Q_1: H^3 \to H^6\right) = 0, \qquad \mathrm{rk}\!\left(Q_1: H^1 \to H^4\right) = 0.$$
  Thus $|E^\infty_{\mathrm{tors}}| = 2^{29 - 3} = 2^{26}$. The combined 39-generator presentation evaluates via SNF to $\mathbb{Z}^3 \oplus \mathbb{Z}_8 \oplus \mathbb{Z}_4^8 \oplus \mathbb{Z}_2^7$ (torsion order $2^{26}$), and $\Phi$ into $\mathrm{TP}_4(\mathcal{H}_{C_{2h}})^8 \times \mathbb{Z}_4^4 \times \mathbb{Z}_4^2$ (using $f_0, f_1$ from $Pm$) has image $\mathbb{Z}_8 \oplus \mathbb{Z}_4^8 \oplus \mathbb{Z}_2^7$ (order $2^{26}$), proving exactness ($q_{\min} = 1$).
- **$C2/m$ (12) — exact $\mathrm{rk}\,Q_1 = 2$:** Change lattice basis to $a = (\frac12, 0, \frac12)$, $b = (\frac12, 0, -\frac12)$, $c = (0, 1, 0)$; then $M(a) = b, M(b) = a, M(c) = c$, and $I$ negates $(a,b,c)$. Thus $C2/m = \mathbb{Z}^3 \rtimes (\mathbb{Z}_2^M \times \mathbb{Z}_2^I)$, with $w_1 = m + x$ ($m = w_1(M)$, $x = w_1(I)$). Comparing the LHS $E_2^{p,q} = H^p(C_{2h}, H^q(T^3, \mathbb{Z}_2))$ dimensions $(4, 8, 12, 16)$ for $k=1,\dots,4$ against our Wall resolution (`monoclinic_cohom.py`) shows all mod-2 LHS differentials vanish. In the $c$-direction $D_\infty = \langle I_0, I_1 \rangle$ (with $I_0 = I$, $I_1 = T_c I$), $H^*(D_\infty, \mathbb{Z}_2) = \mathbb{F}_2[x_0, x_1]/(x_0 x_1)$; note that $m, x_0, x_1$ pull back directly from the exact quotient homomorphisms $C2/m \to \mathbb{Z}_2^M$ and $C2/m / \langle a, b, M \rangle \cong D_\infty$ (so the proof below does not rely on LHS degeneration). Setting $x = x_0 + x_1$ and $w = x_1$, we have $\mathrm{Sq}^1(w) = x_1^2 = w x$. Therefore both $\alpha_1 = m x$ and $\alpha_2 = m w$ satisfy
  $$\mathrm{Sq}^1_U(m x U) = (m^2 x + m x^2 + (m+x)mx)U = 0, \qquad \mathrm{Sq}^1_U(m w U) = (m^2 w + m w x + (m+x)mw)U = 0,$$
  so they define classes in $H^2(C2/m, \mathbb{Z}^T) = \mathbb{Z}_2^2$. Restricting to the $C_{2h}$ sites $0 = (0,0,0)$ (where $x \mapsto x, w \mapsto 0$) and $1 = (0,\frac12,0)$ (where $x \mapsto x, w \mapsto x$), we get $Q_1(mx U) = (m^3 x^2 + m^2 x^3)U \neq 0$ in $H^5(C_{2h}, \mathbb{Z}^T) = \mathbb{Z}_2$, so
  $$\bigl(Q_1(\alpha_1), Q_1(\alpha_2)\bigr)\big|_{0,1} = \begin{pmatrix} 1 & 0 \\ 1 & 1 \end{pmatrix} \in \mathrm{GL}_2(\mathbb{F}_2).$$
  Hence $\mathrm{rk}(Q_1: H^2(C2/m, \mathbb{Z}^T) \to H^5(C2/m, \mathbb{Z}^T)) = 2$ (full rank!). Thus $|E^\infty_{\mathrm{tors}}| \le 2^{19 - 2} = 2^{17}$. The combined 27-generator presentation (4 $C_{2h}$, 2 $C_i$, 2 $C_2$, 1 $C_s$) gives $\mathbb{Z}^3 \oplus \mathbb{Z}_8 \oplus \mathbb{Z}_4^5 \oplus \mathbb{Z}_2^4$ (torsion order $2^{17}$), and $\Phi$ into $\mathrm{TP}_4(\mathcal{H}_{C_{2h}})^4 \times \mathrm{TP}_4(\mathcal{H}_{C_i})^2 \times \mathbb{Z}_4^2 \times \mathbb{Z}_4$ (using $f_0$ from $Cm$) hits order $2^{17}$ identically — which also forces $Q_1: H^3 \to H^6$ to vanish ($q_{\min} = 1$).
- **$P2_1/m$ (11), $P2/c$ (13), $P2_1/c$ (14), $C2/c$ (15):** In all four groups there are no $C_{2h}$ sites; minimal Wyckoff multiplicities are $2$, so $q_{\min} = 2$ (with $G_{\mathrm{gen}}$ having charge $4$). The verified pullbacks $\Phi$ (using $\mathrm{TP}_4(\mathcal{H}_{C_s})$, $\mathrm{TP}_4(\mathcal{H}_{C_i})$, and the subgroup $\mathbb{Z}_4$ homomorphisms $f_0$ from $Pm$ for $P2_1/m$, from $P2$ for $P2/c$, and from $C2$ for $C2/c$) attain the full $E^2$ torsion orders $2^{13}, 2^{13}, 2^9, 2^{11}$ respectively (`full_check_1_to_15.py`), proving $Q_1 = 0$ and the exact abelian stacking groups listed in Section 3.1.

### 4.4 All 4 non-orientable Bieberbach groups ($Pc$ 7, $Cc$ 9, $Pca2_1$ 29, $Pna2_1$ 33)

These four groups are torsion-free with $w_1 \neq 0$, so they have no 0D, 1D, or 2D special strata. Exact Wall resolutions (`monoclinic_cohom.py`, `solve_d2_and_bieberbach.py`) prove for all four:
$$H_0(G, \mathbb{Z}^T) = \mathbb{Z}_2, \qquad H^1(G, \mathbb{Z}^T)_{\mathrm{tors}} = \mathbb{Z}_2, \qquad H^3(G, \mathbb{Z}^T)_{\mathrm{tors}} = 0, \qquad H^4(G, \mathbb{Z}^T) = H^5(G, \mathbb{Z}^T) = H^6(G, \mathbb{Z}^T) = 0.$$
Therefore $E^2_{\mathrm{tors}} = E^2_{1,4} = \mathbb{Z}_2^2$ (one strong $\mathbb{Z}_2$ $E_8$ parity and one strong $\mathbb{Z}_2$ Chern/axion $\theta=\pi$ class, since $H^5 = H^6 = 0$ forces $Q_1 = 0$ and no extensions can occur!). The free parts are $\mathbb{Z}^3$ ($b_1^T = 1$, $q_{\min} = 2$) for $Pc, Cc$ and $\mathbb{Z}$ ($b_1^T = 0$, $q_{\min} = 4$) for $Pca2_1, Pna2_1$, giving:
$$\mathrm{TP}_4(\mathcal{H}_{Pc}) = \mathrm{TP}_4(\mathcal{H}_{Cc}) = \mathbb{Z}^3 \oplus \mathbb{Z}_2^2, \qquad \mathrm{TP}_4(\mathcal{H}_{Pca2_1}) = \mathrm{TP}_4(\mathcal{H}_{Pna2_1}) = \mathbb{Z} \oplus \mathbb{Z}_2^2.$$
Together with the 9 orientable Bieberbach groups ($P1, P2_1, P2_12_12_1, P4_1, P4_3, P3_1, P3_2, P6_1, P6_5$), this completes all **13 / 13** torsion-free 3D Bieberbach space groups.

### 4.5 Universal proof for all 20 cyclic Sohncke space groups

For any Sohncke space group $G$ with cyclic point group $P = C_n$ ($n \in \{1, 2, 3, 4, 6\}$), $w_1 = 0$, $b_1 = 3$ ($n=1$) or $b_1 = 1$ ($n>1$), and all special strata are parallel 1D rotation axes along $\hat{z}$ with cyclic stabilizers $C_{m_\alpha}$ ($m_\alpha \mid n$). Every torsion-free screw group ($P2_1, P4_1, P4_3, P3_1, P3_2, P6_1, P6_5$) has $H^3 = \mathbb{Z}$ and $H^5 = 0$, giving $\mathrm{TP}_4 = \mathbb{Z}^3$ with $q_{\min} = n$.

For the remaining 12 groups with rotation axes $\{m_\alpha\}_{\alpha=1}^r$ (`verify_wyckoff_and_cyclic.py` fixes the checkerboard projection $L_{xy} = \{(x,y)\in (\frac12\mathbb{Z})^2 : x+y \in \mathbb{Z}\}$ for $I4, I4_1$, correctly yielding axes $[4,2]$ for $I4$ and $[2]$ for $I4_1$), the real-space generators are $C_z, e_z, G_0$ ($Q=n$) and $(g_\alpha, s_\alpha)$ ($Q = n/m_\alpha, 0$) with relations
$$m_\alpha s_\alpha = 0, \qquad m_\alpha g_\alpha + \epsilon_\alpha s_\alpha = G_0 \qquad \bigl(\epsilon_\alpha = \tfrac{m_\alpha}{2} \text{ if } m_\alpha \text{ even, } 0 \text{ if } m_\alpha \text{ odd}\bigr),$$
and $q_{\min} = \gcd(n, \{n/m_\alpha\})$. In `solve_20_cyclic.py`, we compute the SNF of this presentation and verify that the pullback $\Phi: \mathrm{TP}_4(\mathrm{Spin}^c \times BG) \to \prod_{\alpha=1}^r \widetilde{\mathrm{TP}}_3(\mathrm{Spin}^c \times BC_{m_\alpha})$ vanishes on every relation and maps $\ker(Q, C_z, e_z)$ **isomorphically** onto a subgroup of order **identically equal to $|E^2_{\mathrm{tors}}| = |H^3(G, \mathbb{Z})_{\mathrm{tors}}| \cdot |H^5(G, \mathbb{Z})|$** for all 20/20 groups. This simultaneously proves $Q_1 = 0$ and every abelian stacking-group extension (note in particular the nontrivial $3$-primary/mixed structure in $P3, R3, P6, P6_3$ and the $\mathbb{Z}_8$ extension in $P4$).

### 4.6 All 9 orthorhombic Sohncke ($P = D_2$) space groups (Nos. 16–24)

Here $w_1 = 0$ and $b_1 = 0$, so the free part is $\mathbb{Z}\langle \nu\rangle$ ($q_{\min} = 4$ for Bieberbach $P2_12_12_1$, and $q_{\min} = 2$ for the other 8 groups — in particular, $P222, C222, F222, I222$ have $q_{\min} = 2$ rather than $1$ despite multiplicity-1 $D_2$ sites because $-I_2 \in [2D_2, 2D_2]$ forces even $Q$). Exact Wall resolutions (`solve_d2_and_bieberbach.py`) and Wyckoff incidence graphs (`verify_all_42_master.py`) divide them into two subfamilies:

1. **Five $D_2$-free groups ($P222_1$ 17, $P2_12_12$ 18, $P2_12_12_1$ 19, $C222_1$ 20, $I2_12_12_1$ 24):** Only isolated $C_2$ axes occur (`[4, 2, 0, 2, 3]` axes respectively). The exact same cyclic $\Phi$ pullback into $\mathbb{Z}_4^{n_{C_2}}$ attains the full $E^2$ orders $2^7, 2^3, 1, 2^3, 2^5$ (`verify_extras.py`), proving $Q_1 = 0$ and exact groups $\mathbb{Z} \oplus \mathbb{Z}_4^{n_{C_2}-1} \oplus \mathbb{Z}_2$ (and $\mathbb{Z}$ for $P2_12_12_1$).
2. **Four groups with $D_2$ sites ($P222$ 16, $C222$ 21, $F222$ 22, $I222$ 23):** Every $D_2$ site $i$ carries $\widetilde{\mathrm{TP}}_4(\mathrm{Spin}^c \times BD_2) = \mathbb{Z}_2^2\langle s_{x,i}, s_{y,i}\rangle$ ($2s_{x,i} = 2s_{y,i} = 0$) and a charge-$2$ state $g_i$ ($2 g_i = G_{\mathrm{gen}}$). Whenever two $D_2$ sites are joined by a $C_2$ axis, sliding $g_i$ along the axis equates their classes $g_i = g_j$ (no $s$-shift, as $C_2(c_1^\dagger c_2^\dagger) = +c_1^\dagger c_2^\dagger$!).

   To rigorously lower-bound $\mathrm{rk}(Q_1: H^3(G, \mathbb{Z})_{\mathrm{tors}} \to H^6(G, \mathbb{Z}))$, `solve_all_d2.py` explicitly lifts each $D_2$-site 2-cycle $z_s = (a_s - 1)\phi(b_s) - (b_s - 1)\phi(a_s) \in W_1(G)$ into $W_2(G)$ (checking $D_2(c_2) = z_s$ identically in $\mathbb{Z}[G]$), computes its coordinates in $H_2(G, \mathbb{Z})$, and takes the exact $\mathrm{Ext}^1(-, \mathbb{Z})$ dual map $\mathrm{Tors}(H^3(G, \mathbb{Z})) \to H^3(D_2, \mathbb{Z})^{n_{D_2}} = \mathbb{F}_2^{n_{D_2}}$ (where $\mathbb{Z}_2 \xrightarrow{v} \mathbb{Z}_{2^k}$ dualizes to $1 \mapsto (v / 2^{k-1}) \bmod 2$). By naturality of $Q_1$ and $Q_1|_{D_2} \neq 0$, this yields:
   - **$P222$ (16):** $8$ $D_2$ sites in **1** $C_2$-connected component; $H_2 = \mathbb{Z}_2^7$, exact $\mathrm{Ext}^1$ rank $= 7/7 \implies \mathrm{rk}\,Q_1 = 7$. Thus $|E^\infty_{\mathrm{tors}}| = 2^{23-7} = 2^{16}$, matching $\Phi: \mathrm{ker}(Q) \to (\mathbb{Z}_2^2)^8 = \mathbb{Z}_2^{16}$ identically: **$\mathbb{Z} \oplus \mathbb{Z}_2^{16}$**.
   - **$I222$ (23):** $4$ $D_2$ sites in **1** component; $H_2 = \mathbb{Z}_2^3$, exact $\mathrm{Ext}^1$ rank $= 3/3 \implies \mathrm{rk}\,Q_1 = 3$. Thus $|E^\infty_{\mathrm{tors}}| = 2^{11-3} = 2^8$, matching $\Phi \to \mathbb{Z}_2^8$: **$\mathbb{Z} \oplus \mathbb{Z}_2^8$**.
   - **$C222$ (21):** $4$ $D_2$ sites in **1** component plus **1** free $C_{2z}$ axis `4k` at $(\frac14, \frac14, z)$; $H_2 = \mathbb{Z}_2^4$, exact $\mathrm{Ext}^1$ rank $= 3/4 \implies \mathrm{rk}\,Q_1 \ge 3$, so $|E^\infty_{\mathrm{tors}}| \le 2^{13-3} = 2^{10}$. Meanwhile $\Phi$ into $(\mathbb{Z}_2^2)^4 \times \mathbb{Z}_4$ hits $\mathbb{Z}_4 \oplus \mathbb{Z}_2^8$ (order $2^{10}$), forcing $\mathrm{rk}\,Q_1 = 3$ identically (the surviving class in $E^\infty_{3,2} = \mathbb{Z}_2$ corresponds to `4k`, forming the $\mathbb{Z}_4$ extension with $s_f$): **$\mathbb{Z} \oplus \mathbb{Z}_4 \oplus \mathbb{Z}_2^8$**.
   - **$F222$ (22):** $4$ $D_2$ sites (`4a=(0,0,0)`, `4b=(0,0,\frac12)`, `4c=(\frac14,\frac14,\frac14)`, `4d=(\frac14,\frac14,\frac34)`) in **2 disjoint** $C_2$-connected components `{4a, 4b}` and `{4c, 4d}` (`verify_all_42_master.py`). Here $H_2(F222, \mathbb{Z}) = \mathbb{Z}_2 \oplus \mathbb{Z}_2 \oplus \mathbb{Z}_4$, with site images `[1,0,2], [1,0,0], [1,1,2], [1,1,0]`. Dualizing via $\mathrm{Ext}^1(-, \mathbb{Z})$ sends $e_1^* \mapsto (1,1,1,1)$, $e_2^* \mapsto (0,0,1,1)$, $e_3^* \mapsto (1,0,1,0)$, and $2e_3^* \mapsto (0,0,0,0)$ — rank **3** over $\mathbb{F}_2$! Since $Q_1(2e_3^*) = 2Q_1(e_3^*) = 0$ in $H^6(F222, \mathbb{Z}) = \mathbb{Z}_2^{10}$, we obtain $\mathrm{rk}\,Q_1 = 3$, $E^\infty_{3,2} = \langle 2e_3^*\rangle \cong \mathbb{Z}_2$, $E^\infty_{5,0} = \mathbb{Z}_2^8$, and $|E^\infty_{\mathrm{tors}}| = 2^{12-3} = 2^9$. Explicitly checking the $4c$ stabilizer lifts $a_c = (C_{2x}, (0,\frac12,\frac12))$, $b_c = (C_{2y}, (\frac12,0,\frac12))$, $c_c = (C_{2z}, (\frac12,\frac12,0))$ acting on a 4-point generic orbit near $4c$ (`verify_all_42_master.py`) yields permutations $[2,1,4,3], [3,4,1,2], [4,3,2,1]$ (each two 2-cycles: permutation sign $+1$, spin sign $(-1)^2 = +1$, eigenvalue $+1$ on all three axes), proving $2g_{4c} = G_{\mathrm{gen}} = 2g_{4a}$, i.e., $2(g_{4c} - g_{4a}) = 0$. The real-space group is therefore **$\mathbb{Z} \oplus \mathbb{Z}_2^9$** (order $2^9 = |E^\infty_{\mathrm{tors}}|$).

---

## 5. Cross-Checks Against Prior Literature

1. **Zhang, Ning, Qi, Gu, `arXiv:2204.13558v2` (June 2024), Table II (32 point groups, spin-1/2 with $U(1)^f$):**
   - Exact agreement for $C_1$ ($\mathbb{Z}_1$), $C_i$ ($\mathbb{Z}_8 \times \mathbb{Z}_2$), $C_s$ ($\mathbb{Z}_8 \times \mathbb{Z}_2$), $C_{2h}$ ($\mathbb{Z}_8 \times \mathbb{Z}_4 \times \mathbb{Z}_2$), $D_4$ ($\mathbb{Z}_2^2$), $T$ ($\mathbb{Z}_1$), $O$ ($\mathbb{Z}_2$).
   - **Documented discrepancy for $D_2$ and $D_6$:** Table II of `2204.13558v2` lists $\mathbb{Z}_2^3$ for spin-1/2 $D_2$ and $D_6$, retaining a 0D odd-$U(1)^f$-charge mode. As proved in Section 2.2 (`verify_all_42_master.py`), $-I_2 \in [2D_2, 2D_2]$ and $-I_2 \in [2D_6, 2D_6]$, so every 1D representation of $2D_2$ and $2D_6$ carries $(-1)^F = +1$ (even $Q$ only), reducing both spin-1/2 point-group classifications to **$\mathbb{Z}_2^2$**.
2. **Ren, Wang, Qi, Gu, `arXiv:2310.19058`, Table I (2D wallpaper groups, spin-1/2 with $U(1)^f$):**
   - The bosonic layer $B$ matches our Wall-resolution $H^5(G_{\mathrm{wp}} \times \mathbb{Z}, \mathbb{Z})$ identically for all 5 rotation-only wallpaper groups: `p1` ($0$), `p2` ($\mathbb{Z}_2^4$), `p3` ($\mathbb{Z}_3^3$), `p4` ($\mathbb{Z}_2 \oplus \mathbb{Z}_4^2$), `p6` ($\mathbb{Z}_6^2$).
3. **Ning, Zhang, Gu, `arXiv:2512.25069` (Dec 2025), Table I (230 space groups, TSC without $U(1)^f$):**
   - $E_b$ matches our Wall-resolution $H^5(G, \mathbb{Z}^T)$ identically for all **29/29 orientable** groups solved here (verified by assertion for all 20 cyclic Sohncke groups in `verify_wyckoff_and_cyclic.py` and directly against lines 352–360 for all 9 $D_2$ groups) and all **4/4 non-orientable Bieberbach** groups ($Pc, Cc, Pca2_1, Pna2_1$: $E_b = 0$) — **33/33 exact matches**.
   - For the 9 non-orientable groups with $H^5(G, \mathbb{Z}^T) \neq 0$ ($P\bar{1}, Pm, Cm, P2/m, P2_1/m, C2/m, P2/c, P2_1/c, C2/c$), `2512.25069` Table I reports smaller $E_b$ because in TSCs without $U(1)^f$ the bosonic layer $H^4(G_b, U_T(1)) \cong H^5(G, \mathbb{Z}^T)$ is quotiented by the trivialization $\Gamma_4$ induced by Kitaev-chain ($n_2$) and complex-fermion ($n_3$) decorations (e.g., $P\bar{1}$ has $H^5(\mathbb{Z}^T) = \mathbb{Z}_2^8$ vs. $E_b = \mathbb{Z}_2$ in Table I row 2). Under $U(1)^f$, $n_2 = 0$, so $E^2_{5,0} = H^5(G, \mathbb{Z}^T)$ is unquotiented on $E^2$.
   - Minor typo noted in `2512.25069` Table I row 1 ($P1$): prints $(E_{2D}, E_{1D}, E_{0D}, E_b) = (\mathbb{Z}^3, \mathbb{Z}_1, \mathbb{Z}_2^3, \mathbb{Z}_2)$, shifted relative to its own Sec. V.B text ($\mathbb{Z}^3, \mathbb{Z}_2^3, \mathbb{Z}_2, \mathbb{Z}_1$).
4. **Lee, Shiozaki, Hsieh, `arXiv:2411.19287` (Nov 2024):** Only the arXiv abstract (`2411.19287.abs.html`) was inspected (full text was not retrieved); we cite it solely as establishing an AHSS framework linking free-fermion and interacting crystalline SPT phases with examples in 1D ($U(1)$+reflection), 2D ($U(1)+C_n$), and 3D ($U(1)$+inversion), without quoting any internal results or tables.

---

## 6. Weakest Steps and Honest Limitations

1. **`F222` (No. 22) extension of $g_{4c} - g_{4a}$:** We proved $|E^\infty_{3,2}| = 2$ (generated by $2e_3^*$), $|E^\infty_{5,0}| = 2^8$ (detected by $\Phi$ into $(\mathbb{Z}_2^2)^4$), and that the explicit 0D state $x = g_{4c} - g_{4a}$ satisfies $Q = 0$ and $2x = 0$ (verified via explicit $4c$ stabilizer action in `verify_all_42_master.py`). However, we did **not** construct an independent global spectrum-level homomorphism separating $x$ from $2e_3^*$; rigorously excluding a 2D Chern-bubble deformation shifting $2x$ to a nonzero element of $E^\infty_{5,0}$ rests on the fact that `F222` has no $C_s, C_i, C_{2h}$ strata, $x$ is purely 0D with exact relation $2x = 0$ under generic-orbit sliding, and $E^\infty_{3,2} = \mathbb{Z}_2$ has no other candidate generator.
2. **Algebraic vs. chain-level $Q_1$ for `P2/m` (10) and `C2/m` (12):** Our exact proofs of $\mathrm{rk}\,Q_1 = 3$ (`P2/m`) and $\mathrm{rk}\,Q_1 = 2$ (`C2/m`) use the exact mod-2 cohomology rings (verified via Künneth / LHS spectral sequence dimension matching against our Wall resolution) and functorial restriction to $C_{2h}$ sites, rather than constructing an explicit chain-level diagonal approximation $\Delta$ directly on the Wall resolution $W_*(G)$.
3. **Subgroup $\mathbb{Z}_4$ homomorphisms $f_0$:** While we checked algebraically that $f_0$ vanishes on all real-space relations of $Pm, Cm, P2, C2$ (and derived $\mathrm{TP}_4(\mathcal{H}_{Pm}) = \mathrm{TP}_4(\mathcal{H}_{D_\infty}) \oplus \mathrm{TP}_2(\mathcal{H}_{D_\infty})$ via stable splitting of $T^2_+$), an independent direct bordism computation of $\mathrm{TP}_2(\mathcal{H}_{D_\infty})$ and of $\mathrm{TP}_4(\mathcal{H}_{G})$ for $P2_1/m, P2/c, P2_1/c, C2/c$ via an explicit `Pin^c` Adams/AHSS spectral sequence would further harden those four groups against any subtle missing $d_3$.
4. **Partial scope (42 / 230):** The remaining **188 / 230** space groups — 36 Sohncke groups with non-abelian point groups $P \in \{D_3, D_4, D_6, T, O\}$ (where $D_4, D_6, T, O$ require $W_*(G)$ chain-map lifts analogously to $D_2$, and $D_3$ allows odd $Q$ since $-I_2 \notin [2D_3, 2D_3]$) and 152 non-Sohncke groups outside triclinic, monoclinic, and $\{Pca2_1, Pna2_1\}$ — remain **open**.

---

## 7. Reproducibility

All 9 scripts live in `submission/PC-001105/` with no hardcoded external paths and run sequentially in ~29 seconds on 1 CPU core:

```bash
OMP_NUM_THREADS=1 python3 submission/PC-001105/run_all.py
```

| Script | Role |
|---|---|
| `monoclinic_cohom.py` | Wall $\mathbb{Z}[G]$-free resolution ($D^2=0$ in $\mathbb{Z}[G]$) & SNF cohomology for Nos. 1–15 |
| `analyze_nonsoh.py` | Exact $\mathrm{Sq}^1_U$ and $Q_1 = \mathrm{Sq}^1_U \mathrm{Sq}^2_U$ on $H^*(P2/m, \mathbb{Z}_2)$ proving $\mathrm{rk}\,Q_1 = 3$ |
| `full_check_1_to_15.py` | Combined SNF, $\Phi$ pullbacks for Nos. 2, 3, 5, 6, 8, 10–15, and $C2/m$ $\mathrm{rk}\,Q_1 = 2$ proof |
| `verify_wyckoff_and_cyclic.py` | Wyckoff strata for Nos. 1–15; Wall resolution + asserted `2512.25069` $E_b$ match for all 20 cyclic Sohncke SGs |
| `solve_20_cyclic.py` | Exact SNF + $\Phi$ pullback proofs for all 20 cyclic Sohncke SGs (Nos. 1, 3–5, 75–80, 143–146, 168–173) |
| `solve_d2_and_bieberbach.py` | Wall resolution & Wyckoff strata for all 9 $D_2$ SGs (Nos. 16–24) and $Pca2_1$ (29), $Pna2_1$ (33) |
| `solve_all_d2.py` | Chain-map lifts into $W_2(G)$ & exact $\mathrm{Ext}^1$ lower bounds on $\mathrm{rk}\,Q_1$ for $P222, C222, F222, I222$ |
| `verify_all_42_master.py` | $SU(2)$ $[2G, 2G]$ symbolic witnesses, $D_2$-site/$C_2$-axis graphs, $F222$ $4c$ stabilizer check |
| `verify_extras.py` | $C_{2h}$ relations, $f_0$ homomorphisms, $D_2$ $\Phi$ checks, $\mathrm{TP}_4/\langle G_{\mathrm{gen}}\rangle$, and $q_{\min}$ table |
| `run_all.py` | Single-command runner for all 9 scripts with `OMP_NUM_THREADS=1` |
