# PC-014924: Systematic Lattice Realizations of Fermionic Symmetry-Enriched Topological Phases

## 1. Summary and Scope of Results

PC-014924 asks for a systematic local, gapped 2D fermionic lattice Hamiltonian construction (or symmetry-preserving gapped boundary of a 3+1D fermionic SPT bulk in the anomalous case) for general fermionic symmetry groups $G^f = \mathbb{Z}_2^f \times_{\omega_2} G$ (including anti-unitary elements), covering nonsplit $\omega_2 \neq 0$, $H^2(G, \mathbb{Z}_2)$ Kitaev-chain anomalies, $H^3(G, \mathbb{Z}_2)$ complex-fermion anomalies, anti-unitary $H^1(G, \mathbb{Z}_T)$ anomalies, and chiral phases.

This work does **not** settle the full conjecture for chiral, general anti-unitary, or arbitrary non-Abelian $H^2$-anomalous fSET phases (nor does it resolve the open categorical definition of a general $G$-graded super fusion category for $\omega_2 \neq 0$ noted in Zhou & Gu, [arXiv:2410.19126](https://arxiv.org/abs/2410.19126), Rem. IV.5). Instead, it delivers **three concrete, fully verified advances**:

1. **Entry-Point Validation (Section 2):** Explicit commuting-projector honeycomb Hamiltonians for fermionic $\mathbb{Z}_2$ topological order $\mathcal{Z}_1(\mathrm{Vec}_{\mathbb{Z}_2}) \boxtimes \{1, f\}$ enriched by unitary $\mathbb{Z}_2$ ($G^f = \mathbb{Z}_2^f \times \mathbb{Z}_2$, $\omega_2 = 0$), both the $m$-fractionalized model (`Model 1a`: $U_m(1)^2 = -U_m(0)$, $U_e(1)^2 = U_f(1)^2 = +1$, $m \times m = c$) and the $eCmC$ model (`Model 1b`: $U_e(1)^2 = U_m(1)^2 = -1$, $U_\psi(1)^2 = U_f(1)^2 = +1$), with exact stabilizer verification on $(2,2), (2,3), (3,3)$ honeycomb tori ($\mathrm{GSD} = 4$), exact block-diagonalized spectrum on the 3-plaquette sphere ($\dim = 2048$, $\mathrm{GSD} = 1$, gap $= 1$), exact $2\times 1$ $T^2$ ($Q_l=1$, $\mathrm{GSD}=4$), exact $\mathrm{DW}(\mathbb{Z}_4, p=2)$ modular $(S, T)$ verification, and exact plaquette $B_p^s$ algebra checks.
2. **Refutation of Zhou & Gu's $H^2(G, \mathbb{Z}_2)$ Conjecture (`Eq. (177)`) and Corrected Bulk-Boundary Mechanism (Section 3):**
   - **Theorem 1 (Refutation of literal Eq. (177)):** Under the literal assumption of [arXiv:2410.19126](https://arxiv.org/abs/2410.19126) Eqs. (176)–(177) that whether a string type $a_g$ is $m$-type or $q/\sigma$-type is determined solely by $g$ (a function $f: G \to \mathbb{Z}_2$), the per-vertex count is $N_\sigma(g, h) = f(g) + f(h) + f(gh) \equiv (df)(g, h) \pmod 2 \in B^2(G, \mathbb{Z}_2)$, so **$[N_\sigma \bmod 2] = [0] \in H^2(G, \mathbb{Z}_2)$ identically** (Interpretation A), while counting RHS summands only yields $f(gh) \bmod 2$, which **fails the 2-cocycle condition** for every nonzero normalized $f$ (Interpretation B). Exhaustively verified across all $2^{|G|}$ functions $f$ on $\mathbb{Z}_2, \mathbb{Z}_4, \mathbb{Z}_2^2, S_3, D_4, \mathbb{Z}_2 \times \mathbb{Z}_4$.
   - **Explicit $[o_2] \neq 0$ witnesses:** Verified directly in Python for the semion–fermion theory $\mathcal{C} = \mathrm{U}(1)_2 \boxtimes \{1, \psi\}$ with minimal modular extension $\check{\mathcal{C}} = \mathrm{U}(1)_2 \boxtimes \mathrm{U}(1)_{-4}$ and $G_b = \mathbb{Z}_2^T$ (Bulmash & Barkeshli, [arXiv:2109.10922](https://arxiv.org/abs/2109.10922), Sec. VI.A Eqs. (94)–(97): **both** lifts satisfy $T^2 = \alpha_\psi \neq \mathrm{id}$, so $[o_2] = 1 \neq 0 \in H^2(\mathbb{Z}_2^T, \mathbb{Z}_2)$, while literal Eq. (177) yields $[0]$ for all four $f: \mathbb{Z}_2^T \to \mathbb{Z}_2$). We also record why our 19-theory unitary Abelian scan all split ($v$-type extensions have $[o_2] = 0$ when $\alpha_\psi$ respects locality; switching to $\sigma$-type shifts $[o_2]$ by $[\omega_2]$ per [arXiv:2109.10922](https://arxiv.org/abs/2109.10922) Eq. (128), Cor. VI.5).
   - **Corrected $H^2$ surface mechanism on $G = \mathbb{Z}_4 \times \mathbb{Z}_4$:** Exhaustively verified Loo & Wang ([arXiv:2412.18528](https://arxiv.org/abs/2412.18528), Eqs. (151)–(155)) bulk $(n_2, n_3)$ ($dn_2 = 0$ on $4{,}096$, $[n_2] \neq 0$, $dn_3 = n_2 \smile n_2$ on $65{,}536$, $O_5[n_2, n_3]$ cocycle test passed on $500$ random 6-tuples). Letting $\sigma$-type status depend on the **string label $a \in \{0, 1\} = \{m, \sigma\}$** (not $g$ alone) yields the exact bulk-boundary fusion rule $a_g \otimes b_h \otimes \sigma_{\mathrm{bulk}}^{n_2(g,h)} = \mathbb{C}^{p|q}([a+b+n_2(g,h)]_2)_{gh}$ obeying quantum-dimension conservation, per-vertex parity $a + b + c \equiv n_2(g, h) \pmod 2$, the $\mathrm{SVec}$-$\mathrm{Ising}$ ($\mathrm{Cl}_1$) super-pentagon ($19{,}683$ equations, max err $2.22\times 10^{-16}$), bulk $\sigma_{\mathrm{bulk}}$ conservation ($65{,}536$), and Majorana Koszul sign $(-1)^{n_2(g,h)n_2(k,l)} = (-1)^{dn_3(g,h,k,l)}$ (nontrivial on $4{,}096 / 65{,}536$ tuples).
3. **Explicit Nontrivial-$\omega_2$, $H^3(G, \mathbb{Z}_2)$-Anomalous Surface Model (Section 4):**
   Extending [arXiv:2410.19126](https://arxiv.org/abs/2410.19126) Sec. III.F from $\omega_2 = 0$ to $\omega_2 \neq 0$, we construct a complete solution for $G = \mathbb{Z}_2^{(a)} \times \mathbb{Z}_2^{(b)} \times \mathbb{Z}_4^{(c)}$ (order $16$) with $\omega_2(g, h) = g_a h_c \bmod 2$ (so $G^f = \mathbb{Z}_2^f \times_{\omega_2} G$ is **non-Abelian** of order $32$ with $ac = P_f ca$), $n_2 = 0$, genuinely nontrivial $n_3(g, h, k) = g_c h_b k_b \bmod 2 \notin B^3 + \Gamma_3$, and closed-form $\nu_4, {}^{g_0}\Theta, {}^1 F, {}^{g_0} F$. Crucially, adding the $\omega_2$-twist $(-1)^{\omega_2(g_0, g) h_c c}$ to ${}^{g_0}\Theta$ and $(-1)^{g_a \lfloor h_c/2 \rfloor c}$ to ${}^1 F$ satisfies the **full** bulk-boundary system — $d\nu_4 = (-1)^{\omega_2 \smile n_3 + n_3 \smile_1 n_3}$ (Eq. (I6)), Eq. (127), Eq. (128), Eq. (129), Eq. (123), App. H composition (Eq. (H1)), **and** the physical $s(\alpha) = \omega_2(g, h)$ version of Eq. (123) — with **zero mismatches exhaustively across all $16^5 = 1{,}048{,}576$ group 5-tuples**. We also expose the exact anyon-level shift $dw = (0, 2\omega_2 \smile c_1, n_3)$ induced by the projective fermion charge $\eta_f(g, h) = (-1)^{\omega_2(g, h)}$ under $\rho_g(m) = m \times (e^2 f)^{g_c}$.

Section 5 documents exact open obstructions, closest prior results, weakest steps, and single-threaded reproduction commands.

---

## 2. Entry-Point Validation: Commuting-Projector Models for $\mathbb{Z}_1(\mathrm{Vec}_{\mathbb{Z}_2}) \boxtimes \{1, f\}$ with Unitary $\mathbb{Z}_2$ Symmetry ($\omega_2 = 0$)

Following Zhou & Gu ([arXiv:2410.19126](https://arxiv.org/abs/2410.19126), Sec. II.H.1, Eqs. (74)–(83)), we modify their $\mathbb{Z}_4^f$ ($\omega_2 = gh$) construction to the split symmetry $G^f = \mathbb{Z}_2^f \times \mathbb{Z}_2$ ($\omega_2 = 0$) on a honeycomb lattice with bipartite orientation (every link $l$ points from sublattice $A$ to sublattice $B$).

- **Degrees of freedom:** One qubit $|g\rangle_p$ ($g \in \mathbb{Z}_2$, Pauli matrices $\sigma_p^z, \sigma_p^x$) per plaquette $p$; one $\mathbb{Z}_4$ qudit $|n\rangle_l$ ($n \in \{0,1,2,3\} \equiv \{1_0, 1_1, e_0, e_1\}$, $U_l|n\rangle = i^n|n\rangle$, $V_l|n\rangle = |n+1 \bmod 4\rangle$) per link $l$; and one physical complex fermion $c_v$ (parity $P_{f,v} = (-1)^{c_v^\dagger c_v}$) per vertex $v$.
- **Global symmetries:** $U(1) = \prod_p \sigma_p^x$ (unitary $\mathbb{Z}_2$) and $P_f = \prod_v P_{f,v}$ (fermion parity), satisfying $U(1)^2 = P_f^2 = [U(1), P_f] = 1$.

### 2.1 Model 1a ($m$-Fractionalized Phase: $S_{\mathbb{Z}_2} = \mathrm{Vec}_{\mathbb{Z}_4}$, $F^{abc} = 1$)

Setting $\omega_2 = 0$ removes the $(-1)^{gh}$ twist in Eq. (80) of [arXiv:2410.19126](https://arxiv.org/abs/2410.19126), yielding the commuting-projector Hamiltonian
$$H = -\sum_v C_v - \sum_v A_v - \sum_l Q_l - \sum_p B_p,$$
with mutually commuting Hermitian projectors:
$$C_v = \frac{1 + P_{f,v}}{2}, \qquad A_v = \frac{1}{4}\sum_{k=0}^{3} \big(U_{l_1}^{\epsilon_1} U_{l_2}^{\epsilon_2} U_{l_3}^{\epsilon_3}\big)^k, \qquad Q_l = \frac{1 + U_l^2}{2}\frac{1 + \sigma_p^z \sigma_q^z}{2} + \frac{1 - U_l^2}{2}\frac{1 - \sigma_p^z \sigma_q^z}{2},$$
$$B_p = \frac{1}{4}\sum_{k=0}^{3} W_p^k, \qquad W_p = \sigma_p^x V_{l_a} V_{l_b} V_{l_c} V_{l_d}^\dagger V_{l_e}^\dagger V_{l_f}^\dagger,$$
where $\epsilon_i = +1$ (resp. $-1$) on $A$- (resp. $B$-) vertices and $p, q$ border link $l$. Around any plaquette $p$, alternating link orientations give $W_p^2 = V_{l_a}^2 \cdots V_{l_f}^2$ and globally $\prod_p W_p = \prod_p \sigma_p^x = U(1)$ (every link enters once as $V_l$ and once as $V_l^\dagger$). Hence the localized $\mathbb{Z}_2$ symmetry operator on a disk $R$ is $U_R(1) = \prod_{p \in R} W_p$, with $U_R(1)^2 = \prod_{l \in \partial R} V_l^2$.

**Excitations and symmetry fractionalization:**
- **$m$-anyon** (endpoint of open dual string $S_m = \prod_{l \in \gamma^*} U_l$): violates $W_{p_0} = \pm i \implies U_R(1)^2|m\rangle = W_{p_0}^2|m\rangle = -|m\rangle$ (half $\mathbb{Z}_2$ charge).
- **$c = m \times m$** (endpoint of $S_m^2 = \prod_{l \in \gamma^*} U_l^2 = \prod \sigma_p^z$ modulo $Q_l$): trivial boson carrying unit $\mathbb{Z}_2$ charge ($W_{p_0}|c\rangle = -|c\rangle$, $W_{p_0}^2|c\rangle = +|c\rangle$).
- **$e$-anyon** (endpoint of open primal string $S_e = \prod_{l \in \gamma} V_l^2$): violates $A_v$, commutes with all $W_p$ ($U_e(1)^2 = +1$), and braids with $m$ by $M_{e,m} = -1$ (since a closed $e$-loop around $p_0$ is literally $W_{p_0}^2$).
- **Physical fermion $f$** (created by $c_v^\dagger$): decoupled from $W_p$, so $U_f(1) = U_f(1)^2 = +1$.

**Verified numerically (`verify_entry_point.py`, saved in `entry_point_data.json`):**
- **Honeycomb tori** (embedding each plaquette qubit $(\sigma^x, \sigma^z)$ into $\mathbb{Z}_4$ as $(X^2, Z)$ with gauge stabilizer $Z^2 = 1$; exact Howell normal form over $\mathbb{Z}_4$):

| Lattice $L_x \times L_y$ | Links / Plaqs / Verts | $\|S\|$ | $\mathrm{GSD}$ | Comm. errs | $M_{e,m}$ | $U_m(1)^2$ | $U_e(1)^2$ | $U_c(1) / U_c(1)^2$ | $U_f(1)^2$ |
|---|---|---|---|---|---|---|---|---|---|
| $2\times 2$ | 12 / 4 / 8 | $1{,}073{,}741{,}824$ | **4** | 0 | $-1$ | $-1$ | $+1$ | $-1 / +1$ | $+1$ |
| $2\times 3$ | 18 / 6 / 12 | $70{,}368{,}744{,}177{,}664$ | **4** | 0 | $-1$ | $-1$ | $+1$ | $-1 / +1$ | $+1$ |
| $3\times 3$ | 27 / 9 / 18 | $1{,}180{,}591{,}620{,}717{,}411{,}303{,}424$ | **4** | 0 | $-1$ | $-1$ | $+1$ | $-1 / +1$ | $+1$ |

- **Exact diagonalization on 3-plaquette sphere $S^2$** (theta graph: 2 vertices, 3 links, 3 plaquettes, 2 fermions; $\dim = 2^3 \cdot 4^3 \cdot 2^2 = 2048$): all 10 projectors $C_0, C_1, A_0, A_1, Q_0, Q_1, Q_2, B_0, B_1, B_2$ are Hermitian, idempotent, and pairwise commuting (max error $< 10^{-12}$); exact block-diagonalized spectrum is
  $$\{-10:1,\,-9:5,\,-8:26,\,-7:72,\,-6:162,\,-5:346,\,-4:516,\,-3:480,\,-2:293,\,-1:121,\,0:26\}$$
  ($\mathrm{GSD} = 1$, gap $= 1$), with exact localized eigenstates $W_{p_0}|m\rangle = -i|m\rangle$, $W_{p_0}^2|m\rangle = -|m\rangle$, $W_{p_0}|c\rangle = -|c\rangle$, $W_{p_0}^2|c\rangle = +|c\rangle$, $W_{p_0}|e\rangle = +|e\rangle$, $W_{p_0}|f\rangle = +|f\rangle$.
- **Exact diagonalization on $2\times 1$ $T^2$ ($Q_l = 1$ subspace, $\dim = 256$):** $\mathrm{GSD} = 4$. *(Here $l_2(0,0), l_2(1,0)$ self-border the same plaquette, giving net shift $0$ in $W_p$.)*

### 2.2 Model 1b ($eCmC$ Variant: $S_{\mathbb{Z}_2} = \mathrm{Vec}_{\mathbb{Z}_4}^\omega$, Eq. (75) at $\omega_2 = 0$)

Replacing $F^{abc} = 1$ by the $\omega_2 = 0$ version of [arXiv:2410.19126](https://arxiv.org/abs/2410.19126) Eq. (75),
$$F^{abc} = \exp\!\left(\frac{i\pi}{4}\, a(b + c - [b + c]_4)\right) = (-1)^{a \lfloor (b+c)/4 \rfloor},$$
realizes the $p = 2 \in H^3(\mathbb{Z}_4, U(1)) = \mathbb{Z}_4$ twisted Dijkgraaf–Witten theory $\mathcal{Z}_1(\mathrm{Vec}_{\mathbb{Z}_4}^{p=2})$ before ungauging $\mathbb{Z}_2$. Verified in `verify_entry_point.py`:
- Pentagon equation on all $4^4 = 256$ quadruples: max err $4.90\times 10^{-16}$; homogeneous 4-simplex cocycle condition on all $4^5 = 1{,}024$ 5-tuples: max err $< 10^{-12}$.
- Exact branching-structure plaquette operator $B_p^s$ on the $3\times 3$ dual triangular torus (300 random $\mathbb{Z}_4^9$ configurations): $B_p^{s_2} B_p^{s_1} = B_p^{s_1+s_2}$ (`comp_err` $1.47\times 10^{-15}$), $[B_p^s, B_q^t] = 0$ (`comm_err` $4.90\times 10^{-16}$), global shift invariance (`0.00`).
- Exact $16\times 16$ modular $(S, T)$ matrices of $\mathrm{DW}(\mathbb{Z}_4, p=2)$ (fusion group $\mathbb{Z}_4 \times \mathbb{Z}_4$, $\theta(a,b) = e^{2\pi i(2ab+a^2)/8}$, $S_{ab} = \frac{1}{4} e^{-2\pi i B(a,b)/8}$): $S S^\dagger = I$, $S^2 = C$, $(ST)^3 = S^2$ ($c_- = 0 \bmod 8$). Identifying the $\mathbb{Z}_2$ symmetry charge as the boson $c = (0, 2)$ ($\theta_c = 1$, $2c = 0$), the deconfined sector $\{a \text{ even}\}$ forms $\mathrm{TC} \boxtimes \{1, c\}$ with
  $$e = (0, 1), \quad m = (2, 1), \quad \psi = (2, 2), \quad \theta_e = \theta_m = +1, \quad \theta_\psi = -1, \quad M_{e,m} = -1,$$
  and $e^2 = m^2 = (0, 2) = c \implies U_e(1)^2 = U_m(1)^2 = -1$, while $\psi^2 = 0 \implies U_\psi(1)^2 = +1$ and $U_f(1)^2 = +1$. *(Subtlety caught numerically: the bare undressed flux $(2, 0) = \psi \times c$ is a **fermion** with $\theta_{(2,0)} = -1$, explaining why an undressed $V_l^2$ string gives fluctuating signs $\{-1, +1\}$ under $U_R(1)^2$; the bosonic $m = (2, 1)$ string dresses $V_l^2$ by $U_l$.)*

---

## 3. $H^2(G, \mathbb{Z}_2)$ Kitaev-Chain Anomaly: Refutation of Literal Eq. (177) and Corrected Bulk-Boundary Construction

### 3.1 Exact Refutation of Zhou & Gu Eq. (177) as Literally Stated

In [arXiv:2410.19126](https://arxiv.org/abs/2410.19126) Sec. III.G (p. 31, Eqs. (176)–(177)), Zhou & Gu write for vertex fusion rules $a_g \otimes b_h = \bigoplus_{c_{gh}} \mathbb{C}^{n|n} c_{gh}$:
> *"Assume that whether a string type $a_g$ is $m$-type or $q/\sigma$-type is fully determined by the group element label $g$, we denote the total number of $\sigma$-type strings that appear in the above fusion rule as $N_\sigma(g, h)$. We then conjecture that $N_\sigma(g, h) \pmod 2$ is in the same cohomology class as $o_2(g, h)$, i.e., $[N_\sigma \pmod 2] = [o_2] \in H^2(G, \mathbb{Z}_2)$."*

**Theorem 1 (Refutation of literal Eq. (177)).** *Under the stated assumption that $\sigma$-type status is a well-defined function $f: G \to \mathbb{Z}_2$ of the group label $g$ alone:*
1. *(Interpretation A — counting all $\sigma$-type legs $\{a_g, b_h, c_{gh}\}$ at a vertex):* $N_\sigma(g, h) = f(g) + f(h) + f(gh) \equiv (df)(g, h) \pmod 2$. Hence $N_\sigma \bmod 2 \in B^2(G, \mathbb{Z}_2)$ is **always a 2-coboundary**, giving $[N_\sigma \bmod 2] = [0] \in H^2(G, \mathbb{Z}_2)$ identically for every finite group $G$ and every function $f: G \to \mathbb{Z}_2$. *(Even if Eq. (176) has $K_{gh}$ distinct summands $c_{gh}$ on the RHS, $f(g) + f(h) + K_{gh} f(gh) \bmod 2$ equals $df \in B^2$ when $K_{gh}$ is odd, and equals $f(g) + f(h) \bmod 2$ when $K_{gh}$ is even — whose coboundary is $f(gh) + f(hk) \bmod 2$, failing the 2-cocycle condition for every non-constant normalized $f$.)*
2. *(Interpretation B — counting RHS $\sigma$-type summands $c_{gh}$ only, mod 2):* $N_\sigma^{\mathrm{RHS}}(g, h) = f(gh) \pmod 2$. Its coboundary is $(dN_\sigma^{\mathrm{RHS}})(g, h, k) = f(hk) + f(gh) \pmod 2$. For every normalized $f$ ($f(1) = 0$) that is not identically zero, setting $g = 1$ and choosing $h, k$ with $f(hk) = 1$ gives $dN_\sigma^{\mathrm{RHS}}(1, h, k) = f(hk) + f(h)$ (and setting $k = 1, g = h^{-1}$ gives $dN_\sigma^{\mathrm{RHS}}(h^{-1}, h, 1) = f(h) + f(1) = f(h) = 1 \neq 0$), so $N_\sigma^{\mathrm{RHS}} \bmod 2$ **is not even a 2-cocycle**! *(If $f(1) = 1$ and $f$ is constant $1$, then $N_\sigma^{\mathrm{RHS}} \equiv 1 = d(1) \in B^2(G, \mathbb{Z}_2)$ is again trivial.)*
3. *(Interpretation C — weighting RHS $\sigma$-type summands by super-multiplicity $n$ in $\mathbb{C}^{n|n}$):* for even $n$ this vanishes mod 2; for odd $n$ (e.g. $n = 1$ in Ising, $\sigma \otimes 1 = \mathbb{C}^{1|1}\sigma$) it reduces to Interpretation B.

Verified exhaustively in `verify_h2_anomaly.py` across **all** $2^{|G|}$ functions $f: G \to \mathbb{Z}_2$ on $G = \mathbb{Z}_2$ (4), $\mathbb{Z}_4$ (16), $\mathbb{Z}_2^2$ (16), $S_3$ (64), $D_4$ (256), and $\mathbb{Z}_2 \times \mathbb{Z}_4$ (256): Interpretation A lies in $B^2(G, \mathbb{Z}_2)$ in **100%** of cases ($0$ nontrivial classes), and Interpretation B fails the 2-cocycle condition for **100%** of nonzero normalized $f$ ($1/1, 7/7, 7/7, 31/31, 127/127, 127/127$).

### 3.2 Explicit Witness with $[o_2] \neq 0 \in H^2(G, \mathbb{Z}_2)$

By Luo & Tian ([arXiv:2610.14847](https://arxiv.org/abs/2610.14847), Main Theorem Eq. (1.3), Rem. 6.3), for every slightly degenerate (in particular super-modular) $\mathcal{C}$ and minimal modular extension $\mathcal{C} \subset \mathcal{E}$, the restriction map fits into the central exact sequence
$$1 \longrightarrow \mathbb{Z}/2 \xrightarrow{1 \mapsto [\alpha_\psi]} \mathrm{Aut}_{\mathrm{LR}}(\mathcal{E}) \xrightarrow{\;r\;} \mathrm{Aut}_{\mathrm{LR}}(\mathcal{C}) \longrightarrow 1,$$
so the obstruction $o_2(g, h) = [\check{\rho}_{gh}][\check{\rho}_h]^{-1}[\check{\rho}_g]^{-1}$ canonically defines a class $[o_2] \in H^2(G_b, \mathbb{Z}_2)$ with trivial coefficients.

- **Explicit $[o_2] \neq 0$ witness (verified in `verify_h2_anomaly.py`, following Bulmash & Barkeshli [arXiv:2109.10922](https://arxiv.org/abs/2109.10922), Sec. VI.A, Eqs. (94)–(97), p. 18):**
  Take the semion–fermion super-modular category $\mathcal{C} = \mathrm{U}(1)_2 \boxtimes \{1, \psi\}$ with minimal modular extension $\mathcal{E} = \mathrm{U}(1)_2 \boxtimes \mathrm{U}(1)_{-4}$ (simple objects $(a, b) \in \mathbb{Z}_2 \times \mathbb{Z}_4$, topological spin $\theta(a, b) = \exp\!\big(\frac{2\pi i}{8}(2a^2 - b^2)\big)$, fermion $\psi = (0, 2)$, semion $s = (1, 0)$, parity vortex $v = (0, 1)$, $\mathcal{C} = \psi^\perp = \{(0,0), (0,2), (1,0), (1,2)\}$), and anti-unitary symmetry $G_b = \mathbb{Z}_2^T$ ($G_f = \mathbb{Z}_2^T \times \mathbb{Z}_2^f$, $\omega_2 = 0$) acting by ${}^T s = s \times \psi = (1, 2)$, ${}^T \psi = \psi$ ($T^2|_{\mathcal{C}} = \mathrm{id}$). Enumerating all anti-unitary automorphisms of $\mathcal{E}$ fixing $\psi$ and sending $\theta \mapsto \theta^*$ yields **exactly two** lifts:
  $${}^T v = (1, 1) = sv \qquad \text{and} \qquad {}^T v = (1, 3) = s\psi v,$$
  differing by $\alpha_\psi(v) = (0, 3) = v\psi$. **Both** lifts satisfy $T^2(v) = (0, 3) = \alpha_\psi(v)$, i.e., $T^2 = \alpha_\psi \neq \mathrm{id}$, so $[o_2] = 1 \neq 0 \in H^2(\mathbb{Z}_2^T, \mathbb{Z}_2) = \mathbb{Z}_2$. Yet literal Eq. (177) gives $[N_\sigma \bmod 2] = [0]$ for all four functions $f: \mathbb{Z}_2^T \to \mathbb{Z}_2$ (since $f(1) + f(1) + f(0) \equiv f(0) \bmod 2$ is a coboundary under Interp. A, and $f(0) \bmod 2$ is either $0$ or $d(1)$ under Interp. B).
- **Remark on our unitary Abelian scan:** We also scanned 19 Abelian minimal modular extensions ($\mathrm{TC}^2$, $\mathrm{DS}\boxtimes\mathrm{TC}$, $\mathrm{Sem}^2$, $3\mathrm{F}\boxtimes\mathrm{TC}$, $\mathcal{Z}_1(\mathrm{Vec}_{\mathbb{Z}_4})\boxtimes\mathrm{TC}$, $\mathrm{U}(1)_4\boxtimes\mathrm{U}(1)_{\pm 4}$, $\mathrm{Sem}^4$, $\mathrm{Sem}^2\boxtimes\overline{\mathrm{Sem}}^2$, $\mathrm{Sem}^3\boxtimes\overline{\mathrm{Sem}}$, $\mathcal{Z}_1(\mathrm{Vec}_{\mathbb{Z}_3})\boxtimes\mathrm{TC}$, $\mathrm{U}(1)_4\boxtimes\mathrm{TC}$, $\mathrm{Sem}^2\boxtimes\mathrm{TC}$, $3\mathrm{F}^2$, $\mathcal{Z}_1(\mathrm{Vec}_{\mathbb{Z}_4})\boxtimes 3\mathrm{F}$, $\mathrm{TC}^3$, $\mathrm{U}(1)_4^2\boxtimes\mathrm{TC}$, $3\mathrm{F}\boxtimes\mathrm{TC}^2$); every single one had fiber size $\{2\}$ (confirming Luo–Tian Eq. (1.3)), **17/19** were explicitly verified to split as an exact sequence of object-permutation groups (`full_split = True`), and the remaining 2 ($\mathrm{TC}^3$ and $3\mathrm{F}\boxtimes\mathrm{TC}^2$, $|\mathrm{Aut}_{\mathrm{LR}}(\mathcal{C})| = 720$, `full_split = None`) split by the Dickson invariant $D(r_\psi) = 1$ of the reflection $r_\psi = \alpha_\psi$, which forces $\mathrm{Stab}_{O_{2n}^\pm(2)}(\psi) \cong \mathbb{Z}_2 \times \mathrm{Sp}_{2n-2}(2)$ for all $\mathrm{TC}^n$. This matches Bulmash & Barkeshli [arXiv:2109.10922](https://arxiv.org/abs/2109.10922) Eq. (128) & Cor. VI.5 (pp. 25–27): for unitary $G_b$ with $\alpha_\psi$ respecting locality, all 8 $v$-type extensions have $[o_2] = 0$, whereas switching to the 8 $\sigma$-type extensions shifts $[o_2^{(\nu')}] = [\alpha_\psi]^{(\nu'-\nu)[\omega_2]} [o_2^{(\nu)}]$ by $[\omega_2]$ (which lies in $\Gamma_2$). Meanwhile, for genuine $\Gamma_2$-irreducible unitary $H^2$ anomalies, one needs non-trivial $n_2$ with $\omega_2 = 0$, whose smallest Abelian group is $G = \mathbb{Z}_4 \times \mathbb{Z}_4$ (order 16, [arXiv:2412.18528](https://arxiv.org/abs/2412.18528) Sec. V.E.1).

### 3.3 Corrected $H^2(G, \mathbb{Z}_2)$ Surface Mechanism & $G = \mathbb{Z}_4 \times \mathbb{Z}_4$ Bulk-Boundary Verification

Following the anomaly-inflow picture of [arXiv:2109.10922](https://arxiv.org/abs/2109.10922) Sec. VI.D (p. 25), a bulk 3+1D Majorana-chain decoration $n_2 \in H^2(G, \mathbb{Z}_2)$ attaches a 1+1D Kitaev chain (odd Clifford generator $\sigma_{\mathrm{bulk}}$, $d_{\sigma_{\mathrm{bulk}}} = \sqrt{2}$) to each codimension-2 $(g, h, gh)$ domain-wall trijunction where $n_2(g, h) = 1$. Therefore, in a surface model, **$\sigma$-type status must depend on the string label $a \in \{0, 1\} = \{m, \sigma\}$ rather than $g$ alone**, allowing the bulk-boundary fusion rule:
$$a_g \otimes b_h \otimes \sigma_{\mathrm{bulk}}^{n_2(g, h)} = \mathbb{C}^{p|q}\big([a + b + n_2(g, h)]_2\big)_{gh},$$
where $d_0 = 1$ ($n_0 = 1$, $m$-type), $d_1 = \sqrt{2}$ ($n_1 = 2$, $q/\sigma$-type), and $(p, q) = (1, 0), (1, 1), (1, 1), (2, 2)$ for $a + b + n_2 = 0, 1, 2, 3$ respectively.

Verified in `verify_h2_anomaly.py` (saved in `h2_anomaly_data.json`):
- **Loo & Wang $G = \mathbb{Z}_4 \times \mathbb{Z}_4$ bulk data ([arXiv:2412.18528](https://arxiv.org/abs/2412.18528), Eqs. (151)–(155)):** For $g = (g_1, g_2) \in \mathbb{Z}_4 \times \mathbb{Z}_4$, $n_2(g, h) = g_1 h_2 \bmod 2$ and $n_3(g, h, k) = g_1 h_1 h_2 k_2 + x_1^{(1)}(g) h_2 k_2 \bmod 2$ with $x_1^{(1)}(g) = ([g_1]_4 - [g_1]_2)/2$.
  - $dn_2 = 0$ on all $16^3 = 4{,}096$ triples; $[n_2] \neq 0$ since $n_2(e_1, e_2) = 1 \neq 0 = n_2(e_2, e_1)$ while every 2-coboundary on an Abelian group is symmetric.
  - $dn_3 = n_2 \smile n_2 \pmod 2$ on all $16^4 = 65{,}536$ 4-tuples ($0$ mismatches).
  - $O_5[n_2, n_3]$ (from [arXiv:2410.19126](https://arxiv.org/abs/2410.19126) Eq. (I6) with $\omega_2 = s_1 = 0$) passes the 5-cocycle check on $500/500$ random 6-tuples (value counts mod 4: `[465, 7, 20, 8]`, nonzero mod 4 — note [arXiv:2412.18528](https://arxiv.org/abs/2412.18528) p. 27 omits an explicit closed-form $\nu_4$ as too complicated; we likewise do not fabricate one).
- **Bulk-boundary fusion, quantum dimensions, and Majorana Koszul sign:**
  - All $8$ triples $(a, b, n_2) \in \{0, 1\}^3$ satisfy exact super-fusion quantum-dimension conservation $d_a d_b (\sqrt{2})^{n_2} = \frac{p+q}{n_c} d_c$ and the exact per-vertex $\sigma$-parity law $a + b + c \equiv n_2(g, h) \pmod 2$.
  - Associativity of $\mathrm{SVec}$-$\mathrm{Ising}$ ($\mathrm{Cl}_1$ super-fusion category with $F^{\sigma\sigma\sigma}_\sigma = \frac{1}{\sqrt{2}}\begin{pmatrix}1 & 1\\1 & -1\end{pmatrix}$ mixing even/odd parity channels) passes all $19{,}683$ pentagon checks (max err $2.22 \times 10^{-16}$).
  - Across all $65{,}536$ 4-tuples of $\mathbb{Z}_4 \times \mathbb{Z}_4$, $dn_2 = 0$ enforces exact conservation of total $\sigma_{\mathrm{bulk}}$ legs between LHS and RHS fusion trees, and explicit $4\times 4$ Majorana operators $\{\Gamma_i, \Gamma_j\} = 2\delta_{ij}$ reproduce the exact Koszul sign $\Gamma_1^{n_2(g,h)} \Gamma_2^{n_2(k,l)} = (-1)^{n_2(g,h) n_2(k,l)} \Gamma_2^{n_2(k,l)} \Gamma_1^{n_2(g,h)} = (-1)^{dn_3(g,h,k,l)} \Gamma_2^{n_2(k,l)} \Gamma_1^{n_2(g,h)}$ (nontrivial sign $-1$ on $4{,}096 / 65{,}536$ tuples).

---

## 4. Explicit Nontrivial-$\omega_2$, $H^3(G, \mathbb{Z}_2)$-Anomalous Surface Model

In [arXiv:2410.19126](https://arxiv.org/abs/2410.19126) Sec. III.F (Eqs. (161)–(172)), Zhou & Gu explicitly solve the surface fSET model for $G = \mathbb{Z}_2 \times \mathbb{Z}_4$ with **trivial** $\omega_2 = 0$. Extending to nontrivial $\omega_2 \neq 0$ requires solving $d\nu_4 = O_5[\omega_2; 0, n_3] = (-1)^{\omega_2 \smile n_3 + n_3 \smile_1 n_3}$ (Eq. (I6)) while ensuring $n_3$ is **not** trivialized by $\Gamma_3 = \{ \omega_2 \smile n_1 : n_1 \in H^1(G, \mathbb{Z}_2) \}$ (note that on the smaller $G = \mathbb{Z}_2 \times \mathbb{Z}_4$ with $\omega_2 = g_b h_c$ and $n_3 = g_c h_b k_b$, $n_3$ *is* trivialized into $B^3 + \Gamma_3$!).

### 4.1 Group, Bulk 3+1D fSPT Data, and Surface Solution

Take $G = \mathbb{Z}_2^{(a)} \times \mathbb{Z}_2^{(b)} \times \mathbb{Z}_4^{(c)}$ (order $16$), elements $g = (g_a, g_b, g_c)$, with nontrivial central extension
$$\omega_2(g, h) = g_a h_c \pmod 2.$$
Then $G^f = \mathbb{Z}_2^f \times_{\omega_2} G$ is a **non-Abelian** group of order $32$:
$$G^f = \langle P_f, a, b, c \mid P_f^2 = a^2 = b^2 = c^4 = 1,\; P_f \text{ central},\; ab = ba,\; bc = cb,\; ac = P_f ca \rangle.$$

**Bulk 3+1D fSPT data ($n_2 = 0$, $s_1 = 0$):**
$$n_3(g, h, k) = g_c h_b k_b \pmod 2, \qquad \nu_4(g, h, k, l) = \exp\!\left(\frac{i\pi}{2}\, g_c h_b k_b l_b + i\pi\, g_a \left\lfloor\frac{h_c}{2}\right\rfloor k_b l_b\right).$$
Because $d(\lfloor g_c/2 \rfloor)(h, k) \equiv h_c k_c \pmod 2$ (binary carry in $\mathbb{Z}_4$), the second term has coboundary $(-1)^{g_a (h_c k_c) l_b m_b} = (-1)^{(\omega_2 \smile n_3)(g, h, k, l, m)}$, while the first term has coboundary $(-1)^{g_c h_b k_b l_b m_b} = (-1)^{(n_3 \smile_1 n_3)(g, h, k, l, m)}$.

**Surface fSET model ($S_1 = \mathrm{Vec}_{\mathbb{Z}_4}$, string labels $a_g$ with $a \in \mathbb{Z}_4, g \in G$):**
- **Fusion rule:** $a_g \times b_h = [a + b + g_b h_b]_4$ (i.e. $\mu(g, h) = g_b h_b$), with bulk-boundary fermion-parity shift $n_3(g_0, g, h) = (g_0)_c g_b h_b \bmod 2$.
- **Fermionic obstruction ${}^{g_0}\Theta$ and surface $F$-moves:**
  $${}^{g_0}\Theta(a_g, b_h, c_k) = (-1)^{(g_0)_c g_b h_b c + \omega_2(g_0, g)\, h_c c},$$
  $${}^1 F^{a_g b_h c_k} = \exp\!\left(\frac{i\pi}{2}\, g_c h_b c + i\pi\, g_a \left\lfloor\frac{h_c}{2}\right\rfloor c\right),$$
  $${}^{g_0} F^{a_g b_h c_k} = {}^{g_0}\Theta(a_g, b_h, c_k)\,\nu_4(g_0, g, h, k)\,({}^1 F^{a_g b_h c_k}) \qquad (\text{for } s(\alpha) = 0),$$
  and for the physical $G^f = \mathbb{Z}_2^f \times_{\omega_2} G$ vertex-parity assignment $s(\alpha) = \omega_2(g, h)$, $s'(g_0, \alpha) = \omega_2(g, h) + n_3(g_0, g, h)$ (matching [arXiv:2410.19126](https://arxiv.org/abs/2410.19126) Eqs. (44), (47), (48) & Rem. II.5),
  $${}^{g_0} F_{\mathrm{phys}}^{a_g b_h c_k} = (-1)^{\omega_2(g_0, g)\,\omega_2(h, k)}\,{}^{g_0}\Theta(a_g, b_h, c_k)\,\nu_4(g_0, g, h, k)\,({}^1 F^{a_g b_h c_k}).$$

Why this works (the general $\omega_2 \neq 0$ Abelian-surface mechanism): in $d_G({}^{g_0}\Theta)$, the extra factor $(-1)^{\omega_2(g_0, g) h_c c}$ shifts along $c \mapsto q_{kl} = c + d + k_b l_b$ to produce exactly $(-1)^{\omega_2(g_0, g) h_c k_b l_b} = (-1)^{(\omega_2 \smile n_3)(g_0, g, h, k, l)}$, matching the $\omega_2 \smile n_3$ term of $d\nu_4$ in Eq. (127); simultaneously, in Eq. (128), the extra factor $(-1)^{g_a \lfloor h_c/2 \rfloor c}$ in ${}^1 F$ produces both $(-1)^{g_a \lfloor h_c/2 \rfloor k_b l_b}$ (canceling the $\omega_2$-part of $\nu_4$) and $(-1)^{\omega_2(g, h) k_c d}$ (matching ${}^g \Theta$). Because $\omega_2(g_0, g) h_c$ is additive in $g_0$, ${}^{g_0}\Theta \cdot {}^g\Theta = {}^{g_0 g}\Theta$ holds identically, so Appendix H (Eq. (H1)) and Eqs. (123), (126)–(129) hold **verbatim**! *(Clarification on signs: for ${}^{g_0} F_{\mathrm{phys}}$ with $s(\alpha) = \omega_2(g, h)$, Eq. (123) holds with the explicit Koszul sign $(-1)^{s(\alpha)s(\delta)} = (-1)^{\omega_2(g,h)\omega_2(k,l)}$, whereas Eq. (128) has sign $+1$ per [arXiv:2410.19126](https://arxiv.org/abs/2410.19126) Rem. II.5 — inserting $(-1)^{s(\alpha)s(\delta)}$ into Eq. (128) fails on $4{,}096 / 65{,}536$ tuples at $c=0, d=1$. Likewise, inserting an extra $(-1)^{\omega_2(g_0,g) n_3(g_0 g, h, k)}$ factor into ${}^{g_0} F_{\mathrm{phys}}$ fails Eq. (123) on $49{,}152 / 1{,}048{,}576$ checks.)*

### 4.2 Exhaustive Verification Results (`verify_omega2_h3_surface.py`, `omega2_h3_data.json`)

| Check | Domain / Count | Result |
|---|---|---|
| $G^f$ presentation ($ac = P_f ca$, order 32) | exact group checks | **PASS** |
| $d\omega_2 = 0$ and $[\omega_2] \neq 0$ | $16^3 = 4{,}096$; $\mathrm{rank}(D_1): 13 \to 14$ | **0 mismatches** |
| $dn_3 = 0$ and $n_3 \notin B^3 + \Gamma_3$ (all 8 $n_1 \in H^1(G, \mathbb{Z}_2)$) | $16^4 = 65{,}536$; exact $4096\times 256$ $\mathrm{rank}(D_2) = 237$ | **0 mismatches; 0/8 trivialized** (rev `[]`) |
| $d\nu_4 = (-1)^{\omega_2 \smile n_3 + n_3 \smile_1 n_3}$ (Eq. (I6)) | **exhaustive** $16^5 = 1{,}048{,}576$ | **0 mismatches** (`i^0`: 991,232; `i^2`: 57,344) |
| Eq. (127): $d_G({}^{g_0}\Theta) = d\nu_4$ | **exhaustive** $4 \times 16^5 = 4{,}194{,}304$ | **0 mismatches** |
| Eq. (128) ($g_0 = 1$ anomalous pentagon) | **exhaustive** $16 \times 16^4 = 1{,}048{,}576$ | **0 mismatches** |
| Eq. (129) (general $g_0$ anomalous pentagon) | **exhaustive** $16^5 = 1{,}048{,}576$ (random $c,d$) | **0 mismatches** |
| Eq. (123) (direct surface pentagon with ${}^{g_0 g}F$) | **exhaustive** $16^5 = 1{,}048{,}576$ (random $c,d$) | **0 mismatches** |
| True-$G^f$ Eq. (123) ($s(\alpha) = \omega_2$, with $(-1)^{s(\alpha)s(\delta)}$) | **exhaustive** $16^5 = 1{,}048{,}576$ (random $c,d$) | **0 mismatches** |
| App. H: ${}^{g_0}\Theta\cdot {}^g\Theta = {}^{g_0 g}\Theta$ and Eq. (H1) | exhaustive $16^5$ | **0 mismatches** |

- **Anyon-level symmetry fractionalization (`Z_1(Vec_{Z_4}) \boxtimes \{1, f\}`):** With $\rho_g(a_m, a_e, a_f) = (a_m, a_e + 2g_c a_m, a_f + g_c a_m)$ and $w = (w_m, w_e, w_f) = (g_b h_b,\; g_c h_b + 2g_a \lfloor h_c/2 \rfloor,\; 0) \bmod (4, 4, 2)$, we find identically across all $16^3 = 4{,}096$ triples:
  $$d_\rho w(g, h, k) = \big(0,\; 2\omega_2(g, h) k_c,\; n_3(g, h, k)\big),$$
  where the $e^2$-boson term $2\omega_2(g, h) k_c$ is nonzero on $512/4{,}096$ triples (it is a coboundary $d(2 g_a \lfloor h_c/2 \rfloor)$). Turning to $d_\rho \eta_m$: because $\rho_g^{-1}(m) = m \times (e^2 f)^{g_c}$, with $\eta_{e^2}(h, k) = (-1)^{w_m(h,k)} = (-1)^{h_b k_b}$ (contributing $+2n_3(g, h, k) \bmod 4$) and the physical fermion charge $\eta_f(h, k) = (-1)^{\omega_2(h, k)}$ (contributing $+2g_c \omega_2(h, k) \bmod 4$), exact GF(2) tests verify:
  - for $w_0 = (g_b h_b, g_c h_b, 0)$: $d_\rho \eta_m = (-1)^{c_1 \smile \omega_2}$, nonzero on **$512/4{,}096$** triples;
  - for the model's ${}^1 F$ shift $w_e = g_c h_b + 2g_a \lfloor h_c/2 \rfloor$: $d_\rho \eta_m = (-1)^{\omega_2 \smile c_1 + c_1 \smile \omega_2}$, nonzero on **$768/4{,}096$** triples;
  - solving $du = c_1 \smile \omega_2$ over $\mathbb{F}_2$ (possible since $[\omega_2 \smile c_1] = [c_1 \smile \omega_2] = [\omega_2 \smile c_1 + c_1 \smile \omega_2] = 0$ in $H^3(G, \mathbb{Z}_2)$), shifting the **$e$-slot** to $w_0 + (0, 2u, 0)$ gives $d_\rho \eta_m = 1$ on **$0/4{,}096$** triples — **however**, replacing $g_a \lfloor h_c/2 \rfloor$ by $u$ directly inside ${}^1 F$ breaks Eq. (128) on **$16{,}384/65{,}536$** tuples (at $c=0, d=1$), showing that the model's ${}^1 F$ shift $2g_a\lfloor h_c/2\rfloor$ is distinct from the $2u$ needed in $w_e$ to reconcile $d_\rho \eta_m = 1$ with $\eta_f = (-1)^{\omega_2}$.
- **Note on the surface parent Hamiltonian $H'$:** For $s'(g_0, \alpha) = \omega_2(g, h) + n_3(g_0, g, h)$, $C_v^{\mathrm{surface}}$ enforces $\langle N_f \rangle \equiv s'(g_0, \alpha) \pmod 2$, and the $\omega_2$ term introduces zero net fermion-parity change around any plaquette in $B_p^{\mathrm{surface}}$ because $d\omega_2 = 0$.

---

## 5. What Remains Open, Closest Prior Results, Weakest Steps, and Reproduction

### 5.1 What Remains Open for PC-014924
1. **Chiral fSET phases ($c_- \neq 0$):** Kapustin & Fidkowski ([arXiv:1810.07756](https://arxiv.org/abs/1810.07756)) prove no local commuting-projector Hamiltonian realizes nonzero Hall conductivity (hence chiral topological order with $c_- \neq 0$ falls outside commuting-projector constructions).
2. **Anti-unitary $H^1(BG_b, \mathbb{Z}_T)$ ($p+ip$ layer) anomalies:** Chavda & Kobayashi ([arXiv:2608.12455](https://arxiv.org/abs/2608.12455), Sec. 8, Conjectures 1–3) conjecture that exact internal symmetries on 2D tensor-product Hilbert spaces cannot realize nontrivial $[n_1] \in H^1(BG_b, \mathbb{Z}_T)$ (in particular, the odd elements of the $\mathbb{Z}_{16}$ anomaly of $T^2 = (-1)^F$). Kobayashi, Inamura, & Shiozaki ([arXiv:2609.12042](https://arxiv.org/abs/2609.12042), abstract only) show that non-onsite exponentially quasi-local symmetries can realize $c_- \in \mathbb{Z} + 1/2$ (e.g. a $p+ip$ superconductor with non-onsite $\mathbb{Z}_4^F$ / $U(1)^f$).
3. **Categorical definition of general $G$-graded super fusion categories ($\omega_2 \neq 0$):** [arXiv:2410.19126](https://arxiv.org/abs/2410.19126) Rem. IV.5 leaves open how to generalize fermion condensation when $\mathcal{Z}_1(\mathcal{C}_G)$ lacks a $\mathbb{Z}_2$-conserved fermion (e.g. $\mathrm{Vec}_{\mathbb{Z}_4}$).
4. **Explicit commuting-projector $B_p$ Hamiltonian for $H^2(G, \mathbb{Z}_2)$-anomalous surfaces** (including explicit $\nu_4$ for $G = \mathbb{Z}_4 \times \mathbb{Z}_4$, omitted in [arXiv:2412.18528](https://arxiv.org/abs/2412.18528) p. 27), general non-Abelian tube algebra for fermionic string-nets, and full bulk-boundary gauging.

### 5.2 Closest Prior Results (Directly Opened and Read)
- Zhou & Gu, *"Exactly solvable models for fermionic symmetry-enriched topological phases and fermionic 't Hooft anomaly"*, *Phys. Rev. X* **16**, 011019 (2026), [arXiv:2410.19126](https://arxiv.org/abs/2410.19126) (full text read) — constructs non-chiral commuting-projector fermionic string-nets and $\omega_2 = 0$, $H^3$-anomalous surface models; poses Eq. (177) and leaves $\omega_2 \neq 0$ surface models open.
- Loo & Wang, *"Systematic Construction of Interfaces and Anomalous Boundaries for Fermionic Symmetry-Protected Topological Phases"*, *Phys. Rev. B* **111**, 205102 (2025), [arXiv:2412.18528](https://arxiv.org/abs/2412.18528) (full text read) — symmetry-extension gapped boundaries for 3+1D fSPTs, including $G = \mathbb{Z}_4 \times \mathbb{Z}_4$ Eqs. (151)–(155) (without explicit $\nu_4$).
- Bulmash & Barkeshli, *"Anomaly cascade in (2+1)D fermionic topological phases"*, *Phys. Rev. B* **105**, 155126 (2022), [arXiv:2109.10922](https://arxiv.org/abs/2109.10922) (full text read) — anomaly cascade, semion–fermion $[o_2] \neq 0$ witness (Eqs. (94)–(97)), and Eq. (128) $[\omega_2]$ shift.
- Luo & Tian, *"Lifts of symmetries to minimal nondegenerate extensions are unique up to fermion attachment"*, [arXiv:2610.14847](https://arxiv.org/abs/2610.14847) (full text read) — proves $1 \to \mathbb{Z}/2 \to \mathrm{Aut}_{\mathrm{LR}}(\mathcal{E}) \to \mathrm{Aut}_{\mathrm{LR}}(\mathcal{C}) \to 1$ (Eq. (1.3)) and identifies $[o_2] \in H^2(G_b, \mathbb{Z}/2)$ (Rem. 6.3).
- Chavda & Kobayashi, *"Fermionic Anomalies of Finite Symmetries on Lattices"*, [arXiv:2608.12455](https://arxiv.org/abs/2608.12455) (full text read) — lattice anomaly indices and Sec. 8 Conjectures 1–3.
- Kobayashi, Inamura, & Shiozaki, *"Remarks on invertible phases with non-onsite symmetry"*, [arXiv:2609.12042](https://arxiv.org/abs/2609.12042) (`abs.html` only).
- Kapustin & Fidkowski, *"Local Commuting Projector Hamiltonians and the Quantum Hall Effect"*, [arXiv:1810.07756](https://arxiv.org/abs/1810.07756) (`abs.html` only).

### 5.3 Weakest Steps / Caveats
1. In Section 3.3 ($G = \mathbb{Z}_4 \times \mathbb{Z}_4$), we verify $(n_2, n_3)$, the $O_5[n_2, n_3]$ cocycle check on 500 random 6-tuples, the corrected bulk-boundary fusion rule, the $\mathrm{Cl}_1$/$\mathrm{SVec}$-$\mathrm{Ising}$ super-pentagon, and the Majorana Koszul sign $(-1)^{dn_3}$, but do **not** construct the explicit bosonic 4-cochain $\nu_4$ (omitted in [arXiv:2412.18528](https://arxiv.org/abs/2412.18528) p. 27) nor a full 2D commuting-projector $B_p^{\mathrm{surface}}$ Hamiltonian with Majorana chains on dynamical plaquettes.
2. In Section 4, we exhaustively verify the bulk-boundary $F$-move system (Eqs. (123), (126)–(129), (H1), and $s = \omega_2$) and $d\nu_4 = O_5$, and document the exact $e^2$-boson mismatch between the model's ${}^1 F$ shift $2g_a\lfloor h_c/2\rfloor$ (`768/4,096` nonzero in $d_\rho\eta_m$) and the $e$-slot shift $2u$ (`du = c_1\smile\omega_2`, `0/4,096` nonzero in $d_\rho\eta_m$ but breaking Eq. (128) on `16,384/65,536` tuples at $c=0,d=1$), while we do **not** construct the full matrix form of $B_p^{\mathrm{surface}}$ on a finite honeycomb lattice (nor verify the $H^3$-anomalous surface ground-state degeneracy numerically).
3. In Section 2.2 (Model 1b, $eCmC$), we verify the exact branching-structure $B_p^s$ operator algebra on a $3\times 3$ dual torus and the full $16\times 16$ modular $(S, T)$ data of $\mathrm{DW}(\mathbb{Z}_4, p=2)$, rather than building the dressed $m = (2, 1)$ string operator explicitly on a finite honeycomb lattice.

### 5.4 Reproduction Commands
Run from the repository root (single-threaded; ~25 s total):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-014924/verify_entry_point.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-014924/verify_h2_anomaly.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-014924/verify_omega2_h3_surface.py
```
JSON outputs: `submission/PC-014924/entry_point_data.json`, `submission/PC-014924/h2_anomaly_data.json`, and `submission/PC-014924/omega2_h3_data.json`.
