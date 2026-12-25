# PC-010679: Energy Barrier for One-Dimensional Dressed Logical Strings in the 3D Gauge Color Hamiltonian

**Recommended verdict:** `partial`

**Summary of claim.** We analyze Bombín's equal-coupling tetrahedral 3D gauge color code (GCC) Hamiltonian $H_{\mathrm{GCC}} = -\sum_f (A_f + B_f)$ on the bitruncated cubic honeycomb family $\mathcal{C}_3(\ell)$ ($\ell \ge 1$, linear size $L = 2\ell + 1$, $n = 4\ell^3 + 6\ell^2 + 4\ell + 1$ qubits). Our results split cleanly into **rigorous theorems**, **exact finite-size diagonalization**, and **converged Monte Carlo evidence with an explicit open gap**:

1. **Theorem 1 (Rigorous, all $L$).** $H_{\mathrm{GCC}}$ decomposes exactly into six pairwise commuting 3D $\mathbb{Z}_2$ lattice gauge theory (LGT) ideals at the self-dual coupling $g = h = 1$: **two simple-cubic** ideals and **four diamond-lattice** ideals (with bulk coordinations $6$ and $4$, and bulk plaquette lengths $4$ and $6$, respectively). Each color pair of faces is pairwise vertex-disjoint, yielding an unconstrained $|c_B|$-qubit representation $H_{\mathrm{free}}^{(c_A, c_B)}$ whose Perron–Frobenius ground state lies strictly in the $A_c = B_c = +1$ cell-stabilizer sector. Every ideal satisfies exact bulk and boundary Gauss laws, $\prod_{f \in c_B,\, f \subset c} B_f = B_c$ and $\prod_{f \in c_B,\, f \subset R_k} B_f = Z_L|_{R_k} B_{E_{ab}}$ (and symmetrically for $A$).
2. **Theorem 2 & Corollary 2a (Rigorous, all $L$).** For *every* ground state $|\psi_0\rangle$ of $H_{\mathrm{GCC}}$ and *every* face $f_0$, we prove unconditionally via a one-parameter variational deformation and Jensen's inequality that
   $$\langle \psi_0 | B_{f_0} | \psi_0 \rangle,\, \langle \psi_0 | A_{f_0} | \psi_0 \rangle \ge \frac{1}{\sqrt{m(f_0)^2 + 1}} > \frac{\sqrt{m(f_0)^2 + 4} - m(f_0)}{2},$$
   where $m(f_0) = \#\{p \in c_A : |p \cap f_0| \text{ odd}\} \le |f_0| \le 6$ (so $\ge 1/\sqrt{37} \approx 0.1644$ universally, $\ge 1/\sqrt{17} \approx 0.2425$ for $m=4$, $\ge 1/\sqrt{10} \approx 0.3162$ for $m=3$; the looser $(\sqrt{m^2+4}-m)/2$ form is checked in `gcc_data.json`). Consequently, for **any** of the six length-$L$ edge 1D dressed logical strings $X_{E_{ab}}$ (and symmetrically $Z_{E_{ab}}$), **any** sequence of single-qubit Pauli gates whose net Pauli operator is $X_{E_{ab}}$ ends at excess energy
   $$\Delta E \ge \frac{2L}{\sqrt{10}} \approx 0.6325\,L \quad \bigl(> (\sqrt{13} - 3)\,L \approx 0.6056\,L\bigr).$$
3. **Exact diagonalization ($n = 15, 65, 175$; $L = 3, 5, 7$).** Reproduces Burton's spectra ([arXiv:1801.03243](https://arxiv.org/abs/1801.03243)) to $10^{-6}$ (with $\sum r_i = 6, 32, 94$), verifies Theorem 2 on every face, contrasts the linearly growing Pauli energy of $X_{E_{01}}$ ($\Delta E_{\mathrm{final}} = 4.2426, 7.7211, 11.3060$; peak $5.6569, 9.2635, 12.8940$) with the bounded *static sector* excess energy ($\max_k \Delta E_{\mathrm{sector}} = 3.2411, 3.6467, 3.8727$; single bulk $w=24$ cell at $n=175$: $1.0494$), and demonstrates single-defect polarization of the symmetric $g=h=1$ ideal ground state from self-dual coexistence into the deconfined branch ($m_A$ rises while $m_B$ drops and $P(\text{all } B_f = +1)$ collapses from $0.1716$ / $0.1101$ to $0.0$).
4. **4D classical $\mathbb{Z}_2$ LGT Monte Carlo (converged evidence, not a proof).** Hamiltonian-limit anisotropic MC ($\beta_s = \Delta\tau$, $e^{-2\beta_t} = \tanh\Delta\tau$) at $g = h = 1$ reveals sharp first-order coexistence between confined and deconfined phases in **both** the simple-cubic ideal (coexistence gap $\Delta m \approx 0.50\text{--}0.51$) and the diamond ideal ($\Delta m \approx 0.61\text{--}0.62$). Direct defect-pair Polyakov scaling ($\Delta\tau = 0.15$, cross-checked against exact $2\times 2\times 2$ ED) resolves the static-sector paradox cleanly: in the deconfined branch $\Delta E_{\mathrm{sector}}^{\mathrm{dec}}(r) = 2\mu_e \approx 0.043$ is flat in $r$ with localized endpoint polarization, whereas in the confined branch $\Delta E_{\mathrm{sector}}^{\mathrm{conf}}(r) \approx \sigma_e r$ ($\sigma_e \approx 1.28\text{--}1.33$ at $\Delta\tau = 0.15$) with a directly imaged width-$\sim 1$ electric flux tube ($\Delta B_p = +0.218$ on axis vs bulk $0.335$). Umbrella sampling confirms a growing phase-coexistence free-energy barrier between the two phases ($\Delta F_{\mathrm{UI}}/L^3 = 0.065, 0.076, 0.081$ isotropic $L=4,5,6$; $\Delta F_{\mathrm{UI}}/(L^2\beta) \approx 0.18$ at $L=4, \beta=1.8,2.4$; single-slice $\Delta F_{\mathrm{UI}} = 2.54, 5.38, 9.91$ at $L=4,5,6$). This supports a physical mechanism for an $\Omega(L)$ single-trajectory barrier at exact self-duality $g = h = 1$, while explaining why any bias $g = 1+\epsilon$ destroys the cat superposition and collapses the conjugate logical barrier to $O(1)$, reconciling with [arXiv:2305.06389](https://arxiv.org/abs/2305.06389).

**What remains open (why `partial`, not `result`).** We do **not** rigorously prove an $\Omega(L)$ lower bound for arbitrary local-unitary or local-channel paths (nor for arbitrary Pauli paths ending in bare $X_L$ rather than $X_{E_{ab}}$). Section 6 lists the exact missing ingredients, including rigorous proofs of $\sigma_e > 0$ and interface tension $\tau_{\mathrm{int}} > 0$ at $g=h=1$, $\Omega(1)$ cat-branch weight on finite tetrahedra, ruling out non-Pauli boundary-assisted shortcuts, and closing the constant-length $G_{23}$ boundary bridge ($\mathrm{dist}_{G_{23}}(R_2, R_3) = 3$ for $\ell = 1,\dots,4$).

---

## 1. Problem Setup and Prior Work

On a tetrahedral 3-colex with qubits on vertices and a proper 4-coloring $\{0,1,2,3\}$ of 3-cells and boundary facets $R_0, R_1, R_2, R_3$, each 2-face $f$ separates two cells (or a cell and a facet) of colors $a \ne b$ and carries the complementary color pair $c(f) = \{0,1,2,3\} \setminus \{a,b\}$. The gauge generators are $A_f = \prod_{v\in f} X_v$ and $B_f = \prod_{v\in f} Z_v$; cell stabilizers are $A_c = \prod_{v\in c} X_v$ and $B_c = \prod_{v\in c} Z_v$. One logical qubit is encoded, with bare logicals $X_L|_{R_k} = \prod_{v\in R_k} X_v$ and $Z_L|_{R_k} = \prod_{v\in R_k} Z_v$. The equal-coupling gauge Hamiltonian is
$$H_{\mathrm{GCC}} = -\sum_f (A_f + B_f),$$
with ground-state energy $E_0 = -\lambda_1(-H_{\mathrm{GCC}})$ lying in the $A_c = B_c = +1$ sector. Starting from a ground state $|\psi_0\rangle$, we apply a finite sequence of local operations (single-qubit or bounded-range unitaries or channels) implementing a nontrivial logical Pauli on the encoded qubit (gauge degrees of freedom may end in any state). The barrier cost is $\max_t (\operatorname{Tr}(\rho_t H_{\mathrm{GCC}}) - E_0)$.

Prior papers opened and verified for this work:
- **Brown, Loss, Pachos, Self, Wootton**, *Quantum memories at finite temperature*, Rev. Mod. Phys. 88, 045005 (2016) ([arXiv:1411.6643](https://arxiv.org/abs/1411.6643), Sec. IX.C, Fig. 23): poses whether 1D dressed logical strings in $H_{\mathrm{GCC}}$ can be created at $O(1)$ energy cost under local noise channels.
- **Burton**, *Spectra of Gauge Code Hamiltonians* ([arXiv:1801.03243](https://arxiv.org/abs/1801.03243), Jan 2018): decomposes $H_{\mathrm{GCC}}$ into stabilizer blocks and six commuting ideals and computes exact eigenvalues of $-H_{\mathrm{GCC}}$ for $n = 15, 65, 175$ (noting $r = 94$ for $n = 175$), without bounding multi-step local-path barriers.
- **Roberts and Bartlett**, *Symmetry-protected self-correcting quantum memories*, Phys. Rev. X 10, 031041 (2020) ([arXiv:1805.01474](https://arxiv.org/abs/1805.01474), Sec. IV): analyzes a commuting variant $H_{G_b}$ related to the 3D RBH model, not the frustrated equal-coupling $H_{\mathrm{GCC}}$.
- **Li, von Keyserlingk, Zhu, Jochym-O'Connor**, *Phase diagram of the three-dimensional subsystem toric code* ([arXiv:2305.06389](https://arxiv.org/abs/2305.06389), Aug 2024, Sec. V): maps the 3D subsystem toric code (STC) to two 3D $\mathbb{Z}_2$ LGTs with a kinetic constraint, finding no thermal stability (all zero-temperature transitions first-order), and conjectures an analogous ungauging picture might carry over to $H_{\mathrm{GCC}}$. Sec. V also notes earlier ungauging by Kubica and Yoshida (not opened here) yielding six copies of cubic LGT; on the tetrahedral 3-colex $\mathcal{C}_3(\ell)$ we obtain two simple-cubic and four diamond ideals directly.
- **Coane, Gu, Kubica**, *Fault Tolerant Quantum Phases of Matter* ([arXiv:2609.39879](https://arxiv.org/abs/2609.39879), Sep 2026): studies active fault-tolerant phases via shallow channel circuits with measurements, not the $H_{\mathrm{GCC}}$ energy barrier.
- **Douglas and Mghirbi**, *The energy-barrier scale limits passive quantum memory for every local Hamiltonian* ([arXiv:2612.34269](https://arxiv.org/abs/2612.34269), Dec 2026): proves an upper bound $\log T \le C L^{D-2}$ (up to $\operatorname{polylog} L$, i.e., $O(L)$ in $D=3$) for any bounded finite-range Hamiltonian, which does not separate $O(1)$ from $\Theta(L)$ for $H_{\mathrm{GCC}}$.

---

## 2. Theorem 1: Exact Six-Ideal Cubic/Diamond 3D $\mathbb{Z}_2$ LGT Decomposition

**Lattice family $\mathcal{C}_3(\ell)$.** In `submission/PC-010679/gcc_analysis.py`, we construct the tetrahedral 3-colex family $\mathcal{C}_3(\ell)$ ($\ell = 1, 2, \dots$; linear size $L = 2\ell + 1$) as the intersection of the bitruncated cubic honeycomb (BCC truncated octahedra with 24 vertex offsets given by permutations of $(\pm 2, \pm 1, 0)$) with four half-spaces along normals $(1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1)$, using plane offsets `tet_M(ell-1)` starting from $(8,4,2,6)$ and incrementing indices $[2,1,3,0]$ cyclically by $+8$, with vertex shift $3$. Table 1 lists exact counts verified for $\ell = 1,\dots,5$.

| $\ell$ | $L = 2\ell+1$ | $n$ | #cells | #faces | Faces per ideal (cub / dia) | $|R_k|$ | $|E_{ab}|$ | Cell weights |
|---:|---:|---:|---:|---:|---:|---:|---:|:---|
| 1 | 3 | 15 | 4 | 18 | 3 / 3 | 7 | 3 | $\{8: 4\}$ |
| 2 | 5 | 65 | 16 | 80 | 14 / 13 | 19 | 5 | $\{8: 8,\, 12: 4,\, 18: 4\}$ |
| 3 | 7 | 175 | 40 | 214 | 39 / 34 | 37 | 7 | $\{8: 12,\, 12: 12,\, 18: 12,\, 24: 4\}$ |
| 4 | 9 | 369 | 80 | 448 | 84 / 70 | 61 | 9 | $\{8: 16,\, 12: 24,\, 18: 24,\, 24: 16\}$ |
| 5 | 11 | 671 | 140 | 810 | 155 / 125 | 91 | 11 | $\{8: 20,\, 12: 40,\, 18: 40,\, 24: 40\}$ |

These match the closed forms verified across $\ell = 1,\dots,5$:
$$n = 4\ell^3 + 6\ell^2 + 4\ell + 1, \quad \#\text{cells} = 4\binom{\ell+2}{3}, \quad |R_k| = 3\ell^2 + 3\ell + 1, \quad |E_{ab}| = L,$$
$$\#\text{faces}_{\mathrm{cub}} = \ell^3 + \ell^2 + \ell, \quad \#\text{faces}_{\mathrm{dia}} = \frac{4\ell^3 + 9\ell^2 + 5\ell}{6}, \quad \#\text{faces} = 2\,\#\text{faces}_{\mathrm{cub}} + 4\,\#\text{faces}_{\mathrm{dia}}.$$

**Theorem 1 (Exact 6-ideal LGT mapping and ground-sector proof).** Let $\mathcal{P}$ be the six 2-element subsets (color pairs) of $\{0,1,2,3\}$. For each ordered complementary pair $(c_A, c_B)$ with $c_A \sqcup c_B = \{0,1,2,3\}$, define
$$H^{(c_A, c_B)} = -\sum_{p \in c_A} A_p - \sum_{f \in c_B} B_f.$$
Then on any tetrahedral 3-colex (and specifically on $\mathcal{C}_3(\ell)$ for all $\ell \ge 1$):

1. **Commuting decomposition:** $H_{\mathrm{GCC}} = \sum_{(c_A, c_B)} H^{(c_A, c_B)}$ with $[H^{(c_A, c_B)}, H^{(c'_A, c'_B)}] = 0$ for all pairs.
2. **Pairwise vertex-disjointness:** For any fixed color pair $c_B = \{c, d\}$, every vertex $v$ belongs to **at most one** face $f \in c_B$ (zero if $v \in E_{ab} = R_a \cap R_b$ where $\{a,b\} = c_A$, and one otherwise). Hence $\{B_f : f \in c_B\}$ are pairwise vertex-disjoint (linearly independent over $\mathbb{F}_2$), and symmetrically $\{A_p : p \in c_A\}$ are pairwise vertex-disjoint.
3. **3D $\mathbb{Z}_2$ LGT representation & Gauss laws:** Define the graph $G_{c_A}$ whose vertices are cells of color in $c_A$ (plus boundary facet nodes $R_a, R_b$) and whose edges are faces $f \in c_B$ (each connecting the two cells/facets of colors in $c_A$ that share $f$). Placing an unconstrained qubit $\tau_f$ on each edge $f \in c_B$ and identifying $B_f \mapsto \tau_f^x$ and $A_p \mapsto s_p \prod_{f \in S(p)} \tau_f^z$ (where $S(p) = \{f \in c_B : |p \cap f| \text{ odd}\}$ and $s_p \in \{\pm 1\}$ encodes the eigenvalues $s_A(c) \in \{\pm 1\}$ of $A_c$ for $c \in c_B$ via $\prod_{p \subset c} s_p = s_A(c)$) reproduces the exact operator algebra of $H^{(c_A, c_B)}$ in any physical stabilizer sector $(s_A, s_B)$ (with $B_c = \prod_{f \in c_B, f \subset c} \tau_f^x = s_B(c)$ for $c \in c_A$). This is the **3D transverse-field $\mathbb{Z}_2$ lattice gauge theory** at the equal-coupling point $g = h = 1$:
   $$H_{\mathrm{free}}^{(c_A, c_B)} = -\sum_{p \in c_A} \prod_{f \in S(p)} \tau_f^z - \sum_{f \in c_B} \tau_f^x.$$
   - For $(01, 23)$ and $(23, 01)$ (2 ideals): **simple-cubic** LGT (bulk cell coordination $6$, all bulk plaquettes are squares with $|S(p)| = 4$; verified for $\ell = 3,4,5$).
   - For $(02, 13), (13, 02), (03, 12), (12, 03)$ (4 ideals): **diamond-lattice** LGT (bulk cell coordination $4$, all bulk plaquettes are hexagons with $|S(p)| = 6$; verified for $\ell = 3,4,5$).
   - **Bulk Gauss law** (for every cell $c$ with color in $c_A$): $\prod_{f \in c_B,\, f \subset c} B_f = B_c$.
   - **Boundary Gauss law** (for each facet $R_k$, $k \in c_A = \{a,b\}$): $\prod_{f \in c_B,\, f \subset R_k} B_f = Z_L|_{R_k}\, B_{E_{ab}}$, where $B_{E_{ab}} = \prod_{v \in E_{ab}} Z_v$ is the 1D dressed logical $Z$ string along the edge $E_{ab} = R_a \cap R_b$. Multiplying over all cells of color in $c_A$ and both facets gives $\big(\prod_{\mathrm{col}(c) \in c_A} B_c\big) Z_L|_{R_a} Z_L|_{R_b} = I$ (verified for $\ell = 1,\dots,5$).
4. **Unique ground sector ($A_c = B_c = +1$):** In the $\tau^z$ basis, $-H_{\mathrm{free}}^{(c_A, c_B)} = \sum_p \prod_{f \in S(p)} \tau_f^z + \sum_f \tau_f^x$ has non-negative off-diagonal entries $+1$ connecting every single-bit flip on $\{0,1\}^{|c_B|}$, so it is irreducible (after shifting by $+|c_A|I$, entrywise non-negative). By the Perron–Frobenius theorem, $H_{\mathrm{free}}^{(c_A, c_B)}$ has a unique ground state $|\psi_0\rangle$ with strictly positive amplitudes in the $\tau^z$ basis. Each $B_c = \prod_{f \subset c} \tau_f^x$ is a permutation matrix commuting with $H_{\mathrm{free}}^{(c_A, c_B)}$, so $B_c|\psi_0\rangle$ is also strictly positive and degenerate with $|\psi_0\rangle$, forcing $B_c |\psi_0\rangle = +|\psi_0\rangle$ for all $c \in c_A$. For any physical sector $(s_A, s_B)$ (note every linear relation $\prod_{p \in T} A_p = I$ in the representation satisfies $S(T) = \emptyset$, and on a tetrahedral 3-colex these relations are generated solely by the cell stabilizers $A_c$, $c \in c_B$ — verified independently for $\ell = 1,\dots,4$ — so there exists $s_p \in \{\pm 1\}$ reproducing every consistent assignment $s_A$ over $\mathbb{F}_2$), let $|\phi\rangle$ be a unit eigenstate in the $\tau^x$ basis (where $B_f$ and $B_c$ are diagonal and $A_p$ are off-diagonal with entries $s_p$). Replacing amplitudes by their absolute values preserves membership in the $s_B$ eigenspace and gives
   $$\langle \phi | (-H^{(c_A, c_B)}(s_A, s_B)) | \phi \rangle \le \langle |\phi| | (-H_{\mathrm{free}}^{(c_A, c_B)}) | |\phi| \rangle \le \lambda_1(-H_{\mathrm{free}}^{(c_A, c_B)}),$$
   with **strict** inequality whenever any $s_B(c) = -1$ (since $|\,|\phi|\,\rangle \perp |\psi_0\rangle$). Swapping the roles of $c_A$ and $c_B$ (working in the dual $|c_A|$-qubit representation, which shares the same $\lambda_1$ on $s_A = s_B = +1$) proves strict inequality whenever any $s_A(c) = -1$. Thus every ground state of $H_{\mathrm{GCC}}$ lies in $A_c = B_c = +1$.
5. **Exact self-duality:** Each pair $(c_A, c_B)$ satisfies $|c_A| = |c_B|$, identical face-size distributions, and identical anticommutation degree histograms (verified independently for $\ell = 1,\dots,5$; `gcc_analysis.py` records the counts and checks $m_A = m_B$ numerically), so the ground states of $H^{(c_A, c_B)}$ and $H^{(c_B, c_A)}$ are related by exact electric–magnetic duality ($A_p \leftrightarrow B_f$).

*Proof sketch of (1)–(2).* Two distinct color pairs $c_1, c_2 \in \mathcal{P}$ share exactly one color, so their faces intersect in an even number of vertices (in a 3-colex, every 2-face is a closed polygon separating two colors, and the intersection of two faces of color pairs $\{x,y\}$ and $\{x,z\}$ is either empty or an edge shared by the two colors $\{y,z\}$ of length 2). Hence $[A_p, B_f] = 0$ unless $c(p) \sqcup c(f) = \{0,1,2,3\}$, proving (1). At any bulk vertex $v$, the 4 incident cells carry all 4 distinct colors, so each of the $\binom{4}{2} = 6$ color pairs labels a unique face incident to $v$. At a boundary facet vertex $v \in R_a \setminus \bigcup_{b \ne a} R_b$, $R_a$ replaces the missing $a$-colored cell, giving the same count (1 face per color pair). At an edge vertex $v \in E_{ab} = R_a \cap R_b$, the two facets $R_a, R_b$ share the edge and the remaining two colors $\{c,d\} = c_B$ are carried by two bulk cells (or, at the two corner endpoints of $E_{ab}$, one bulk cell and one facet $R_c$ or $R_d$), so the unique face of color pair $c_A = \{a,b\}$ meets $v$ while *no* face of color pair $c_B$ contains $v$ (and the two colors $\{a,b\}$ contribute $0$ faces of $c_B$). This proves (2). $\square$

*Note on inter-ideal coupling.* On the exact stabilizer-fixed code space ($A_c = B_c = +1$), the six ideals tensor-product decouple: for $n = 15, 65, 175$, exact symplectic reduction in `gcc_analysis.py` gives $\sum_i r_i = 6, 32, 94 = n - 1 - 2(\#\text{cells})$. However, **cell-stabilizer excitations** ($A_c = -1$ or $B_c = -1$) couple the three ideals sharing $\mathrm{col}(c)$ in $c_A$ (or $c_B$): a single-qubit $X_v$ flips all incident $B_c$, creating defects simultaneously in multiple ideals.

---

## 3. Theorem 2 & Corollary 2a: Unconditional Local Expectation and $E_{ab}$ Pauli Lower Bound

**Theorem 2 (Exact local expectation lower bound, all $L$).** Let $|\psi_0\rangle$ be any ground state of $H_{\mathrm{GCC}}$, and let $f_0$ be any face of color pair $c_B$ (or $c_A$). Let $m = m(f_0) = \#\{p \in c_A : |p \cap f_0| \text{ odd}\}$ (note $m \le |f_0| \le 6$ on $\mathcal{C}_3(\ell)$). Then
$$\langle \psi_0 | B_{f_0} | \psi_0 \rangle \ge \frac{\sqrt{m^2 + 4} - m}{2},$$
and the identical bound holds for $\langle \psi_0 | A_{f_0} | \psi_0 \rangle$. In particular:
- $m = 3$: $\ge (\sqrt{13}-3)/2 \approx 0.302776$,
- $m = 4$: $\ge (\sqrt{20}-4)/2 \approx 0.236068$,
- $m \le 6$ (all faces): $\ge (\sqrt{40}-6)/2 \approx 0.162278$.

*Proof.* By Theorem 1, the restriction of any ground state $|\psi_0\rangle$ of $H_{\mathrm{GCC}}$ to the ideal $(c_A, c_B)$ yields the unique strictly positive Perron–Frobenius ground state of $H_{\mathrm{free}}^{(c_A, c_B)}$ in the $\tau^z$ basis (the logical degree of freedom commutes with all $A_p, B_f$, and all ground states satisfy $A_c = B_c = +1$). Separate the qubit $\tau_{f_0}$:
$$H_{\mathrm{free}} = H_0 - \tau_{f_0}^x - \tau_{f_0}^z Q_{f_0},$$
where $H_0 = -\sum_{f \ne f_0} \tau_f^x - \sum_{p : f_0 \notin S(p)} \prod_{f \in S(p)} \tau_f^z$ and $Q_{f_0} = \sum_{p : f_0 \in S(p)} \prod_{f \in S(p)\setminus\{f_0\}} \tau_f^z$ is diagonal in the $\tau^z_{\mathrm{rest}}$ basis with eigenvalues $q_x \in [-m, m]$.

Write $|\psi_0\rangle = \sum_x |x\rangle (u_x |0\rangle + v_x |1\rangle)$ with $u_x, v_x > 0$ and $\sum_x (u_x^2 + v_x^2) = 1$. For $\lambda \in [0, 1]$, define the normalized trial family
$$|\psi(\lambda)\rangle = \sum_x |x\rangle \bigl(u_x(\lambda)|0\rangle + v_x(\lambda)|1\rangle\bigr), \quad u_x(\lambda) = \sqrt{(1-\lambda)u_x^2 + \lambda v_x^2},\quad v_x(\lambda) = \sqrt{\lambda u_x^2 + (1-\lambda)v_x^2}.$$
Note that $u_x(\lambda)^2 + v_x(\lambda)^2 = u_x^2 + v_x^2$ is independent of $\lambda$, while $u_x'(0) = (v_x^2 - u_x^2)/(2u_x)$ and $v_x'(0) = (u_x^2 - v_x^2)/(2v_x)$. Evaluate $\frac{d}{d\lambda}\langle \psi(\lambda)| H_{\mathrm{free}} |\psi(\lambda)\rangle\big|_{\lambda=0^+}$ term by term:

1. *Diagonal part of $H_0$:* depends only on $u_x(\lambda)^2 + v_x(\lambda)^2$, so its derivative is $0$.
2. *Off-diagonal part of $H_0$:* each unordered pair $\{x, y\}$ connected by flipping some $f \ne f_0$ contributes $-(u_x(\lambda)u_y(\lambda) + v_x(\lambda)v_y(\lambda))$. Writing $r_x = v_x/u_x > 0$, $r_y = v_y/u_y > 0$, its derivative at $\lambda = 0$ is
   $$-\frac{u_x u_y}{2}\bigl[(r_x^2 - 1)(1 - r_y/r_x) + (r_y^2 - 1)(1 - r_x/r_y)\bigr] = -\frac{u_x u_y}{2}(r_x - r_y)^2 \frac{r_x r_y + 1}{r_x r_y} \le 0.$$
3. *Interaction $-\tau_{f_0}^z Q_{f_0}$:* equals $-(1 - 2\lambda)\sum_x q_x(u_x^2 - v_x^2)$, whose derivative is
   $$2\sum_x q_x (u_x^2 - v_x^2) \le 2\sum_x |q_x|(u_x^2 + v_x^2) \le 2m.$$
4. *Transverse field $-\tau_{f_0}^x$:* equals $-2\sum_x u_x(\lambda)v_x(\lambda)$, whose derivative at $\lambda = 0$ is
   $$-\sum_x \frac{(u_x^2 - v_x^2)^2}{u_x v_x} = -2\sum_x a_x \frac{1 - t_x^2}{t_x} = -2\sum_x a_x g(t_x),$$
   where $a_x = u_x^2 + v_x^2$ ($\sum_x a_x = 1$), $t_x = 2u_x v_x / a_x \in (0, 1]$, and $g(t) = t^{-1} - t$. Since $g''(t) = 2t^{-3} > 0$ on $(0, 1]$, Jensen's inequality yields $\sum_x a_x g(t_x) \ge g(\mu)$, where $\mu = \sum_x a_x t_x = \sum_x 2u_x v_x = \langle \psi_0 | \tau_{f_0}^x | \psi_0 \rangle = \langle \psi_0 | B_{f_0} | \psi_0 \rangle$.

By optimality of $|\psi_0\rangle$, the total derivative at $\lambda = 0^+$ is non-negative:
$$0 \le 2m - 2(\mu^{-1} - \mu) \implies \mu^2 + m\mu - 1 \ge 0 \implies \mu \ge \frac{\sqrt{m^2 + 4} - m}{2}.$$
*Sharpening (tight for an isolated qubit in field $m$).* Keeping $|u_x^2 - v_x^2| = a_x\sqrt{1 - t_x^2}$ in step 3 and applying Jensen's inequality to the concave function $h(t) = \sqrt{1 - t^2}$ on $[0, 1]$ improves $2m$ to $2m\sqrt{1 - \mu^2}$:
$$0 \le 2m\sqrt{1 - \mu^2} - 2\frac{1 - \mu^2}{\mu} = 2\sqrt{1 - \mu^2}\left(m - \frac{\sqrt{1 - \mu^2}}{\mu}\right) \implies \mu \ge \frac{1}{\sqrt{m^2 + 1}}$$
(the case $\mu = 1$ holds trivially; for $\mu \in (0, 1)$, divide by $2\sqrt{1-\mu^2} > 0$), giving $\ge 1/\sqrt{10} \approx 0.316228$ ($m=3$), $\ge 1/\sqrt{17} \approx 0.242536$ ($m=4$), and $\ge 1/\sqrt{37} \approx 0.164399$ ($m \le 6$). Swapping $c_A$ and $c_B$ proves the same bound for $\langle \psi_0 | A_{f_0} | \psi_0 \rangle$. (In `gcc_data.json`, `min_jensen_margin` is evaluated against $(\sqrt{m^2+4}-m)/2$, which lies at most $0.08907$ below $1/\sqrt{m^2+1}$ for all integer $m \ge 0$, and at most $0.01345$ below for $m \ge 3$ — far smaller than the observed margins $\ge 0.1746$.) $\square$

**Corollary 2a (Unconditional $\Omega(L)$ lower bound for Pauli realizations of $X_{E_{ab}}$ / $Z_{E_{ab}}$).** Let $X_{E_{ab}} = \prod_{v \in E_{ab}} X_v$ be the length-$L$ 1D dressed logical $X$ string along any of the six edges $E_{ab} = R_a \cap R_b$ (and symmetrically for $Z_{E_{ab}}$). On $\mathcal{C}_3(\ell)$, every $X_{E_{ab}}$ commutes with all cell stabilizers, anticommutes with all four bare logical operators $Z_L|_{R_k}$, anticommutes with exactly $L$ faces of color pair $(a,b)$ (each a weight-4 face with $|f \cap E_{ab}| = 1$ and $m(f) = 3$ in the ideal $((a,b), c_B)$ — including the four diamond-pair edges, verified independently for $\ell = 1,\dots,5$ and in `gcc_analysis.py` for $E_{01}$), and anticommutes with **zero** faces of the other five color pairs. Therefore, starting from any ground state $|\psi_0\rangle$ of $H_{\mathrm{GCC}}$, any sequence of single-qubit Pauli gates whose net Pauli operator equals $X_{E_{ab}}$ produces the final state $X_{E_{ab}}|\psi_0\rangle$ with excess energy
$$\Delta E_{\mathrm{final}} = \langle \psi_0 | X_{E_{ab}} H_{\mathrm{GCC}} X_{E_{ab}} | \psi_0 \rangle - E_0 = 2\sum_{f \in F_{ab}(E_{ab})} \langle \psi_0 | B_f | \psi_0 \rangle \ge \frac{2L}{\sqrt{10}} \approx 0.632456\,L$$
(and $\ge (\sqrt{13}-3)L \approx 0.605551\,L$ from the looser form recorded in `gcc_data.json`). For $L = 3, 5, 7, 9, 11$, $2L/\sqrt{10} = 1.8974,\, 3.1623,\, 4.4272,\, 5.6921,\, 6.9570$ (looser form: $1.8167,\, 3.0278,\, 4.2389,\, 5.4500,\, 6.6611$).

*Scope caveat on Corollary 2a.* This lower bound applies specifically to a Pauli trajectory whose **actual final operator** is $X_{E_{ab}}$ (or $Z_{E_{ab}}$). It does **not** by itself bound (a) Pauli trajectories ending at a different logical representative $X_L g_X$ (such as bare $X_L$, see Sec. 6), nor (b) non-Pauli local unitary/channel trajectories, which can relax the gauge subsystem into a lower-energy state inside the $A_c = B_c = +1$ sector (since $X_L$ commutes with $H_{\mathrm{GCC}}$).

---

## 4. Exact Diagonalization on $n = 15, 65, 175$ ($L = 3, 5, 7$)

All numbers below come directly from `submission/PC-010679/gcc_data.json` generated by `gcc_analysis.py`. Following Burton ([arXiv:1801.03243](https://arxiv.org/abs/1801.03243)), $\lambda_1 = -E_0$ denotes the largest eigenvalue of $-H_{\mathrm{GCC}} = \sum_f (A_f + B_f)$.

### 4.1 Ground-state spectra, self-duality, bimodal fluctuations, and single-cell gaps

| $n$ ($L$) | $\sum r_i$ | $\lambda_1$ (Burton) | $\mathrm{gap}(H_{00})$ | $\mathrm{gap}_{\mathrm{stab}}$ | Cubic $r$ / $E_0$ / $m_A=m_B$ / $P(\text{all } +)$ / var ratio | Diamond $r$ / $E_0$ / $m_A=m_B$ / $P(\text{all } +)$ / var ratio | Min Jensen margin (cub / dia) |
|---:|---:|---:|---:|---:|:---|:---|---:|
| 15 (3) | 6 | 25.455844 (25.455844) | 8.485281 | 3.241089 | 1 / 4.242641 / 0.707107 / 0.8536 / 1.0000 | 1 / 4.242641 / 0.707107 / 0.8536 / 1.0000 | 0.404331 / 0.404331 |
| 65 (5) | 32 | 104.076026 (104.076026) | 5.061929 | 1.693543 | 6 / 18.052875 / 0.644746 / 0.4443 / 2.1095 | 5 / 16.992569 / 0.653560 / 0.5011 / 1.7706 | 0.257755 / 0.275316 |
| 175 (7) | 94 | 267.197577 (267.197576) | 2.946931 | 1.049389 | 19 / 48.219094 / 0.618194 / 0.1101 / 2.8036 | 14 / 42.689847 / 0.627792 / 0.1716 / 2.2388 | 0.174589 / 0.176935 |

Single-cell stabilizer excitation eigenvalues $\lambda_1$ (all matching [arXiv:1801.03243](https://arxiv.org/abs/1801.03243) to $10^{-6}$):
- $n=15$: $w=8$: `22.214755`.
- $n=65$: $w=8$: `100.429340, 100.585413`; $w=12$: `101.602340`; $w=18$: `102.382483`.
- $n=175$: $w=8$: `263.171190, 263.324858, 263.340832`; $w=12$: `264.269636, 264.617135, 264.745549`; $w=18$: `264.843630, 265.413935, 265.754773`; $w=24$: `266.148188`.

Three physical signatures stand out already by $L = 7$:
1. The finite-size ideal gap $\mathrm{gap}(H_{00})$ closes rapidly ($8.49 \to 5.06 \to 2.95$ in cubic; $8.49 \to 5.62 \to 4.25$ in diamond), as expected for a first-order coexistence cat state between confined and deconfined sectors.
2. The variance ratio $\operatorname{Var}(\sum_{\text{bulk sq}} B_f) / \sum_{\text{bulk sq}} \operatorname{Var}(B_f)$ grows steadily ($1.00 \to 2.11 \to 2.80$ cubic; $1.00 \to 1.77 \to 2.24$ diamond), directly signaling emerging positive macroscopic correlations (bimodality).
3. Exact self-duality holds numerically: $m_A = m_B$ to $< 10^{-14}$ in every ideal. Theorem 2 holds with positive minimum margin on every single face of $n = 15, 65, 175$.

### 4.2 Sequential $X_{E_{01}}$ Pauli energy vs static sector excess energy

| $n$ ($L$) | Jensen LB (Cor. 2a) | Final Pauli $\Delta E$ | Max Pauli $\Delta E$ | Max static sector $\Delta E_{\mathrm{sector}}$ | Midpoint cell $\Delta E_{\mathrm{sector}}$ |
|---:|---:|---:|---:|---:|---:|
| 15 (3) | 1.8167 | 4.2426 | 5.6569 | 3.2411 ($w=8$) | 3.2411 ($k=2, w=8$) |
| 65 (5) | 3.0278 | 7.7211 | 9.2635 | 3.6467 ($w=8$) | 2.4737 ($k=3, w=12$) |
| 175 (7) | 4.2389 | 11.3060 | 12.8940 | 3.8727 ($w=8$) | 2.9279 ($k=4, w=12$); 2.4520 ($k=2,5, w=12$) |

At every intermediate step $k = 1,\dots,L-1$ of building $X_{E_{01}}$ along the edge, exactly **one** cell stabilizer (alternating color 2 and color 3 along $E_{01}$) is violated. The **Pauli** energy grows linearly with $L$ (consistent with Corollary 2a), while the **static ground energy of that violated-cell sector** $\Delta E_{\mathrm{sector}}$ stays around $2.4\text{--}3.9$ (and $1.0494$ for a bulk $w=24$ cell at $n=175$).

### 4.3 Mechanism of bounded $\Delta E_{\mathrm{sector}}$: single-defect polarization ($n = 175$)

| Ideal | Flipped cells | $\Delta E_{\mathrm{ideal}}$ | Gap | $m_A$ | $m_B$ | $P(\text{all } B_f = +1)$ |
|:---|:---|---:|---:|---:|---:|---:|
| Diamond `(02,13)` ($r=14$) | `none` | 0.0000 | 4.2471 | 0.6278 | 0.6278 | 0.1716 |
| Diamond `(02,13)` | `c23_w24` | 0.3602 | 4.6312 | 0.6828 | 0.5621 | 0.0000 |
| Diamond `(02,13)` | `c9_w18` | 0.6125 | 4.5873 | 0.7051 | 0.5325 | 0.0000 |
| Diamond `(02,13)` | `c7_w8` | 0.8950 | 4.2742 | 0.6744 | 0.5548 | 0.0000 |
| Diamond `(02,13)` | `c23+c9` | 0.8230 | 4.8828 | 0.7317 | 0.4997 | 0.0000 |
| Diamond `(02,13)` | `c23+c7` | 1.2151 | 4.6761 | 0.7233 | 0.4966 | 0.0000 |
| Diamond `(02,13)` | `4_cells` | 2.0532 | 4.3569 | 0.8165 | 0.3787 | 0.0000 |
| Cubic `(23,01)` ($r=19$) | `none` | 0.0000 | 2.9469 | 0.6182 | 0.6182 | 0.1101 |
| Cubic `(23,01)` | `c14_w24` | 0.4293 | 3.1258 | 0.6948 | 0.5306 | 0.0000 |
| Cubic `(23,01)` | `c15_w18` | 0.4937 | 2.9524 | 0.6830 | 0.5407 | 0.0000 |
| Cubic `(23,01)` | `c1_w12` | 1.2996 | 2.8713 | 0.7433 | 0.4597 | 0.0000 |
| Cubic `(23,01)` | `c0_w8` | 1.2646 | 2.8021 | 0.6701 | 0.5339 | 0.0000 |
| Cubic `(23,01)` | `c14+c16` | 0.7268 | 3.2454 | 0.7229 | 0.4949 | 0.0000 |

This resolves an apparent paradox: $\Delta E_{\mathrm{sector}} = O(1)$ does **not** mean a local path has $O(1)$ barrier! Introducing even a single static $B_c = -1$ defect immediately polarizes the entire symmetric $g = h = 1$ ground state out of the confined branch into the deconfined branch ($m_A$ jumps up, $m_B$ drops down, and $P(\text{all } B_f = +1)$ collapses to $0$). Note that globally polarizing the entire bulk via bounded-range local unitaries requires transforming one macroscopic bulk phase into the other across a domain wall (see Sec. 6).

---

## 5. 4D Classical $\mathbb{Z}_2$ LGT Monte Carlo (Bulk Ideals at $g = h = 1$)

To probe the thermodynamic limit ($L \to \infty$) of both bulk ideal types — simple-cubic and diamond — we map $Z = \operatorname{Tr} e^{-\beta H_{\mathrm{free}}}$ via Suzuki–Trotter discretization ($L_t = \beta / \Delta\tau$) to the 4D classical $\mathbb{Z}_2$ LGT with action $S = -\beta_s \sum_{\text{space } p} U_p - \beta_t \sum_{\text{time } p} U_p$, where $\beta_s = h\Delta\tau$ and $e^{-2\beta_t} = \tanh(g\Delta\tau)$ (here $g = h = 1$). Differentiating $\ln Z$ with respect to $g\Delta\tau$ yields the exact identity (up to $O(\Delta\tau^2)$ Trotter error relative to continuous time):
$$\langle \tau^x \rangle = \cosh(2\beta_t) - \sinh(2\beta_t)\langle P_t \rangle.$$
All simulations are produced by `submission/PC-010679/run_mc.py` driving `lgt4d.c` and `diamond_lgt4d.c` (periodic boundary conditions, single-link Metropolis updates, 1/3 burn-in sweeps, measurements every 2 sweeps), saved verbatim in `submission/PC-010679/mc_data.json`.

### 5.1 Sanity checks

- Exact $h = 0$ limit ($L=2, \beta=3.6$, exact $\langle P_s\rangle = 0, \langle \tau^x\rangle = 1$): $\Delta\tau = 0.15$ gives $\langle P_s\rangle = -0.0004$ ($\mathrm{std}=0.0565$), $\langle \tau^x\rangle = 1.0020$; $\Delta\tau = 0.10$ gives $\langle P_s\rangle = 0.0005$ ($\mathrm{std}=0.0561$), $\langle \tau^x\rangle = 1.0041$. (Small overshoot above 1 reflects $\sinh(2\beta_t) \approx 3.3\text{--}5.0$ amplifying tiny MC variance in $\langle P_t\rangle$.)
- Kramers–Wannier comparison ($L=4, L_t=18, \Delta\tau=0.10$): $g=0.5$ gives $\langle P_s\rangle = 0.9687, \langle \tau^x\rangle = 0.1348, PP(r_2) = 0.9988$; $g=2.0$ gives $\langle P_s\rangle = 0.1524, \langle \tau^x\rangle = 0.9728, PP(r_2) = -0.0034$. (The small $0.018$ offset between $0.1348$ and $0.1524$ occurs because fixed $\Delta\tau = 0.10$ at $g=0.5$ vs $g=2.0$ is only the Hamiltonian-limit dual, not the exact finite-$\Delta\tau$ 4D dual $(\beta_s=0.10, \beta_t(0.20)) \leftrightarrow (\beta_s=0.20, \beta_t(0.10))$. The independent audit `#66` verified the exact finite-$\Delta\tau$ 4D dual to $\le 0.0015$ on cubic $L=4, L_t=18$, plus exact diamond $h=0$ and 4D duality checks.)

### 5.2 Simple-cubic ideal

**Isotropic self-dual point** ($\beta^* = \frac{1}{2}\ln(1+\sqrt{2}) = 0.440687$, 1200 sweeps):
- $L = L_t = 4$: cold $\langle P_s\rangle = 0.5022$ ($\mathrm{std}=0.0493$, $PP(r_2)=0.0196$), hot $\langle P_s\rangle = 0.6058$ ($\mathrm{std}=0.1781$, $PP(r_2)=0.2058$) — finite-size tunneling between phases.
- $L = L_t = 6$: cold $\langle P_s\rangle = 0.9147$ ($PP(r_3)=0.7247$) vs hot $\langle P_s\rangle = 0.4984$ ($PP(r_3)=0.0003$).
- $L = L_t = 8$: cold $\langle P_s\rangle = 0.9159$ ($PP(r_4)=0.6567$) vs hot $\langle P_s\rangle = 0.5003$ ($PP(r_4)=-0.0014$).

**Hamiltonian-limit $\Delta\tau$ convergence** ($g=h=1$, $L=6$, $\beta=1.8$, 2000 sweeps):

| $\Delta\tau$ | $L_t$ | Init | $\langle P_s\rangle$ (std) | $\langle \tau^x\rangle$ | $PP(r_1)$ | $PP(r_2)$ | $PP(r_3)$ |
|---:|---:|:---|:---|---:|---:|---:|---:|
| 0.30 | 6 | cold | 0.8765 (0.0224) | 0.4016 | 0.8928 | 0.8879 | 0.8880 |
| 0.30 | 6 | hot | 0.4030 (0.0259) | 0.8747 | 0.0828 | 0.0098 | 0.0029 |
| 0.20 | 9 | cold | 0.8495 (0.0238) | 0.3544 | 0.9116 | 0.9070 | 0.9068 |
| 0.20 | 9 | hot | 0.3498 (0.0222) | 0.8513 | 0.0852 | 0.0113 | 0.0076 |
| 0.15 | 12 | cold | 0.8403 (0.0235) | 0.3341 | 0.9238 | 0.9197 | 0.9192 |
| 0.15 | 12 | hot | 0.3336 (0.0237) | 0.8437 | 0.0863 | 0.0071 | 0.0008 |
| 0.10 | 18 | cold | 0.8296 (0.0244) | 0.3247 | 0.9164 | 0.9129 | 0.9129 |
| 0.10 | 18 | hot | 0.3295 (0.0261) | 0.8233 | 0.1044 | 0.0167 | 0.0138 |

At $\Delta\tau = 0.10$, self-duality holds closely ($\langle P_s\rangle_{\mathrm{cold}} = 0.8296 \approx \langle \tau^x\rangle_{\mathrm{hot}} = 0.8233$, $\langle \tau^x\rangle_{\mathrm{cold}} = 0.3247 \approx \langle P_s\rangle_{\mathrm{hot}} = 0.3295$), giving a persistent first-order jump $\Delta m \approx 0.500$.

**Size convergence** ($\Delta\tau=0.15$, $L_t=16$, $\beta=2.4$, 1500 sweeps):
- $L=4$: cold $\langle P_s\rangle = 0.8429$ ($PP(r_2)=0.8959$); hot **tunneled** to cold ($\langle P_s\rangle = 0.8186$, $\mathrm{std}=0.0781$, $PP(r_2)=0.8361$).
- $L=6$: cold $\langle P_s\rangle = 0.8369$ ($PP(r_3)=0.8765$) vs hot $\langle P_s\rangle = 0.3312$ ($PP(r_2)=0.0016, PP(r_3)=-0.0041$).
- $L=8$: cold $\langle P_s\rangle = 0.8392$ ($PP(r_4)=0.8867$) vs hot $\langle P_s\rangle = 0.3356$ ($PP(r_2)=0.0012, PP(r_4)=-0.0033$).

**Confined-phase Polyakov loop decay** ($L=8$, $\Delta\tau=0.15$, hot start, 2500 sweeps):
- $L_t = 8$ ($\beta = 1.2$): **partially tunneled** ($\langle P_s\rangle = 0.4683$, $\mathrm{std}=0.0727$, $PP = [0.4986, 0.4126, 0.3909, 0.3857]$).
- $L_t = 10$ ($\beta = 1.5$): $\langle P_s\rangle = 0.3397$ ($\mathrm{std}=0.0193$), $PP = [0.1456, 0.0327, 0.0100, 0.0043]$ $\Rightarrow -\ln(PP(r_2)/PP(r_1))/\beta \approx 1.00$.
- $L_t = 12$ ($\beta = 1.8$): $\langle P_s\rangle = 0.3343$ ($\mathrm{std}=0.0148$), $PP = [0.0889, 0.0101, 0.0047, 0.0013]$ $\Rightarrow -\ln(PP(r_2)/PP(r_1))/\beta \approx 1.21$.

Because $PP(r_3), PP(r_4)$ are small and noisy without jackknife error bars at 2500 sweeps in `mc_data.json`, we treat $\sigma_e \sim 1.0\text{--}1.2$ from `mc_data.json` as semi-quantitative. In the independent audit `#66` (8000 sweeps, jackknife errors, `L=8, dt=0.15, hot=1`), $L_t = 10, 12, 16$ gave converged $\langle P_s\rangle = 0.3367\pm 0.0010,\, 0.3359\pm 0.0008,\, 0.3360\pm 0.0009$ with $\sigma_{12} = -\ln(PP(r_2)/PP(r_1))/\beta = 1.081\pm 0.032,\, 1.117\pm 0.029,\, 1.043\pm 0.069$ (and `L=6, dt=0.10, 6k` sweeps confirmed $PP(r_3) = -0.0012\pm 0.0036$ with $\Delta m = 0.510$, showing the `0.0138` value above was 2k-sweep noise). Section 5.4 reports our own blocked-error-bar $\beta$-scaling and flux-tube imaging.

### 5.3 Diamond-lattice ideal

The diamond lattice in `diamond_lgt4d.c` implements the exact periodic bulk geometry of ideal `(02, 13)` ($K=2$: 128 spatial edges, 128 hexagonal plaquettes; $K=3$: 432 spatial edges, 432 hexagonal plaquettes; coordination 4, 6 plaquettes/edge; 1600 sweeps).

**$\Delta\tau$ convergence** ($K=2$, $\beta=1.8$):

| $\Delta\tau$ | $L_t$ | Init | $\langle P_s\rangle$ (std) | $\langle \tau^x\rangle$ | $PP_{\mathrm{nn}}$ | $PP_{\mathrm{far}}$ |
|---:|---:|:---|:---|---:|---:|---:|
| 0.20 | 9 | cold | 0.8985 (0.0448) | 0.3094 | 0.8044 | 0.7770 |
| 0.20 | 9 | hot | 0.3096 (0.0570) | 0.8956 | 0.0505 | 0.0009 |
| 0.15 | 12 | cold | 0.8844 (0.0465) | 0.2756 | 0.8412 | 0.8262 |
| 0.15 | 12 | hot | 0.2783 (0.0573) | 0.8835 | 0.0593 | 0.0293 |
| 0.10 | 18 | cold | 0.8741 (0.0486) | 0.2521 | 0.8498 | 0.8361 |
| 0.10 | 18 | hot | 0.7485 (0.2441) | 0.3748 | 0.6883 | 0.6611 |

At $K=2, \Delta\tau=0.10$, the single hot trajectory tunneled into the cold phase ($\mathrm{std}=0.2441$).

**Size convergence** ($\Delta\tau=0.15$, $L_t=12$, $\beta=1.8$):
- $K=2$ (128 edges): cold $\langle P_s\rangle = 0.8750, \langle\tau^x\rangle = 0.2842, PP_{\mathrm{far}} = 0.8018$; hot $\langle P_s\rangle = 0.2770, \langle\tau^x\rangle = 0.8861, PP_{\mathrm{far}} = 0.0136$.
- $K=3$ (432 edges): cold $\langle P_s\rangle = 0.8827, \langle\tau^x\rangle = 0.2776, PP_{\mathrm{far}} = 0.8115$; hot $\langle P_s\rangle = 0.2741, \langle\tau^x\rangle = 0.8858, PP_{\mathrm{far}} = 0.0011$.

At $K=3$, tunneling is suppressed ($\mathrm{std} \approx 0.026$), self-duality holds to $\le 0.004$ ($\langle P_s\rangle_{\mathrm{cold}} = 0.8827$ vs $\langle\tau^x\rangle_{\mathrm{hot}} = 0.8858$), and the coexistence gap $\Delta m \approx 0.609$ is even larger than in the cubic ideal ($\approx 0.50$). (The independent audit `#66` pushed $K=3$ further to $\Delta\tau = 0.10, L_t = 18$, finding $\Delta m = 0.624$ with self-duality error $\le 0.0014$, and $L_t = 16, \Delta\tau = 0.15$, finding $\Delta m = 0.608$.)

### 5.4 Static defect-pair scaling $\Delta E_{\mathrm{sector}}(r)$, flux-tube imaging, and coexistence barrier

To resolve the scaling of the static pair-defect energy $\Delta E_{\mathrm{sector}}(r) = E_0(G_0 = G_r = -1) - E_0(G \equiv +1)$ directly in the simple-cubic 3D $\mathbb{Z}_2$ LGT at $g = h = 1$ (without the finite-volume bias of $n \le 175$), we use the exact Polyakov-loop identity $\langle P(0) P(r) \rangle = Z(G_0 = G_r = -1)/Z(G \equiv +1)$ and measure blocked errors and defect-conditioned plaquettes $\langle O \rangle_{0,r} = \langle O\,P(0)P(r)\rangle / \langle P(0)P(r)\rangle$ (`lgt4d_defect.c`, `run_defect_barrier.py`, `defect_scaling.json`).

- **Exact $2\times 2\times 2$ ED cross-check ($\Delta\tau = 0.15$, $\beta = 2.4$, summing all 8 topological sectors):** `lgt4d_defect.c` reproduces the exact partition-function ratio $Z(G_0=G_1=-1)/Z(G\equiv +1)$ (top 12 eigenstates): $g=0.5$: exact `0.99894` vs MC `0.9984 ± 0.0006` (cold) / `0.9993 ± 0.0004` (hot); $g=1.0$: exact `0.62327` vs MC `0.6072 ± 0.0320` (cold) / `0.5753 ± 0.0375` (hot); $g=1.5$: exact `0.00439` vs MC `0.0024 ± 0.0043` (cold) / `0.0127 ± 0.0034` (hot). (The identity was also verified to 6 digits by brute-force summation on a 2-vertex Trotterized ring.)
- **$\beta$-scaling at $L=6, \Delta\tau=0.15, g=1.0$ (`defect_scaling.json`, 20 blocks):**
  - *Deconfined (cold) branch* ($\beta = 1.2, 1.8, 2.4, 3.0, 3.6$, zero tunneling): $PP(r_3) = 0.9272\pm 0.0049,\, 0.9093\pm 0.0040,\, 0.8870\pm 0.0039,\, 0.8595\pm 0.0048,\, 0.8378\pm 0.0037$ ($PP(r_2) = 0.8380$ at $\beta = 3.6$). An OLS fit of $-\ln PP(r_3)$ vs $\beta$ gives a flat, $r$-independent pair energy $2\mu_e = 0.0432$ (intercept $0.0202$; the small value reflects the $O(g^6)$ perturbative onset of $G_v = -1$ splitting in $H = -\sum B_p - g\sum\tau^x$).
  - *Confined (hot) branch* ($\beta = 1.8, 2.4, 3.0, 3.6$, zero tunneling; $\beta = 1.2$ partially tunneled to $\langle P_s\rangle = 0.7263$): $PP(r_1) = 0.0929\pm 0.0023,\, 0.0416\pm 0.0020,\, 0.0186\pm 0.0016,\, 0.0094\pm 0.0017$. OLS of $-\ln PP(r_1)$ vs $\beta$ gives $\sigma_e = 1.2817$ (intercept $0.0928$). On $L=8, \beta=1.8$, $PP(r_1) = 0.09195\pm 0.00211$ and $PP(r_2) = 0.00885\pm 0.00111$, giving $-\ln PP(r_1)/\beta = 1.3259$ and $-\ln(PP(r_2)/PP(r_1))/\beta = 1.3003$ — consistent with pure zero-intercept linear scaling $\Delta E_{\mathrm{sector}}^{\mathrm{conf}}(r) \approx \sigma_e r$ ($\sigma_e \approx 1.28\text{--}1.33$ at $\Delta\tau = 0.15$).
- **Direct flux-tube imaging ($L=8, \Delta\tau=0.15, g=1.0$):** Comparing the mean of the 4 spatial plaquettes touching the straight $x$-axis segment from $0$ to $r$ (`on_def`) against a parallel segment shifted by $(L/2, L/2)$ (`off_def`):
  - *Deconfined (cold, $\beta = 2.4$):* $r \cdot (\text{on\_def} - \text{off\_def}) = 0.0187,\, 0.0222,\, 0.0225,\, 0.0224$ for $r = 1, 2, 3, 4$ — strictly constant, confirming polarization localized at the two free endpoints with no flux tube.
  - *Confined (hot, $\beta = 1.8$, $r=1$):* $\text{on\_def} = 0.5541$ vs $\text{off\_def} = 0.3364$ (bulk $0.3353$), a localized $+0.2177$ enhancement along the connecting link (and $+0.2522$ at $r=2$, noisier denominator $0.00885$), consistent with a width-$\sim 1$ confining electric flux tube where $\tau^x$ weakens and $B_p$ aligns upward.
- **Umbrella-sampling phase-coexistence barrier (`lgt4d_barrier.c`, `barrier_scaling.json`):** Using harmonic bias $\frac{1}{2}K(p - p_0)^2$ (17–19 windows, `max_gap` $\le 0.037$) with both WHAM and umbrella integration (UI, $\int K(p_0 - \langle p\rangle)\,dp$):

| Regime | System | $\Delta F_{\mathrm{WHAM}}$ | $\Delta F_{\mathrm{UI}}$ | Scaling ratio (UI) |
|:---|:---|---:|---:|:---|
| Isotropic $\beta^* = 0.440687$ | $L=4,5,6$ ($L_t=L$) | 4.71, 9.96, 11.27$^\dagger$ | 4.17, 9.44, 17.50 | $\Delta F_{\mathrm{UI}}/L^3 = 0.0652,\, 0.0755,\, 0.0810$ |
| Hamiltonian $g=h=1, \Delta\tau=0.15$ | $L=4, L_t=8,12,16$ ($\beta=1.2,1.8,2.4$) | 2.41, 5.65, 6.70 | 1.51, 5.12, 6.98 | $\Delta F_{\mathrm{UI}}/(L^2\beta) = 0.079,\, 0.178,\, 0.182$ |
| Hamiltonian $g=h=1, \Delta\tau=0.15$ | $L=5, L_t=10$ ($\beta=1.5$, WHAM tilt $+0.19$, UI tilt $-1.78$) | 4.29 | 5.93 | $\Delta F_{\mathrm{UI}}/(L^2\beta) = 0.158$ |
| Instantaneous slice $P_{s0}$ ($t=0, L_t=12$) | $L=4,5,6$ ($\Delta\tau=0.15$) | 2.85, 6.20, 9.10 | 2.54, 5.38, 9.91 | $\Delta F_{\mathrm{UI}}/L^2 = 0.159,\, 0.215,\, 0.275$ |

$^\dagger$At isotropic $L=6$, 500 WHAM iterations did not fully converge across the steep valley (window gap $0.032$ vs $\min\mathrm{std}=0.006$); the independent audit `#94` ran the same `iso_L6` histograms to `max_diff < 1e-9` (39,804 iterations), yielding converged $\Delta F_{\mathrm{WHAM}} = 18.32$ (tilt $+1.74$), closely confirming $\Delta F_{\mathrm{UI}} = 17.50$ (UI integrates $F'(p)$ smoothly without needing bin-overlap convergence). Similarly, the 500-iteration `ham_L5_Lt10` WHAM difference ($4.29$ vs $5.93$) reflects unconverged WHAM tilt ($+0.19$ vs UI tilt $-1.78$). Together, these runs directly quantify both $\Delta E_{\mathrm{sector}}^{\mathrm{dec}}(r) = 2\mu_e = O(1)$ (explaining why the *static* ground state of $G_0 = G_r = -1$ stays $O(1)$ at coexistence!) and the growing phase-coexistence barrier separating the two branches ($\Delta F_{\mathrm{UI}} \propto L^3$ isotropic, $\propto L^2\beta$ Hamiltonian limit for $\beta = 1.8 \to 2.4$, and growing rapidly for the instantaneous slice $P_{s0}$).

---

## 6. Physical Implication, Reconciliation with [arXiv:2305.06389], and Remaining Open Gap

**Heuristic mechanism for $\Omega(L)$ under arbitrary local channels at $g = h = 1$.** Combining Theorem 1, ED polarization (Sec. 4.3), and the converged 4D LGT MC coexistence (Sec. 5) gives a coherent physical picture at the exact self-dual point $g = h = 1$:
- Each bulk ideal sits at a first-order transition between a **deconfined** phase $|\mathrm{dec}\rangle$ ($m_A \approx 0.83\text{--}0.88$, $m_B \approx 0.28\text{--}0.33$, deconfined $e$-charges, confined $m$-flux loops) and a **confined** phase $|\mathrm{conf}\rangle$ ($m_A \approx 0.28\text{--}0.33$, $m_B \approx 0.83\text{--}0.88$, confined $e$-charges with $\sigma_e > 0$, deconfined $m$-charges).
- On a finite lattice, the symmetric $g = h = 1$ ground state is a cat-like superposition containing both all-confined and all-deconfined components (consistent with the closing gap $\mathrm{gap}(H_{00})$ and growing variance ratio in Sec. 4.1).
- Creating a logical $X_L$ requires transporting an $e$-defect across distance $\Theta(L)$ in the $(c_A, c_B)$ ideals: on the $|\mathrm{conf},\dots,\mathrm{conf}\rangle$ branch, stretching a pair of $e$-defects costs $\sigma_e L = \Omega(L)$ (whereas $Z_L$ costs $O(1)$ on that branch because $m$-charges are deconfined). Symmetrically, on the $|\mathrm{dec},\dots,\mathrm{dec}\rangle$ branch, $Z_L$ costs $\Omega(L)$ while $X_L$ costs $O(1)$. If a local path tries to sidestep $\sigma_e L$ inside $|\mathrm{conf}\rangle$ by forming a **deconfined tube/droplet** of radius $R$ enclosing both charges separated by $L$, the cylinder surface area is $2\pi R L$, costing $\Omega(\tau_{\mathrm{int}} L)$ (while two separate $O(1)$ droplets leave a length-$(L-2R)$ confining flux string between them by Gauss's law). Driving the entire bulk from $|\mathrm{conf}\rangle$ to $|\mathrm{dec}\rangle$ instead crosses a macroscopic domain wall of area $\Theta(L^2)$, costing $\Theta(\tau_{\mathrm{int}} L^2)$ (consistent with Sec. 5.4).

**Subtlety on CPTP trajectory mixtures.** Literally minimizing $\max_t (\operatorname{Tr}(\rho_t H) - E_0)$ over *arbitrary* bounded-range non-detailed-balance CPTP channels allows a classical-mixture loophole: even in the 2D Ising model $H = -\sum_{\langle i,j\rangle} Z_i Z_j$ on a periodic $L \times L$ torus (whose unitary/Pauli barrier is $\Theta(L)$), resetting site $(1,1)$ from $|0\rangle$ to $|1\rangle$ with probability $\varepsilon = 1/(16L)$ and conditionally sweeping a 3-qubit reset channel row-by-row (setting $(i,j)\mapsto|1\rangle$ if its left or upper neighbor is $|1\rangle$, leaving $|0^N\rangle$ and $|1^N\rangle$ fixed — a one-way reset channel driving $|0^N\rangle \to |1^N\rangle$, not a coherent $|0^N\rangle \leftrightarrow |1^N\rangle$ swap) sends at most $\varepsilon$ of the probability mass across a domain wall of at most $2L+2$ broken bonds (energy $\le 4(L+1)$, average excess energy $\le 0.25 + 0.25/L < 0.5$ for all $L \ge 2$), repeating $O(L\log(1/\delta))$ times to reach $|1^N\rangle$ with fidelity $1-\delta$ while keeping $\operatorname{Tr}(\rho_t H) - E_0 < 0.5$ at every step. The physically relevant barrier question (as in [arXiv:1411.6643](https://arxiv.org/abs/1411.6643) and detailed-balance thermal noise) therefore concerns single trajectories, local unitary paths, or Gibbs-preserving Markovian baths, not arbitrary conditional-reset mixtures.

**Fine-tuning and reconciliation with [arXiv:2305.06389].** Any tiny perturbation $g = 1 + \epsilon$ ($\epsilon > 0$) breaks exact self-duality, collapses the ground state to $|\mathrm{conf},\dots,\mathrm{conf}\rangle$, and makes the conjugate logical $Z_L$ achieve an $O(1)$ barrier (while $g = 1 - \epsilon$ collapses to $|\mathrm{dec}\rangle$ and makes $X_L$ cost $O(1)$). Thus any apparent $\Omega(L)$ barrier at $g = h = 1$ is strictly non-robust (fine-tuned to the first-order coexistence point), completely consistent with the absence of a thermally stable phase in the 3D STC ([arXiv:2305.06389](https://arxiv.org/abs/2305.06389)).

**Exact open items separating this work from a full proof of PC-010679:**
1. **Rigorous bulk phase proof at $g=h=1$:** Prove (rather than infer from MC) that both the 3D simple-cubic and 3D diamond $\mathbb{Z}_2$ LGTs at $g = h = 1$ exhibit first-order coexistence with strictly positive electric string tension $\sigma_e > 0$ and phase-coexistence interface tension $\tau_{\mathrm{int}} > 0$.
2. **Finite-tetrahedron cat weight:** Prove that the exact ground state on the open-boundary tetrahedral lattice $\mathcal{C}_3(\ell)$ preserves $\Omega(1)$ weight on both the confined and deconfined sectors simultaneously as $L \to \infty$ (without boundary pinning lifting coexistence).
3. **Arbitrary local-channel lower bound (including boundary shortcuts):** Rule out non-Pauli local unitary/channel strategies (e.g., sequentially sweeping a domain wall or exploiting corner/edge boundary terms) and handle the coupling of three ideals at every violated cell stabilizer.
4. **Bare $X_L$ / general $X_L g_X$ Pauli-path bound:** Our Corollary 2a bounds any Pauli sequence ending at $X_{E_{ab}}$ (or $Z_{E_{ab}}$), not arbitrary $X_L g_X$. A naive graph-distance invariant across $G_{23}$ from $R_2$ to $R_3$ **fails**: we verified directly on $\mathcal{C}_3(\ell)$ for $\ell = 1,2,3,4$ that $\mathrm{dist}_{G_{23}}(R_2, R_3) = 3$ (constant, not $L$) via the 3-face bridge `R_2 -- C(col=3, w=8) -- C(col=2, w=18) -- R_3` (`w=8` at $\ell=1$) adjacent to $E_{23}$.

---

## 7. Files and Reproduction Commands

All deliverables live under `submission/PC-010679/`:
- `gcc_analysis.py` — standalone exact $\mathcal{C}_3(\ell)$ builder, Theorem 1/2 verifier, symplectic ideal decomposition, ED spectra, $X_{E_{01}}$ path comparison, and $n=175$ polarization table.
- `gcc_data.json` — full JSON output of `gcc_analysis.py`.
- `lgt4d.c`, `diamond_lgt4d.c` — C Metropolis Monte Carlo codes for simple-cubic and diamond 4D classical $\mathbb{Z}_2$ LGTs.
- `run_mc.py` — compiles both C binaries into `.tmp/PC-010679/mc_bin/` and runs all sanity, convergence, and Polyakov scans.
- `mc_data.json` — full JSON output of `run_mc.py`.
- `lgt4d_defect.c`, `lgt4d_barrier.c` — C codes for blocked-error Polyakov/flux-tube defect imaging and harmonic umbrella sampling.
- `run_defect_barrier.py` — compiles both C binaries into `.tmp/PC-010679/mc_bin/` and produces `defect_scaling.json` and `barrier_scaling.json` (~86 s).
- `defect_scaling.json`, `barrier_scaling.json` — full JSON outputs of `run_defect_barrier.py`.
- `solution.md` — this report.

Reproduction (single-threaded BLAS, $\le 1$ CPU core; total runtime $\approx 5.5$ min):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-010679/gcc_analysis.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-010679/run_mc.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-010679/run_defect_barrier.py
```
