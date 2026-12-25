# Microscopic Ultraviolet Protection of a Chiral Nelson–Barr Model on $M_4 \times (S^1/\mathbb{Z}_2)$

**Problem:** PC-002360 — *Microscopic ultraviolet protection of the Nelson–Barr strong CP mechanism*  
**Verdict proposed:** `partial` (explicit 5D field-theory + gravity orbifold UV realization below the 5D Planck scale $M_* = 3.05 \times 10^{17}\,\mathrm{GeV}$, **not** a UV-complete string/quantum-gravity embedding; explicit refinement/counterexample to an unconditional reading of arXiv:2507.10680 Eq. (9)).  
**Reproduction command (<15 s, 1 CPU core):**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  TMPDIR=./.tmp/PC-002360 python3 submission/PC-002360/verify_nb_uv.py
```
Outputs are saved to [results_data.json](file://results_data.json).

---

## 1. Summary of Result and Scope

Existing Nelson–Barr (NB) field-theory completions achieve high quality or radiative stability by assuming (i) an exact UV $\mathrm{CP}$ symmetry, (ii) the CP-preserving bare value $\theta_{\rm UV}=0$ rather than $\pi$, and (iii) discrete or chiral symmetries forbidding dangerous operators (e.g., [1506.05433](https://arxiv.org/abs/1506.05433), [2106.09108](https://arxiv.org/abs/2106.09108), [2212.03882](https://arxiv.org/abs/2212.03882), [2507.15935](https://arxiv.org/abs/2507.15935), [2604.00166](https://arxiv.org/abs/2604.00166), [2610.30773](https://arxiv.org/abs/2610.30773)). Conversely, [2510.18951](https://arxiv.org/abs/2510.18951) explains how gauged $P/\mathrm{CP}$ can emerge from higher-dimensional Lorentz and gauge symmetries without constructing an NB model, and [2507.10680](https://arxiv.org/abs/2507.10680) shows how enlarged $\theta$-periodicity in $[\mathrm{SU}(6)\times\mathrm{USp}(4)_L\times\mathrm{USp}(4)_R]/\mathbb{Z}_2$ excludes bare $\theta_1 = \pi$ without constructing an NB realization or checking the sign of the fermion mass determinant after breaking.

Here we construct and explicitly verify an anomaly-free, 5D orbifold UV realization on $M_4 \times (S^1/\mathbb{Z}_2)$ that combines these three ingredients into a single concrete model below the 5D gravity cutoff $M_* = (M_{\rm Pl}^2 M_c / 2\pi)^{1/3} = 3.048 \times 10^{17}\,\mathrm{GeV}$ (with $M_c = 1/R = 3.0\times 10^{16}\,\mathrm{GeV}$):

1. **Exact gauged 4D $\mathcal{CP}$ without an external charge-conjugation postulate.** The 5D gauge group is
   $$G_5 = \left(\frac{\mathrm{SU}(6) \times \mathrm{USp}(4)_L \times \mathrm{USp}(4)_R}{\mathbb{Z}_2} \times \mathrm{U}(1)_X\right) \rtimes \mathbb{Z}_2^J,$$
   where $\mathbb{Z}_2 = \langle (-\mathbb{I}_6, -\mathbb{I}_4, -\mathbb{I}_4) \rangle$ is the diagonal center subgroup and $J \in \mathbb{Z}_2^J$ acts as the outer automorphism $(A_6, A_L, A_R, A_X) \mapsto (-A_6^T, A_L, A_R, -A_X)$. All 4D chiral fermions arise from 5D symplectic-Majorana-Weyl (SMW) pairs on $S^1/\mathbb{Z}_2$. Because the fields satisfy the SMW reality condition $\Psi^* = R\Psi$, the combination $\mathcal{CP} = \Lambda_5 \circ J \in \mathrm{SO}^+(4,1) \times G_5$ (with $\Lambda_5 = \mathrm{diag}(+1,-1,-1,-1,-1)$ a proper orthochronous 5D Lorentz rotation) acts directly as exact 4D $\mathrm{CP}$ on the zero modes with no external $C_5$ added by hand, commutes with the orbifold projection $P_{\rm orb}$, satisfies $\mathcal{CP}^2 = +1$, and forbids all 5D Chern–Simons terms (with $\mathrm{CS}_5(A_{L,R}) \equiv 0$).
2. **Enlarged $4\pi$ periodicity of $\theta_1^{(f)}$ and a sharp caveat to [2507.10680](https://arxiv.org/abs/2507.10680) Eq. (9).** The 4D zero-mode gauge group $G_4 = [\mathrm{SU}(6)\times\mathrm{USp}(4)_L\times\mathrm{USp}(4)_R]/\mathbb{Z}_2 \times \mathrm{U}(1)_X$ has spin-manifold fractional instanton charge vector $\vec{q} = (1/2, 0, 0, 0) \pmod 1$ (confirmed by explicit Abelian $T^4$ bundles with $Q_1 = 3/2, 1/2$ and $Q_2 = Q_3 = 0$). Exact $\mathcal{CP}$ forces each orbifold fixed-point angle to satisfy $\theta_1^{(f)} \in \{0, 2\pi\} \pmod{4\pi}$, so $\theta_{\rm QCD}^{\rm bare} = \theta_1^{(0)} + \theta_1^{(\pi R)} \equiv 0 \pmod{2\pi}$. However, we also exhibit an explicit counterexample showing that with a complex bidoublet $\Phi \sim (\mathbf{1},\mathbf{4}_L,\mathbf{4}_R)$ and real Yukawas yielding $\det(\mathcal{M}_u \mathcal{M}_d \mathcal{M}_{\rm VLQ}) < 0$, bare $\theta_a = 0$ remains strictly CP-invariant on $T^4$ fractional-instanton backgrounds while yielding $\bar{\theta}_{\rm QCD} = \pi$ (compensated in the broken phase by $\Delta\theta_{\mathrm{SU}(2)_L} = \Delta\theta_{\mathrm{SU}(2)_R} = \pi$). We remove the complex $m_{12}^2$ Higgs-portal problem in our model by using a single **quaternionic real** scalar $\Phi_R \sim (\mathbf{1},\mathbf{4}_L,\mathbf{4}_R; 0)$, for which $\det\langle\Phi_R\rangle \ge 0$ identically and $\mathrm{Tr}(\Phi_R^\dagger \Phi_R)$ is the unique quadratic invariant. The discrete sign $\mathrm{sgn}\det(m_u m_d) = +1$ once $m_u \neq m_d$ is turned on (via the real dim-5 operator $\Phi_R T_{R1}/M_*$) remains a branch choice.
3. **Complete anomaly-free chiral $\mathrm{U}(1)_X$ protection and dim-6/1-loop stability.** A single vector-like NB pair $(\mathcal{D},\mathcal{D}^c)$ in $\mathbf{4}_R$ plus its left-handed anomaly partner $(\mathcal{E},\mathcal{E}^c)$ in $\mathbf{4}_L$ cancels all 4D gauge, gravitational, and Witten anomalies, ensures $\mathbb{Z}_2$-center neutrality of all 17 multiplets, forbids **all** unwanted dim-4 and dim-5 fermion bilinears (even including $\Sigma_{15}, \Delta_R$), and forbids all four SMEFT dim-6 proton-decay operator classes.
4. **Explicit matching and quantitative $|\bar{\theta}| < 10^{-10}$ stability.** A concrete strictly real potential $V(\eta_1,\eta_2,\rho)$ achieves spontaneous CP breaking ($\delta_{12} = +1.5157\,\mathrm{rad}$) with no tachyons, one eaten $\mathrm{U}(1)_X$ Goldstone mode, and one heavy pseudo-Goldstone ($m_a = 98.5\,\mathrm{TeV}$) lifted by the dim-5 operator $\eta_a \rho^4 / M_*$. Matching the full $4\times 4$ quark mass matrices $\mathbb{M}_u, \mathbb{M}_d$ reproduces all six running quark masses at $\mu = M_D = 1.964\times 10^4\,\mathrm{GeV}$, $|V_{\rm CKM}|$, $J_{\rm CKM} = 3.0800\times 10^{-5}$, and $\gamma_{\rm CKM} = 1.1235\,\mathrm{rad}$ with $|\arg\det(\mathbb{M}_u \mathbb{M}_d)| = 5.55\times 10^{-17}\,\mathrm{rad}$. Including all symmetry-allowed dim-6 operators and the 1-loop BBP/Alves–Nishi threshold (with analytic Goldstone/pNGB projection and $\gamma_r$) yields median $|\bar{\theta}_{\rm dim\text{-}6}| = 4.43\times 10^{-12}$ ($P(<10^{-10}) = 1.0000$ for $|c_i|\le 1$) and median $|\bar{\theta}_{\rm dim\text{-}6+1\text{-}loop}| = 4.38\times 10^{-11}$ ($P(<10^{-10}) = 0.9024$ for $|c_i|, |\gamma_{ij}|, |\gamma_r|\le 1$, converged over $N = 10^3$–$3\times 10^4$). All four gauge couplings stay perturbative up to $M_c = 3.0\times 10^{16}\,\mathrm{GeV}$, with collective 5D NDA loop factor $< 1$ on $S^1/\mathbb{Z}_2$ ($\pi R$ volume: $\mathrm{SU}(6)=0.749$ at $M_*^{(\pi R)}=3.840\times 10^{17}\,\mathrm{GeV}$; conservative $2\pi R$ volume: $\mathrm{SU}(6)=1.189$ at $M_*=3.048\times 10^{17}\,\mathrm{GeV}$, i.e., $\Lambda_{\mathrm{SU}(6)}\simeq 2.56\times 10^{17}\,\mathrm{GeV}$, dropping below $1$ for $M_c \gtrsim 4.5\times 10^{16}\,\mathrm{GeV}$).

**What this does *not* solve (why verdict is `partial`):** This is a 5D EFT+gravity construction, not a UV-complete string/quantum-gravity theory; $\mathbb{Z}_2^J$ is an outer-automorphism gauge factor (not embedded in a connected 6D/10D group—we note a $18 \equiv 2 \pmod 4$ 6D $\mathrm{USp}(8)$ $\mathrm{Tr}(F^4)$ obstruction for minimal $N_g=3$ SMW $(\mathbf{12},\mathbf{8})$ multiplets); the $\mathrm{sgn}\det(m_u m_d)=+1$ branch sign is chosen; the mixed twisted-bordism anomaly $\Omega_5^{\mathrm{Spin}\text{-}G_4\rtimes\mathbb{Z}_2^J}$ and radius stabilization are uncomputed; and the EW hierarchy, mild $y_D\sim 10^{-4}$, $f\sim 10^{-5}$, $\lambda_{\rho\eta}\sim 0.002$, and $\sim 1/80$ $m_b/m_t$ cancellations are not dynamically explained.

---

## 2. 5D Orbifold Realization of Exact Gauged $\mathcal{CP}$

We work on $M_5 = M_4 \times (S^1/\mathbb{Z}_2)$ with 5D gravity (signature $\eta_{AB} = \mathrm{diag}(+1,-1,-1,-1,-1)$) and 5D gauge group
$$G_5 = \left(\frac{\mathrm{SU}(6) \times \mathrm{USp}(4)_L \times \mathrm{USp}(4)_R}{\mathbb{Z}_2} \times \mathrm{U}(1)_X\right) \rtimes \mathbb{Z}_2^J.$$
Here $J \in \mathbb{Z}_2^J$ commutes with $\mathbb{Z}_2 = \langle(-\mathbb{I}_6, -\mathbb{I}_4, -\mathbb{I}_4)\rangle$, satisfies $J^2 = \mathrm{id}$, and acts on the gauge fields as
$$J: (A_6, A_L, A_R, A_X) \longmapsto (-A_6^T, A_L, A_R, -A_X).$$
Note that $G_5$ is a well-defined compact Lie group with $\pi_0(G_5) = \mathbb{Z}_2$.

### 2.1 Clifford Algebra and 5D Symplectic-Majorana-Weyl Fermions

In the Weyl basis $\Gamma^\mu = \gamma^\mu$ ($\mu=0,1,2,3$), $\Gamma^5 = -i\gamma^5$ (with $\gamma^5 = i\gamma^0\gamma^1\gamma^2\gamma^3 = \mathrm{diag}(-1,-1,+1,+1)$), we define $C_4 = i\gamma^2\gamma^0$, $C_5 = C_4 \gamma^5$, and $B_5 = C_5 (\gamma^0)^T$. These satisfy:
$$C_5^{-1} \Gamma^A C_5 = +(\Gamma^A)^T, \qquad B_5^{-1} (\Gamma^A)^* B_5 = +\Gamma^A \quad (A=0,1,2,3,5), \qquad B_5^* B_5 = -\mathbb{I}_4.$$
The proper orthochronous 5D Lorentz rotation $\Lambda_5 = \mathrm{diag}(+1,-1,-1,-1,-1) = R_{12}(\pi) R_{35}(\pi) \in \mathrm{SO}^+(4,1)$ is represented on spinors by $S(\Lambda_5) = \Gamma^1\Gamma^2\Gamma^3\Gamma^5 = -\gamma^0$, satisfying $S(\Lambda_5)^{-1}\Gamma^A S(\Lambda_5) = \Lambda_5{}^A{}_B \Gamma^B$.

Each 4D chiral fermion multiplet in a representation $(\mathbf{6}, \mathbf{r}_L, \mathbf{r}_R; q)$ (with exactly one of $\mathbf{r}_L, \mathbf{r}_R$ equal to $\mathbf{4}$ and the other $\mathbf{1}$) is lifted to a 5D Dirac fermion arranged in the reducible $(\mathbf{6}\oplus\overline{\mathbf{6}})$ SMW multiplet $\Psi = (\Psi_{\mathbf{6}}, \Psi_{\overline{\mathbf{6}}})^T$ subject to
$$\Psi^* = R\Psi, \qquad R = B_5 \otimes \sigma_1 \otimes \Omega_4,$$
where $\Omega_4 = \mathbb{I}_2 \otimes (i\sigma_2)$ is the real antisymmetric symplectic form ($\Omega_4^T = -\Omega_4$, $\Omega_4^2 = -\mathbb{I}_4$). Since $B_5^* B_5 = -\mathbb{I}_4$, $\Omega_4^* \Omega_4 = -\mathbb{I}_4$, and $\sigma_1^2 = +\mathbb{I}_2$, we have $R^* R = +\mathbb{I}_{32}$, so the SMW condition is self-consistent. Moreover, all gauge generators commute with the SMW constraint:
- $\mathrm{SU}(6)$: $T_6 = \mathrm{diag}(t_6, -t_6^T)$ satisfies $(\sigma_1\otimes\mathbb{I}_6)(-T_6^*)(\sigma_1\otimes\mathbb{I}_6) = +T_6$;
- $\mathrm{U}(1)_X$: $Q_X = q\,\sigma_3$ satisfies $\sigma_1(-Q_X^*)\sigma_1 = +Q_X$;
- $\mathrm{USp}(4)_{L,R}$: Hermitian $T_4 \in \mathfrak{usp}(4)$ satisfies $T_4^T\Omega_4 + \Omega_4 T_4 = 0$, hence $\Omega_4(-T_4^*)\Omega_4^{-1} = +T_4$.

### 2.2 Orbifold Projection and Exact Gauged $\mathcal{CP}$

On $S^1/\mathbb{Z}_2$ ($y \sim -y$), we impose the orbifold parity
$$P_{\rm orb} = (-\gamma^5) \otimes \sigma_3 \otimes \mathbb{I}_4,$$
while all 5D gauge vectors $A_\mu$ are even ($+$) and $A_5$ are odd ($-$), leaving **no** $A_5$ zero modes and **no** extra $\mathrm{U}(1)_6$ factor. The $P_{\rm orb} = +1$ zero modes of $\Psi$ are the 4D left-handed Weyl spinor $\psi_L$ in $(\mathbf{6}, \mathbf{r}_L, \mathbf{r}_R; q)_L$ ($\gamma^5 = -1, \sigma_3 = +1$) and its Hermitian conjugate $\psi_R^{\rm SMW} = B_5\Omega_4 \psi_L^*$ in $(\overline{\mathbf{6}}, \mathbf{r}_L, \mathbf{r}_R; -q)_R$ ($\gamma^5 = +1, \sigma_3 = -1$).

Define $\mathcal{CP} \equiv \Lambda_5 \circ J = (-\gamma^0) \otimes \sigma_1 \otimes \mathbb{I}_4 \in \mathrm{SO}^+(4,1) \times G_5$. Direct $32\times 32$ matrix verification (`verify_nb_uv.py`, Section 1) confirms:
1. $P_{\rm orb}^2 = \mathbb{I}_{32}$, $P_{\rm orb}^* R = R P_{\rm orb}$, and $\mathcal{CP}^* R = R\mathcal{CP}$;
2. $[\mathcal{CP}, P_{\rm orb}] = 0$ and $\mathcal{CP}^2 = +\mathbb{I}_{32}$;
3. $\{\Lambda_5, P_{\rm orb}\} = 0$ and $\{J, P_{\rm orb}\} = 0$ (neither $\Lambda_5$ nor $J$ survives individually at the boundaries; only the diagonal $\mathcal{CP} = \Lambda_5 \circ J$ survives);
4. On the 4D LH zero mode $\psi_L$, $\mathcal{CP}(\psi_L) = (-\gamma^0 B_5)|_{LL} \otimes \Omega_4\, \psi_L^* = (i\sigma^2 \otimes \Omega_4)\,\psi_L^*$;
5. All 5D kinetic terms $i\bar{\Psi}\Gamma^A D_A \Psi$ ($A=0,1,2,3,5$) and the kink localization mass $M\epsilon(y)\bar{\Psi}\sigma_3\Psi$ (which localizes zero modes at $y=0$) are strictly $P_{\rm orb}$-even and $\mathcal{CP}$-even.

Because $\mathcal{CP}$ lives strictly inside $\mathrm{SO}^+(4,1) \times G_5$ and commutes with $P_{\rm orb}$, no external charge-conjugation operator $C_5$ is postulated, and $\mathcal{CP}$ descends to an exact gauged discrete symmetry of the 4D orbifold effective theory.

### 2.3 Absence of 5D Bulk $\theta$-Terms and Chern–Simons Terms

In 5D there is no bulk $\mathrm{Tr}(F\wedge F)$ term. Every possible 5D Chern–Simons 5-form is even under $\Lambda_5$ ($\det\Lambda_5 = +1$), and its parity under $J$ is:

| 5D Chern–Simons term | $J$-parity | Status |
|---|---|---|
| $\mathrm{CS}_5(A_6) \sim \mathrm{Tr}(A_6 F_6^2 + \dots)$ | $-1$ | Forbidden |
| $\mathrm{CS}_5(A_L),\, \mathrm{CS}_5(A_R)$ | $0$ ($d_{abc}\equiv 0$) | Identically zero |
| $A_X \wedge F_X \wedge F_X$ | $-1$ | Forbidden |
| $A_X \wedge \mathrm{Tr}(F_6 \wedge F_6)$ | $-1$ | Forbidden |
| $A_X \wedge \mathrm{Tr}(F_L \wedge F_L)$, $A_X \wedge \mathrm{Tr}(F_R \wedge F_R)$ | $-1$ | Forbidden |
| $A_X \wedge \mathrm{Tr}(R \wedge R)$ | $-1$ | Forbidden |

---

## 3. Global Gauge Structure, Enlarged $\theta_1$-Periodicity, and Refinement of [2507.10680](https://arxiv.org/abs/2507.10680)

At each orbifold fixed point $y_f \in \{0, \pi R\}$, the unbroken 4D gauge group is
$$G_4 = \frac{\mathrm{SU}(6) \times \mathrm{USp}(4)_L \times \mathrm{USp}(4)_R}{\mathbb{Z}_2} \times \mathrm{U}(1)_X.$$
Following [2507.10680](https://arxiv.org/abs/2507.10680), on spin 4-manifolds (with $m = \frac{1}{2}\int_{M_4}\mathcal{P}(w_2)\in\mathbb{Z}$), the minimal fractional instanton charges are $q(\mathrm{SU}(N)/\mathbb{Z}_k) = -N(N-1)/k^2 \bmod 1$ and $q(\mathrm{USp}(2r)/\mathbb{Z}_2) = r/2 \bmod 1$, giving for $G_4$:
$$\vec{Q} = \left(n_1 + \tfrac{1}{2}m,\; n_2,\; n_3,\; n_X\right), \qquad \vec{q} = \left(\tfrac{1}{2},\; 0,\; 0,\; 0\right) \pmod 1.$$
Because $\vec{k}\cdot\vec{q} = \frac{1}{2} \notin \mathbb{Z}$ for all $\vec{k} = (1, k_2, k_3, k_X) \in \mathbb{Z}^4$, the period lattice of $(\theta_1^{(f)}, \theta_2^{(f)}, \theta_3^{(f)}, \theta_X^{(f)})$ in units of $2\pi$ is $\Lambda = 2\mathbb{Z}\times\mathbb{Z}\times\mathbb{Z}\times\mathbb{Z}$, i.e., $\theta_1^{(f)}$ has period $4\pi$. Since $\mathcal{CP} = \Lambda_5 \circ J$ maps $y_f \mapsto y_f$ and $\theta_a^{(f)} \mapsto -\theta_a^{(f)}$, invariance requires $2\theta_1^{(f)} \in 4\pi\mathbb{Z}$, forcing
$$\theta_1^{(f)} \in \{0, 2\pi\} \pmod{4\pi} \quad \Longrightarrow \quad \theta_{\rm QCD}^{\rm bare} = \theta_1^{(0)} + \theta_1^{(\pi R)} \in \{0, 2\pi, 4\pi\} \equiv 0 \pmod{2\pi}.$$
(Note that $\mathrm{SU}(3)_c \subset \mathrm{SU}(4)_C \subset \mathrm{SU}(6)$ has embedding index $1$, and $\mathrm{U}(1)_X$ is outside the $\mathbb{Z}_2$ quotient, so $\theta_X^{(f)} \in \{0, \pi\}$ cannot compensate $\theta_1^{(f)} = \pi$.)

### 3.1 Explicit $T^4$ Fractional-Instanton Verification

We construct two explicit Abelian $T^4 = T^2_{12}\times T^2_{34}$ bundles with $c_{12} = (\frac{1}{2},\frac{1}{2},\frac{1}{2},-\frac{1}{2},-\frac{1}{2},-\frac{1}{2})$, $p_{L,12} = p_{R,12} = (\frac{1}{2},-\frac{1}{2},\frac{1}{2},-\frac{1}{2})$, and $p_{L,34} = p_{R,34} = (\frac{1}{2},-\frac{1}{2},-\frac{1}{2},\frac{1}{2})$ (giving $Q_2 = Q_3 = 0$):
- **Bundle 1:** $c_{34} = (\frac{1}{2},\frac{1}{2},\frac{1}{2},-\frac{1}{2},-\frac{1}{2},-\frac{1}{2}) \implies Q_1 = \frac{3}{2}$, $Q_2 = Q_3 = 0$. All fluxes on $(\mathbf{6},\mathbf{4}_L,\mathbf{1})$ and $(\overline{\mathbf{6}},\mathbf{1},\mathbf{4}_R)$ are strictly integral. Component Atiyah–Singer indices per generation are $\mathrm{idx}(u, d, M_3, M_4) = (3, 3, 0, 0)$ (total $6 = 4Q_1 + 6Q_2$).
- **Bundle 2:** $c_{34} = (-\frac{1}{2},\frac{1}{2},\frac{1}{2},\frac{1}{2},-\frac{1}{2},-\frac{1}{2}) \implies Q_1 = \frac{1}{2}$, $Q_2 = Q_3 = 0$, with integral fluxes and $\mathrm{idx}(u, d, M_3, M_4) = (2, 2, -1, -1)$ (total $2 = 4Q_1 + 6Q_2$).

### 3.2 Caveat / Counterexample to an Unconditional Reading of [2507.10680](https://arxiv.org/abs/2507.10680) Eq. (9)

In [2507.10680](https://arxiv.org/abs/2507.10680), Eq. (9) concludes that in $[\mathrm{SU}(6)\times\mathrm{USp}(4)_L\times\mathrm{USp}(4)_R]/\mathbb{Z}_2$, *"regardless of how CP is spontaneously broken, $\bar{\theta} \approx \bar{\theta}_1 \in \{0, 2\pi\}$."* Strictly, this holds for the bare UV angle $\theta_1$ (and unbroken $\mathrm{USp}(4)_{L,R}$-symmetric fermion masses), **not** automatically for the low-energy $\bar{\theta}_{\rm QCD} = \theta_1 + \arg\det(\mathcal{M}_u\mathcal{M}_d)$ once $\mathrm{USp}(4)_{L,R}$ is broken to split $u$ and $d$:

Consider $N_g = 3$ generations of $(\mathbf{6},\mathbf{4}_L,\mathbf{1}) \oplus (\overline{\mathbf{6}},\mathbf{1},\mathbf{4}_R)$ with a **complex** scalar $\Phi \sim (\mathbf{1},\mathbf{4}_L,\mathbf{4}_R)$, bare $\theta_1 = \theta_2 = \theta_3 = 0$, strictly real Yukawa matrices $Y = \mathbb{I}_3$, $\tilde{Y} = \mathrm{diag}(0,0,-3/2)$ (coupling to $\Phi$ and $\tilde{\Phi} = \Omega_4 \Phi^*\Omega_4^T$), and CP-invariant real VEV $\langle\Phi\rangle = \mathrm{diag}(2, 1, M, M)$ (note $\det\langle\Phi\rangle = +2M^2 > 0$!). Then:
$$m_u = \mathrm{diag}(2, 2, \tfrac{1}{2}), \quad m_d = \mathrm{diag}(1, 1, -2), \quad M_3 = M_4 = M\,\mathrm{diag}(1, 1, -\tfrac{1}{2}).$$
Thus $\det(m_u m_d M_3 M_4) = -M^6 < 0$, giving $\bar{\theta}_{\rm QCD} = \pi$! Yet on both explicit $T^4$ bundles, the fermion path integral is strictly real ($Z_F(\text{B1}) = -64.0$, $Z_F(\text{B2}) = +64.0$ at $M=1$, or $+64/M^6$ for general $M$), and $e^{i\theta_1 Q_1} = 1$, so exact CP is preserved everywhere. The shift $\Delta\bar{\theta}_1 = \pi$ is compensated in the broken phase by the discrete shift $\Delta\theta_{\mathrm{SU}(2)_L} = \Delta\theta_{\mathrm{SU}(2)_R} = \pi$ (allowed because $\mathrm{SU}(6)\times\mathrm{SU}(2)_L\times\mathrm{SU}(2)_R/\mathbb{Z}_2$ has $\vec{q} = (1/2, 1/2, 1/2)$).

In our construction below, we eliminate the complex $\Phi^\dagger\tilde{\Phi}$ portal by using a **quaternionic real** scalar $\Phi_R$ ($\Phi_R^* = \Omega_4 \Phi_R \Omega_4^T$), for which $\tilde{\Phi}_R \equiv \Phi_R$, $\mathrm{Tr}(\Phi_R^\dagger\Phi_R) > 0$ is the unique quadratic invariant, and the Moore determinant satisfies $\det(\Phi_R) \ge 0$ identically (verified over 500 random trials: $\min\det = 0.1111$, $\max|\mathrm{Im}\det| = 6.3\times 10^{-15}$). Still, splitting $m_u \neq m_d$ via the real dim-5 operator $Y_T \psi_L (\Phi_R T_{R1}) \psi_R^c / M_*$ permits either sign of $\det(m_u m_d)$, so $\mathrm{sgn}\det(m_u m_d) = +1$ remains an explicit discrete branch condition.

---

## 4. Field Content, Anomaly Cancellation, and Operator Classification

### 4.1 Complete 4D Zero-Mode Spectrum

| Field | Type | $\mathrm{SU}(6)$ | $\mathrm{USp}(4)_L$ | $\mathrm{USp}(4)_R$ | $\mathrm{U}(1)_X$ | Mult. | $\mathbb{Z}_2$ |
|---|---|---:|---:|---:|---:|---:|---:|
| $\psi_{L,i}$ | LH Weyl (5D SMW) | $\mathbf{6}$ | $\mathbf{4}$ | $\mathbf{1}$ | $-1$ | 3 | $+1$ |
| $\psi_{R,i}^c$ | LH Weyl (5D SMW) | $\overline{\mathbf{6}}$ | $\mathbf{1}$ | $\mathbf{4}$ | $+1$ | 3 | $+1$ |
| $\mathcal{D}$ | LH Weyl (5D SMW) | $\mathbf{6}$ | $\mathbf{1}$ | $\mathbf{4}$ | $+11$ | 1 | $+1$ |
| $\mathcal{D}^c$ | LH Weyl (5D SMW) | $\overline{\mathbf{6}}$ | $\mathbf{1}$ | $\mathbf{4}$ | $-14$ | 1 | $+1$ |
| $\mathcal{E}$ | LH Weyl (5D SMW) | $\mathbf{6}$ | $\mathbf{4}$ | $\mathbf{1}$ | $-11$ | 1 | $+1$ |
| $\mathcal{E}^c$ | LH Weyl (5D SMW) | $\overline{\mathbf{6}}$ | $\mathbf{4}$ | $\mathbf{1}$ | $+14$ | 1 | $+1$ |
| $\eta_{1,2}$ | Complex scalar | $\mathbf{1}$ | $\mathbf{1}$ | $\mathbf{1}$ | $-12$ | 2 | $+1$ |
| $\rho$ | Complex scalar | $\mathbf{1}$ | $\mathbf{1}$ | $\mathbf{1}$ | $+3$ | 1 | $+1$ |
| $\Phi_R$ | Quat. real scalar | $\mathbf{1}$ | $\mathbf{4}$ | $\mathbf{4}$ | $0$ | 1 | $+1$ |
| $\Sigma_{15}$ | Complex scalar | $\overline{\mathbf{15}}$ | $\mathbf{1}$ | $\mathbf{1}$ | $+2$ | 1 | $+1$ |
| $\Delta_R$ | Complex scalar | $\overline{\mathbf{21}}$ | $\mathbf{1}$ | $\mathbf{10}$ | $-2$ | 1 | $+1$ |
| $\Sigma_{35}$ | Real scalar | $\mathbf{35}$ | $\mathbf{1}$ | $\mathbf{1}$ | $0$ | 1 | $+1$ |
| $S_L, S_R$ | Real scalars | $\mathbf{1}$ | $\mathbf{5},\mathbf{1}$ | $\mathbf{1},\mathbf{5}$ | $0$ | $1,1$ | $+1$ |
| $T_{L1,2}, T_{R1,2,3}$ | Real scalars | $\mathbf{1}$ | $\mathbf{10},\mathbf{1}$ | $\mathbf{1},\mathbf{10}$ | $0$ | $2,3$ | $+1$ |

All 17 multiplets are $\mathbb{Z}_2$-center neutral. All 4D anomalies vanish identically:
- $\mathrm{SU}(6)^3 = 3(4-4) + (4-4) + (4-4) = 0$;
- $\mathrm{SU}(6)^2\mathrm{U}(1)_X = 2[3(-1+1)+(11-14)+(-11+14)] = 0$;
- $\mathrm{USp}(4)_L^2\mathrm{U}(1)_X = 3[3(-1)+(-11+14)] = 0$;
- $\mathrm{USp}(4)_R^2\mathrm{U}(1)_X = 3[3(+1)+(11-14)] = 0$;
- $\mathrm{grav}^2\mathrm{U}(1)_X = 24[3(-1+1)+(11-14)+(-11+14)] = 0$;
- $\mathrm{U}(1)_X^3 = 24[3(-1+1)+(11^3-14^3)+((-11)^3-(-14)^3)] = 0$;
- Witten anomalies: $n(\mathbf{4}_L) = 30$ (even), $n(\mathbf{4}_R) = 30$ (even).

Symmetry-breaking chain: $\Sigma_{15}$ ($\langle\Sigma_{15}\rangle^{56}=v_{15}\sim M_{\rm GUT}$) breaks $\mathrm{SU}(6)\to\mathrm{SU}(4)_C\times\mathrm{SU}(2)'$ and gives $M\sim v_{15}$ to all colorless $(\mathbf{1},\mathbf{2}')$ exotics in $\psi_L,\psi_R^c$ via $\Sigma_{15}\psi_L\psi_L + \Sigma_{15}^*\psi_R^c\psi_R^c$ (zero mass to $\mathbf{4}_C$); $\Sigma_{35}$ (transforming as $\mathcal{CP}(\Sigma_{35})=+\Sigma_{35}^T$, covariant with $D_\mu\Sigma_{35}$ under $J: A_6\mapsto -A_6^T$, preserving $\langle\Sigma_{35}\rangle\propto\mathrm{diag}(1,1,1,-3,0,0)$ and forbidding $\mathrm{Tr}(\Sigma_{35}F_6\tilde{F}_6)$) breaks $\mathrm{SU}(4)_C\to\mathrm{SU}(3)_c\times\mathrm{U}(1)_{B-L}$ and splits $m_d\neq m_e$ via the real dim-5 operator $\Sigma_{35}\Phi_R\psi_L\psi_R^c/M_*$; $S_{L,R}$ and $T_{L1,2}, T_{R2,3}$ break $\mathrm{USp}(4)_{L,R}\to\mathrm{SU}(2)_{L,R}$ (leaving $\mathbb{Z}_2$ broken by $\langle\Phi_R\rangle_{33,44}=M_{3,4}\sim M_{\rm GUT}$, which also lifts the $X^{(1,2)}$ exotics in $\psi_{L,R}$); $T_{R1}$ along $T_{3R}=\mathrm{diag}(+1,-1,0,0)$ breaks $\mathrm{SU}(2)_R\to\mathrm{U}(1)_R$ and splits $m_u\neq m_d$ via the real dim-5 operator $Y_T\psi_L(\Phi_R T_{R1})\psi_R^c/M_*$. Note that plain $\mathcal{CP}(T_R)=+\Omega_4 T_R^*\Omega_4^{-1}$ flips $\mathrm{diag}(1,-1,0,0)\mapsto -\mathrm{diag}(1,-1,0,0)$, breaking plain $\mathcal{CP}$; instead, the gauge-equivalent transformation $\mathcal{CP}' = (U_{{\rm Weyl},L}, U_{{\rm Weyl},R})\circ\mathcal{CP}$ with $U_{\rm Weyl}=\mathrm{diag}(i\sigma_2,\mathbb{I}_2)\in\mathrm{USp}(4)$ (so $\Omega_{\rm eff}=U_{\rm Weyl}\Omega_4=\mathrm{diag}(-\mathbb{I}_2,i\sigma_2)$) preserves $\langle\Phi_R\rangle$, $\langle T_{R1}\rangle$, and $\langle S_R\rangle=\mathrm{diag}(i\sigma_2,-i\sigma_2)$, acts diagonally as $-\mathbb{I}_2$ on $(u,d)$, and leaves real $Y_T\psi_L^T\Omega_4(\Phi_R T_{R1})\psi_R^c/M_*$ strictly $\mathcal{CP}'$-invariant (verified in `verify_nb_uv.py` Section 1), with $\mathrm{Tr}(\Phi_R^\dagger\Phi_R T_{R1})\equiv 0$. Generating $m_t=138\,\mathrm{GeV}$ and $m_b=2.38\,\mathrm{GeV}$ at $v_\phi=174.10/\sqrt{2}=123.1\,\mathrm{GeV}$ requires $Y_{33}=0.570$ and $c_{T,33}(v_{T_{R1}}/M_*)=0.551$, i.e., $c_{T,33}=11.19$ at $v_{T_{R1}}=1.5\times 10^{16}\,\mathrm{GeV}$ ($0.049\,M_*$) or $c_{T,33}=5.60$ at $v_{T_{R1}}=3.0\times 10^{16}\,\mathrm{GeV}=M_c$ (both below $4\pi$). $\Delta_R$ along $(4,4; T_{3R}=+1)$ breaks $\mathrm{U}(1)_{B-L}\times\mathrm{U}(1)_R\to\mathrm{U}(1)_Y$ and generates $M_{\nu_R}$ via $\Delta_R\psi_R^c\psi_R^c$; $\eta_{1,2},\rho$ break $\mathrm{U}(1)_X$ and $\mathcal{CP}'$ at $v_\eta \sim 4\times 10^9\,\mathrm{GeV}$, $v_\rho \sim 2\times 10^8\,\mathrm{GeV}$; finally $\langle\Phi_R\rangle_{11,22} = v_\phi = 123.1\,\mathrm{GeV}$ breaks $\mathrm{SU}(2)_L\times\mathrm{U}(1)_Y\to\mathrm{U}(1)_{\rm em}$.

### 4.2 Exact Operator Enumeration (Dimensions 4–7)

Running `enumerate_operators()` in `verify_nb_uv.py` exhaustively checks every $\mathrm{U}(1)_X$-invariant fermion bilinear times products of $\{\eta, \eta^*, \rho, \rho^*\}$ (plus $\Sigma_{15}, \Delta_R$):

- **Dimension 4 (allowed):** $\eta_a \psi_{R,j}^c \mathcal{D}$, $\rho \mathcal{D}\mathcal{D}^c$, $\rho^*\mathcal{E}\mathcal{E}^c$, $\psi_{L,i}\Phi_R\psi_{R,j}^c$, $\Sigma_{15}\psi_L\psi_L$, $\Sigma_{15}^*\psi_R^c\psi_R^c$, $\Delta_R\psi_R^c\psi_R^c$. (All couplings real by $\mathcal{CP}$.) This is **strictly** the Nelson–Barr texture.
- **Dimension 5 (allowed, excluding insertions of real $q_X=0$ fields $\Sigma_{35}, S_{L,R}, T_{L,R}$):** **EMPTY ($\emptyset$)**. Zero dangerous dim-5 NB operators exist—even including $\Sigma_{15}$ and $\Delta_R$! (Attaching real $\Sigma_{35}, T_{R1}$ to $\psi_L\Phi_R\psi_R^c$ yields the real $m_d\neq m_e$ and $m_u\neq m_d$ splittings; attaching them to $\rho\mathcal{D}\mathcal{D}^c$ gives only real splittings of $M_U, M_D, M_{D^{(1,2)}}$.)
- **Dimension 6 (allowed $\mathrm{SU}(6)\times\mathrm{USp}(4)^2$-singlet bilinears):**
  - Dangerous for $\bar{\theta}$: (a) $\frac{c^{ij}_{ab}}{M_*^2}(\eta_a^*\eta_b)\psi_{L,i}\Phi_R\psi_{R,j}^c$, (b) $\frac{c'_{a,j}}{M_*^2}(\eta_a^*\rho)\psi_{L,j}\Phi_R\mathcal{D}^c$, (c) $\frac{c''_{ab}}{M_*^2}(\eta_a^*\eta_b)\rho\mathcal{D}\mathcal{D}^c$, (d) $\frac{c^E_{ab}}{M_*^2}(\eta_a^*\eta_b)\rho^*\mathcal{E}\mathcal{E}^c$.
  - Harmless (affect only real $M_{D,E}$ magnitudes or $B$-block): $|\rho|^2\rho\mathcal{D}\mathcal{D}^c$, $|\rho|^2\rho^*\mathcal{E}\mathcal{E}^c$, $|\rho|^2\psi_L\Phi_R\psi_R^c$, $(\eta_a^*\eta_b^*)\eta_c^*\psi_R^c\mathcal{D}$, $|\rho|^2\eta_a\psi_R^c\mathcal{D}$.
  - $\Sigma_{15}/\Delta_R$ dim-6 operators: $\psi_L\psi_L\Sigma_{15}(|\eta|^2,|\rho|^2)$, $\psi_R^c\psi_R^c\Sigma_{15}^*(|\eta|^2,|\rho|^2)$, $\psi_R^c\psi_R^c\Delta_R(|\eta|^2,|\rho|^2)$, $\psi_R^c\mathcal{D}^c\Sigma_{15}^*(\eta^*\rho)$, $\mathcal{D}\mathcal{D}\Sigma_{15}(\eta^2)$, $\psi_R^c\mathcal{D}^c\Delta_R(\eta^*\rho)$. None couples to colored quarks because $\langle\Sigma_{15}\rangle$ lies in $(\mathbf{1},\mathbf{2}')$ and $\langle\Delta_R\rangle$ lies in $(4,4; T_{3R}=+1)$.
- **Dimension 7 (nontrivial, excluding $|\eta|^2,|\rho|^2$ multiples of dim 5):** $\psi_R^c\mathcal{D}(\rho^*)^4$, $\mathcal{D}\mathcal{D}^c(\eta^*\rho^{*3})$, $\mathcal{E}\mathcal{E}^c(\eta\rho^3)$ — all suppressed by $(v_\rho/M_*)^3 \sim 10^{-28}$.
- **Phase-fixing pure-$(\eta,\rho)$ scalar operators ($\dim\le 6$):** The unique non-Hermitian operator is the dim-5 term $\frac{c_a}{M_*}\eta_a\rho^4 + \mathrm{h.c.}$ (which lifts the orthogonal global $\mathrm{U}(1)$ pseudo-Goldstone boson to $98.5\,\mathrm{TeV}$).
- **Dim-6 CP-odd gauge operator:** $\frac{c_F}{M_*^2} i(\eta_1^*\eta_2 - \eta_2^*\eta_1)\,\mathrm{Tr}(F_6\tilde{F}_6)$ is gauge- and $\mathcal{CP}$-invariant (real $c_F$), contributing $\delta\bar{\theta}_F = \frac{16\pi^2}{g_6^2}\frac{-2 c_F\mathrm{Im}(\eta_1^*\eta_2)}{M_*^2}$ in canonical normalization (or $\frac{8\pi^2}{g_6^2}\frac{|\mathrm{Im}(\eta_1^*\eta_2)|}{M_*^2} = 5.74\times 10^{-15}$ at the benchmark, $3.68\times 10^{-14}$ at $v_\eta=10^{10}\,\mathrm{GeV}$); both are $\ll 10^{-10}$.
- **SMEFT dim-6 proton decay:** All four classes ($QQQL \subset \psi_L^4$, $u^c u^c d^c e^c \subset (\psi_R^c)^4$, $QQ u^{c*} e^{c*}$ and $QL u^{c*} d^{c*} \subset \psi_L^2(\psi_R^{c*})^2$) carry $q_X = \pm 4 \neq 0$ and are strictly forbidden.

---

## 5. Explicit CP-Breaking Potential and Nelson–Barr CKM Matching

### 5.1 Strictly Real Scalar Potential $V(\eta_1,\eta_2,\rho)$

For the benchmark parameters $v_{\eta,0} = 3.0\times 10^9\,\mathrm{GeV}$, $v_{\rho,0} = 3.0\times 10^8\,\mathrm{GeV}$, $M_c = 3.0\times 10^{16}\,\mathrm{GeV}$, $M_* = 3.048\times 10^{17}\,\mathrm{GeV}$, with strictly real couplings ($m_1 = 1.2 v_{\eta,0}$, $m_2 = 1.0 v_{\eta,0}$, $m_{12}^2 = 0.15 v_{\eta,0}^2$, $m_{r,\rm eff}^2 = 0.004 v_{\eta,0}^2 + (0.8 v_{\rho,0})^2$, $\lambda_1=\lambda_2=0.5$, $\lambda_{12}=0.4$, $\lambda'_{12}=0.35$, $\lambda'_1=0.05$, $\lambda'_2=-0.05$, $\lambda_r=0.4$, $\lambda_{r1}=\lambda_{r2}=0.002$, $\lambda_{r12}=0$, $c_1=1.0$, $c_2=-0.7$):
- Global minimum (in $\mathrm{U}(1)_X$ gauge $\langle\rho\rangle \in \mathbb{R}_{>0}$):
  $$|\langle\eta_1\rangle| = 4.140\times 10^9\,\mathrm{GeV},\; \delta_1 = -2.5487\,\mathrm{rad}; \qquad |\langle\eta_2\rangle| = 3.772\times 10^9\,\mathrm{GeV},\; \delta_2 = -1.0330\,\mathrm{rad},$$
  $$\delta_{12} \equiv \delta_2 - \delta_1 = +1.5157\,\mathrm{rad}, \qquad \langle\rho\rangle = 1.964\times 10^8\,\mathrm{GeV}\;(\mathrm{Im}/\mathrm{Re} = 0.0).$$
- Strictly lower than CP-even minima: $V_{\rm CP\text{-}break}/v_{\eta,0}^4 = -2.176243 < V_{\rm CP\text{-}even}/v_{\eta,0}^4 = -1.052797$, with degenerate CP-conjugate vacuum $(\eta_1^*,\eta_2^*,\rho^*)$.
- Mass-squared spectrum ($6\times 6$ canonical Hessian): four heavy radial/relative-phase modes at $6.17\times 10^{16}$, $2.15\times 10^{19}$, $3.90\times 10^{19}$, and $4.62\times 10^{19}\,\mathrm{GeV}^2$ (all strictly positive); one exact eaten $\mathrm{U}(1)_X$ Goldstone mode ($-4.94\times 10^{13}\,\mathrm{GeV}^2$, zero within the $\mathcal{O}(10^{-6} v_\eta^2)$ finite-difference Hessian floor); and one heavy pseudo-Goldstone mode lifted by $\frac{c_a}{M_*}\eta_a\rho^4 + \mathrm{h.c.}$ to $m_a = 9.846\times 10^4\,\mathrm{GeV}$ ($98.5\,\mathrm{TeV}$), independently confirmed by isolated 1D curvature $m_{a,\rm num} = 9.845\times 10^4\,\mathrm{GeV}$ (while $V_{\rm dim\le 4}$ is flat along $a$ to $<10^{-13} v_{\eta,0}^4$).

### 5.2 Exact $4\times 4$ Nelson–Barr Mass Matrix Matching

Setting $y_D = 1.0\times 10^{-4}$ and $y_E = 1.0$ gives $M_U = M_D = y_D\langle\rho\rangle = 1.964\times 10^4\,\mathrm{GeV}$ and $M_E = y_E\langle\rho\rangle = 1.964\times 10^8\,\mathrm{GeV}$. Taking real couplings $f_1 = (1.2, 1.8, 0.4)\times 10^{-5}$, $f_2 = (0.3, 0.9, 1.9)\times 10^{-5}$ gives $B_u = -B_d = f_1\langle\eta_1\rangle + f_2\langle\eta_2\rangle$ with $|B| = 1.232\times 10^5\,\mathrm{GeV}$ ($|B|/M_D = 6.27$, inside the perturbative $d$-mediation window $2 \lesssim |\xi/m_\psi| \ll 10^3$ of [2105.09122](https://arxiv.org/abs/2105.09122)). Fitting real $3\times 3$ matrices $m_u, m_d$ (with $\det m_u > 0, \det m_d > 0$) via exact SVD of the $4\times 4$ block-triangular matrices
$$\mathbb{M}_u = \begin{pmatrix} m_u & 0 \\ B_u & M_U \end{pmatrix}, \qquad \mathbb{M}_d = \begin{pmatrix} m_d & 0 \\ B_d & M_D \end{pmatrix}$$
reproduces (fit residual cost $1.41\times 10^{-18}$):
- Light quark masses at $\mu = M_D$: $(m_u, m_c, m_t) = (1.10\times 10^{-3}, 0.520, 138.0)\,\mathrm{GeV}$, $(m_d, m_s, m_b) = (0.00240, 0.0470, 2.38)\,\mathrm{GeV}$, heavy $(U, D) = 1.248\times 10^5\,\mathrm{GeV}$.
- CKM moduli:
  $$|V_{\rm CKM}| = \begin{pmatrix} 0.97435 & 0.22500 & 0.00373 \\ 0.22487 & 0.97349 & 0.04180 \\ 0.00849 & 0.04110 & 0.99912 \end{pmatrix}.$$
- Weak CP violation: $J_{\rm CKM} = 3.0800\times 10^{-5}$, $\gamma_{\rm CKM} = 1.1235\,\mathrm{rad}$ (target $1.14\,\mathrm{rad}$).
- Tree-level strong CP phase: $|\arg\det(\mathbb{M}_u\mathbb{M}_d)| = 5.55\times 10^{-17}\,\mathrm{rad}$ (machine zero), and $\det(M_{\mathcal{E}}) = (y_E v_\rho)^4 > 0$.
- CKM unitarity deviation: $\max|V^\dagger V - \mathbb{I}_3| = 6.59\times 10^{-7}$.

---

## 6. Complete Quantitative $|\bar{\theta}|$ Budget, Convergence, and Stability

All dim-6 contributions are evaluated both via $\delta\bar{\theta} = \mathrm{Im}\,\mathrm{Tr}(\mathbb{M}^{-1}\delta\mathbb{M})$ and by exact nonlinear $4\times 4$ complex determinant evaluation ($\arg\det(\mathbb{M}_u+\delta\mathbb{M}_u) + \arg\det(\mathbb{M}_d+\delta\mathbb{M}_d) + 4\,\mathrm{Im}(\delta M_E/M_E)$) for random real Wilson coefficients $c_i \in [-1, 1]$. Note that the 1-loop BBP/Alves–Nishi contribution ([2506.03257](https://arxiv.org/abs/2506.03257) Eqs. (64), (94), (114)) is evaluated by explicitly projecting out the exact analytic $\mathrm{U}(1)_X$ Goldstone $g_X$ and the orthogonal pNGB $u_{\rm pNGB}$ (both strictly orthogonal to $\gamma'$ to $<10^{-12}$, avoiding float64 eigenvector roundoff in `eigh(M2_6)`), diagonalizing $M_6^2$ on the exact 4D massive complement via SVD, including the $|\rho|^2\mathrm{Tr}(\Phi_R^\dagger\Phi_R)$ portal coupling $\gamma_r$, and multiplying by $2$ for $u+d$ in $\mathbf{4}_R$. The underlying 1-loop Euclidean integral is independently verified against partial fractions to relative error $4.87\times 10^{-12}$. Evaluating the 1-loop logarithm with the physical VLQ mass $M_{\rm VLQ} = \sqrt{M_D^2 + |B|^2} = 1.248\times 10^5\,\mathrm{GeV}$ instead of bare $M_D = 1.964\times 10^4\,\mathrm{GeV}$ lowers the 1-loop threshold by 15% ($1.22\times 10^{-11}$ vs $1.44\times 10^{-11}$, ratio $0.848$).

| Contribution (benchmark: $M_c=3\times 10^{16}$, $M_*=3.05\times 10^{17}$, $|\eta_1|=4.14\times 10^9$, $|\eta_2|=3.77\times 10^9$, $\rho=1.96\times 10^8$, $M_D=M_U=1.96\times 10^4$, $M_{\rm VLQ}=1.25\times 10^5$, $M_E=1.96\times 10^8\,\mathrm{GeV}$) | Median $|\delta\bar{\theta}|$ | 95th percentile |
|---|---:|---:|
| (a) Dim-6 $(\eta_a^*\eta_b)\psi_{L,i}\Phi_R\psi_{R,j}^c / M_*^2$ | $3.93\times 10^{-12}$ | $1.06\times 10^{-11}$ |
| (b) Dim-6 $(\eta_a^*\rho)\psi_{L,j}\Phi_R\mathcal{D}^c / M_*^2$ | $5.58\times 10^{-13}$ | $1.18\times 10^{-12}$ |
| (c) Dim-6 $(\eta_a^*\eta_b)\rho\mathcal{D}\mathcal{D}^c / M_*^2$ | $1.98\times 10^{-12}$ | $5.24\times 10^{-12}$ |
| (d) Dim-6 $(\eta_a^*\eta_b)\rho^*\mathcal{E}\mathcal{E}^c / M_*^2$ | $3.93\times 10^{-16}$ | $1.04\times 10^{-15}$ |
| (e) Dim-6 $i(\eta_1^*\eta_2-\eta_2^*\eta_1)\mathrm{Tr}(F_6\tilde{F}_6)/M_*^2$ | $5.74\times 10^{-15}$ (2$\times$ $2.30\times 10^{-14}$ canon.) | $3.68\times 10^{-14}$ at $v_\eta=10^{10}$ |
| **Total dim-6 (exact $4\times 4$ det $+\mathcal{E}$)** | **$4.43\times 10^{-12}$** | **$1.22\times 10^{-11}$** (max $1.96\times 10^{-11}$) |
| 1-loop BBP/Alves–Nishi, $\gamma=(1.0, 0.8, 0.5)$, $\gamma_r=0$ | $1.44\times 10^{-11}$ | ($\gamma_r=+1$: $1.44\times 10^{-11}$; $-1$: $1.45\times 10^{-11}$; $\gamma_r$-only: $4.42\times 10^{-14}$) |
| 1-loop BBP/Alves–Nishi, $\gamma=(1.0, 0.8, 0.5)$ with $M_{\rm VLQ}$ | $1.22\times 10^{-11}$ | (ratio $0.848$ vs bare $M_D$) |
| 1-loop BBP/Alves–Nishi, $\gamma=(0.5, 0.4, 0.25)$, $\gamma_r=0$ | $7.21\times 10^{-12}$ | — |
| 1-loop BBP heavy $(3,4)$ block ($M_{\rm GUT}=10^{16}$) | $4.53\times 10^{-24}$ | — |
| 2-loop Dine–Draper estimate ($\gamma_{\eta^4}=1$, $g_6^2(M_c)=2.31$, [1506.05433](https://arxiv.org/abs/1506.05433) Eq. (12)) | $\sim 1.15\times 10^{-13}$ | — |
| 3-loop irreducible Valenti–Vecchi estimate ([2105.09122](https://arxiv.org/abs/2105.09122)) | $\sim 1.09\times 10^{-13}$ | — |
| **Combined dim-6 + 1-loop** ($N=10^4$, $c_i, \gamma_{ij}, \gamma_r\in[-1,1]$) | **$4.45\times 10^{-11}$** | **$1.14\times 10^{-10}$** ($P(<10^{-10}) = 0.8970$) |

### 6.1 Monte Carlo Convergence Check (dim-6 + 1-loop, $c_i, \gamma_{ij}, \gamma_r \in [-1,1]$)

| Sample size $N$ | Median $|\bar{\theta}|$ | 95th percentile | $P(|\bar{\theta}| < 10^{-10})$ |
|---:|---:|---:|---:|
| 1,000 | $4.2994\times 10^{-11}$ | $1.1496\times 10^{-10}$ | 0.9010 |
| 3,000 | $4.3704\times 10^{-11}$ | $1.1495\times 10^{-10}$ | 0.8963 |
| 10,000 | $4.3808\times 10^{-11}$ | $1.1364\times 10^{-10}$ | 0.9012 |
| 30,000 | $4.3808\times 10^{-11}$ | $1.1308\times 10^{-10}$ | 0.9024 |

### 6.2 Parametric Stability Window ($M_*=3.05\times 10^{17}\,\mathrm{GeV}$, $v_\rho=0.1 v_\eta$, $y_d=1.38\times 10^{-5}$, $\gamma=1$)

| $v_\eta$ (GeV) | $M_D$ (GeV) | $y_D$ | $\delta\bar{\theta}_{\rm dim6}^{m_d}$ | $\delta\bar{\theta}_{\rm dim6}^{M_D}$ | $\delta\bar{\theta}_{\rm 1\text{-}loop}$ | $\max$ | Safe ($<10^{-10}$)? |
|---:|---:|---:|---:|---:|---:|---:|---|
| $1.0\times 10^9$ | $1.0\times 10^4$ | $1.0\times 10^{-4}$ | $7.80\times 10^{-13}$ | $1.08\times 10^{-13}$ | $2.92\times 10^{-11}$ | $2.92\times 10^{-11}$ | **YES** |
| $3.0\times 10^9$ | $1.0\times 10^4$ | $3.3\times 10^{-5}$ | $7.02\times 10^{-12}$ | $2.91\times 10^{-12}$ | $3.55\times 10^{-12}$ | $7.02\times 10^{-12}$ | **YES** |
| $3.0\times 10^9$ | $3.0\times 10^4$ | $1.0\times 10^{-4}$ | $7.02\times 10^{-12}$ | $9.69\times 10^{-13}$ | $2.92\times 10^{-11}$ | $2.92\times 10^{-11}$ | **YES** |
| $1.0\times 10^{10}$ | $3.0\times 10^4$ | $3.0\times 10^{-5}$ | $7.80\times 10^{-11}$ | $3.59\times 10^{-11}$ | $2.90\times 10^{-12}$ | $7.80\times 10^{-11}$ | **YES** |
| $1.0\times 10^{10}$ | $1.0\times 10^5$ | $1.0\times 10^{-4}$ | $7.80\times 10^{-11}$ | $1.08\times 10^{-11}$ | $2.92\times 10^{-11}$ | $7.80\times 10^{-11}$ | **YES** |
| $1.0\times 10^9$ | $3.0\times 10^4$ | $3.0\times 10^{-4}$ | $7.80\times 10^{-13}$ | $3.59\times 10^{-14}$ | $2.37\times 10^{-10}$ | $2.37\times 10^{-10}$ | no |
| $3.0\times 10^9$ | $1.0\times 10^5$ | $3.3\times 10^{-4}$ | $7.02\times 10^{-12}$ | $2.91\times 10^{-13}$ | $2.90\times 10^{-10}$ | $2.90\times 10^{-10}$ | no |

Note that even with $\mathcal{O}(1)$ Higgs-portal couplings ($\gamma \sim 1$) and generic $\mathcal{O}(1)$ 5D-Planck-suppressed Wilson coefficients, a stable window spans $v_\eta \sim 10^9$–$10^{10}\,\mathrm{GeV}$ and $M_D \sim 10^4$–$10^5\,\mathrm{GeV}$ (safe from LHC VLQ bounds $m_B > 1.49\,\mathrm{TeV}$ cited in [2506.03257](https://arxiv.org/abs/2506.03257)).

---

## 7. Perturbativity, 1-Loop RG Running, and 5D NDA Check

Using SM inputs $\alpha_3^{-1}(M_Z)=1/0.1180$, $\alpha_2^{-1}(M_Z)=1/0.03381$, $\alpha_Y^{-1}(M_Z)=1/0.01017$ and thresholds $M_D = 1.964\times 10^4$, $M_E = 1.964\times 10^8$, $M_{Z_X} = 1.0\times 10^8$, $M_{\rm GUT} = 1.0\times 10^{16}$, $M_c = 3.0\times 10^{16}$, $M_* = 3.048\times 10^{17}\,\mathrm{GeV}$ ($M_*/M_c = 10.16$):

- At $M_D$: $(\alpha_3^{-1}, \alpha_2^{-1}, \alpha_Y^{-1}) = (14.46, 32.28, 92.49)$.
- At $M_E$: $(\alpha_3^{-1}, \alpha_2^{-1}, \alpha_Y^{-1}) = (16.90, 36.93, 74.00)$ ($\mathcal{D}$ adds 4 Dirac triplets, 0 doublets, $\sum Y^2 = 13/3$).
- At $M_{\rm GUT}$: $(\alpha_6^{-1}, \alpha_L^{-1}, \alpha_R^{-1}) = (6.55, 30.81, 29.00)$ with $\alpha_Y^{-1} = 33.36$ ($\mathcal{E}$ adds 4 Dirac triplets, 4 Dirac doublets, $\sum Y^2 = 4/3$; matched via $\alpha_R^{-1} = \alpha_Y^{-1} - \frac{2}{3}\alpha_3^{-1}$).
- Above $M_{\rm GUT}$ (computed directly from Table 4.1 via $b = \frac{11}{3}C_2 - \frac{2}{3}\sum_{\rm Weyl} T - \frac{1}{3}\sum_{\rm cplx} T - \frac{1}{6}\sum_{\rm real} T$):
  - $b_6 = 22 - \frac{2}{3}(20) - \frac{1}{3}(2 + 40) - \frac{1}{6}(6) = -\frac{19}{3}$ (since $\sum_{\rm Weyl} T_6 = (3\cdot 4 + 3\cdot 4 + 4 + 4 + 4 + 4)\cdot\frac{1}{2} = 20$);
  - $b_L = 11 - \frac{2}{3}(15) - \frac{1}{6}(4\cdot\frac{1}{2} + 1 + 6) = -\frac{1}{2}$;
  - $b_R = 11 - \frac{2}{3}(15) - \frac{1}{3}(21\cdot 3) - \frac{1}{6}(4\cdot\frac{1}{2} + 1 + 3\cdot 3) = -22$ (corrected from $-43/2$, adding the 3rd real $T_R$ in $\mathbf{10}_R$).
  At $M_c$, $(\alpha_6^{-1}, \alpha_L^{-1}, \alpha_R^{-1}) = (5.44, 30.72, 25.15)$.
- $\mathrm{U}(1)_X$ (normalized by $q_{\max} = 14$): taking $\tilde{g}_X(M_{Z_X}) = 0.12$ ($\tilde{\alpha}_X^{-1} = 872.7$), we get $\tilde{\alpha}_X^{-1}(M_c) = 711.4$. Note that `bX_low` and `bX_mid` conservatively retain the $M_{\rm GUT}$-lifted $(\mathbf{1},\mathbf{2}')$ and $(\mathbf{4}_C,\mathbf{2}'_{L,R})$ exotics (and include $\eta_{1,2}$ from $M_E$ rather than $v_\eta \sim 4\times 10^9\,\mathrm{GeV}$), so true $\mathrm{U}(1)_X$ running below $M_{\rm GUT}$ is slower.
- 5D NDA loop factors:
  - Simple estimate $g_4^2(M_*/M_c)/(8\pi)$ at $M_* = 3.048\times 10^{17}\,\mathrm{GeV}$: $\mathrm{SU}(6): 0.934$, $\mathrm{USp}(4)_L: 0.165$, $\mathrm{USp}(4)_R: 0.202$, $\mathrm{U}(1)_X$ (collective): $0.388$.
  - Non-Abelian collective 5D NDA factor $C_2(G) g_5^2 E / (24\pi^3)$:
    - Circle-volume normalization $L = 2\pi R$ ($M_* = 3.048\times 10^{17}\,\mathrm{GeV}$): $\mathrm{SU}(6): 1.189$, $\mathrm{USp}(4)_L: 0.105$, $\mathrm{USp}(4)_R: 0.129$, $\mathrm{U}(1)_X: 0.082$. Thus under the conservative $2\pi R$ norm, $\mathrm{SU}(6)$ reaches strong coupling slightly below $M_*$ at $\Lambda_{\mathrm{SU}(6)} \simeq M_*/1.189 = 2.56\times 10^{17}\,\mathrm{GeV}$ ($8.5\,M_c$), or stays $< 1$ all the way to $M_*$ if $M_c \gtrsim 4.5\times 10^{16}\,\mathrm{GeV}$ ($M_* = 3.49\times 10^{17}\,\mathrm{GeV}$, factor $0.981$).
    - Orbifold fundamental-domain volume $L = \pi R$ ($M_*^{(\pi R)} = (M_{\rm Pl}^2 M_c / \pi)^{1/3} = 3.840\times 10^{17}\,\mathrm{GeV}$): $\mathrm{SU}(6): 0.749$, $\mathrm{USp}(4)_L: 0.066$, $\mathrm{USp}(4)_R: 0.081$, $\mathrm{U}(1)_X: 0.052$ — all strictly $< 1$ at $M_*^{(\pi R)}$.
All four couplings remain perturbative from $M_Z$ to $M_c$ with no Landau poles.

---

## 8. Origin of Protection in Prior Completions and Open Questions

| Prior completion | Assumed UV input | Accounted for here? |
|---|---|---|
| [1506.05433](https://arxiv.org/abs/1506.05433) (Dine–Draper, BBP) | Exact CP, $\theta=0$, $\mathbb{Z}_N$ quality, suppressed $\gamma$ | Gauged $\mathcal{CP}=\Lambda_5\circ J$; $\theta_1^{(f)}\in\{0,2\pi\}$; anomaly-free $\mathrm{U}(1)_X$ kills all dim-5 ops; $\gamma\sim\mathcal{O}(1)$ allowed via $M_D/v_\eta\sim 10^{-5}$. |
| [2106.09108](https://arxiv.org/abs/2106.09108) (Valenti–Vecchi) | Exact CP, $\theta_{\rm QCD}=0$, $\theta_{\rm dark}=0$, real dim-6 UV ops | Gauged $\mathcal{CP}$ + $4\pi$ periodicity accounts for $\theta_1^{\rm bare}=0$ without needing an exotic confining sector. (EW hierarchy stays tuned here, unlike super-soft compositeness.) |
| [2212.03882](https://arxiv.org/abs/2212.03882) (Asadi–Homiller–Lu–Reece) | Exact CP, $\theta_{\rm UV}=0$, chiral $\mathrm{U}(1)_X$ | Lifted to 5D SMW + $G_4$ with $4\pi$ periodicity and exact $\mathcal{CP}$; no separate spectator $B$ pairs (uses $L\leftrightarrow R$-paired $\mathcal{D},\mathcal{E}$). |
| [2507.10680](https://arxiv.org/abs/2507.10680) (Vecchi) | Enlarged $4\pi$ periodicity in $G_4$ (no NB sector) | Embedded into explicit 5D gauged-$\mathcal{CP}$ chiral NB model; explicit $T^4$ caveat refined (complex $\Phi$ allows $\bar{\theta}_{\rm QCD}=\pi$ at $\theta_a=0$). |
| [2510.18951](https://arxiv.org/abs/2510.18951) (Benabou et al.) | Gauged $P/\mathrm{CP}$ in higher-D/string theory (no NB sector) | Realized explicitly for a chiral NB quark sector via 5D SMW fermions on $S^1/\mathbb{Z}_2$ with $\mathcal{CP}=\Lambda_5\circ J$. |
| [2507.15935](https://arxiv.org/abs/2507.15935), [2604.00166](https://arxiv.org/abs/2604.00166), [2610.30773](https://arxiv.org/abs/2610.30773) | Exact CP, $\theta_{\rm UV}=0$ (or $\pi$), extra $\mathbb{Z}_2$/$\mathrm{U}(1)$ | UV origin of exact CP and $\theta_1^{\rm bare}=0\bmod 2\pi$ made explicit. |

**Note on 6D connected-group embedding:** If one attempts to replace the disconnected $\mathbb{Z}_2^J$ outer automorphism by an inner automorphism of $[\mathrm{SO}(12)\times\mathrm{USp}(8)]/\mathbb{Z}_2$ on $T^2/\mathbb{Z}_2$ (with $P_{12}=\mathrm{diag}(i\mathbb{I}_6,-i\mathbb{I}_6)$, $P_8=\mathrm{diag}(\mathbb{I}_4,-\mathbb{I}_4)$), one 6D SMW fermion in $(\mathbf{12},\mathbf{8})$ cleanly produces one chiral 4D generation $(\mathbf{6},\mathbf{4}_L,\mathbf{1})\oplus(\overline{\mathbf{6}},\mathbf{1},\mathbf{4}_R)$ with inner $\mathcal{CP}$, **but** for $N_g=3$ generations the irreducible 6D $\mathrm{USp}(8)$ box anomaly is $A_{\mathrm{USp}(8)} = 3\times\frac{1}{2}\times 12 = 18 \equiv 2 \pmod 4$, which cannot be canceled by any small $\mathbb{Z}_2$-even representation (since $\mathbf{8}$ is $\mathbb{Z}_2$-odd, $\mathbf{27}$ has $A=0$, $\mathbf{36}$ has $A=16$, $\mathbf{42}$ has $A=-16$, and $\mathbf{12}\otimes\mathbf{48}$ gives $-60$). Finding a fully anomaly-free 6D or 10D string completion (with moduli stabilization) remains open.

---

## References (All Opened Directly)

- M. Dine, P. Draper, *Challenges for the Nelson–Barr Mechanism*, JHEP 08 (2015) 132, [arXiv:1506.05433](https://arxiv.org/abs/1506.05433).
- A. Valenti, L. Vecchi, *The CKM Phase and $\bar{\theta}$ in Nelson–Barr Models*, JHEP 07 (2021) 203, [arXiv:2105.09122](https://arxiv.org/abs/2105.09122).
- A. Valenti, L. Vecchi, *Super-Soft CP Violation*, JHEP 07 (2021) 152, [arXiv:2106.09108](https://arxiv.org/abs/2106.09108).
- P. Asadi, S. Homiller, Q. Lu, M. Reece, *Chiral Nelson–Barr Models: Quality and Cosmology*, PRD 107 (2023) 115012, [arXiv:2212.03882](https://arxiv.org/abs/2212.03882).
- F. Feruglio, A. Marrone, A. Strumia, A. Titov, *Solving the strong CP problem in string-inspired theories with modular invariance*, [arXiv:2505.20395](https://arxiv.org/abs/2505.20395).
- G. H. S. Alves, C. C. Nishi, *Effective description of Nelson–Barr models and the theta parameter*, JHEP 09 (2025) 162, [arXiv:2506.03257](https://arxiv.org/abs/2506.03257).
- L. Vecchi, *When CP requires $\bar{\theta}=0$, not $\bar{\theta}=\pi$*, [arXiv:2507.10680](https://arxiv.org/abs/2507.10680).
- C. Csáki, S. Homiller, T. Youn, *Strong CP from a Hidden Chiral Condensate*, JHEP 03 (2026) 220, [arXiv:2507.15935](https://arxiv.org/abs/2507.15935).
- J. N. Benabou, A. Hook, C. A. Manzari, H. Murayama, B. R. Safdi, *Clearing up the Strong CP problem*, [arXiv:2510.18951](https://arxiv.org/abs/2510.18951).
- C. Murgui, *A Pati–Salam realization of the Nelson–Barr mechanism*, PRD 114 (2026) 055012, [arXiv:2604.00166](https://arxiv.org/abs/2604.00166).
- G. H. S. Alves, C. C. Nishi, L. Vecchi, *Nelson–Barr Models with Vector-Like Quark Doublets*, PRD 114 (2026), [arXiv:2604.02506](https://arxiv.org/abs/2604.02506).
- X.-G. Liu, M. Ratz, A. Stewart, *Strong $\mathcal{CP}$ and Quark Mass Hierarchies from Modular Invariance*, [arXiv:2608.13796](https://arxiv.org/abs/2608.13796).
- W.-Y. Ai, *Status of the strong CP problem*, [arXiv:2609.00620](https://arxiv.org/abs/2609.00620).
- N. Yokozaki, *Safety of dynamical SUSY breaking and gaugino condensation in models of spontaneous CP violation*, [arXiv:2610.08002](https://arxiv.org/abs/2610.08002).
- C. Arzate, J. Iascau, *A Chiral Nelson–Barr Relaxion*, [arXiv:2610.30773](https://arxiv.org/abs/2610.30773).
