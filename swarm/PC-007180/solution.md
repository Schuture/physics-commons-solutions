# Symmetry-Restored Deformed Bogoliubov Coupled Cluster ($P^N P^J_{KK} P^\pi$-BCCSD) for Nuclear Parity Doublets

**Problem:** PC-007180 (*Symmetry-restored deformed Bogoliubov coupled cluster for nuclear parity doublets*)  
**Verdict:** `partial` (self-contained formal construction, polynomial-scaling implementation, exact Fock-space algebraic verification, and systematic benchmarks on schematic pairing-plus-octupole and 3D spherical actinide-like models including odd-$A$ $K^\pi=\tfrac{1}{2}^\pm$ parity doublets and Schiff-like transition matrix elements; full *ab initio* $^{225}\mathrm{Ra}$ with chiral $NN+3N$ forces, $e_{\max}\ge 12\text{--}14$, $W_{>2}$ / exact disentanglement, and shape-fluctuation mixing remains open).

---

## 1. Literature Triage and Scope

All citations below were directly opened and inspected (cached in `.tmp/PC-007180/papers/`); no unread arXiv IDs are cited.

| Paper | Venue / Date | Key Content Inspected | Gap Remaining for PC-007180 |
|---|---|---|---|
| Engel, [arXiv:2501.02744](https://arxiv.org/abs/2501.02744) | *Annu. Rev. Nucl. Part. Sci.* (Jan 2025) | Sec. 4.5 Eq. (28): rigid-rotor Schiff moment $S = -2\frac{J}{J+1}\frac{\langle S_z\rangle_{\mathrm{int}}\langle V_{PT}\rangle_{\mathrm{int}}}{\Delta E}$; Table 5 ($^{225}\mathrm{Ra}$); Sec. 5.3 explicitly notes quasiparticle CC *"has been developed [104, 105], but not yet combined with the version that allows deformation."* | No deformed symmetry-restored BCC formalism or implementation. |
| Zhou, Yao, Engel, Meng, [arXiv:2507.01369](https://arxiv.org/abs/2507.01369) | v2 Aug 2026 (v1 Jul 2025) | Abstract: MR-CDFT beyond-mean-field study of $^{225}\mathrm{Ra}$, $^{229}\mathrm{Th}$, $^{229}\mathrm{Pa}$ with symmetry restoration and quadrupole–octupole shape mixing; collective shape fluctuations reduce Schiff moments *"by factors of two to four."* | DFT/CDFT energy density functional, not *ab initio* Bogoliubov CC. |
| Hagen, Bally, Papenbrock, [arXiv:2610.13449](https://arxiv.org/abs/2610.13449) | Oct 9, 2026 | Octupole-constrained **fixed-number** axial HF + CCSD with $P^{J\pi} = P^J P^\pi$, Eq. (13) $P^\pi = \sum_{\Theta=0,\pi}\omega_\Theta^\pi e^{i\Theta\hat N_-}$, Eq. (15) disentangled $W_0+W_1+W_2$, 20-point Gauss–Legendre $\beta$ mesh on $^{20}\mathrm{Ne}$ bands. | No pairing / Bogoliubov quasiparticles / $P^N$; no odd-$A$ nuclei; no $P$-odd/$PT$-odd doublet transition matrix elements or Schiff moments. |
| Hagen, Papenbrock, [arXiv:2611.26404](https://arxiv.org/abs/2611.26404) | Nov 19, 2026 | Fixed-number axial HF + EOM-CCSD + $P^J_{KK'}$ for positive/negative-parity bands in $^{34}\mathrm{Mg}$. | No pairing / BCC / $P^N$; no parity-violating transition matrix elements. |
| Marino et al., [arXiv:2512.17311](https://arxiv.org/abs/2512.17311) | v2 Feb 27, 2026 | Compares deformed CCSD, spherical BCCSD, and 2PA/2PR-EOM-CC; Eq. (19) $\Omega = H - \lambda_N N - \lambda_Z Z$; Sec. IV: *"a unified treatment that incorporates both deformation and pairing correlations within a single many-body framework remains desirable."* | No deformed symmetry-restored BCC. |
| Aytekin, Bally, Tichai, [arXiv:2612.26264](https://arxiv.org/abs/2612.26264) | Dec 16, 2026 | Deformed CCSD+$\Lambda$-CCSD(T)+$\delta E_{\mathrm{PHF}}$ on Ne isotopes; final paragraph calls for *"a full-fledged projected CC framework ... to treat static and dynamic correlations on an equal footing and to target rotational bands in CC theory."* | Perturbative $\delta E_{\mathrm{PHF}}$, no pairing/BCC/$P^{NJ\pi}$. |
| Qiu, Henderson, Duguet, Scuseria, [arXiv:1810.11245](https://arxiv.org/abs/1810.11245) | *Phys. Rev. C* **99**, 044301 (2019; v2 Jan 2019) | One-sided ($\Lambda=0$) $P^N$-BCCSD (`PBCS-CCSD`) on the reduced BCS pairing Hamiltonian; App. D.2 proves angle-dependent BCC equations yield a constant connected Hamiltonian kernel (requiring Lie-algebra disentanglement $R(\varphi)=e^Xe^Ye^Z$). | $U(1)$ only, reduced BCS pairing only, no deformation/$P^J$/$P^\pi$, no bivariational $\Lambda$, no odd-$A$ or transition matrix elements. |
| Song, Henderson, Scuseria, [arXiv:2611.20108](https://arxiv.org/abs/2611.20108) | Nov 15, 2026 | Coherent $(T)$ and $+(T)$ triples corrections for molecular spin- and point-group-projected CCSD. | Fixed-$N$ electronic structure; no Bogoliubov pairing / $P^N$. |
| Ghosh, Henderson, Scuseria, [arXiv:2609.34128](https://arxiv.org/abs/2609.34128) | v2 Dec 14, 2026 | BCC theory for $\mathfrak{su}(2)$ spin/pairing Hamiltonians (abstract inspected). | Model $\mathfrak{su}(2)$ algebra, not nuclear $P^{NJ\pi}$-BCCSD for parity doublets. |
| Scalesi, Duguet, Somà, [arXiv:2608.28091](https://arxiv.org/abs/2608.28091) | Aug 28, 2026 | Deformed *ab initio* SCGF calculations toward $^{238}\mathrm{U}$ (abstract inspected). | Green's functions (unprojected), not projected BCC. |
| Duguet, [arXiv:1406.7183](https://arxiv.org/abs/1406.7183); Signoracci et al., [arXiv:1412.2696](https://arxiv.org/abs/1412.2696); Duguet & Signoracci, [arXiv:1512.02878](https://arxiv.org/abs/1512.02878) | 2014–2015 | Foundational formalisms for SBR-CC I ($SU(2)$), *ab initio* BCC, and SBR-CC II ($U(1)$). | Formal foundations without combined deformed $P^{NJ\pi}$ parity-doublet implementation. |
| Robledo, [arXiv:0901.3213](https://arxiv.org/abs/0901.3213); Bertsch & Robledo, [arXiv:1108.5479](https://arxiv.org/abs/1108.5479) | 2009, 2011 | Pfaffian formulas resolving the HFB overlap sign ambiguity, including quasiparticle-excited / blocked odd-$A$ states. | Mean-field HFB overlaps (used here inside BCC kernels). |

**Conclusion of triage:** PC-007180 is **partially resolved**, not already solved. No opened 2025–2026 paper implements combined $P^N P^J_{KK} P^\pi$-restored deformed BCCSD with odd-$A$ blocking and symmetry-violating parity-doublet transition matrix elements.

---

## 2. Formal Derivation of $P^N P^J_{KK} P^\pi$-BCCSD

### 2.1 Reference State, Broken Symmetries, and Cluster Ansatz

We work in an orthonormal single-particle basis $\{c_p^\dagger\}_{p=0}^{M-1}$ of definite parity $\pi_p\in\{+1,-1\}$ and angular-momentum projection $m_p$. The Bogoliubov quasiparticle transformation is (matching Signoracci et al. `1412.2696` and Qiu et al. `1810.11245`):
$$\beta = U^\dagger c + V^\dagger c^\dagger, \qquad \beta^\dagger = V^T c + U^T c^\dagger, \qquad c = U\beta + V^*\beta^\dagger, \qquad c^\dagger = V\beta + U^*\beta^\dagger,$$
with unitarity $U^\dagger U + V^\dagger V = I$ and $U^T V + V^T U = 0$. An axial symmetry-breaking HFB (or fixed-$N$ HF) vacuum $|\Phi\rangle$ satisfies $\beta_k|\Phi\rangle = 0$ for all $k$ and is diagonalized block-by-block in $(+\Omega,-\Omega)$ (`hfb.py:_diag_hfb_axial`) so every quasiparticle column carries an exact axial projection $m_k$ ($U_{pk}\neq 0 \Rightarrow m_p=m_k$; $V_{pk}\neq 0 \Rightarrow m_p=-m_k$):
- **Even-$A$ ($K=0$):** even number parity, $J_z|\Phi\rangle = 0$, breaking $U(1)$ (pairing), $SO(3)$ (quadrupole/octupole), and $\mathbb{Z}_2$ (parity, spontaneously or via $\lambda_3 Q_{30} + \lambda_1 Q_{10}$ with center-of-mass dipole constraint $\langle Q_{10}\rangle = 0$).
- **Odd-$A$ ($K = +\tfrac{1}{2}$):** self-consistent 1-quasiparticle blocking (`block_two_m=1`) swaps the lowest $m_k = +\tfrac{1}{2}$ column $(U_k, V_k) \leftrightarrow (V_k^*, U_k^*)$, giving odd number parity and exact $J_z|\Phi\rangle = +\tfrac{1}{2}|\Phi\rangle$ (verified $\mathrm{Var}(J_z) \le 3.5\times 10^{-31}$ in `exp_m1.json`).

The correlated intrinsic ket and bivariational bra are
$$|\Psi\rangle = e^{\mathcal{T}}|\Phi\rangle, \qquad \langle\tilde\Psi| = \langle\Phi|(1+\Lambda)e^{-\mathcal{T}},$$
with $\mathcal{T} = \mathcal{T}_1 + \mathcal{T}_2$ and $\Lambda = \Lambda_1 + \Lambda_2$ conserving $J_z$ ($\sum m_k = 0$) and preserving number parity (allowing parity-breaking excitations):
$$\mathcal{T}_1 = \tfrac{1}{2} t_{ab}\beta_a^\dagger\beta_b^\dagger, \quad \mathcal{T}_2 = \tfrac{1}{24} t_{abcd}\beta_a^\dagger\beta_b^\dagger\beta_c^\dagger\beta_d^\dagger, \quad \Lambda_1 = \tfrac{1}{2} \lambda_{ab}\beta_b\beta_a, \quad \Lambda_2 = \tfrac{1}{24} \lambda_{abcd}\beta_d\beta_c\beta_b\beta_a.$$
Unprojected BCCSD (or BCCD with $\mathcal{T}_1=\Lambda_1=0$) solves $\langle\Phi|\beta_b\beta_a e^{-\mathcal{T}}\Omega e^{\mathcal{T}}|\Phi\rangle = 0$, $\langle\Phi|\beta_d\beta_c\beta_b\beta_a e^{-\mathcal{T}}\Omega e^{\mathcal{T}}|\Phi\rangle = 0$ for the Routhian $\Omega = H - \mu \hat N - \lambda_1 Q_{10} - \lambda_3 Q_{30}$, and solves the dual $\Lambda$ equations by exact complex-step Jacobian (`pbcc.py`).

### 2.2 Multi-Symmetry Projection Operator

For $G = U(1)_N \times SU(2)_J \times \mathbb{Z}_{2,\pi}$ acting on an axial intrinsic state with exact $J_z = K$ and number parity $(-1)^N$:
$$P^{NJ\pi}_{MK} = P^N P^J_{MK} P^\pi,$$
with
$$P^N = \frac{1}{\pi}\int_0^\pi d\varphi\, e^{i\varphi(\hat N - N)} \quad (\text{exact when } (-1)^{\hat N}=(-1)^N),$$
$$P^J_{MK} = \frac{2J+1}{2}\int_0^\pi d\beta\,\sin\beta\, d^J_{MK}(\beta)\, e^{-i\beta \hat J_y} \quad (\text{for axial } J_z=K\text{, } \alpha,\gamma \text{ integrals are trivial}),$$
$$P^\pi = \frac{1}{2}\sum_{\Theta\in\{0,\pi\}} e^{i\Theta(\hat N_- - \frac{1-\pi}{2})} = \frac{1+\pi e^{i\pi\hat N_-}}{2},$$
where $\hat N_- = \sum_{\pi_p=-1} c_p^\dagger c_p$ (matching `2610.13449` Eq. (13)). Defining the group element $g = (\varphi,\beta,\Theta)$ and one-body rotation matrix $r(g) = e^{i\varphi} e^{-i\beta j_y} e^{i\Theta n_-}$, the Fock-space operator is $R(g) = \exp(\sum_{pq}[\ln r(g)]_{pq} c_p^\dagger c_q)$.

### 2.3 Sign-Free Pfaffian Norm Overlap and Holomorphic Disentanglement

Transforming $R(g)$ holomorphically to the quasiparticle basis (using $r(g)^{-1}$ and $r(g)^T$ rather than $r(g)^\dagger$ and $r(g)^*$, so the expressions remain analytic for complex gauge/parity contours) gives $R\beta R^{-1} = \mathcal{A}\beta + \mathcal{B}\beta^\dagger$ and $R\beta^\dagger R^{-1} = \bar{\mathcal{B}}\beta + \bar{\mathcal{A}}\beta^\dagger$, with
$$\mathcal{A}(g) = U^\dagger r^{-1} U + V^\dagger r^T V, \qquad \mathcal{B}(g) = U^\dagger r^{-1} V^* + V^\dagger r^T U^*,$$
$$\bar{\mathcal{B}}(g) = V^T r^{-1} U + U^T r^T V, \qquad \bar{\mathcal{A}}(g) = V^T r^{-1} V^* + U^T r^T U^*.$$
Whenever $\mathcal{A}(g)$ is invertible, the holomorphic Balian–Brézin / Thouless disentanglement reads (`1810.11245` App. D.2, Eq. (92); `qpalg.py:bogoliubov_rotation_disentangle`):
$$R(g) = n(g)\, e^{X(g)}\, e^{Y(g)}\, e^{Z(g)},$$
where $n(g) = \langle\Phi|R(g)|\Phi\rangle$, $X(g) = \tfrac{1}{2} X_{ab}\beta_a^\dagger\beta_b^\dagger$ with $X = -\mathcal{A}^{-1}\mathcal{B}$ (skew-symmetrized), $D(g) = \mathcal{A}(g)^{-1} = e^{Y_{11}}$ acts via $e^{Y(g)}\beta_a^\dagger e^{-Y(g)} = \sum_b D_{ba}(g)\beta_b^\dagger$, and $Z(g) = \tfrac{1}{2} Z_{ab}\beta_a\beta_b$ with $Z = -\bar{\mathcal{B}}\mathcal{A}^{-1}$ (skew-symmetrized; verified against full Fock-space action $R e^{\mathcal{T}}|\Phi\rangle = n e^{W_0} e^{\hat{\mathcal{T}}}|\Phi\rangle$ to `1.50e-09` in `tests_verify.py`).

To eliminate the Onishi square-root sign ambiguity (`0901.3213`, `1108.5479`), `qpalg.py:bogoliubov_overlap_pfaffian` evaluates $n(g) = \langle\Phi|R(g)|\Phi\rangle$ via Bloch–Messiah canonical reduction of $(U,V)$ and the Wick Pfaffian identity $\mathrm{Pf}(S(r))/\mathrm{Pf}(S(I))$ (Parlett–Reid partial pivoting), which is valid for even-$A$, odd-$A$ blocked, mixed empty/full/paired, and complex non-unitary rotations without branch tracking (`tests_verify.py`: errors $3.55\times 10^{-16}\text{--}5.90\times 10^{-16}$).

### 2.4 Linear-Thouless Homotopy, Pole Structure, and Disentangled Kernels

Using $R(g) e^{\mathcal{T}}|\Phi\rangle = n(g) e^{X(g)} e^{Y(g)} e^{Z(g)} e^{\mathcal{T}}|\Phi\rangle$, one defines the disentangled cluster operator
$$e^{Z(g)} e^{\mathcal{T}}|\Phi\rangle = e^{W_0(g) + W_1(g) + W_2(g) + W_3(g) + \cdots}|\Phi\rangle,$$
and the similarity-transformed operator $\hat{\mathcal{T}}(g) = X(g) + e^{Y(g)} W_{>0}(g) e^{-Y(g)}$ (`apply_D_to_T`).

**Pole and monodromy obstacle of angle-contour ODEs:** Integrating the differential equation along the physical gauge angle $\varphi\in[0,\pi]$ crosses quasiparticle poles at $\mathrm{Re}\,\varphi=\pi/2$, $\mathrm{Im}\,\varphi = \tfrac{1}{2}\ln\frac{v_p^2}{1-v_p^2}$, and integrating along $\Theta\in[0,\pi]$ crosses negative-parity poles near $\Theta=\pi/2$, causing quadratic Riccati blowups or spurious complex monodromy in truncated $W_{\le 2}$ (Sec. 5.4).

**Linear-Thouless homotopy (`pbcc_kernels.py:integrate_linear_Z`):** Instead of integrating along the group parameter $(\varphi,\beta,\Theta)$, at each quadrature point $g$ we compute the exact finite endpoint matrix $Z(g)$ directly from $r(g)$ and integrate the straight-line homotopy $\tilde Z(s) = s\,Z(g)$ for $s\in[0,1]$:
$$\frac{dW}{ds}|\Phi\rangle = e^{-W(s)} Z(g) e^{W(s)}|\Phi\rangle, \qquad W(0) = \mathcal{T}_1 + \mathcal{T}_2.$$
Because $Z(g)$ is constant and finite at every non-nodal grid point, this bypasses all intermediate $\varphi=\pi/2$, $\Theta=\pi/2$, and $\beta$ poles, has identically zero monodromy ($Z(\pi)=0 \Rightarrow W(\pi)=W(0)$), preserves exact reality for real $(U,V,\mathcal{T},Z)$, and needs no Riccati step for $Z$. We pair it with the midpoint trapezoid gauge mesh $\varphi_k = \pi(k+\tfrac{1}{2})/n_\varphi$ (avoiding $\varphi=\pi/2$ for even $n_\varphi$) and Gauss–Legendre $\beta_j\in(0,\pi)$ (avoiding the odd-$A$ $K=\tfrac{1}{2}$ node $\langle\Phi_{1/2}|e^{-i\pi J_y}|\Phi_{1/2}\rangle = 0$ where the integrand vanishes cubically as $\mathcal{O}((\pi-\beta)^3)$).

With $\Delta\mathcal{T}(g) = \hat{\mathcal{T}}(g) - \mathcal{T}$, every one- and two-body projected kernel takes the connected bivariational polynomial form (evaluated once per $(g,\mathcal{O})$ in `qpalg.py:bivariational_expectation` and `pbcc_kernels.py:compute_fast_kernels_m1`):
$$\mathcal{N}(g) = n(g)e^{W_0(g)}\langle\Phi|(1+\Lambda)e^{\Delta\mathcal{T}(g)}|\Phi\rangle,$$
$$\mathcal{O}(g) = n(g)e^{W_0(g)}\langle\Phi|(1+\Lambda)e^{\Delta\mathcal{T}(g)}\bigl(e^{-\hat{\mathcal{T}}(g)}\mathcal{O}_{\mathrm{qp}} e^{\hat{\mathcal{T}}(g)}\bigr)|\Phi\rangle,$$
where setting $\Lambda=0$ recovers the one-sided (`L0`) projection generalizing `1810.11245`, and keeping $\Lambda\neq 0$ gives the bivariational linear-response (`LR`) projection generalizing `2610.13449`. Because $P^{NJ\pi}$ commutes with the Hamiltonian, scalar expectation values use the right-projected kernel $\mathcal{O}^{NJ\pi}_{KK} / \mathcal{N}^{NJ\pi}_{KK}$.

### 2.5 Parity-Doublet Transition Matrix Elements and Schiff Moment

For a spherical tensor operator $\mathcal{O}_{\lambda\mu}$ connecting parity-doublet states $|J^\pi, M\rangle = P^{NJ\pi}_{MK}|\Psi\rangle/\sqrt{\mathcal{N}^{NJ\pi}_{KK}}$ (with $\pi'=-\pi$ for parity-odd operators $Q_{1\mu}, Q_{3\mu}, S_\mu, V_{PT}$), the Wigner–Eckart theorem in the Edmonds convention yields the rephasing-invariant reduced matrix element (`pbcc_kernels.py:extract_doublet_from_kernels`):
$$\langle J^{\pi'} \|\mathcal{O}_\lambda\| J^\pi\rangle = \frac{\sqrt{2J+1}}{\sqrt{\mathcal{N}^{NJ\pi'}_{KK}\,\mathcal{N}^{NJ\pi}_{KK}}}\sum_{\nu=-\lambda}^{\lambda} \langle J, K-\nu, \lambda, \nu \mid J, K\rangle \int dg\, w^{NJ\pi}_{K-\nu,K}(g)\,\mathcal{O}_{\lambda\nu}(g),$$
with lab-frame $M=J$ matrix elements $S_z^{\pi'\pi} = \frac{\langle J,J,1,0|J,J\rangle}{\sqrt{2J+1}}\langle J^{\pi'}\|S_1\|J^\pi\rangle$ and $V_{PT}^{\pi'\pi} = \frac{1}{\sqrt{2J+1}}\langle J^{\pi'}\|V_{PT}\|J^\pi\rangle$. The two-level parity-doublet Schiff moment is
$$S_{\mathrm{doublet}} = -\frac{S_z^{+-} V_{PT}^{-+} + V_{PT}^{+-} S_z^{-+}}{E_{\mathrm{opp}} - E_{\mathrm{gs}}} \quad (\text{or } + \leftrightarrow - \text{ when } \pi_{\mathrm{gs}}=-1),$$
benchmarked against the exact full sum-over-states linear response $S_{\mathrm{exact}} = \partial\langle S_z\rangle/\partial\lambda_{PT}|_{\lambda_{PT}=0} = \sum_{k\neq g}\frac{2\,\mathrm{Re}(\langle g|S_z|k\rangle\langle k|V_{PT}|g\rangle)}{E_g-E_k}$ (evaluated in the fixed $M_J = +\tfrac{1}{2}$ sector to avoid Kramers-partner sign flipping) and the rigid-rotor estimate $S_{\mathrm{RR}} = -2\frac{J}{J+1}\frac{\langle S_z\rangle_{\mathrm{int}}\langle V_{PT}\rangle_{\mathrm{int}}}{\Delta E_{\mathrm{exact}}}$ (`2501.02744` Eq. (28)).

### 2.6 Multi-Symmetry Collapse of Angle-Dependent BCC Equations

Generalizing Qiu et al. (`1810.11245` App. D.2) from $U(1)$ to $G=U(1)\times SU(2)\times\mathbb{Z}_2$: suppose instead of integrating the disentangled ODE, one attempted to determine $W(g)$ by solving the angle-dependent BCCSD equations $\langle\Phi^\mu|e^{-W(g)} H_Z(g) e^{W(g)}|\Phi\rangle = 0$ where $H_Z(g) = e^{Z(g)} H' e^{-Z(g)}$ (with $H' = H - \mu\hat N$ for the unrotated Routhian). Defining $W(g) = e^{-Y(g)}(\mathcal{T}(0) - X(g))e^{Y(g)} = D^{-1}(g)(\mathcal{T}(0) - X(g))$ yields $\hat{\mathcal{T}}(g) = \mathcal{T}(0)$, which satisfies both $h(g) = \langle\Phi|e^{-\mathcal{T}(0)} H e^{\mathcal{T}(0)}|\Phi\rangle = h(0)$ **and** vanishing excited residuals $r_1(g)=r_2(g)=0$ identically for all $g=(\varphi,\beta,\Theta)$. Hence one-sided (`L0`) projection collapses identically to unprojected BCCSD $E_{\mathrm{BCCSD}}(0)$, while bivariational (`LR`) projection collapses identically to unprojected $\Lambda$-BCCSD $E_{\mathrm{LR}}(0)$ (which equals $E_{\mathrm{BCCSD}}(0)$ for the Routhian $H'$, and differs by $\mu(N_{\mathrm{LR}}-N_{\mathrm{BCC}})$ when evaluating $H$). Direct Fock-space construction of $H_Z(g)$ confirms this to machine precision (Sec. 4.4).

---

## 3. Exact Fock-Space Algebraic Verification (`tests_verify.py`)

All tests run on 1 CPU core (`OMP_NUM_THREADS=1`, etc.) and pass (`exit 0`):

| Test | Result |
|---|---|
| Model 1 time-reversal symmetries (`Q10, Q20, Q30, S0` T-even; `V_PT` T-odd; `h` T-even) | `0.00e+00`, `0.00e+00`, `0.00e+00`, `0.00e+00`, `0.00e+00`, `1.11e-16` |
| Model 1 2-body rotational invariance (`Jx, Jy, Jz`) | `1.11e-16`, `1.11e-16`, `6.94e-18` |
| Canonical Fock Bogoliubov vacuum `max \|\|beta_k \|Phi>\|\|` | `8.17e-16` |
| Quasiparticle normal ordering (`1b`, `2b`) vs Fock space | `4.02e-15`, `4.18e-14` |
| `BCCSD` residuals (`1b`: `r0, r1, r2`; `2b`: `r0, r1, r2`) vs Fock space | `1.34e-15, 4.28e-15, 7.42e-15`; `6.40e-15, 6.55e-15, 6.38e-15` |
| Bivariational expectation (`2b`) vs Fock space | `9.49e-15` |
| Robledo Pfaffian overlap (`random_even`, `random_odd_blocked`, `mixed_emp_full_pair`) | `5.90e-16`, `3.55e-16`, `5.66e-16` |
| Riccati $Z$ generator vs direct matrix formula | `4.75e-11` |
| ODE $W_{\le 3}$ vs exact `e^Z e^T \|Phi>` ($M=6$) | `9.46e-10` |
| Full disentanglement `R e^T \|Phi> = n e^{W0} e^{\hat T} \|Phi>` | `1.50e-09` |
| `H_g = R H R^{-1}` and `R H e^T = H_g R e^T` | `1.91e-13`, `8.11e-09` |
| `PHFB` odd-$A$ $K=\tfrac{1}{2}$ kernel engine vs `exact_w_doublet_m1` (`n_beta=16`) | `err = 1.36e-15`, `\|<J^2>-3/4\| = 3.22e-15` |
| High-$Z$ (`v^2=1-1e-4..1-1e-6`) degenerate/complex canonical vacua (4 cases) | `1.39e-18` to `6.49e-18` |

*(Note: `fock_exact.py:fock_bogoliubov_vacuum` uses an exact canonical $\rho=V^*V^T$ + iterative Youla/Autonne skew-symmetric decomposition in its high-$Z$ branch—verified to $\le 6.49\times 10^{-18}$ on real-degenerate and complex rotated pairs, and `2.0e-19..3.4e-12` in independent stress tests—and asserts `max ||beta_k |Phi>|| < 1e-7` [using `tol=1e-10` on canonical occupations, so synthetic inputs right at `u ~ 1e-5` could hit that guarded `RuntimeError`], achieving `9.22e-16` on odd-$A$ blocked 3D HFB `hfb5` and `3.39e-10`/`6.71e-10` on Model 2 `chi3=0.55/0.45`. `pbcc_kernels.py:exact_w_doublet_m1` applies exact $M=K$ masking to `P_psi`, `P_braL`, and `P_phi` plus $P^J_{KK}$ to `P_phi`, matching the polynomial-scaling PHFB kernel engine to `1.36e-15`.)*

---

## 4. Model 2 Benchmarks: Deformed Pairing-Plus-Octupole ($P^N P^\pi$)

Parameters: `make_pairing_octupole_model(n_pairs=6, delta_eps=1.0, delta_pi=0.25, G=0.65, chi2=0.05)` ($M=12$, alternating parities, T-even $Q_2, Q_3, S_z$, T-odd P-odd $V_{PT}=\mathrm{diag}(A,-A)$). Data: `data/exp_m2.json` and `data/m2_odd_verified.json`.

### 4.1 Even-$A$ ($N=6$) Spontaneous $U(1)+\mathbb{Z}_2$ Phase-Transition Sweep

| $\chi_3$ | $\mathrm{Var}(N)_{\mathrm{HFB}}$ | $Q_{3,\mathrm{HFB}}$ | Exact $E_+$ ($\Delta E$) | HFB | BCCSD | PHFB $E_+$ | $W_{\le 2}$ L0 | $W_{\le 2}$ LR | ExW-LR $E_+$ ($\Delta E$) |
|---|---|---|---|---|---|---|---|---|---|
| `0.00` | `4.57` | `0.00` | `-2.4123` (`3.079`) | `-1.4248` | `-2.0486` | `-2.3483` | `-2.4451` | `-2.3003` | `-2.4149` (n/a) |
| `0.20` | `4.83` | `0.00` | `-3.4673` (`2.923`) | `-2.1895` | `-3.0361` | `-3.2911` | `-3.5129` | `-3.3141` | `-3.4699` (n/a) |
| `0.35` | `4.69` | `1.78` | `-4.5481` (`2.076`) | `-2.7932` | `-4.0441` | `-4.2126` | `-4.6063` | `-4.3449` (`E_-=+23.06`) | `-4.5454` (`2.974`) |
| `0.40` | `3.76` | `3.70` | `-4.9904` (`1.750`) | `-3.1470` | `-4.3375` | `-4.9277` | `-5.0137` | `-4.6696` | `-4.9259` (`1.838`) |
| `0.45` | `2.91` | `4.63` | `-5.4850` (`1.445`) | `-3.6671` | `-4.7279` | `-5.1830` | `-5.5428` | `-5.0802` | `-5.3983` (`1.396`) |
| `0.50` | `1.85` | `5.31` | `-6.0370` (`1.176`) | `-4.3311` | `-5.3300` | `-5.1949` | `-5.9981` | `-5.6065` | `-5.9359` (`1.091`) |
| `0.60` | `4.2e-10` | `5.99` | `-7.3123` (`0.767`) | `-6.0296` | `-6.8970` | `-6.0296` | `-7.0229` | `-7.7050` | `-7.2880` (`0.835`) |

*Key observation:* `ExW-LR` (exact untruncated $W$, isolating $T_{>2}$ error) tracks the exact ground-state energy across the entire spontaneous transition within `0.0026–0.1011` and reproduces $\Delta E$ cleanly for $\chi_3 \ge 0.40$. By contrast, $W_{\le 2}$-LR breaks down badly near the onset of octupole breaking ($\chi_3=0.35$, where `norm_m=0.0047`, producing $E_-=+23.06$) and overshoots at $\chi_3=0.60$ (`-7.7050` vs `-7.3123`), isolating $W_{>2}$ truncation as the dominant error source.

### 4.2 Projector Hierarchy, BCCD vs BCCSD, and $W_{\le 2}\to W_{\le 3}$ Truncation ($\chi_3=0.45$, $N=6$)

| Method | $E_+$ | $E_-$ | $\Delta E$ | $\mathrm{Var}(N)_+$ | $|Q_{3,+-}|$ | $|S_{z,+-}|$ |
|---|---|---|---|---|---|---|
| Exact | `-5.48504` | `-4.03992` | `1.4451` | `0` | `4.3944` | `3.7223` |
| Unproj HFB / BCCSD / BCCD | `-3.66713` / `-4.72793` / `-4.66825` | — | — | `2.909` / `1.179` / `1.199` | — | — |
| `PHFB` $P^N$ only | `-4.57418` | — | — | `-1.4e-14` | — | — |
| `PHFB` $P^\pi$ only | `-4.30431` | `-2.91079` | `1.3935` | `3.079` | `4.6519` | `4.0016` |
| `PHFB` $P^N P^\pi$ | `-5.18297` | `-3.88194` | `1.3010` | `-1.4e-14` | `5.0721` | `4.3235` |
| `BCCSD` $P^N$ only (`L0` / `LR`) | `-5.09548` / `-4.87536` | — | — | `0.084` / `0.498` | — | — |
| `BCCSD` $P^\pi$ only (`L0` / `LR`) | `-5.18319` / `-4.88636` | `-3.54280` / `-4.02005` | `1.6404` / `0.8663` | `1.366` / `1.352` | `3.3386` / `3.5501` | `2.8473` / `3.0355` |
| `BCCD` $P^N P^\pi$ $W_{\le 2}$ (`L0` / `LR`) | `-5.52276` / `-5.10609` | `-3.90959` / `-4.11137` | `1.6132` / `0.9947` | `0.202` / `0.614` | `3.6912` / `3.8080` | `3.1381` / `3.2711` |
| `BCCSD` $P^N P^\pi$ $W_{\le 2}$ (`L0` / `LR`) | `-5.54281` / `-5.08017` | `-4.00698` / `-4.15269` | `1.5358` / `0.9275` | `0.183` / `0.568` | `3.4401` / `3.4370` | `2.9063` / `2.9229` |
| `BCCD` $P^N P^\pi$ **exact-$W$** (`L0` / `LR` / `Var`) | `-5.51926` / `-5.43717` / `-5.43379` | `-3.98524` / `-3.95252` / `-3.94590` | `1.5340` / `1.4847` / `1.4879` | `0` | `4.1846` / `4.2400` / `4.5313` | `3.5581` / `3.6168` / `3.8636` |
| `BCCSD` $P^N P^\pi$ **exact-$W$** (`L0` / `LR` / `Var`) | `-5.55794` / `-5.39832` / `-5.40659` | `-4.04973` / `-4.00234` / `-3.98198` | `1.5082` / `1.3960` / `1.4246` | `0` | `3.9712` / `3.9286` / `4.3685` | `3.3579` / `3.3177` / `3.6886` |

- Note nonzero $\mathrm{Var}(N)_+ = 0.183$ (`L0`) / `0.568` (`LR`) under $W_{\le 2}$ truncation vs exact `0` in `PHFB` and `exact-W`, showing particle-number leakage comes purely from $W_{>2}$ (not from the gauge grid).
- **Direct $W_{\le 2} \to W_{\le 3}$ norm-kernel error** (vs exact Fock overlap at $N=6, \chi_3=0.45$):
  - $(\varphi,\Theta)=(\pi/4, 0)$: `3.175e-02` $\to$ `2.242e-03` (**14.2×** reduction)
  - $(0, \pi)$: `1.423e-01` $\to$ `2.049e-02` (**6.9×** reduction)
  - $(\pi/4, \pi)$: `4.373e-01` $\to$ `1.000e-01` (**4.4×** reduction)

### 4.3 Odd-$A$ ($N=5$) Parity-Doublet Schiff Moment

*(Note on provenance: `exp_m2.json` predates two fixes: (a) fixing `two_M=+1` in exact $S_{\mathrm{exact}}$ to prevent Kramers-partner sign flipping at $\chi_3=0.30$ and orthogonal $M_z=\pm\tfrac{1}{2}$ pairing at $\chi_3=0.45, 0.55$; (b) upgrading `fock_bogoliubov_vacuum` to canonical decomposition so `exact-W` at $\chi_3=0.45, 0.55$ is finite instead of `NaN`. The fixed values are reproduced in `data/m2_odd_verified.json` and `run_exp_m2.py` is patched.)*

| $\chi_3$ | Exact $\Delta E$ ($P_{\mathrm{gs}}$) | Exact $S_d$ / $S_{\mathrm{SOS}}$ (frac) | $S_{\mathrm{RR}}$ | PHFB $S_d$ | $W_{\le 2}$-LR $S_d$ | ExW-L0 $S_d$ | ExW-LR $S_d$ ($\Delta E$) | ExW-Var $S_d$ |
|---|---|---|---|---|---|---|---|---|
| `0.20` | `-0.0166` ($-$) | `-1.77` / `-2.77` (`63.9%`) | `+7.24` | `+13.68` | `+3.14` | `+6.67` | `+3.43` (`+0.0224`) | `+3.68` |
| `0.30` | `-0.0399` ($-$) | `-7.61` / `-8.88` (`85.7%`) | `+22.35` | `+1.05` | `-2.38` | `+13.88` | `-6.64` (`+0.1857`) | `-14.84` |
| `0.35` | `-0.0194` ($-$) | `-4.93` / `-7.38` (`66.8%`) | `-49.37` | `-1.47` | `-7.12` | `-5.42` | `-4.86`* (`+0.7249`) | `-9.29` |
| `0.45` | `+0.1029` ($+$) | `+28.43` / `+31.70` (`89.7%`) | `+64.15` | `+2470.17` | `+19.62` | `+45.79` | `+32.30` (`+0.1728`) | `+35.55` |
| `0.55` | `+0.0939` ($+$) | `+55.94` / `+55.97` (`99.95%`) | `+69.66` | `+4710.44` | `+35.61` | `+75.90` | `+56.78` (`+0.1056`) | `+59.44` |

*\*Honest caveat:* At $\chi_3=0.35$, `ExW-LR` gives $S_d=-4.86$ vs exact $-4.93$, but this agreement reflects a **cancellation** between an overestimated splitting (`+0.7249` vs `-0.0194`, wrong ground-state parity) and an overestimated $|S_{z,+-}|$ (`2.743` vs `0.0787`). At $\chi_3=0.45, 0.55$ (where the doublet carries `89.7%` and `99.95%` of the full Schiff response and the HFB pairing collapses to an unpaired determinant), `ExW-LR` captures the correct parity ordering, splitting (`0.1728/0.1056` vs `0.1029/0.0939`), and Schiff moment (`+32.30/+56.78` vs `+28.43/+55.94`, i.e., `+13.6%`/`+1.5%`), vastly improving over `PHFB` (`+2470/+4710`) and rigid-rotor `S_RR` (`+64.15/+69.66`).

### 4.4 Collapse Theorem, $\mu$-Sensitivity, $n_\varphi$ Drift, and $M=16$ Scaling

- **Direct Fock-space $H_Z(g)$ collapse check with simultaneous $U(1)+\mathbb{Z}_2$ breaking (`data/m2_odd_verified.json`, $M=6, N=4, G=0.8, \chi_3=0.9, \chi_2=0.1$, $\mathrm{Var}(N)=2.1212, Q_3=0.8824, E_{\mathrm{BCC}}=-3.519154$):** Across all 6 points $(\varphi,\Theta)\in\{0, 0.35, 0.70\}\times\{0,\pi\}$, the angle-dependent BCCSD candidate $T_W(g)=D^{-1}(g)(T(0)-X(g))$ satisfies $r_1\le 1.5\times 10^{-14}$, $r_2\le 2.6\times 10^{-14}$ with constant $h_{\mathrm{ang}}(g)=-3.519154$ ($\mathrm{Im}\le 4.0\times 10^{-15}$), while the ODE-disentangled kernel varies genuinely with **both** $\varphi$ and $\Theta$: `(-3.5192, -3.5740+0.2411j, -3.7182+0.4529j)` at $\Theta=0$ and `(-3.5600, -3.6226+0.2263j, -3.7932+0.4110j)` at $\Theta=\pi$. (Also confirmed in `data/collapse_direct.json` at $\chi_3=0.6$ and `exp_m2.json` at $M=12$.)
- **$\mu$-sensitivity ($\Delta\mu\in[-0.30, +0.30]$, $N_{\mathrm{HFB}}\in[5.381, 6.620]$, $\chi_3=0.45$):** Spread in energy drops from `0.9972` (HFB), `0.6572` (unproj BCCSD), and `0.7204` (unproj LR) to `0.1877` ($W_{\le 2}$-LR), `0.0113` (`ExW-L0`), and **`0.0039`** (`ExW-LR`, **168×** smaller than unprojected BCCSD).
- **Gauge-grid convergence (`exp_m2.json`, $W_{\le 2}$-LR, $n_\varphi=4,6,8,10,12,16$):** Slow drift due to $W_{>2}$ error near $\mathrm{Re}\,\varphi=\pi/2$: $E_+: -5.05535\to -5.09487$ (step $12\to 16$: `-8.78e-3`), $E_-: -4.24074\to -4.10062$ (`+2.98e-2`), $\Delta E: 0.81460\to 0.99425$ (`+3.86e-2`), $N_+: 6.00069\to 6.00124$ (`+5.65e-6`), $\mathrm{Var}(N)_+: 0.61888\to 0.54320$ (`-1.57e-2`), $|Q_{3,+-}|: 3.42668\to 3.43949$ (`+5.32e-4`), $|S_{z,+-}|: 2.91406\to 2.92493$ (`+3.99e-4`).
- **Larger space ($M=16, N=8, \dim_+=6470, \dim_-=6400, n_{\mathrm{var}}=848$, `207.9s`):** Exact $E_+=-2.4940, E_-=-0.7965, \Delta E=1.698$; HFB `-0.6822` ($\mathrm{Var}(N)=4.75, Q_3=4.36$), BCCSD `-1.8341`, PHFB `-2.3951 / -0.4785` ($\Delta E=1.917$), $W_{\le 2}$-L0 `-2.5855 / -0.7441` ($\Delta E=1.841, \mathrm{Var}(N)_+=0.106$), $W_{\le 2}$-LR `-2.2389 / -1.1556` ($\Delta E=1.083, \mathrm{Var}(N)_+=0.522$).

---

## 5. Model 1 Benchmarks: 3D Spherical Actinide-Like Model (Full $P^N P^J_{KK} P^\pi$)

Basis: `shells_m12()` $= \{0s_{1/2}, 0p_{1/2}, 0p_{3/2}, 0d_{3/2}\}$ ($M=12$, dual $\Delta j=0,\Delta\ell=1$ parity doublets) and `shells_m16()` $= \{0p_{1/2}, 0p_{3/2}, 0d_{3/2}, 0d_{5/2}\}$ ($M=16$), with standard nuclear time-reversal phase $\mathcal{T}|n\ell jm\rangle=(-1)^{\ell+j-m}|n\ell j,-m\rangle$, normal-ordered pairing + $Q_2\cdot Q_2$ + $Q_3\cdot Q_3$, Schiff-like $S_\mu=(r^2-\tfrac{5}{3}\langle r^2\rangle_{\mathrm{ref}})rC_{1\mu}$, and PT-odd scalar $V_{PT}=(\boldsymbol\sigma\cdot\hat{\mathbf r})(1+0.15r^2)$. Data: `data/exp_m1.json` and `data/m1_extra.json`.

### 5.1 Even-$A$ ($N=6, K=0$) Octupole-Constrained PES vs Fixed-$N$ HF+$P^J P^\pi$-CCSD

Parameters: $G=0.35, \chi_2=0.10, \chi_3=0.20$, `fix_com=True` ($|Q_{10}|\le 3.7\times 10^{-16}$). Exact: $0^+ = -0.61473$, $2^+ = 2.18446$, $0^- = 2.52316$, $1^- = 2.52915$.

| $q_3$ | HFB | BCCSD | PHFB $0^+$ | $W_{\le 2}$ L0 ($0^+$) | $W_{\le 2}$ LR ($0^+$) | ExW-L0 ($0^+$) | ExW-LR ($0^+$) | ExW-Var ($0^+$) | ExW-Var ($1^-$) |
|---|---|---|---|---|---|---|---|---|---|
| `0.5` | `+0.8059` | `+0.6381` | `-0.4307` | `-0.3168` | `-0.4174` | `-0.6174` | `-0.6122` | `-0.5993` | `5.5075` |
| `1.0` | `+0.9029` | `+0.6951` | `-0.4463` | `-0.3463` | `-0.3733` | `-0.6207` | `-0.6138` | `-0.6009` | `5.5060` |
| `1.5` | `+1.0745` | `+0.8033` | `-0.4723` | `-0.4392` | `-0.3155` | `-0.6259` | `-0.6155` | `-0.6025` | `5.5020` |
| `1.8` | `+1.2203` | `+0.9012` | `-0.4925` | `-0.4982` | `-0.3039` | `-0.6297` | `-0.6161` | `-0.6028` | `5.4993` |
| `2.2` | `+1.4786` | `+1.0875` | `-0.5229` | `-0.5699` | `-0.3443` | `-0.6349` | `-0.6153` | `-0.6011` | `5.5030` |
| **Spread** | **`0.6727`** | **`0.4494`** | **`0.0923`** | `0.2531` | `0.1134` | **`0.0174`** | **`0.0039`** | **`0.0035`** | `0.0082` |

- `ExW-LR(0^+)` errors vs exact `-0.61473` are `+0.00253, +0.00095, -0.00079, -0.00137, -0.00056` — constraint sensitivity (`0.00390`) is **172.3× smaller than HFB** (`0.672738 / 0.003904`)!
- For $1^-$, the single $K=0$ intrinsic reference carries very small $1^-$ projection norm (`5.56e-8` to `7.01e-4` in `L0`, `<=6e-4` in `LR`/`Var`), so `ExW-Var(1^-)` sits at `5.499–5.508` (picking up higher $1^-$ strength rather than the `2.529` lowest $1^-$ state).
- **Fixed-$N$ HF + $P^J P^\pi$-CCSD comparison (`q3=1.8`, `pairing=False`):** Directly mirrors `2610.13449` in this strongly paired open-shell model, where it fails severely: `E_HF = +2.5571` (`Q20=1.273, Q30=2.572`), `E_CCSD = +3.0339`, `E_LR = +2.8373`, $W_{\le 2}$ hits **6 ODE blowups** (`J2_avg = 7.23 / 11.46`), and exact-$W$ gives `L0: norm=-0.0210, E=-0.7865`, `LR: norm=0.00334, E=+1.8422`, and `Var: norm=0.00583, E=+3.2417`. Paired HFB + $P^N P^J P^\pi$-BCCSD achieves **0 blowups** across the entire $q_3\in[0.5,2.2]$ sweep (`min_sv_A >= 0.147`).

### 5.2 Odd-$A$ ($N=5, K^\pi=\tfrac{1}{2}^\pm$) $^{225}\mathrm{Ra}$-Like Parity Doublets

We examine **both** weak valence parity mixing (`exp_m1.json`) and strong octupole mixing (`m1_extra.json`) — exposing the exact norm-balance condition needed for single-reference parity-doublet projection:

| Case (`q3`, `Q30`) | Method | Norms $(\mathcal N_+,\mathcal N_-)$ | $E(\tfrac{1}{2}^+)$ | $E(\tfrac{1}{2}^-)$ | $\Delta E$ | $|S_{z,+-}|$ | $|V_{PT,-+}|$ | $S_{\mathrm{doublet}}$ |
|---|---|---|---|---|---|---|---|---|
| `near_deg_q3_12` (`1.20`) | Exact | — | `-1.7289` | `-1.7311` | `-0.0022` | `0.5532` | `1.1907` | `-600.42` (`S_ex=-600.45`) |
| `near_deg_q3_12` | PHFB / ExW-LR | `(4.4e-5,0.374)` / `(3.0e-5,0.514)` | `+1.745` / `-0.800` | `-1.649` / `-1.728` | `+3.39` / `+0.928` | `0.261` / `0.854` | `0.674` / `0.708` | `-0.10` / `-1.45` (`S_RR=-0.03`) |
| `split_q3_15` (`1.50`) | Exact | — | `-1.1888` | `-1.3218` | `-0.1330` | `0.5346` | `1.1777` | `-9.47` (`S_ex=-9.58`) |
| `split_q3_15` | PHFB / ExW-LR | `(1.7e-4,0.361)` / `(4.7e-5,0.520)` | `+2.869` / `+1.661` | `-1.229` / `-1.316` | `+4.10` / `+2.977` | `0.155` / `0.662` | `0.479` / `0.617` | `-0.04` / `-0.32` (`S_RR=-0.001`) |
| **`chi3_025_q3_20`** (`2.00`, `Q10=-0.66`) | **Exact** | — | **`-1.4578`** | **`-1.4432`** | **`+0.0146`** | **`0.6236`** | **`1.1960`** | **`-102.22`** (`S_ex=-102.19`) |
| `chi3_025_q3_20` | PHFB | `(0.134, 0.177)` | `-1.3321` | `-1.3626` | `0.0306` (inv.) | `0.7849` | `1.1972` | `-61.44` (`S_RR=-59.08`) |
| `chi3_025_q3_20` | $W_{\le 2}$ L0 / LR | `(0.200,0.225)` / `(0.260,0.257)` | `-1.2194` / `-1.2527` | `-1.1960` / `-1.2423` | `+0.0234` / `+0.0105` | `0.6907` / `0.6699` | `1.2929` / `1.2242` | `-75.81` / `-157.03` |
| `chi3_025_q3_20` | **ExW-L0** | `(0.197, 0.223)` | `-1.4433` | `-1.4287` | **`+0.01464`** (`0.36%`) | `0.7032`/`0.8036` | `1.1101`/`1.2894` | `-122.83` (`|S_d|` `+20.2%`) |
| `chi3_025_q3_20` | **ExW-LR** | `(0.263, 0.263)` | **`-1.4492`** | **`-1.4312`** | **`+0.01803`** | **`0.6943`**/`0.7233` | **`1.2201`** (`+2.0%`) | **`-93.97`** (`|S_d|` `-8.1%`) |
| `chi3_025_q3_20` | **ExW-Var** | `(0.300, 0.286)` | **`-1.4476`** | **`-1.4305`** | **`+0.01715`** | **`0.6815`** | **`1.1952`** (`-0.07%`) | **`-94.99`** (`|S_d|` `-7.1%`) |
| `chi3_035_free` (`Q30=2.2e-5`) | Exact / ExW-LR / ExW-Var | `(0.016,0.443)` / `(0.024,0.401)` | `-2.2449`/`-2.2456`/`-2.2423` | `-2.2322`/`-2.2324`/`-2.2291` | `+0.0127`/`+0.0133`/`+0.0132` | `0.6127`/`0.5096`/`0.5983` | `1.1958`/`1.5134`/`1.1962` | `-115.16`/`-115.52`*/`-108.44` (`S_ex=-115.13`) |
| `chi3_040_free` (`Q30=7.3e-6`) | Exact / ExW-LR / ExW-Var | `(0.006,0.439)` / `(0.009,0.395)` | `-2.6418`/`-2.6406`/`-2.6398` | `-2.6288`/`-2.6284`/`-2.6266` | `+0.0130`/`+0.0122`/`+0.0132` | `0.6051`/`0.4939`/`0.6016` | `1.1957`/`1.5699`/`1.1962` | `-111.40`/`-126.22`*/`-108.81` (`S_ex=-111.37`) |

*Physical lessons:*
1. In `near_deg_q3_12` and `split_q3_15`, the blocked $0p_{1/2}$ ($-$) valence orbital barely mixes with $0s_{1/2}$ ($+$), giving `PHFB norm_p = 4.4e-5 / 1.7e-4` and `ExW-LR norm_p = 3.0e-5 / 4.7e-5`, degrading single-reference projection of the $\tfrac{1}{2}^+$ partner (`E_+ = -0.800 / +1.661` vs `-1.729 / -1.189`, `S_doublet = -1.45 / -0.32` vs `-600.42 / -9.47`).
2. In `chi3_025_q3_20` (near-degenerate $0s_{1/2},0p_{1/2}$ split by `0.05`, strong $q_3=2.0$), the norms are balanced (`0.263, 0.263` in `ExW-LR`), the **exact** doublet dominance is `99.97%` (`-102.22` vs `-102.19`, mirroring $^{225}\mathrm{Ra}$), and full $P^N P^J_{1/2,1/2} P^\pi$-BCCSD **restores the correct parity ordering** (which `PHFB` inverts!), hits absolute energies within `0.009–0.012` (`ExW-LR: -1.4492/-1.4312` vs `-1.4578/-1.4432`), matches $\Delta E$ (`+0.0180/+0.0171` vs `+0.0146`), $|V_{PT,-+}|$ (`1.2201` `[+2.0%]` in `LR`, `1.1952` `[-0.07%]` in `Var`), and $|S_{z,+-}|$ (`0.6943/0.6815` vs `0.6236`), giving **`S_doublet = -93.97` (`|S_d|` `-8.1%`) in `ExW-LR` and `-94.99` (`|S_d|` `-7.1%`) in `ExW-Var`** — dramatically outperforming `PHFB` (`-61.44`) and rigid-rotor `S_RR` (`-59.08`). *(Note: `Q10=-0.661` and `N_bcc=5.52` remain imperfect in this constrained odd-$A$ run, and `w2_diag` sees `min_sv_A=0.00172, max_Z=580.9` with `n_blowup=0`.)*
3. *\*Honest caveat on `chi3_035_free` / `chi3_040_free`:* Because `norm_p` is small (`0.006–0.024`), `ExW-LR` exhibits left/right asymmetry (`|Sz|=(0.510, 0.803)` and `|V|=(0.946, 1.513)` at `chi3=0.35`, so `S_d=-115.52` benefits from cancellation), whereas `ExW-Var` is symmetric and matches exact `S_d` to `-5.8%` (`-108.44`) and `-2.3%` (`-108.81`) with `|V|=1.1962` (`+0.03%..+0.04%`).

### 5.3 Per-Observable Convergence, $W_{\le 3}$ Check, Pole Diagnostic, Hellmann–Feynman, and $M=16$

**Per-observable quadrature & step convergence (`exp_m1.json`, $N=6, q_3=1.8$, $W_{\le 2}$):**

| Sweep (fixed params) | Observable | Start $\to$ End | Prev step | Final step | Status |
|---|---|---|---|---|---|
| $n_\beta \in \{6,8,12,16,20,24\}$ (`n_phi=8`) | `E_L0` / `E_LR` | `-0.489428 → -0.499634` / `-0.305352 → -0.303600` | `+4.35e-5` / `+1.33e-4` | `+1.23e-4` / `+2.90e-5` | converged |
| | `N_L0` / `vN_L0` / `J2_L0` | `6.0736→6.0715` / `0.2377→0.2313` / `0.0114→0.00035` | `+5.0e-5`/`-3.9e-4`/`+3.4e-5` | `+3.6e-5`/`+5.9e-5`/`+1.5e-4` | converged |
| | `N_LR` / `vN_LR` / `J2_LR` | `6.1269→6.1285` / `0.5508→0.5552` / `0.0518→0.0492` | `+6.3e-5`/`-2.8e-5`/`+3.7e-5` | `+6.3e-6`/`-7.3e-5`/`+1.1e-4` | converged |
| odd $N=5$ `exactW` $n_\beta\in\{6..24\}$ | `E_p` / `E_m` / `dE` / `\|Sz\|` / `\|Vpt\|` / `S_d` | converged by $n_\beta=12$ (`1.6607/-1.3165/2.9772/0.6621/0.6173/-0.3214`) | `<=1.6e-15` | `<=1.6e-15` | machine precision |
| $n_{\mathrm{steps}} \in \{8,16,32,64\}$ (`8,10`) | `E_L0` / `E_LR` / `vN_L0` / `vN_LR` | `-0.496203→-0.496200` / `-0.303764→-0.303508` / `0.2354→0.2353` / `0.5532→0.5533` | `+2.2e-7`/`+1.2e-5`/`-5.2e-6`/`+6.6e-6` | `+1.6e-8`/`+6.9e-7`/`-2.9e-7`/`+3.6e-7` | converged |
| **$n_\varphi \in \{4,6,8,12,16\}$ (`n_beta=12`)** | `E_L0` / **`E_LR`** | `-0.520916 → -0.506755` / **`-0.285946 → -0.429277`** | `-5.27e-3` / **`-6.76e-2`** | `-3.29e-3` / **`-5.78e-2`** | **slow drift ($W_{>2}$)** |
| | `vN_L0` / **`vN_LR`** / `J2_LR` | `0.2317→0.2211` / **`0.6672→0.3362`** / `0.0736→-0.0324` | `-1.46e-2`/`-1.29e-1`/`-4.80e-2` | `+1.56e-3`/`-8.92e-2`/`-3.48e-2` | **slow drift ($W_{>2}$)** |

The $n_\varphi$ non-convergence under $W_{\le 2}$ occurs because refining the midpoint grid drives samples closer to the $\mathrm{Re}\,\varphi=\pi/2$ pole line (`min_sv_A: 0.3178 → 0.0819`), amplifying the omitted $W_{>2}$ kernel error.

- **Direct Model 1 $W_{\le 2}\to W_{\le 3}$ norm-kernel check (`data/m1_extra.json`, $N=6, q_3=1.8$):**
  - $(\pi/8, 0, \beta=0.5)$: $n_0$ `0.0043→0.0001` (**37×**), $n_L$ `0.0210→0.0011` (**19×**)
  - $(3\pi/8, 0, \beta=0.7)$: $n_0$ `0.2608→0.0432` (**6.0×**), $n_L$ `0.1900→0.0280` (**6.8×**)
  - $(3\pi/8, \pi, \beta=0.7)$: $n_0$ `0.2537→0.0418` (**6.1×**), $n_L$ `0.1863→0.0282` (**6.6×**)
- **$\Theta$-contour pole diagnostic (`exp_m1.json`, $N=6, q_3=1.8, \Theta=\pi$):** `linear_Z_homotopy` yields purely real `exp(W0) = 1.121279 - 5.96e-17j` (`max_Z=0.663`); angle-contour integration at `eta=0.0` gives unphysical complex `0.8470 - 0.5278j` (`max_Z=10.46, ||dW1||=1.76, ||dW2||=5.76`); `eta=+0.3` gives `1.2674 + 0.2183j`; `eta=-0.3` and `+0.6` hit `pole_blowup`; `eta=-0.6` gives `1.1510 - 2.22e-5j` (`||dW1||=0.122, ||dW2||=0.680`).
- **Hellmann–Feynman consistency on $\langle r^2\rangle$ (`exp_m1.json`, $N=6, q_3=1.8, \epsilon=10^{-4}$):**
  - Unprojected BCC: $dE/d\epsilon = 15.5309$ vs $\langle r^2\rangle = 15.3827$ (`0.964%` diff); unprojected LR: `15.0949` vs `15.1168` (`0.145%`).
  - Projected `exact-W`: `L0` gives `14.1883` vs `14.0313` (`1.119%`); **`LR` gives `14.1844` vs `14.1776` (`0.048%`, 23.2× smaller discrepancy)**.
- **Larger 3D spherical model space ($M=16$, `{0p1/2,0p3/2,0d3/2,0d5/2}`, $N=8$, `dim_p=906`, `n_var=324`, `96.4s`, `0` blowups):** Exact `0+ = 0.3839` (`0- = 3.9434`); HFB `2.4238` ($\mathrm{Var}(N)=6.84$), BCCSD `0.4867`, PHFB `1.1963`, $W_{\le 2}$-L0 `0.1911` ($\mathrm{Var}(N)=0.189, \langle J^2\rangle=-0.052$), $W_{\le 2}$-LR `0.5889` ($\mathrm{Var}(N)=1.271, \langle J^2\rangle=-0.0021$).

---

## 6. Reproduction

Single-core execution (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1`, $\le 3$ GB RAM, `TMPDIR=$PWD/.tmp/PC-007180`):

```bash
bash submission/PC-007180/reproduce.sh
```

Scripts and saved artifacts:
- `models.py` (Model 1 & Model 2 Hamiltonians and operators), `qpalg.py` (polynomial-scaling QP algebra, Pfaffian, disentanglement, $W_{\le 3}$ ODE), `hfb.py` (axial HFB/HF + blocking + $\lambda_1,\lambda_3$ constraints), `pbcc.py` (BCCSD/BCCD + $\Lambda$ + Wigner $d^J_{MK}$), `pbcc_kernels.py` (linear-$Z$ homotopy multi-operator kernel engine + exact-$W$ benchmarks), `fock_exact.py` (canonical Bogoliubov vacuum + exact Fock diag).
- `tests_verify.py` (algebraic suite, exit 0), `run_exp_m2.py` (`data/exp_m2.json`, 47 KB, ~18 min; patched post-run for `two_M=+1` in `S_exact_full`), `run_exp_m1.py` (`data/exp_m1.json`, 41 KB, ~11 min, supports `--resume`), `check_collapse_direct.py` (`data/collapse_direct.json`, 2.1 KB), `verify_m2_odd_and_schiff.py` (`data/m2_odd_verified.json`, 7.8 KB, supersedes `exp_m2.json` `odd_N5` `S_exact_full` and `chi3=0.45/0.55` `exactW`), `run_m1_odd_strong.py` (`data/m1_extra.json`, 13 KB, ~4.4 min).

---

## 7. What Remains Open for Full *Ab Initio* $^{225}\mathrm{Ra}$

1. **Disentanglement truncation $W_{>2}$:** Truncating $W$ at $W_{\le 2}$ dominates projected errors (`25%–44%` kernel errors near $\varphi=\pi/2$) and causes slow $n_\varphi$ drift (`-0.058` on `E_LR` from `12→16`). Scalable inclusion of $W_3$ (or resummed / nonperturbative $e^Z e^{\mathcal{T}}$ approximations beyond $M=16$) is essential, especially for bivariational LR kernels.
2. **Polynomial scaling & heavy actinide model spaces:** Full $^{225}\mathrm{Ra}$ requires $e_{\max}\ge 12\text{--}14$ with broken parity, broken $U(1)$, broken $SO(3)$, and NO2B chiral $NN+3N$ forces (compare `2608.28091` on $^{238}\mathrm{U}$ and `2612.26264` on Ne); storing and contracting full 4-index $W_2, W_3$ tensors on a $(\varphi,\beta,\Theta)$ mesh requires axial/block-sparse compression and HPC parallelization beyond our $\mathcal{O}(M^6)$ prototype.
3. **Balanced odd-$A$ parity-doublet references and VAP/PGCM shape mixing:** As shown in Sec. 5.2, single-reference projection fails whenever the blocked valence orbital has small opposite-parity weight ($\mathcal{N}_+\sim 10^{-4}$). Furthermore, MR-CDFT (`2507.01369`) shows collective $(Q_{20}, Q_{30})$ shape fluctuations reduce $^{225}\mathrm{Ra}$ Schiff moments by factors of two to four, so multi-reference PGCM-BCC (mixing constrained octupole shapes and/or $\pm K$ blocked configurations) is required.
4. **Variation-after-projection (VAP) / chemical-potential and dipole control:** Optimizing $(\mathcal{T},\Lambda)$ in the presence of $P^{NJ\pi}$ (rather than project-after-CC) and enforcing $\langle Q_{10}\rangle=0$ and $\langle N\rangle=N_0$ inside odd-$A$ projected states (`Q10=-0.661`, `N_bcc=5.52` in Sec. 5.2).
5. **Realistic chiral $V_{PT}$ and triples/correlations:** Adding realistic $P$-odd/$T$-odd chiral $\pi NN$ and contact interactions, two-body Schiff/dipole currents, triaxial/cranking degrees of freedom, and coherent triples corrections (cf. `2611.20108`).
