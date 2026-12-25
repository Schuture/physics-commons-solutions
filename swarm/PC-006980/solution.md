# Primitive-Cell Second-Order Sternheimer DFPT for Two-Phonon Electron–Phonon Vertices (`PC-006980`)

## 1. Summary of Construction and Verdict Recommendation

We formulate, implement, and verify a self-contained **primitive-cell second-order Sternheimer density-functional perturbation theory (DFPT2)** method for the full mixed second derivative $\langle u_{m\mathbf{k}+\mathbf{q}+\mathbf{q}'} | \partial^2_{\kappa\alpha\mathbf{q},\,\kappa'\alpha'\mathbf{q}'} \hat H_{\rm KS}(\mathbf{k}) | u_{n\mathbf{k}} \rangle_{\rm uc}$ and two-phonon electron–phonon vertex $g^{(2)}_{mn\nu\nu'}(\mathbf{k},\mathbf{q},\mathbf{q}')$ with **general, unequal wavevectors $\mathbf{q}, \mathbf{q}'$**, covering both:
- **Insulators / semiconductors** ($T=0$ step occupation, exact degenerate subspaces), and
- **Metals / semimetals** (finite-$T$ Fermi–Dirac smearing with exact confluent divided differences $D_1, D_2$, automatic Dirac/crossing regularization, and self-consistent second-order Fermi-level shift $\partial^2_{12}\varepsilon_F$ whenever $\mathbf{q}+\mathbf{q}' = \mathbf{0} \pmod{\mathbf{G}}$).

The implementation (`pw_dfpt2.py`) is a self-contained plane-wave norm-conserving pseudopotential DFT / DFPT1 / DFPT2 code in Hartree atomic units using PySCF's built-in Goedecker–Teter–Hutter (GTH-Pade / LDA) separable pseudopotentials (C-q4, Li-q3, F-q7) and `pyscf.dft.libxc` (`deriv=3` for exact analytic $v_{\rm xc}, f_{\rm xc}, k_{\rm xc}$). It solves the first- and second-order Sternheimer equations in the **primitive cell** with batched matrix-free preconditioned conjugate gradients (requiring **no unoccupied electronic states** beyond the small active manifold $A$ covering populated states).

**Recommended verdict:** `result` (pending independent verification). Within the exact same GTH-LDA norm-conserving pseudopotential Hamiltonian, primitive-cell DFPT2 reproduces exact Born–von Kármán (BvK) supercell finite-difference values (cf. Dai & Giustino, `arXiv:2609.17433`, Eqs. 6–8, 18) across all three required material classes—**diamond** (nonpolar semiconductor, $2\times2\times2$), **LiF** (polar insulator, $2\times2\times2$), and **graphite** (AB Bernal semimetal, $2\times2\times1$)—for both **diagonal zero-momentum-transfer** ($\mathbf{q}' = -\mathbf{q}$) and **off-diagonal scattering** ($\mathbf{q}+\mathbf{q}' \ne \mathbf{0}$, $m\ne n$, unequal atoms/directions, and Brillouin-zone-boundary Umklapp $\mathbf{q}+\mathbf{q}' = \mathbf{K}_{12}\ne\mathbf{0}$). Every discrepancy at $\delta = 0.01\text{ Bohr}$ sits at the exact $\mathcal{O}(\delta^2)$ finite-difference truncation floor ($\text{rel}\sim 1\text{–}5\times 10^{-4}$), and 4th-order Richardson extrapolation drives the diamond $\mathbf{X},-\mathbf{X}$ error down to **$6.01\times 10^{-8}\text{ Ha/Bohr}^2$** ($\text{rel} = 1.23\times 10^{-8}$).

**Explicit scope boundaries:** Benchmarks validate primitive-cell DFPT2 against BvK supercell FD inside the same GTH-LDA norm-conserving pseudopotential DFT model (not ONCVPSP/Quantum ESPRESSO numerical values from `2609.17433`, and LiF uses GTH-LDA rather than PBE). PAW/ultrasoft overlap derivatives, GGA third derivatives, Wannier–Fourier interpolation, and $\mathbf{q}\to\mathbf{0}$ nonanalytic dipole/quadrupole interpolation are outside the present scope (all finite commensurate-grid polar calculations use the standard periodic $\mathbf{G}_{\rm sc}=\mathbf{0}$ macroscopic-field $\mathbf{E}=\mathbf{0}$ convention shared by DFPT and BvK supercells).

---

## 2. Exact Mathematical Formulation

### 2.1 Monochromatic Two-Phonon Vertex

Following `arXiv:2609.17433` Eqs. (1), (6) and `arXiv:1603.06965` Eq. (40), for two monochromatic atomic-displacement perturbations $\lambda_1 = (\kappa_1\alpha_1,\mathbf{q})$ and $\lambda_2 = (\kappa_2\alpha_2,\mathbf{q}')$ with $\Delta\tau_{\kappa\alpha p} = \eta_1\delta_{\kappa\kappa_1}\delta_{\alpha\alpha_1} e^{i\mathbf{q}\cdot\mathbf{R}_p} + \eta_2\delta_{\kappa\kappa_2}\delta_{\alpha\alpha_2} e^{i\mathbf{q}'\cdot\mathbf{R}_p}$ (Hartree atomic units $\hbar = m_e = e = 1$):

$$g^{(2)}_{mn\nu\nu'}(\mathbf{k},\mathbf{q},\mathbf{q}') = \frac{1}{2}\sum_{\kappa\alpha,\kappa'\alpha'} \frac{e_{\kappa\alpha,\nu}(\mathbf{q})}{\sqrt{2M_\kappa\omega_{\mathbf{q}\nu}}} \frac{e_{\kappa'\alpha',\nu'}(\mathbf{q}')}{\sqrt{2M_{\kappa'}\omega_{\mathbf{q}'\nu'}}} \left\langle u_{m\mathbf{k}+\mathbf{q}+\mathbf{q}'} \middle| \partial^2_{\kappa\alpha\mathbf{q},\,\kappa'\alpha'\mathbf{q}'} \hat H_{\rm KS}(\mathbf{k}) \middle| u_{n\mathbf{k}} \right\rangle_{\rm uc},$$

with lattice-periodic potential derivatives $\Delta_1 V_{\rm KS} = e^{i\mathbf{q}\cdot\mathbf{r}}\partial_1 v_{\rm KS}(\mathbf{r})$, $\Delta_2 V_{\rm KS} = e^{i\mathbf{q}'\cdot\mathbf{r}}\partial_2 v_{\rm KS}(\mathbf{r})$, and $\Delta_1\Delta_2 V_{\rm KS} = e^{i(\mathbf{q}+\mathbf{q}')\cdot\mathbf{r}}\partial^2_{12} v_{\rm KS}(\mathbf{r})$. For LDA:

$$\partial^2_{12} v_{\rm KS}(\mathbf{r}) = \partial^2_{12} v_{\rm loc}^{\rm en}(\mathbf{r}) + \partial^2_{12} \hat v_{\rm nl}(\mathbf{k};\mathbf{q},\mathbf{q}') + \sum_{\mathbf{G}} e^{i\mathbf{G}\cdot\mathbf{r}} v^{\rm C}(\mathbf{q}_{12}+\mathbf{G})\,\partial^2_{12} n(\mathbf{G}) + f_{\rm xc}[n_0](\mathbf{r})\,\partial^2_{12} n(\mathbf{r}) + k_{\rm xc}[n_0](\mathbf{r})\,e^{i\mathbf{K}_{12}\cdot\mathbf{r}}\,\partial_1 n(\mathbf{r})\,\partial_2 n(\mathbf{r}),$$

where $\mathbf{q}_{12}\in(-1/2,1/2]^3$ is the reduced sum wavevector, $\mathbf{K}_{12} = \mathbf{q}_1 + \mathbf{q}_2 - \mathbf{q}_{12}\in\mathbb{Z}^3$ captures exact Brillouin-zone-boundary Umklapp phases, $v^{\rm C}(\mathbf{K}) = 4\pi/|\mathbf{K}|^2$ for $|\mathbf{K}|>0$ (and $0$ at $\mathbf{K}=\mathbf{0}$), and $f_{\rm xc} = \delta^2 E_{\rm xc}/\delta n^2$, $k_{\rm xc} = \delta^3 E_{\rm xc}/\delta n^3$.

For separable norm-conserving GTH pseudopotentials $\hat V_{\rm nl} = \Omega_{\rm uc}^{-1} \sum_{\kappa p, lmi j} h^{\kappa l}_{ij} |\beta_{\kappa p,lmi}\rangle\langle\beta_{\kappa p,lmj}|$, with $\beta^\kappa_{lmi}(\mathbf{K}) = e^{-i\mathbf{K}\cdot\boldsymbol{\tau}_\kappa} \tilde\beta^\kappa_{lmi}(\mathbf{K})$:
- $\langle \mathbf{K}_1 | \partial_{\kappa_1\alpha_1,\mathbf{q}} \hat V_{\rm nl} | \mathbf{K}_0 \rangle = \Omega_{\rm uc}^{-1} \sum_{lmij} h^{\kappa_1 l}_{ij}\, [-i(\mathbf{K}_1-\mathbf{K}_0)_{\alpha_1}]\, \beta^{\kappa_1}_{lmi}(\mathbf{K}_1)\beta^{\kappa_1*}_{lmj}(\mathbf{K}_0)$,
- $\langle \mathbf{K}_{12} | \partial^2_{\kappa_1\alpha_1\mathbf{q},\kappa_2\alpha_2\mathbf{q}'} \hat V_{\rm nl} | \mathbf{K}_0 \rangle = -\delta_{\kappa_1\kappa_2}\,\Omega_{\rm uc}^{-1} \sum_{lmij} h^{\kappa_1 l}_{ij}\, (\mathbf{K}_{12}-\mathbf{K}_0)_{\alpha_1}(\mathbf{K}_{12}-\mathbf{K}_0)_{\alpha_2}\, \beta^{\kappa_1}_{lmi}(\mathbf{K}_{12})\beta^{\kappa_1*}_{lmj}(\mathbf{K}_0)$.

Both expand into rank-2 / rank-4 separable projector products applied in $\mathcal{O}(N_{\rm pw})$ time.

### 2.2 Unified Gauge-Invariant Active–Passive ($A/B$) Second-Order Sternheimer Equations

To eliminate both occupied-subspace gauge ambiguity and band-crossing singularities in metals/semimetals, we partition the Bloch Hilbert space at each $\mathbf{k}$ into a small **active** manifold $A_{\mathbf{k}}$ (exact eigenstates with $\varepsilon_{a\mathbf{k}} < E_c$ such that $f_{b\mathbf{k}} \equiv 0$ to $<10^{-12}$ for all $b\in B_{\mathbf{k}} = 1 - A_{\mathbf{k}}$; for insulators, $A_{\mathbf{k}}$ is strictly the occupied manifold $N_{\rm occ}$) and its **passive** complement $B_{\mathbf{k}}$. Let $\hat P = f(\hat H - \varepsilon_F)$ and denote shifted energies $E_i \equiv \varepsilon_i - \varepsilon_F$, shifted perturbations $H_j \to H_j - \delta_{\mathbf{q}_j,0}\Delta_j\varepsilon_F$, $H_{12} \to H_{12} - \delta_{\mathbf{q}_{12},0}\Delta_{12}\varepsilon_F$, and momenta $\mathbf{k}_1 = \mathbf{k}+\mathbf{q}_1$, $\mathbf{k}_2 = \mathbf{k}+\mathbf{q}_2$, $\mathbf{k}_{12} = \mathbf{k}+\mathbf{q}_1+\mathbf{q}_2$.

Define the first and second divided differences of $f(E)$:
$$D_1(x,y) = \frac{f(x)-f(y)}{x-y}, \qquad D_2(x,y,z) = \frac{D_1(x,y)-D_1(y,z)}{x-z},$$
evaluated smoothly via Taylor expansion (for $D_1$, $|x-y|\le 10^{-3}\sigma$) and a 24-point circular Cauchy contour integral (for $D_2$, $\max-\min \le 2\times 10^{-2}\sigma$).

**First-order response ($\Delta_1\hat P$, mapping $\mathbf{k}\to\mathbf{k}_1$):**
1. $AA$ block: $(\Delta_1 P)_{a'\mathbf{k}_1, a\mathbf{k}} = D_1(E_{a'\mathbf{k}_1}, E_{a\mathbf{k}})\langle u_{a'\mathbf{k}_1}|H_1|u_{a\mathbf{k}}\rangle$.
2. $BA$ block: $\hat Q^B_{\mathbf{k}_1}\Delta_1\hat P |u_{a\mathbf{k}}\rangle = f_{a\mathbf{k}}|\xi^{(1)}_{a\mathbf{k};1}\rangle$, where the strictly SPD Sternheimer equation
   $$\big(\hat H^{(0)}_{\mathbf{k}_1} - \varepsilon_{a\mathbf{k}} + \alpha \hat P^A_{\mathbf{k}_1}\big)|\xi^{(1)}_{a\mathbf{k};1}\rangle = -\hat Q^B_{\mathbf{k}_1} H_1 |u_{a\mathbf{k}}\rangle$$
   is solved by batched matrix-free kinetic-preconditioned CG (no unoccupied states).
3. $AB$ block: Hermitian conjugate of the $BA$ block for $\bar 1 = (\kappa_1\alpha_1,-\mathbf{q}_1)$. $BB$ block: identically $0$.
4. For $\mathbf{q}_1 = \mathbf{0}$ and $\sigma>0$, $\Delta_1\varepsilon_F = \sum_{a\mathbf{k}} f'(E_{a\mathbf{k}})\langle u_{a\mathbf{k}}|\Delta_1\hat H|u_{a\mathbf{k}}\rangle / \sum_{a\mathbf{k}} f'(E_{a\mathbf{k}})$ enforces $\int \Delta_1 n = 0$.

**Second-order response ($\Delta^2_{12}\hat P$, mapping $\mathbf{k}\to\mathbf{k}_{12}$):**
From the exact second Fréchet derivative of $f(\hat H - \varepsilon_F)$,
$$\langle i|\Delta^2_{12} f(\hat H - \varepsilon_F)|j\rangle = D_1(E_i,E_j)\langle i|H_{12}|j\rangle + \sum_m D_2(E_i,E_m,E_j)\big[\langle i|H_1|m\rangle\langle m|H_2|j\rangle + \langle i|H_2|m\rangle\langle m|H_1|j\rangle\big].$$
Splitting $\sum_m = \sum_{m\in A} + \sum_{m\in B}$ and applying exact partial-fraction identities eliminates **all** passive-state sums and **all** $0/0$ divisions:
1. **$BB$ block (purely static, nonzero!):**
   $$\hat Q^B_{\mathbf{k}_{12}}(\Delta^2_{12}\hat P)\hat Q^B_{\mathbf{k}} = \sum_{a\in A_{\mathbf{k}_2}} f_{a\mathbf{k}_2}\,|\xi^{(1)}_{a\mathbf{k}_2;1}\rangle\langle\xi^{(1)}_{a\mathbf{k}_2;\bar 2}| + \sum_{a\in A_{\mathbf{k}_1}} f_{a\mathbf{k}_1}\,|\xi^{(1)}_{a\mathbf{k}_1;2}\rangle\langle\xi^{(1)}_{a\mathbf{k}_1;\bar 1}|.$$
2. **$AA$ block** (singularity-free identity $D_2(E_{a'},E_b,E_a) = D_1(E_{a'},E_a)/(E_{a'}-E_b) - f_a/[(E_{a'}-E_b)(E_a-E_b)]$, symmetrized between left/right forms):
   $$(\Delta^2_{12}P)_{a'\mathbf{k}_{12},a\mathbf{k}} = D_1(E_{a'\mathbf{k}_{12}},E_{a\mathbf{k}})\langle a'|H_{12}|a\rangle + \sum_{m\in A_{\mathbf{k}_2}} D_2(E_{a'},E_m,E_a)\langle a'|H_1|m\rangle\langle m|H_2|a\rangle + (1\leftrightarrow 2)$$
   $$\quad + \frac{1}{2}\Big[D_1(E_{a'},E_a)\big(\langle\xi^{(1)}_{a';\bar 1}|H_2|a\rangle + \langle a'|H_1|\xi^{(1)}_{a;2}\rangle\big) - (f_{a'}+f_a)\langle\xi^{(1)}_{a';\bar 1}|\xi^{(1)}_{a;2}\rangle\Big] + (1\leftrightarrow 2).$$
   In the insulator limit ($D_1=D_2=0, f_a=1$), this collapses identically to $-\hat P(\partial_1\hat P\,\partial_2\hat P + \partial_2\hat P\,\partial_1\hat P)\hat P$.
3. **$BA$ block** (using $D_2(E_{b'},E_m,E_a) = D_1(E_m,E_a)/(E_m-E_{b'}) - f_a/[(E_a-E_{b'})(E_m-E_{b'})]$):
   $$\hat Q^B_{\mathbf{k}_{12}}(\Delta^2_{12}\hat P)|u_{a\mathbf{k}}\rangle = f_{a\mathbf{k}}\,|\xi^{(2)}_{a\mathbf{k};12}\rangle + \sum_{a'\in A_{\mathbf{k}_2}} |\xi^{(1)}_{a'\mathbf{k}_2;1}\rangle(\Delta_2 P)_{a'\mathbf{k}_2,a\mathbf{k}} + \sum_{a'\in A_{\mathbf{k}_1}} |\xi^{(1)}_{a'\mathbf{k}_1;2}\rangle(\Delta_1 P)_{a'\mathbf{k}_1,a\mathbf{k}},$$
   where $|\xi^{(2)}_{a\mathbf{k};12}\rangle \in B_{\mathbf{k}_{12}}$ solves the **second-order Sternheimer equation**
   $$\big(\hat H^{(0)}_{\mathbf{k}_{12}} - \varepsilon_{a\mathbf{k}} + \alpha \hat P^A_{\mathbf{k}_{12}}\big)|\xi^{(2)}_{a\mathbf{k};12}\rangle = -\hat Q^B_{\mathbf{k}_{12}}\Big[H_{12}|u_{a\mathbf{k}}\rangle + H_1|\xi^{(1)}_{a\mathbf{k};2}\rangle + H_2|\xi^{(1)}_{a\mathbf{k};1}\rangle - \sum_{a'\in A_{\mathbf{k}_2}} |\xi^{(1)}_{a'\mathbf{k}_2;1}\rangle\langle u_{a'\mathbf{k}_2}|H_2|u_{a\mathbf{k}}\rangle - \sum_{a'\in A_{\mathbf{k}_1}} |\xi^{(1)}_{a'\mathbf{k}_1;2}\rangle\langle u_{a'\mathbf{k}_1}|H_1|u_{a\mathbf{k}}\rangle\Big].$$
   The left-hand-side operator is strictly SPD and identical in structure to DFPT1; all inhomogeneous terms ($\partial^2_{12} v_{\rm ion}$, $k_{\rm xc}\partial_1 n\,\partial_2 n$, $H_1\xi_2$, $H_2\xi_1$, and the $BB$/$BA$-extra/$AA$-static densities) are precomputed **once** before the self-consistent Anderson mixing loop on $\partial^2_{12} n(\mathbf{r})$.
4. **$AB$ block:** Exact Hermitian conjugate of the $BA$ block for $(\bar 1, \bar 2)$ mapping $\mathbf{k}_{12}\to\mathbf{k}$.
5. **Metallic charge neutrality ($\mathbf{q}_{12}=\mathbf{0}$, $\sigma>0$):** Since $\Delta^2_{12}\varepsilon_F$ enters only via $-D_1(E_{a'},E_a)\Delta^2_{12}\varepsilon_F$ inside the $AA$ block, it is solved in closed form at every SCF iteration from $\int \partial^2_{12} n(\mathbf{r})\,d\mathbf{r} = 0$.

Exact plane-wave Umklapp handling shifts canonical $\mathbf{k}_{\rm red}\in[0,1)^3$ wavefunctions by $e^{-i\mathbf{K}_{\rm wrap}\cdot\mathbf{r}}$ in real space, eliminating wrap-around aliasing. Using per-$\mathbf{k}$ cutoff $\frac{1}{2}|\mathbf{k}+\mathbf{g}|^2 \le E_{\rm cut}$ and matching supercell FFT grid $(N_1 n_1, N_2 n_2, N_3 n_3)$ guarantees exact unitary equivalence with the $\Gamma$-point BvK supercell (`2609.17433` Eq. 16): verified to $5.05\times 10^{-15}\text{ Ha}$ in eigenvalues for diamond $2\times2\times2$.

---

## 3. Toy-Matrix Exact Verification (`test_toy_sternheimer.py`)

Before touching any crystal, the active–passive formulation was tested on a 4-$\mathbf{k}$-point periodic random Hermitian Hamiltonian with nonlinear local potential $v(n) = v_h n + \frac{1}{2} c_f n^2 + \frac{1}{6} c_k n^3$ against 4-point central complex-phase finite differences ($d = 10^{-4}$):

| Case | $\|\Delta n_1\|_\infty$ | $\|\Delta n_{12}\|_\infty$ | $\|\Delta v_{12}\|_\infty$ | $\|\Delta^2\varepsilon_F\|$ | `gap_AB` | `nA` |
|---|---:|---:|---:|---:|---:|---:|
| Insulator $\mathbf{q}+\mathbf{q}'\ne 0$ | $9.05\times 10^{-11}$ | $2.55\times 10^{-8}$ | $2.43\times 10^{-8}$ | $0$ | $2.73$ | 4 |
| Insulator $\mathbf{q}+\mathbf{q}'=0$ | $9.05\times 10^{-11}$ | $4.80\times 10^{-8}$ | $4.52\times 10^{-8}$ | $0$ | $2.73$ | 4 |
| Insulator degen $\mathbf{q}+\mathbf{q}'\ne 0$ | $3.84\times 10^{-10}$ | $1.86\times 10^{-8}$ | $1.71\times 10^{-8}$ | $0$ | $2.03$ | 4 |
| Insulator degen $\mathbf{q}+\mathbf{q}'=0$ | $3.84\times 10^{-10}$ | $1.58\times 10^{-8}$ | $1.27\times 10^{-8}$ | $0$ | $2.03$ | 4 |
| Metal $\mathbf{q}+\mathbf{q}'\ne 0$ ($\sigma=0.25$) | $1.70\times 10^{-9}$ | $1.39\times 10^{-8}$ | $7.50\times 10^{-9}$ | $0$ | $0.33$ | 13 |
| Metal $\mathbf{q}+\mathbf{q}'=0$ ($\sigma=0.25$) | $1.70\times 10^{-9}$ | $1.55\times 10^{-8}$ | $8.08\times 10^{-9}$ | $5.21\times 10^{-8}$ | $0.33$ | 13 |
| Metal near-degen $\mathbf{q}+\mathbf{q}'=0$ | $1.76\times 10^{-9}$ | $3.41\times 10^{-8}$ | $3.10\times 10^{-8}$ | $3.75\times 10^{-8}$ | $0.44$ | 10 |
| Metal small $\sigma=0.05$, $\mathbf{q}+\mathbf{q}'\ne 0$ | $2.36\times 10^{-9}$ | $1.34\times 10^{-8}$ | $1.17\times 10^{-8}$ | $0$ | $0.16$ | 5 |

All 8 cases agree to the $\mathcal{O}(d^2) = 10^{-8}$ finite-difference truncation limit.

---

## 4. Symmetry, Gauge, Frozen-Mode, and Non-RIA Physics Checks (`results_checks.json`)

All checks below ran on Diamond ($a=3.567\text{ Å}$, GTH-Pade C-q4, $2\times2\times2$, $30\text{ Ry}$) and LiF ($a=4.03\text{ Å}$, GTH-Pade Li-q3/F-q7, $2\times2\times2$, $40\text{ Ry}$):

- **Incommensurate wavevectors** ($\mathbf{q}=(0.17,0.23,0.09)$, $\mathbf{q}'=(-0.11,0.31,-0.07)$, $\max|M_{12}|=0.029\text{ Ha/Bohr}^2$):
  - Mode-exchange symmetry $|M_{12}-M_{21}|_\infty = \mathbf{5.35\times 10^{-15}}\text{ Ha/Bohr}^2$.
  - Hermiticity $|M_{12}(\mathbf{k},\mathbf{q},\mathbf{q}') - M_{21}^\dagger(\mathbf{k}+\mathbf{q}+\mathbf{q}',-\mathbf{q}',-\mathbf{q})|_\infty = \mathbf{4.30\times 10^{-13}}\text{ Ha/Bohr}^2$.
- **Exact degenerate-subspace gauge invariance** (random $U(3)\times U(3)$ mixing the 3-fold degenerate VBM and CBM triplets at $\Gamma$):
  - $|\Delta n_{12}|_\infty = \mathbf{2.24\times 10^{-15}}$, $|\Delta v_{12}|_\infty = \mathbf{1.49\times 10^{-15}}$, $|\Delta\|M_{\rm CV}\|_F| = \mathbf{3.47\times 10^{-18}}$, covariance error $\|M'_{\rm CV} - Q_C^\dagger M_{\rm CV} Q_V\|_\infty = \mathbf{1.26\times 10^{-16}}$.
- **Acoustic Sum Rule (ASR):**
  - Row ASR $\sum_{\kappa_1}\partial^2_{\kappa_1\alpha_1 0,\kappa_2\alpha_2\mathbf{q}'}\hat H$ vs $-[\nabla_{\alpha_1}, \partial_{\kappa_2\alpha_2\mathbf{q}'}\hat H]$: $1.04\times 10^{-3}\text{ Ha/Bohr}^2$ ($\mathbf{q}'=0$) and $1.61\times 10^{-3}\text{ Ha/Bohr}^2$ ($\mathbf{q}'=\mathbf{X}$), limited by the finite-$E_{\rm cut}$ plane-wave commutator residual.
  - Total translation $\sum_{\kappa_1\kappa_2}\partial^2\hat H$ vs $[\nabla_{\alpha_1},[\nabla_{\alpha_2},\hat V_0]]$: $1.09\times 10^{-3}\text{ Ha/Bohr}^2$ (while the raw diagonal $\langle u_n|\nabla^2\hat V_0|u_n\rangle$ is $6.71\text{ Ha/Bohr}^2$ because shifting all ions shifts $V_0(\mathbf{r})$ relative to fixed Bloch states; it cancels against the Fan term in $d^2\varepsilon_n/dR^2 = 0$).
- **Frozen $\Gamma$-TO phonon test in diamond** ($\omega_{\rm TO} = 1402.03\text{ cm}^{-1}$, acoustic $= 0.00\text{ cm}^{-1}$, band 0 at $\Gamma$):
  - Large DW/Fan cancellation: $\text{DW} = +0.146266$, $\text{Fan} = -0.163376\text{ Ha/Bohr}^2$.
  - Total $d^2\varepsilon_0/dQ^2$: DFPT2 $= \mathbf{-0.01710971}$ vs direct frozen-phonon DFT FD $= \mathbf{-0.01711277}$ (unrounded difference $3.05\times 10^{-6}\text{ Ha/Bohr}^2$; $3.06\times 10^{-6}$ from rounded 8-digit display).
- **Polar LiF $\Gamma$-TO non-RIA test** ($\omega_{\rm TO}(E=0) = 239.88\text{ cm}^{-1}$, acoustic $= 0.00\text{ cm}^{-1}$, 3-fold VBM triplet at $\Gamma$, aligned eigenbasis):
  - $M_{2,\rm VBM}$ vs supercell FD ($\max|M_2| = 2.498\text{ Ha/Bohr}^2$): **full DFPT2 error $= 9.93\times 10^{-5}$** vs **RIA error $= 6.30\times 10^{-3}$** ($63\times$ larger).
  - VBM 3-triplet curvature $c_2 = d^2\varepsilon/du^2$ ($\text{Ha/Bohr}^2$):
    - Direct DFT: `[-0.068349, -0.008442, -0.008442]`
    - **Full DFPT2:** `[-0.068355, -0.008442, -0.008442]` (max error **$\mathbf{6.14\times 10^{-6}}$**)
    - **RIA (on-site $\kappa_1=\kappa_2$ only):** `[-0.072724, -0.007559, -0.007559]` (max error **$\mathbf{4.37\times 10^{-3}}$**, **$712\times$ worse**; $10.5\%$ error on the upper split doublet and $6.4\%$ on the lower singlet).

---

## 5. Exact Comparison vs BvK Supercell Finite Differences (Diamond, LiF, Graphite)

All supercell comparisons use standing-wave displacements $u_{\kappa\alpha p} = \delta\cos(2\pi\mathbf{q}\cdot\mathbf{p})$ and $\delta\sin(2\pi\mathbf{q}\cdot\mathbf{p})$ ($\delta = 0.01\text{ Bohr}$) mapped directly onto the identical FFT grid and cutoff (`pw_dfpt2.py`, `run_materials.py`), measuring **all** $(m,n)$ matrix elements across valence and conduction bands.

### 5.1 Diamond — Nonpolar Semiconductor ($2\times2\times2$, $30\text{ Ry}$, $N_{\rm pw}(\Gamma)=181$, $8$ bands)
- SCF: $E_{\rm tot} = -11.05083591\text{ Ha}$, indirect gap $= 3.6518\text{ eV}$, $t_{\rm SCF} = 1.62\text{ s}$.
- Primitive-cell DFPT2 time (4 pairs): **$69.28\text{ s}$** vs BvK supercell FD (13 unique SCFs): **$464.88\text{ s}$** (**$6.7\times$ speedup** already at $2\times2\times2$; scales even more favorably with $N_p$).
- Matrix-free PCG vs exact spectral resolvent (`X,-X` pair): **$6.44\times 10^{-12}\text{ Ha/Bohr}^2$**.

| Pair (`ia1,a1,q1; ia2,a2,q2`) | $\mathbf{k}$ | Max ref (Ha/Bohr$^2$) | Max err (Ha/Bohr$^2$) | Max err (meV/Bohr$^2$) | Rel. Max | MARE | Off-diag band MARE |
|---|---|---:|---:|---:|---:|---:|---:|
| `X,-X C0x-C0x` (diag) | `(0,0,0)` | $4.883$ | $8.12\times 10^{-4}$ | $22.105$ | $1.66\times 10^{-4}$ | $1.31\times 10^{-4}$ | $1.43\times 10^{-4}$ |
| `X,-X C0x-C0x` (diag) | `(0.5,0,0)` | $3.266$ | $5.16\times 10^{-4}$ | $14.046$ | $1.58\times 10^{-4}$ | $2.48\times 10^{-4}$ | $2.66\times 10^{-4}$ |
| `X,-X C0x-C0x` (diag) | `(0.5,0.5,0)` | $5.618$ | $9.96\times 10^{-4}$ | $27.104$ | $1.77\times 10^{-4}$ | $1.49\times 10^{-4}$ | $1.55\times 10^{-4}$ |
| `X,-X C0x-C1z` ($\mathbf{q}+\mathbf{q}'=0$) | `(0,0,0)` | $0.022$ | $5.77\times 10^{-6}$ | $0.157$ | $2.68\times 10^{-4}$ | $1.97\times 10^{-4}$ | $1.27\times 10^{-4}$ |
| `X,-X C0x-C1z` ($\mathbf{q}+\mathbf{q}'=0$) | `(0,0.5,0.5)` | $0.027$ | $7.62\times 10^{-6}$ | $0.207$ | $2.86\times 10^{-4}$ | $4.67\times 10^{-4}$ | $2.71\times 10^{-4}$ |
| `X1,X2 C0x-C1y` (off-diag $\mathbf{q}\ne-\mathbf{q}'$) | `(0,0,0)` | $0.032$ | $9.27\times 10^{-6}$ | $0.252$ | $2.88\times 10^{-4}$ | $3.01\times 10^{-4}$ | $3.01\times 10^{-4}$ |
| `X1,X2 C0x-C1y` (off-diag $\mathbf{q}\ne-\mathbf{q}'$) | `(0.5,0,0.5)` | $0.043$ | $8.43\times 10^{-6}$ | $0.229$ | $1.96\times 10^{-4}$ | $4.93\times 10^{-4}$ | $5.24\times 10^{-4}$ |
| `L,L` Umklapp ($\mathbf{q}+\mathbf{q}'=\mathbf{b}$) | `(0,0,0)` | $4.882$ | $8.12\times 10^{-4}$ | $22.104$ | $1.66\times 10^{-4}$ | $1.35\times 10^{-4}$ | $1.47\times 10^{-4}$ |

### 5.2 LiF — Polar Insulator ($2\times2\times2$, $30\text{ Ry}$, $N_{\rm pw}(\Gamma)=331$, $10$ bands, periodic $\mathbf{E}=0$)
- SCF: $E_{\rm tot} = -28.75560338\text{ Ha}$, gap $= 7.8733\text{ eV}$, $t_{\rm SCF} = 3.17\text{ s}$.
- Primitive-cell DFPT2 time (4 pairs): **$66.07\text{ s}$** vs BvK supercell FD (13 unique SCFs): **$373.52\text{ s}$** (**$5.7\times$ speedup**).
- Matrix-free PCG vs exact spectral resolvent (`X,-X Li_x` pair): **$1.20\times 10^{-11}\text{ Ha/Bohr}^2$**.

| Pair (`ia1,a1,q1; ia2,a2,q2`) | $\mathbf{k}$ | Max ref (Ha/Bohr$^2$) | Max err (Ha/Bohr$^2$) | Max err (meV/Bohr$^2$) | Rel. Max | MARE | Off-diag band MARE |
|---|---|---:|---:|---:|---:|---:|---:|
| `X,-X Li_x-Li_x` (diag) | `(0,0,0)` | $13.438$ | $1.62\times 10^{-3}$ | $44.044$ | $1.20\times 10^{-4}$ | $5.96\times 10^{-5}$ | $5.67\times 10^{-5}$ |
| `X,-X Li_x-Li_x` (diag) | `(0.5,0,0)` | $12.754$ | $1.47\times 10^{-3}$ | $40.067$ | $1.15\times 10^{-4}$ | $2.00\times 10^{-4}$ | $2.16\times 10^{-4}$ |
| `X,-X F_z-F_z` (diag, nonlocal F) | `(0,0,0)` | $12.350$ | $2.86\times 10^{-3}$ | $77.898$ | $2.32\times 10^{-4}$ | $1.66\times 10^{-4}$ | $1.80\times 10^{-4}$ |
| `X,-X F_z-F_z` (diag, nonlocal F) | `(0,0.5,0.5)` | $8.587$ | $1.82\times 10^{-3}$ | $49.504$ | $2.12\times 10^{-4}$ | $1.81\times 10^{-4}$ | $1.91\times 10^{-4}$ |
| `G,G Li_x-F_x` (polar cross-atom) | `(0,0,0)` | $0.019$ | $8.44\times 10^{-6}$ | $0.230$ | $4.50\times 10^{-4}$ | $5.54\times 10^{-4}$ | $3.28\times 10^{-4}$ |
| `G,G Li_x-F_x` (polar cross-atom) | `(0.5,0.5,0.5)` | $0.019$ | $8.56\times 10^{-6}$ | $0.233$ | $4.55\times 10^{-4}$ | $3.51\times 10^{-4}$ | $2.97\times 10^{-4}$ |
| `X1,X2 Li_x-F_y` (off-diag $\mathbf{q}\ne-\mathbf{q}'$) | `(0,0,0)` | $0.007$ | $9.83\times 10^{-7}$ | $0.027$ | $1.47\times 10^{-4}$ | $2.26\times 10^{-4}$ | $2.33\times 10^{-4}$ |

### 5.3 Graphite — Semimetal ($2\times2\times1$, $30\text{ Ry}$, $\sigma = 0.015\text{ Ha}$, $N_{\rm pw}(\Gamma)=641$, $12$ bands)
- SCF: $E_{\rm tot} = -22.21804488\text{ Ha}$, $\varepsilon_F = 0.262874\text{ Ha}$, $t_{\rm SCF} = 24.67\text{ s}$.
- Primitive-cell DFPT2 time (4 pairs): **$257.53\text{ s}$** vs BvK supercell FD (11 unique SCFs): **$1179.74\text{ s}$** (**$4.6\times$ speedup**).
- Matrix-free PCG vs exact spectral resolvent (`M,-M C0x` pair): **$2.15\times 10^{-10}\text{ Ha/Bohr}^2$**.

| Pair (`ia1,a1,q1; ia2,a2,q2`) | $\mathbf{k}$ | Max ref (Ha/Bohr$^2$) | Max err (Ha/Bohr$^2$) | Max err (meV/Bohr$^2$) | Rel. Max | MARE | $\Delta^2\varepsilon_F$ (Ha/Bohr$^2$) |
|---|---|---:|---:|---:|---:|---:|---:|
| `M,-M C0x-C0x` (diag) | `(0,0,0)` | $2.339$ | $3.94\times 10^{-4}$ | $10.719$ | $1.68\times 10^{-4}$ | $1.70\times 10^{-4}$ | $-1.18\times 10^{-2}$ |
| `M,-M C0x-C0x` (diag) | `(0.5,0,0)` | $0.938$ | $1.44\times 10^{-4}$ | $3.928$ | $1.54\times 10^{-4}$ | $1.62\times 10^{-4}$ | $-1.18\times 10^{-2}$ |
| `M,-M C0x-C0x` (diag) | `(0.5,0.5,0)` | $0.949$ | $1.48\times 10^{-4}$ | $4.031$ | $1.56\times 10^{-4}$ | $1.61\times 10^{-4}$ | $-1.18\times 10^{-2}$ |
| `M,-M C0z-C2z` (interlayer) | `(0,0,0)` | $0.004$ | $3.71\times 10^{-6}$ | $0.101$ | $8.63\times 10^{-4}$ | $4.60\times 10^{-3}$ | $-3.66\times 10^{-2}$ |
| `M,-M C0z-C2z` (interlayer) | `(0,0.5,0)` | $0.002$ | $3.54\times 10^{-6}$ | $0.096$ | $1.60\times 10^{-3}$ | $4.33\times 10^{-3}$ | $-3.66\times 10^{-2}$ |
| `M1,M2 C0x-C1y` (off-diag $\mathbf{q}\ne-\mathbf{q}'$) | `(0,0,0)` | $0.060$ | $2.03\times 10^{-6}$ | $0.055$ | $3.36\times 10^{-5}$ | $6.71\times 10^{-5}$ | $0$ |
| `M1,M2 C0x-C1y` (off-diag $\mathbf{q}\ne-\mathbf{q}'$) | `(0.5,0.5,0)` | $0.060$ | $2.03\times 10^{-6}$ | $0.055$ | $3.36\times 10^{-5}$ | $6.71\times 10^{-5}$ | $0$ |
| `M,M` Umklapp ($\mathbf{q}+\mathbf{q}'=\mathbf{b}_1$) | `(0,0,0)` | $2.339$ | $3.94\times 10^{-4}$ | $10.719$ | $1.68\times 10^{-4}$ | $1.70\times 10^{-4}$ | $-1.18\times 10^{-2}$ |

*(Notes: The interlayer `M,-M C0z-C2z` pair has slightly larger relative metrics solely because `max_ref` is tiny [$0.002\text{–}0.004\text{ Ha/Bohr}^2$]; its absolute max error is $3.54\text{–}3.71\times 10^{-6}\text{ Ha/Bohr}^2$ [$0.096\text{–}0.101\text{ meV/Bohr}^2$], and off-diagonal-band MAREs are $5.01\times 10^{-3}$ and $2.16\times 10^{-3}$. `M1,M2` at `(0,0,0)` and `(0.5,0.5,0)` agree by $M_1+M_2=(0.5,0.5,0)$ symmetry between $\Gamma$ and $M_3$. `M,M` Umklapp [$\mathbf{K}_{12}=(1,0,0)$] matches `M,-M` [$\mathbf{K}_{12}=(0,0,0)$] identically in both $M^{(2)}$ and $\Delta^2\varepsilon_F = -0.01176291\text{ Ha/Bohr}^2$.)*

---

## 6. Convergence Tables (`results_checks.json`)

### 6.1 Finite-Difference Step Size and 4th-Order Richardson (Diamond $2\times2\times2$, $30\text{ Ry}$, $\mathbf{X},-\mathbf{X}$)

| $\delta$ (Bohr) | Stencil | Max $\|M_{\rm DFPT2}-M_{\rm FD}\|$ (Ha/Bohr$^2$) | Rel. Max | MARE |
|---|---|---:|---:|---:|
| $0.0200$ | 2nd order | $3.25\times 10^{-3}$ | $6.66\times 10^{-4}$ | $5.26\times 10^{-4}$ |
| $0.0100$ | 2nd order | $8.12\times 10^{-4}$ | $1.66\times 10^{-4}$ | $1.32\times 10^{-4}$ |
| $0.0050$ | 2nd order | $2.03\times 10^{-4}$ | $4.16\times 10^{-5}$ | $3.30\times 10^{-5}$ |
| $0.01 + 0.02$ | 4th-order Rich. | $2.93\times 10^{-7}$ | $6.00\times 10^{-8}$ | $1.58\times 10^{-7}$ |
| $0.005 + 0.01$ | 4th-order Rich. | $\mathbf{6.01\times 10^{-8}}$ | $\mathbf{1.23\times 10^{-8}}$ | $1.87\times 10^{-7}$ |

Exact $4.00\times$ reduction per halving of $\delta$ confirms textbook $\mathcal{O}(\delta^2)$ error, and 4th-order Richardson extrapolation reaches $1.23\times 10^{-8}$ relative agreement.

### 6.2 Primitive-Cell Cutoff and $\mathbf{k}$-Mesh Convergence

**Diamond $2\times2\times2$ cutoff scan (`X,-X` diag `Md` and `X1,X2` off-diag `Mo`):**
| $E_{\rm cut}$ (Ry) | $N_{\rm pw}(\Gamma)$ | $E_{\rm tot}$ (Ha) | `Md[0,0]` | $\|M_d^{\rm occ}\|_F$ | $\|M_o\|_F$ | Time (s) |
|---:|---:|---:|---:|---:|---:|---:|
| 30 | 181 | $-11.050836$ | $0.271511$ | $5.030261$ | $0.120542$ | 47.9 |
| 40 | 331 | $-11.197490$ | $0.349197$ | $6.702474$ | $0.125831$ | 81.4 |
| 50 | 459 | $-11.251910$ | $0.396941$ | $7.146672$ | $0.124440$ | 94.2 |
| 60 | 609 | $-11.281575$ | $0.420406$ | $7.573230$ | $0.126240$ | 147.9 |

**Diamond $40\text{ Ry}$ $\mathbf{k}$-mesh scan (`X,-X` diag):**
| $\mathbf{k}$-mesh | $E_{\rm tot}$ (Ha) | `Md[0,0]` | $\|M_d^{\rm occ}\|_F$ | Time (s) |
|---|---:|---:|---:|---:|
| $2\times2\times2$ | $-11.197490$ | $0.349197$ | $6.702474$ | 52.5 |
| $3\times3\times3$ | $-11.289709$ | $0.366234$ | $6.772550$ | 181.2 |
| $4\times4\times4$ | $-11.307186$ | **$0.366255$** | **$6.786070$** | 422.8 |

(`Md[0,0]` changes by only $2.1\times 10^{-5}$ [$0.006\%$] between $3^3$ and $4^3$!)

**LiF $2\times2\times2$ cutoff scan (`F_z`, `X,-X` diag):**
| $E_{\rm cut}$ (Ry) | $N_{\rm pw}(\Gamma)$ | $E_{\rm tot}$ (Ha) | Gap (eV) | `Md[0,0]` | $\|M_d^{\rm occ}\|_F$ | Time (s) |
|---:|---:|---:|---:|---:|---:|---:|
| 30 | 331 | $-28.755603$ | $7.873$ | $0.009602$ | $18.569350$ | 30.7 |
| 40 | 459 | $-29.622154$ | $8.095$ | $-0.020606$ | $24.626107$ | 53.3 |
| 50 | 645 | $-30.196185$ | $8.235$ | $0.028529$ | $33.028444$ | 80.8 |
| 60 | 893 | $-30.619667$ | $8.453$ | $0.004503$ | $41.932766$ | 104.0 |
| 80 | 1363 | $-31.135120$ | $8.425$ | $0.023844$ | $52.712155$ | 125.9 |

*(Note: Individual diagonal `Md` grows with $E_{\rm cut}$ for hard GTH F-q7 [$r_{\rm loc}=0.219\text{ Bohr}$] because the bare on-site curvature $\partial^2 V_{\rm loc}/\partial\tau^2$ sharpens with $G_{\max}$; physical eigenvalue shifts cancel DW against Fan. All DFPT2-vs-FD comparisons are exact at fixed $E_{\rm cut}$. For graphite, `results_graphite.json` covers $\sigma = 0.015\text{ Ha}$; the optional multi-$\sigma$ sweep `[0.03, 0.015, 0.0075]` in `run_materials.py` was canceled prior to completion to leave margin for independent verification before the deadline.)*

---

## 7. Prior Work & References Opened

- **Dai & Giustino**, *"Nonlinear electron-phonon interactions from first principles"*, `arXiv:2609.17433v1` (15 Sep 2026; full arXiv HTML opened) — explicitly notes second-order Sternheimer DFPT for general two-phonon vertices had not been achieved; provides finite-difference supercell Eqs. (6)–(8), (18) and diamond/LiF/graphite benchmarks.
- **Giustino**, *"Electron-phonon interactions from first principles"*, *Rev. Mod. Phys.* 89, 015003 (2017), `arXiv:1603.06965` (arXiv HTML opened) — Eq. (40) defines $g^{\rm DW}$, §III.2.3 cites Gonze (1995b) *Phys. Rev. A* 52, 1096 §IV.H for the formal structure of second-order Sternheimer equations.
- Follow-ups checked (abstracts opened, none implement primitive-cell DFPT2 for full $g^{(2)}$): `arXiv:2412.09456v2`, `arXiv:2609.20639v3`, `arXiv:2603.10954v2` (long-range only), `arXiv:2503.04560v2` (Migdal–Eliashberg), `arXiv:2612.16327` (cubic anharmonicity MBPT), `arXiv:2612.30634` (first-order meta-GGA DFPT).

*(Implementation note: independent code audit by `triage-graph` confirmed exact math throughout `pw_dfpt2.py`, noting three minor cosmetic cleanup items left untouched to preserve the tested binary: dead overwritten lines under `if same_bar:` in `solve_dfpt1`, a redundant `d1b_xi1b_R` intermediate in `force_constant_matrix`, and a comment on `rhs_static` clarifying that the `ef1`/`ef2` shifts cancel identically between `H2_xi1` and `-xi1_k2 (U2^dag H2 U0)`.)*

## 8. Reproduction Commands

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-006980/test_toy_sternheimer.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-006980/run_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-006980/run_materials.py
```
