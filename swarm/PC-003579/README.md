# PC-003579: Quantum Disordering of a Pair Density Wave Above $H_{c2}$ and Origin of the High-Field Small-Pocket CDW Metal in Cuprates

This folder contains the revised analytical report, reproducible Python/Numba code, structured numerical datasets, and automated verification suite for **PC-003579**. See [`solution.md`](solution.md) for full derivations, convergence tables, and literature audit, and [`result.json`](result.json) for the structured summary.

## Scoped Conditional Verdict

Within a coupled three-stage theoretical and numerical model—(I) an all-Landau-level 2+1D large-$N$ field theory of bidirectional charge-$2e$ PDW bosons in perpendicular field $B$ including **both** $2\mathbf{P}$-CDW ($\sigma$) and charge-$4e$ Abrikosov vortex-lattice ($\Delta_{4e}$) order parameters self-consistently, (II) an exact 2D real- and Matsubara-frequency one-loop fermion self-energy analysis on the Dai–Senthil–Lee YBCO dispersion (`arXiv:1906.01656`), and (III) a converged Peierls-substituted Hofstadter recursive Green's function (RGF) calculation cross-checked against full-dispersion Onsager quantization—quantum disordering of a bidirectional charge-$2e$ PDW in perpendicular $B$ yields longer-range bidirectional $2\mathbf{P}$-CDW order hosting a small reconstructed nodal diamond electron pocket ($F_{\text{Ons}} = 480.84\text{ T}$, $m_{\text{band}} = 0.6434\,m_e$) with exponentially suppressed one-loop PDW damping and near-Lifshitz–Kosevich (LK) scaling down to $40\text{ mK}$ **conditionally, inside explicitly narrowed coupling and particle–hole-asymmetry windows**, and assuming the antinodal pseudogap persists non-perturbatively.

Crucially, the phase diagram distinguishes three ordered regimes above the symmetric phase:
1. **Pure vestigial bidirectional $2\mathbf{P}$-CDW ($\sigma > 0, \bar{\Delta}_{4e} = 0, \rho_{2e} = 0$)**;
2. **Purely vestigial bidirectional $2\mathbf{P}$-CDW + charge-$4e$ coexistence ($\sigma > 0, \bar{\Delta}_{4e} > 0, \rho_{2e} = 0, E_{\text{Bog}} > 0$)**;
3. **Secondary charge-$2e$ PDW condensation ($\sigma > 0, \bar{\Delta}_{4e} > 0, \rho_{2e} > 0, E_{\text{Bog}} = 0$)**, which exits the quantum-disordered PDW regime.

### Which Pairing & Charge Correlations Survive (Purely Vestigial Regimes, $\rho_{2e} = 0$)
- **Charge-$2e$ PDW pairing:** Quantum-disordered to short range ($\xi_{\text{PDW}}(B) \approx 6.0\text{--}12.4\,a_0 \le \ell_{2e}(B) \approx 6.1\text{--}12.6\,a_0$ across $14\text{--}60\text{ T}$), leaving zero bilinear anomalous pairing gap ($\Sigma_{12}^{\text{anom}} \equiv 0$) on the nodal pocket while supporting a preformed antinodal pseudogap.
- **Axial $2\mathbf{P}$-CDW vs diagonal MDW/CDW:** Bidirectional axial $2\mathbf{P}$-CDW ($\mathbf{Q}_x = 2\mathbf{P}_x, \mathbf{Q}_y = 2\mathbf{P}_y$) acquires longer-range order above $14\text{ T}$ in Model B (pinned to $\xi_{\text{CDW}} \sim 150\,a_0$), while diagonal $(\mathbf{P}_x \pm \mathbf{P}_y)$ MDW/CDW is suppressed by velocity anisotropy $\alpha_v = v_\perp/v_\parallel \neq 1$ by $R_{\text{MDW}}^{\text{LLL}}(\alpha_v) = \frac{2\alpha_v}{1+\alpha_v^2}$ (and charge-$4e$ LLL pairing by $\lambda_{\max}^{(4e)}(\alpha_v) = \frac{1}{4}(1 + \sqrt{2\alpha_v/(1+\alpha_v^2)}) < \frac{1}{2}$).
- **Charge-$4e$ superconductivity:** Absent for $g_{4e}/g_{\text{cdw}} \le r_{\text{crit}}^{\text{CDW}}(B)$ (pure $2\mathbf{P}$-CDW metal, matching vanishing superconducting remnants above $H_{c2}$ as in La-214, Shi et al., *Nature Commun.* **11**, 3323 (2020)), and coexists vestigially with $2\mathbf{P}$-CDW for $r_{\text{crit}}^{\text{CDW}}(B) < g_{4e}/g_{\text{cdw}} < r_{2e}^{\text{tri}}(B)$ (providing a model realization of zero-resistance vortex matter coexisting with a gapless CDW-reconstructed nodal pocket, cf. Hsu et al., *PNAS* **118**, e2021216118 (2021)). Above $r_{2e}^{\text{tri}}(B)$ in a rigid triangular vortex lattice, secondary $2e$-PDW condensation ($\rho_{2e} > 0$) enters instead.

---

## Key Quantitative Findings & Revised Validity Conditions

### 1. When Charge-$2e$ PDW Bosons Stay Gapped vs Condense at $T = 0, B > 0$
- **Strict LLL protection holds only for $\kappa = 0, \Delta_{4e} = 0$ (or flat-band / finite Landau damping $\gamma > 0$):** At $\kappa = 0$ and $\Delta_{4e} = 0$, the exact Hurwitz-zeta tadpole $I_1^{\text{ren}}(M_0, B) = \frac{\omega_B}{4\pi\sqrt{2}}\zeta(\frac{1}{2}, \frac{M_0^2}{2\omega_B^2}) \sim +\frac{\omega_B^2}{4\pi v_b^2 M_0}$ diverges as $M_0 \to 0^+$, keeping the $2e$ bosons gapped ($M_0(B) > 0$, $\xi_{\text{PDW}}(B) \approx 6.0\text{--}12.4\,a_0 \le \ell_{2e}(B) \approx 6.1\text{--}12.6\,a_0$ across $14\text{--}60\text{ T}$).
- **Two explicit mechanisms lift LLL protection and condense the $2e$ PDW ($\rho_{2e} > 0$):**
  1. **Charge-$4e$ vortex-lattice dispersion:** In a rigid periodic charge-$4e$ Abrikosov vortex lattice ($\Delta_{4e}(\mathbf{r}) \neq 0$), 2D magnetic Brillouin zone (MBZ) dispersion of the LLL Bogoliubov band closes $E_{\text{Bog}} \to 0^+$ at the hexagonal $K$-point once $g_{4e}/g_{\text{cdw}} > r_{2e}^{\text{tri}}(B)$, inducing secondary $2e$-PDW condensation ($\rho_{2e} > 0$). For example, at **$g_{4e}/g_{\text{cdw}} = 0.10$** in the rigid triangular lattice, the $2e$ PDW condenses across **$16\text{--}35\text{ T}$** on our sweep grid (exact continuous crossing **$15.22\text{--}37.98\text{ T}$**, with $\rho_{2e} = 0.070\text{--}0.272$).
  2. **Particle–hole asymmetry $\kappa \neq 0$ at zero Landau damping ($\gamma = 0$):** Because $\kappa \neq 0$ with $\gamma = 0$ cuts off the LLL tadpole divergence, on the pure-$2\mathbf{P}$-CDW saddle the physical light branch $M_-(\kappa) = \sqrt{\tilde{M}_-^2 - \kappa^2/4}$ closes (condensing the $2e$ PDW even at $g_{4e} = 0$) at **$|\kappa| = \kappa_{2e}^{\text{CDW}} = 5.33\text{ meV}$ at $20\text{ T}$** ($6.47\text{ meV}$ at $30\text{ T}$, $9.10\text{ meV}$ at $14\text{ T}$). Any finite Landau damping $\gamma > 0$ logarithmically restores $M_- > 0$.

### 2. Revised Coupling Windows (Replacing $g_{4e} < 2 g_{\text{cdw}}$) and Coupled $(2\mathbf{P}\text{-CDW}, \text{charge-}4e)$ Phase Diagram
- **Symmetric-state bubble bound ($\kappa = 0$):** The exact all-LL inequality $\frac{1}{2} < \Pi_{4e}^{(0)}(B)/\Pi_{\text{CDW}}(0; B) < 1$ reaches $1/2$ only in the deep-LLL asymptote $M_0/\omega_B \to 0$. Therefore, symmetric-state $2\mathbf{P}$-CDW dominance at **all** $B > 0$ is guaranteed only for **$g_{4e} \le g_{\text{cdw}}$** (not $g_{4e} < 2 g_{\text{cdw}}$). In Model B ($u_0 = 8.0, g_{\text{cdw}} = 12.5$, quartic stability $g_{\text{cdw}} + g_{4e} < 4 u_0 = 32.0$), symmetric-state dominance holds for $g_{4e}/g_{\text{cdw}} < r_{\text{dom}}^{\text{sym}}(B) \in [1.016, 1.407]$ over $2\text{--}60\text{ T}$ ($1.040$ at $5\text{ T}$, $1.142$ at $12\text{ T}$, $1.190$ at $14\text{ T}$, peaking at $1.407$ at $35\text{ T}$), and avoiding linearized charge-$4e$ onset at $12\text{ T}$ requires $g_{4e}/g_{\text{cdw}} < 1.378$.
  - **Explicit counterexample at $B = 12\text{ T}$, $g_{4e} = 1.5\,g_{\text{cdw}}$, $\kappa = 0$:** Even in the linearized symmetric state, $g_{4e}\Pi_{4e}^{\text{sym}} = 1.0884 > 1$ while $g_{\text{cdw}}\Pi_{\text{CDW}}^{\text{sym}} = 0.8283 < 1$, so charge-$4e$ is already linearly unstable before the $14\text{ T}$ CDW onset. Nonlinearly, first-order cooperative coexistence preempts the symmetric state at $12\text{ T}$ already for $g_{4e}/g_{\text{cdw}} > r_{\text{1st}}^{\text{tri}}(12\text{ T}) = 0.3746$ (rigid triangular) or $r_{\text{1st}}^{\text{flat}}(12\text{ T}) = 0.4806$ (flat-band).
- **Self-consistent coupled $(2\mathbf{P}\text{-CDW}, \text{charge-}4e)$ ground states in Model B** (exact Hermite–Bloch triangular $\beta_A = 1.1596$ and square $\beta_A = 1.1803$ vortex-lattice solver, verified to $3.0\times 10^{-15}$ against finite-$N_{\text{LL}}$ $\Pi_{4e}$ and converged across $N_k = 32, 64$ and $N_{\text{LL}} = 1, 4, 8$, plus a flat-band $\beta_A = 1$ melted vortex-liquid benchmark):
  - **Pure charge-$4e$ ($\sigma = 0$) never wins anywhere in Model B** (checked across $B = 5\text{--}60\text{ T}$ and $g_{4e}/g_{\text{cdw}} \in [0.01, 1.50]$); bidirectional coexistence strictly beats both pure charge-$4e$ and unidirectional coexistence.
  - **Pure vestigial $2\mathbf{P}$-CDW** spans the entire $14\text{--}60\text{ T}$ window only for $g_{4e} \le 0$ or $g_{4e}/g_{\text{cdw}} \le r_{\text{crit}}^{\text{CDW,min}} = 0.0195$ (at $22\text{ T}$), and persists on the dome wings for $0.02 < g_{4e}/g_{\text{cdw}} < 0.27$.
  - **Purely vestigial bidirectional $2\mathbf{P}$-CDW + charge-$4e$ coexistence ($\rho_{2e} = 0, E_{\text{Bog}} > 0$)** spans $r_{\text{crit}}^{\text{CDW}}(B) < g_{4e}/g_{\text{cdw}} < r_{2e}^{\text{tri}}(B)$ in the rigid triangular vortex lattice (e.g., $g_{4e}/g_{\text{cdw}} = 0.05$ remains purely vestigial with $\rho_{2e} = 0$ across all $14\text{--}60\text{ T}$: pure $2\mathbf{P}$-CDW at $14\text{ T}$ and $45\text{--}60\text{ T}$, vestigial coexistence across $16\text{--}40\text{ T}$ with $E_{\text{Bog}} = 0.282\text{ meV}$ at $20\text{ T}$). Including first-shell spatial modulation of $(m^2(\mathbf{r}), \sigma(\mathbf{r}))$ at $20\text{ T}$ restores $F_{\text{tri}} < F_{\text{sq}}$ in the vestigial phase, raises $E_{\text{Bog}}(0.05)$ from $0.282$ to $0.475\text{ meV}$, and shifts $r_{2e}^{\text{tri}}$ upward from $0.0552$ to $0.0599$ ($r_{2e}^{\text{sq}}: 0.0381 \to 0.0590$). In the flat-band (melted vortex-liquid) limit, coexistence stays purely vestigial ($\rho_{2e} = 0$) throughout up to $12\text{ T}$ preemption at $0.4806$.
  - **Secondary $2e$-PDW condensation ($\rho_{2e} > 0, E_{\text{Bog}} = 0$):** Occurs for $g_{4e}/g_{\text{cdw}} > r_{2e}^{\text{tri}}(B)$ in the rigid triangular lattice. At $g_{4e}/g_{\text{cdw}} = 0.10$, $14\text{ T}$ and $40\text{--}45\text{ T}$ are vestigial coexistence ($E_{\text{Bog}} = 3.21, 0.625, 2.24\text{ meV}$), $50\text{--}60\text{ T}$ are pure $2\mathbf{P}$-CDW, and the dome core **$16\text{--}35\text{ T}$** (continuous crossing **$15.22\text{--}37.98\text{ T}$**) condenses the $2e$ PDW ($\rho_{2e} = 0.070\text{--}0.272$); in the flat-band limit, $14\text{--}45\text{ T}$ remain purely vestigial coexistence ($E_{\text{Bog}} = 1.40\text{--}3.53\text{ meV}$).

### 3. Revised Particle–Hole Asymmetry ($\kappa$) Bounds (Replacing $|\kappa| < 2 M_0$)
- The crossing $|\kappa_c|/M_0 = 2$ applies **only** in the deep-LLL limit $M_0/\omega_B \to 0$ at $g_{4e} = g_{\text{cdw}}, \gamma = 0$.
- Exact all-LL evaluation (closed-form residue formulas verified to $< 3\times 10^{-16}$ against quadrature) in Model B's symmetric state at $g_{4e} = g_{\text{cdw}}, \gamma = 0$ yields strictly smaller crossings: $|\kappa_c|/M_0 = 0.426$ ($2\text{ T}$) and $0.636\text{--}1.467$ over $5\text{--}60\text{ T}$ (self-consistently $0.634\text{--}1.296\,M_0(0)$ over $5\text{--}60\text{ T}$ and $1.007\text{--}1.296\,M_0(0)$ over $12\text{--}60\text{ T}$, vanishing as $B \to 0$).
- On the pure-$2\mathbf{P}$-CDW saddle at $\gamma = 0$, the light branch closes at $|\kappa| = \kappa_{2e}^{\text{CDW}} = 5.33\text{ meV}$ at $20\text{ T}$ ($6.47\text{ meV}$ at $30\text{ T}$, $9.10\text{ meV}$ at $14\text{ T}$).
- Finite Landau damping $\gamma > 0$ restores $M_- > 0$ logarithmically and lifts the $20\text{ T}$ all-LL crossing ($g_{4e} = g_{\text{cdw}}$) from $1.365$ ($\gamma = 0$) to $1.524$ ($\gamma/M_0 = 0.25$), $1.680$ ($\gamma/M_0 = 0.5$), and $1.988$ ($\gamma/M_0 = 1.0$).

#### Summary of Model B Coupling ($g_{4e}/g_{\text{cdw}}$) and $\kappa$ ($\gamma = 0$) Boundaries

| $B$ (T) | $r_{\text{dom}}^{\text{sym}}$ | $r_{\text{lin},4e}^{\text{sym}}$ | $r_{\text{1st}}^{\text{tri}}$ / $r_{\text{1st}}^{\text{flat}}$ | $r_{\text{crit}}^{\text{CDW}}$ | $r_{2e}^{\text{tri}}$ / $r_{2e}^{\text{sq}}$ | $\lvert\kappa_c\rvert/M_0$ (all-LL, $g_{4e}=g_{\text{cdw}}$, fix / sc) | $\kappa_{2e}^{\text{CDW}}$ (meV) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $5$ | $1.0403$ | $1.8662$ | $0.6963$ / $0.9362$ | (sym) | (sym) | $0.636$ / $0.634$ | (sym) |
| $12$ | $1.1416$ | $1.3782$ | $0.3746$ / $0.4806$ | (sym) | (sym) | $1.034$ / $1.007$ | (sym) |
| $14$ | $1.1902$ | $1.1943$ | — | $0.0983$ | $0.1444$ / $0.1195$ | $1.145$ / $1.096$ | $9.10$ |
| $20$ | $1.3247$ | $0.8515$ | — | $0.0207$ | $0.0552$ / $0.0381$ | $1.365$ / $1.240$ | **$5.33$** |
| $22$ | $1.3531$ | $0.8053$ | — | **$0.0195$** | $0.0525$ / $0.0359$ | $1.402$ / $1.260$ | $5.38$ |
| $30$ | $1.4023$ | $0.7854$ | — | $0.0247$ | $0.0650$ / $0.0450$ | $1.462$ / $1.290$ | $6.47$ |
| $35$ | **$1.4069$** | $0.8340$ | — | $0.0335$ | $0.0846$ / $0.0597$ | **$1.467$** / $1.295$ | $7.58$ |
| $40$ | $1.4043$ | $0.9002$ | — | $0.0476$ | $0.1123$ / $0.0815$ | $1.464$ / $1.296$ | $8.98$ |
| $50$ | $1.3920$ | $1.0529$ | — | $0.1046$ | $0.1942$ / $0.1527$ | $1.450$ / $1.294$ | $13.06$ |
| $60$ | $1.3785$ | $1.2122$ | — | $0.2720$ | $0.3118$ / $0.2727$ | $1.434$ / $1.291$ | melts ($29.45$)$^*$ |

*(At $B = 20\text{ T}$, first-shell spatial modulation of $(m^2(\mathbf{r}), \sigma(\mathbf{r}))$ shifts $r_{2e}^{\text{tri}}: 0.0552 \to 0.0599$ and $r_{2e}^{\text{sq}}: 0.0381 \to 0.0590$. $^*$At $B = 60\text{ T}$, $\gamma = 0$, $M_-(\kappa) \ge 4.69\text{ meV}$ never closes on the pure-CDW branch; instead, CDW melts continuously into the gapped symmetric phase at $|\kappa_{\text{melt}}^{\text{CDW}}| = 29.45\text{ meV}$, deferring $2e$ condensation to $\kappa_{2e}^{\text{sym}} = 54.05\text{ meV}$.)*

### 4. Nodal Pocket, One-Loop Scattering & Hofstadter Quantum Oscillations (Scoped to $\rho_{2e} = 0$, One-Loop Order)
- **Reconstructed nodal diamond pocket (`1906.01656` YBCO dispersion, $p = 0.108, Q = 0.308 \times 2\pi$):** $F_{\text{Ons}} = 480.84\text{ T}$ ($A/A_{\text{BZ}} = 1.723\%$), $m_{\text{band}} = 0.6434\,m_e$, Luttinger boson count $N_b = 9.040$ per effective MDW cell (target $9$; $8.093$ vs target $8$ at $p = 0.080, Q = 2\pi/3$).
- **One-loop protection in both pure $2\mathbf{P}$-CDW and vestigial coexistence ($\rho_{2e} = 0$):** $U(1)$ charge conservation enforces $\Sigma_{12}^{\text{anom}} \equiv 0$, and momentum mismatch ($|\xi_{-\mathbf{k}+\mathbf{P}}| \ge 147.6\text{ meV}$) locks $\Omega_{\text{th}} \ge 73.1\text{ meV}$ ($72.5\text{ meV}$ at $\mathbf{k}_{\text{TIP}}$) and $E_{\text{act}} \ge 47.0\text{ meV}$. Thus $\Gamma_{\text{TIP}}^{(1\text{-loop})}(15\text{ K}) = 9.4\times 10^{-17}\text{ meV}$ (pure CDW, $\Delta_b = 2.5\text{ meV}$), $8.2\times 10^{-17}\text{ meV}$ (two-branch coexistence $G_{11}$ at $E_{\text{Bog}} = 0.282\text{ meV}, 7.88\text{ meV}$; $9.6\times 10^{-17}\text{ meV}$ single branch $0.282\text{ meV}$; $8.9\times 10^{-17}\text{ meV}$ ultra-soft $0.05\text{ meV}$), with $Z_{\text{pocket}} = 0.9887\text{--}0.9895$ ($m^*_{\text{ren}} = 0.650\text{--}0.651\,m_e$). Quasistatic scattering at $\xi_{\text{PDW}} = 9.0\,a_0$ opens an antinodal pseudogap $\Delta_{\text{PG}} = 78.25\text{ meV}$ ($\hbar\omega_c(20\text{ T})/\Delta_{\text{PG}} = 0.0455 \le 0.06$, invariant under uniform Gutzwiller scaling $Z_{\text{corr}} \approx 0.40 \implies m^* \to 1.62\,m_e$).
- **Converged Peierls Hofstadter RGF & Onsager LK scaling ($B \in [25, 45]\text{ T}, T = 0.04\text{--}15\text{ K}$):** $F_{\text{Hof}} = 481.79\text{ T}$ ($0.197\%$ vs $F_{\text{Ons}}$); low-$T$ LK slope vs $X^2$ is $0.1579$ (Hofstadter) and $0.1704$ (Onsager) vs exact $1/6 = 0.1667$ for **both** pure $2\mathbf{P}$-CDW and one-loop vestigial coexistence (coexistence/pure-CDW $T \to 0$ amplitude ratio $0.9994$), whereas matched uniform $d$-wave SC (BPT vortex state) is suppressed $333\times\text{--}460\times$ with collapsed slope ($0.0641\text{--}0.0897$).
- **Scoped QO onset envelope:** Inside the purely vestigial Model B windows ($g_{4e}/g_{\text{cdw}} \le 0.0195$ pure $2\mathbf{P}$-CDW, or e.g. $g_{4e}/g_{\text{cdw}} = 0.05$ across $14\text{--}60\text{ T}$ in the rigid triangular lattice, or $< 0.481$ in the melted vortex-liquid limit at one-loop order), the $14\text{ T}$ transition jumps $\xi_{\text{CDW}}$ from $< 10\,a_0$ to $\xi_{\text{pin}} = 150\,a_0$, turning on QO at $B_{\text{on}} \approx 18\text{--}24\text{ T}$. Once $\rho_{2e} > 0$ (e.g., $16\text{--}35\text{ T}$ at $g_{4e}/g_{\text{cdw}} = 0.10$) or below-$14\text{ T}$ preemption occurs, this gapped-boson envelope no longer applies.

---

## Explicit Scope & Remaining Open Questions

- **Large-$N$ & vortex physics:** Physical $N = 1$ 3D vortex-solid/melting physics, interlayer coupling $J_\perp$, full multi-shell spatial modulation of $(m^2(\mathbf{r}), \sigma(\mathbf{r}))$, and charge-$2e$ condensate harmonics when $\rho_{2e} > 0$ are outside our large-$N$ model.
- **Beyond one-loop in coexistence:** Two-loop four-fermion scattering from $\Delta_{4e}^* c c c c$ and charge-$4e$ vortex superflow are omitted, and ordered-$2e$-PDW BdG vortex physics (`arXiv:2103.01892`) replaces our Part II/III analysis when $\rho_{2e} > 0$.
- **Microscopic cuprate physics:** A non-perturbative 2D derivation of the antinodal bosonic Mott gap, uniform Gutzwiller mass enhancement ($Z_{\text{corr}} \approx 0.40$ to reach $m^* = 1.676\,m_e$), and orthorhombic uniaxial vs biaxial CDW selection in real YBCO remain open.

---

## Reproducibility & Repository Layout

Run the complete deterministic single-core calculation and automated assertion suite:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 run_all.py
```

- **Expected runtime & resources:** $\approx 300\text{ s}$ on 1 CPU core, `< 350 MB` peak RAM, exit code `0`, ending with `ALL ASSERTIONS PASSED!`.
- **Dependencies:** Python 3 with `numpy`, `scipy`, `mpmath`, and `numba`.

### Files

- `README.md`: This overview (aligned with `solution.md` and `result.json`).
- `solution.md`: Full analytical derivations, convergence tables, coupled phase diagram, and discussion.
- `result.json`: Structured JSON summary of the scoped claim, open parts, prior art, and verification checks.
- `run_all.py`: End-to-end driver executing Parts I–III and verifying all analytical identities, coupling/$\kappa$ bounds, coexistence thresholds, and convergence assertions.
- `code/part1_boson_landau_field_theory.py`: Part I all-LL bosonic field theory, Hurwitz-zeta & 1D charge-$4e$ proper-time integrals, anisotropic LLL eigenvalue proof, all-LL $\kappa$ & finite-$\gamma$ bounds, and self-consistent coupled $(2\mathbf{P}\text{-CDW}, \text{charge-}4e)$ vortex-lattice / flat-band / first-shell inhomogeneous solver.
- `code/part2_fermion_self_energy_luttinger.py`: Part II YBCO nodal diamond pocket reconstruction, MDW Luttinger counting, exact 2D real- and Matsubara-frequency one-loop self-energies (pure CDW and vestigial coexistence Bogoliubov regimes), $\sigma_q \to 0$ BdG check, antinodal pseudogap dichotomy, and `1906.01656` $36 \times 36$ ordered-PDW benchmark.
- `code/part3_hofstadter_qo_damping.py`: Part III Numba-JIT Peierls Hofstadter RGF, independent full-DSL Onsager cross-check, LK $T$-dependence for pure $2\mathbf{P}$-CDW and one-loop vestigial coexistence vs uniform $d$-SC (BPT & BCS avg), real-space finite-$\xi_{\text{CDW}}$ disordered cylinder, and scoped Model B field-onset envelope.
- `data/{part1_results.json, part2_results.json, part3_results.json}`: Full structured numerical outputs reproducing every number and table in `solution.md` and this `README.md`.
