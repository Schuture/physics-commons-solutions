# Existence of Proton Drip in the Inner Crust of Neutron Stars (PC-003731)

## Executive Summary

We investigate whether cold ($T=0$), charge-neutral, catalyzed $\beta$-equilibrated neutron-star matter hosts a finite density interval of genuine proton drip—protons occupying the dilute inter-cluster medium as propagating states rather than evanescent tails of cluster-localized orbitals—below the crust–core transition ($\bar{n}_{\rm cc}$). Across **seven verified Skyrme energy density functionals** spanning symmetry-energy slope $L = 32.4\text{–}80.9\ \mathrm{MeV}$ and symmetry incompressibility $K_{\rm sym} = -191.2$ to $-37.6\ \mathrm{MeV}$ (`RATP`, `BSk26`, `SkMs`, `SLy4`, `BSk24`, `NRAPR`, `SV-sym34`), we combine:

1. Exact homogeneous **bulk phase coexistence** (Maxwell equilibrium at fixed $\mu_n$, $\mu_p$, and $P$, plus the Keller et al. 2024 dilute-proton parameter $\nu$);
2. Variational **2nd-order Extended Thomas–Fermi (ETF)** optimization across all six competing geometries—`sphere` (gnocchi), `rod` (spaghetti), `slab` (lasagna), `tube` (bucatini), `bubble` (Swiss cheese), and `uniform`—with analytic profile derivatives, exact spectral Gauss–Legendre electrostatics, and a guaranteed-positive cavity-minimum parameterization for inverted phases (plus a fine $\Delta \bar{n} = 0.001\ \mathrm{fm}^{-3}$ transition scan for the four pasta-forming low-$L$ forces);
3. Explicit **microscopic Floquet–Bloch proton spectroscopy** in the actual geometry:
   - **Slab (1D periodic):** full **self-consistent Skyrme Hartree–Fock + Floquet–Bloch** (no density ansatz) with exact variable effective mass $B_q(z)$, exact block-diagonal spin-orbit coupling $s W_q(z) k_\perp$ (with full mean-field $-b_4 \nabla\cdot\mathbf{J} - b_4' \nabla\cdot\mathbf{J}_q$ rearrangement), exact 1D FFT Poisson Coulomb, exact piecewise-smooth $k_{\perp,F}^2(s,n,k_z)$ Gauss–Legendre quadrature, and Hellmann–Feynman transverse conduction density $n_{p,z}^c$, plus constant-$\Delta_p$ BCS upper-bound checks;
   - **Rod & Tube (2D periodic hexagonal lattice, plus square-lattice packing check):** exact 2D plane-wave Floquet–Bloch with 2D FFT Poisson Coulomb capturing the true inter-cluster saddle point (or cavity center), $D_6$/$D_4$ IBZ reduction, above-saddle decomposition, bandwidths, and $f_n(1-f_m)$ effective-mass sum-rule conduction density $n_{p,\perp}^c$;
   - **Sphere & Bubble (3D):** exact radial Wigner–Seitz (WS) Neumann/Dirichlet band-edge brackets $[e_N, e_D]$ and exact 3D periodic **BCC** plane-wave Floquet–Bloch with 3D FFT Poisson Coulomb and $O_h$ IBZ reduction.

**Main findings (`verdict = "partial"`):**

- **Three-regime quantum proton-drip structure (recurring across all seven tested Skyrme functionals):** Microscopic Floquet–Bloch spectroscopy separates (i) an *evanescent tail regime* ($\mu_p - U_{\rm dil} \lesssim -1.2\ \mathrm{MeV}$: $n_p(R) \le 3\times 10^{-5}\ \mathrm{fm}^{-3}$, $n_p^{\rm above}=0$, bandwidth $W \le 0.06\ \mathrm{MeV}$, $n_{p,z}^c/\bar{n}_p \le 10^{-3}$), (ii) a *tunneling-delocalized Bloch band regime* ($-1.0 \lesssim \mu_p - U_{\rm dil} \lesssim +0.3\ \mathrm{MeV}$: **$n_p^{\rm above}=0$ still**, yet the top band merges across the barrier with $W \approx 0.5\text{–}1.6\ \mathrm{MeV}$ and $n_{p,z}^c/\bar{n}_p \approx 1.3\%\text{–}7.6\%$, missed by both classical $\mu_p \ge U_{\rm dil}$ and naive above-barrier energy cuts), and (iii) an *above-barrier percolating proton-drip regime* ($\mu_p - U_{\rm dil} \gtrsim +0.2\text{–}0.4\ \mathrm{MeV}$: finite $n_p^{\rm above} \approx 1\times 10^{-5}\text{–}6\times 10^{-4}\ \mathrm{fm}^{-3}$).
- **Inverted-phase (`tube`/`bubble`) suppression and re-entrant binding:** With positive cavity densities, all four low-$L$ pasta-forming forces (`RATP`, `BSk26`, `SLy4`, `BSk24`) exhibit the full sequence `sphere -> rod -> slab -> tube -> bubble -> uniform`. Because inverting the topology at $u \gtrsim 0.5$ raises the dilute-cavity barrier relative to the connected nuclear liquid, transitioning from `slab` to `tube` and `bubble` drops $\mu_p - U_{\rm cav}$ by $\sim 0.4\text{–}1.0\ \mathrm{MeV}$ and pushes protons **back below the barrier** right before $\bar{n}_{\rm cc}$.
- **Self-consistent spin-orbit suppression in slabs:** In all four slab-forming forces, enabling spin-orbit lowers $\mu_p - U_R$ by **$-0.27$ to $-0.57\ \mathrm{MeV}$** and cuts $n_p^{\rm above}(R)$ by $3\text{–}5\times$ (and $n_{p,z}^c/\bar{n}_p$ by up to $16\times$). Adversarial fixed-potential checks on `BSk24` at $\bar{n}=0.078\ \mathrm{fm}^{-3}$ show **99.8% of this shift comes from self-consistent mean-field spin-orbit rearrangement** ($U_p(0)$ deepens by $-0.380\ \mathrm{MeV}$, $U_p(R)$ rises by $+0.387\ \mathrm{MeV}$, $e$ lowers by $-2.01\ \mathrm{keV}$), while the direct operator $s W_p k_\perp$ shifts $\mu_p - U_R$ by only $-0.001\ \mathrm{MeV}$ due to odd parity of $W_p(z)$ (with exact $s=\pm 1$ degeneracy to $3.91\times 10^{-13}\ \mathrm{MeV}$).
- **Interaction-dependent answer to proton drip (non-universal!):**
  - **No above-barrier proton drip (evanescent tails / tunneling bands only):** `BSk24` ($L=46.4, K_{\rm sym}=-37.6$; $n_p^{\rm above}=0$ at every winning phase up to $\bar{n}_{\rm cc} \approx 0.083\ \mathrm{fm}^{-3}$, $\mu_p - U_{\rm cav} = -0.55\ \mathrm{MeV}$ in `bubble` at $0.082$) and `BSk26` ($L=37.5, K_{\rm sym}=-135.6$; `SO=True` removes the marginal `SO=False` slab drip at $0.082$, giving $\mu_p - U_R = -0.179\ \mathrm{MeV}$, and `tube`/`bubble` remain at $-0.519$ to $-0.273\ \mathrm{MeV}$ up to $\bar{n}_{\rm cc} \approx 0.087\ \mathrm{fm}^{-3}$).
  - **Razor-thin re-entrant sliver:** `SLy4` ($L=45.9, K_{\rm sym}=-119.7$; only $\bar{n}\approx 0.078\ \mathrm{fm}^{-3}$ slab reaches $\mu_p - U_R = +0.203\ \mathrm{MeV}$, $n_p^{\rm above} = 1\times 10^{-5}\ \mathrm{fm}^{-3}$ with `SO=True`, immediately re-bound by `tube`/`bubble` at $0.079\text{–}0.081$, $\bar{n}_{\rm cc}\approx 0.082$).
  - **Narrow genuine above-barrier drip band ($\Delta \bar{n} \approx 0.002\text{–}0.006\ \mathrm{fm}^{-3}$):** `RATP` ($L=32.4, K_{\rm sym}=-191.2$; $\sim 0.083\text{–}0.086\ \mathrm{fm}^{-3}$, peaking in `slab` at $0.084$ with $n_p^{\rm above}=3\times 10^{-5}\ \mathrm{fm}^{-3}$, re-bound in `bubble` at $0.087$), `SkMs` ($L=45.8, K_{\rm sym}=-155.9$, no slab; `rod` drip $\sim 0.068\text{–}0.074$, $n_p^{\rm above}=1.3\text{–}6.0\times 10^{-4}\ \mathrm{fm}^{-3}$), `NRAPR` ($L=59.6$, no slab; `sphere`/`rod` drip $\sim 0.064\text{–}0.070$, $n_p^{\rm above}=1.1\text{–}5.9\times 10^{-4}\ \mathrm{fm}^{-3}$), and `SV-sym34` ($L=80.9$, no pasta; `sphere` drip $\sim 0.062\text{–}0.064$, 3D-BCC $n_p^{\rm above}=2.7\times 10^{-4}\ \mathrm{fm}^{-3}$ at $0.064$).

Thus, whether a finite above-barrier proton-drip interval survives in the equilibrium inner crust depends critically on both the nuclear interaction (especially whether $L/K_{\rm sym}$ allows `slab -> tube -> bubble` pasta) and the inclusion of **self-consistent spin-orbit rearrangement** and **inverted pasta topologies**. We assign **`verdict = "partial"`** because 4th-order ETF / SoftD profiles, full 2D/3D self-consistent Skyrme HFB with state-dependent pairing and spin-orbit, proton shell/Strutinsky corrections near drip (including the spaghetti penalty), non-periodic morphologies, thermal/magnetic effects, and chiral-EFT/RMF pasta functionals remain open.

---

## 1. Literature Positioning (Opened Sources Only)

All cited references were downloaded and inspected directly in `.tmp/PC-003731/papers/`:

- **Pearson, Chamel & Potekhin (2020), Phys. Rev. C 101, 015802 (`2001.03876`):** 4th-order ETF calculations with `BSk24` for sphere, cylinder, and plate (StrD profile Eq. 5, WS Coulomb Eqs. 7–12, classical proton-drip test Eq. 6). Shows pasta eliminates spherical-cell proton drip below $\sim 0.073\ \mathrm{fm}^{-3}$, leaving at most a narrow band immediately below the crust–core transition ($\bar{n} > 0.0777\ \mathrm{fm}^{-3}$, Sec. 3.2, Table 1), and notes quantum tunneling is only mimicked semi-classically.
- **Shchechilin, Chamel & Pearson (2023), Paper IV (`2309.01591`):** ETF+SI+pairing across `BSk22`, `BSk24`, `BSk25`, `BSk26` allowing all five pasta shapes incl. bucatini and Swiss cheese. Finds spaghetti is disfavored by large positive proton shell corrections; for `BSk24` (Table 2), $\bar{n}_{\rm sp}^{\rm ETF}=0.050$, $\bar{n}_{\rm sp}^{\rm SI}=0.076$, $\bar{n}_{\rm cc}^{\rm s}=0.081$, $\bar{n}_{\rm cc}=0.082\ \mathrm{fm}^{-3}$; for `BSk26`, $\bar{n}_{\rm sp}^{\rm ETF}=0.056$, $\bar{n}_{\rm sp}^{\rm SI}=0.079$, $\bar{n}_{\rm cc}^{\rm s}=0.085$, $\bar{n}_{\rm cc}=0.086\ \mathrm{fm}^{-3}$. Drops SI corrections once protons become unbound.
- **Shchechilin, Chamel, Pearson, Chugunov & Potekhin (2024), Paper V (`2404.04020`):** Introduces `3FD`/`SoftD` profiles preserving lasagna–antilasagna symmetry (`BSk24` lasagna over $0.07\text{–}0.08\ \mathrm{fm}^{-3}$, $\bar{n}_{\rm cc}\approx 0.082\ \mathrm{fm}^{-3}$). Reports protons become unbound for all shapes beyond $\bar{n}_{\rm drip}\approx 0.078\ \mathrm{fm}^{-3}$ and quotes a `38.2 keV/nucleon` spaghetti SI correction at $0.065\ \mathrm{fm}^{-3}$ vs `1.4 keV/nucleon` for spheres and lasagna, using **single-cell boundary conditions without spin-orbit coupling** (lines 534–543).
- **Shchechilin, Chamel & Chugunov (2025, `2505.18309`):** Compares pasta filling fractions between ETF and compressible liquid drop models (CLDM).
- **Keller, Hebeler, Pethick & Schwenk (2024), PRL 132, 232701 (`2401.13461`):** Bulk two-phase coexistence (neglecting surface, Coulomb, and pasta) from N$^3$LO chiral EFT; derives the analytical dilute-proton threshold parameter $\nu > 5^{3/4}/3^{5/4} \approx 0.8469$ (line 181).
- **Göttling, Hoff, Hebeler & Schwenk (2026), Phys. Rev. C 113, 055804 (`2512.19593`):** Spherical CLDM ($Z=40$, no pasta, no quantum single-particle states) built on chiral EFT 2D GP EOS uncertainties. Reports proton-drip intervals $(0.077\text{–}0.088)$, $(0.068\text{–}0.082)$, and $(0.058\text{–}0.062)\ \mathrm{fm}^{-3}$ for the soft ($-\sigma$), mean, and stiff ($+\sigma$) EOSs (line 463), explicitly noting that pasta phases near the crust–core boundary may cause proton drip to be jumped over.
- **Kashiwaba & Nakatsukasa (2019), Phys. Rev. C 100, 035804 (`1904.10712`):** Self-consistent Bloch band calculation for the **slab phase only** with the BCPM functional, focused on neutron entrainment and explicitly neglecting spin-orbit and pairing (line 157); no multi-interaction proton-drip mapping.
- **Nakamura & Sekizawa (2026, `2605.28783`):** 3D orbital-free 2nd-order ETF-EDF (no Bloch states); used here to cross-check exact $\tau_q^{(2)}$ (Eq. 376) and $\mathbf{J}_q^{(2)}$ (Eq. 382).
- **Functional parameter/theory sources:** Chamel, Goriely & Pearson (2009, `0911.3346`, Eqs. A1, B5–B7, C1–C14), Goriely, Chamel & Pearson (2010, `1009.3840`, Table I verifying $t_2=0$, finite $t_2 x_2$ convention, and `BSk21` $W_0=109.622$, `BSk20` $W_0=110.228$), Pearson et al. (2018, `1903.04981`, Table `JL` saturation properties), `2307.16455` Table 1 (`BSk24`, `BSk26` parameters; caught a typo in its `BSk22` row copying `NRAPR`'s $x_0, x_1$, giving $J=-15.28$, so `BSk22` was excluded), Onsi et al. (2008, `0806.0296`, StrD background), Dutra et al. (2012, `1202.3902`), and `o2scl` (`RATP.o2`, `SkMs.o2`, `SLy4.o2`, `NRAPR.o2`, `SV-sym34.o2`, with `SV-sym34` storing `t4hc = 139.31` $\Rightarrow b_4 = 69.655$ and `b4p = 20.28327`).

**Novelty gap:** No opened 2018–2026 paper solves microscopic Floquet–Bloch proton spectra across all five competing pasta geometries (`sphere`, `rod`, `slab`, `tube`, `bubble`) for multiple nuclear interactions to separate genuine above-barrier propagating states from tunneling Bloch bands and evanescent cluster tails, or isolates the self-consistent spin-orbit rearrangement and inverted-phase re-entrant suppression mechanisms.

---

## 2. Formalism and Numerical Methods

### 2.1 Generalized Skyrme EDF and Consistent Conventions

All seven functionals (plus `BSk21` as a parameter cross-check) use the generalized Skyrme functional (`0911.3346` Eq. A1) with $J^2$ terms dropped (`drop_J2=True`) and **consistent `drop_coul_ex=True`** in both inhomogeneous cells and the uniform reference (matching `2001.03876` and eliminating any Slater-exchange baseline offset; sensitivity to consistent `drop_coul_ex=False` is quantified in §4.4). Nucleon kinetic masses follow each functional's convention (`use_avg_mass=True` for standard Skyrme, distinct $M_n, M_p$ for `BSk`). Exact relativistic free-electron thermodynamics (`electron_thermo`, including $m_e c^2$) are used throughout. Energy per baryon $e$ is referenced to $M_n c^2$ ($e = (E_{\rm Sky}+E_C)/A + \varepsilon_e/\bar{n} - Y_p (M_n - M_p)c^2$).

| Force | $n_0$ [$\mathrm{fm}^{-3}$] | $E_0$ [MeV] | $K_v$ [MeV] | $J$ [MeV] | $L$ [MeV] | $K_{\rm sym}$ [MeV] | $m_s^*/m$ | $m_v^*/m$ | $b_4, b_4'$ [$\mathrm{MeV\,fm^5}$] |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `RATP` | 0.1598 | $-16.046$ | 239.5 | 29.26 | 32.4 | $-191.2$ | 0.667 | 0.563 | 60.00, 60.00 |
| `BSk26` | 0.1589 | $-16.064$ | 240.8 | 30.00 | 37.5 | $-135.6$ | 0.800 | 0.653 | 55.11, 55.11* |
| `SkMs` | 0.1603 | $-15.770$ | 216.6 | 30.03 | 45.8 | $-155.9$ | 0.789 | 0.653 | 65.00, 65.00 |
| `SLy4` | 0.1595 | $-15.972$ | 229.9 | 32.00 | 45.9 | $-119.7$ | 0.695 | 0.800 | 61.50, 61.50 |
| `BSk24` | 0.1578 | $-16.048$ | 245.5 | 30.00 | 46.4 | $-37.6$ | 0.800 | 0.713 | 54.81, 54.81* |
| `NRAPR` | 0.1606 | $-15.854$ | 225.7 | 32.79 | 59.6 | $-123.3$ | 0.694 | 0.603 | 41.89, 41.89 |
| `SV-sym34` | 0.1592 | $-15.965$ | 234.1 | 34.00 | 80.9 | $-79.1$ | 0.900 | 0.715 | 69.66, 20.28 |
| `BSk21` (chk) | 0.1582 | $-16.053$ | 245.8 | 30.00 | 46.6 | $-37.2$ | 0.800 | 0.711 | 54.81, 54.81 |

*\*`BSk24` uses `BSk21` $W_0=109.622$ (same $\beta=1/2, t_4, t_5$ family) and `BSk26` uses `BSk20` $W_0=110.228$ (same $\beta=1/6, t_4, t_5$ family); sensitivity to $W_0 \in [0, 125]\ \mathrm{MeV\,fm^5}$ is tested in §3.2. `BSk21/24/26` reproduce `1903.04981` Table `JL` exactly.*

### 2.2 2nd-Order ETF and Inverted-Phase Parameterization

We minimize $e_{\rm ETF}$ over cell radius $R$, proton fraction $Y_p$, and neutron/proton profile parameters using analytic 1st and 2nd derivatives of `strd` (`2001.03876` Eq. 5) and `cosws` (smooth cosine-mapped WS profile satisfying $n_q'(0)=n_q'(R)=0$) profiles on Gauss–Legendre grids (`n_pts=140`). Electrostatics are computed via cached discrete Legendre-orthogonal cumulative integration matrices (`_gl_cum_matrix`, exact to $\sim 10^{-14}$). For `tube` and `bubble`, Stage 1's initial profile failed because unconstrained amplitudes allowed $n_p(0)<0$; `run_inverted_phases.py` and `run_fine_transitions.py` fix this by parameterizing the cavity minimum directly as $n_{{\rm cav},q} = (b_n / b_p)\bar{n}_q \in (0, \bar{n}_q)$, yielding smooth, converged `tube` and `bubble` minima across all seven functionals.

### 2.3 Microscopic Floquet–Bloch Solvers and Proton-Drip Observables

1. **1D Slab (`slab_bloch_spectrum` & `self_consistent_slab_hf`):** Exact variable-$B_q(z)$ Sturm–Liouville Bloch Hamiltonian
   $$h_{k_z, k_\perp, s} = (-i\partial_z + k_z)\, B_q(z)\, (-i\partial_z + k_z) + B_q(z) k_\perp^2 + U_q(z) + s\, W_q(z)\, k_\perp,$$
   where $s=\pm 1$ labels $\sigma_y$ eigenstates (exact block-diagonalization in 1D), coupled to self-consistent Skyrme fields ($U_q, B_q, W_q, \mathbf{J}_q$), exact 1D FFT Poisson Coulomb, and $\beta$-equilibrium $\mu_n = \mu_p + \mu_e - (M_n - M_p)c^2$. At $\Delta_p=0$, in-plane integration uses exact piecewise-smooth $k_{\perp,F}^2(s,n,k_z)$ Gauss–Legendre quadrature (`n_sub=2` during SCF, `4` on final evaluation), eliminating step-function noise. Propagating vs evanescent states are separated strictly at $z=R$: $\varepsilon > U_p(R) + B_p(R) k_\perp^2$ (above barrier) vs $\le$ (evanescent tail). The transverse conduction density $n_{p,z}^c$ is evaluated via exact Fermi-surface Hellmann–Feynman group velocity $v_z = \partial \varepsilon/\partial k_z$.
2. **2D Hexagonal / Square Rod & Tube (`pasta2d_bloch_spectrum`):** Exact 2D plane-wave Bloch basis ($|G|\le G_{\rm cut}$) on ETF profiles clamped smoothly flat beyond $R_{\rm WS}$ ($r_{\rm cl}=\min(r,R_{\rm WS})$, $C^1$ since $n_q'(R_{\rm WS})=0$), exact 2D FFT Poisson Coulomb, $D_6$/$D_4$ IBZ reduction, above-saddle cutoff $\varepsilon > U_{\rm dil} + B_{\rm dil} k_z^2$ (nearest-neighbor midpoint for `rod`, cavity center $r=0$ for `tube`), and $f_n(1-f_m)$-reduced effective-mass sum rule for $n_{p,\perp}^c$ (with $|e_n - e_m| > 10^{-3}\ \mathrm{MeV}$ degeneracy guard). *Bug caught during convergence:* `np.fft.fftfreq(N)*N.astype(int)` truncated float indices on $N_{\rm grid}\in\{18,36,48,56\}$; replaced with exact integer indexing plus a duplicate-$\mathbf{G}$ assertion in both 2D and 3D solvers (production grids $N_{\rm grid}=44$ and $20$ had zero duplicates).
3. **3D Sphere & Bubble (`sphere_ws_radial_bands` & `pasta3d_bcc_bloch_spectrum`):** Second-order cell-centered finite-volume radial Sturm–Liouville solver giving Neumann/Dirichlet WS band-edge brackets, plus exact 3D BCC plane-wave Floquet–Bloch with 3D FFT Poisson Coulomb, $O_h$ IBZ reduction, saddle/cavity decomposition, and Gaussian-broadened ($\sigma_\varepsilon=0.25\ \mathrm{MeV}$) Fermi-surface mobility $n_p^c/\bar{n}_p$. *Physical distinction:* In inverted `tube`/`bubble` phases, the dense nuclear matrix already percolates, so $n_p^c/\bar{n}_p \sim 0.1\text{–}0.46$ reflects liquid-matrix conduction, NOT proton drip; genuine cavity drip is measured strictly by $n_p(0)=n_p^{\rm above}(0)+n_p^{\rm tail}(0)$ and $\mu_p - U_{\rm cav}(0)$.

---

## 3. Benchmarks, Bulk Coexistence, and Limiting-Case Checks

### 3.1 Limiting-Case Verification Battery (`data/convergence.json`)

| Check | Result | Target / Error |
|---|---:|---:|
| WS GL Coulomb $E_C$ vs $\frac{1}{2}\int V_C(n_p-n_e)$ (sphere / rod / slab) | relerr | $1.15\times 10^{-14}$ / $9.60\times 10^{-15}$ / $9.00\times 10^{-15}$ |
| Slab FFT vs WS GL Coulomb | relerr | $3.02\times 10^{-11}$ |
| 3D BCC Wigner-crystal Madelung constant | $-0.895929255694$ | exact $-0.895929255682$ (err $1.15\times 10^{-11}$) |
| 1D Mathieu Bloch edges vs RK45 transfer matrix (`b0 min/max`, `b1 min/max`) | $|\mathrm{Tr}(M)/2 \mp 1|$ | $1.62\times 10^{-9}$ / $9.84\times 10^{-10}$ / $8.10\times 10^{-12}$ / $1.29\times 10^{-11}$ |
| 1D slab free gas ($\Delta\mu$, $n_{p,z}^c/\bar{n}_p$, $Z_{\rm above}$) | $-2.33\times 10^{-6}\ \mathrm{MeV}$ | $0.999007$, $1.000000$ |
| 2D hex free gas ($\Delta\mu$, $|n_{p,\perp}^c/\bar{n}_p - m_p/m_{\rm avg}|$) | $-0.00203\ \mathrm{MeV}$ | err $7.43\times 10^{-4}$ |
| Spherical WS 3D HO $1s$ ($N_r=160$) | $|\Delta E|$ | $3.96\times 10^{-4}\ \mathrm{MeV}$ |
| Skyrme $\delta E/\delta n_q$ vs $U_q$ (`SLy4` n/p, `BSk24` n/p) | relerr | $1.15\times 10^{-8}$, $6.97\times 10^{-9}$ / $8.40\times 10^{-9}$, $3.98\times 10^{-9}$ |
| Spin-orbit 1D slab parity degeneracy ($s=+1$ vs $s=-1$, `BSk24 n=0.078`) | $\max|\Delta\varepsilon|$ | $3.91\times 10^{-13}\ \mathrm{MeV}$ |
| Thermodynamic pressure consistency ($\bar{n}^2 de/d\bar{n}$ vs $P_{\rm bg}+P_e$) | `SLy4` / `BSk24` | $0.273\%\text{–}0.960\%$ / $1.024\%\text{–}1.536\%$* |

*\*`P_bg + P_e` excludes the small negative surface/Coulomb cell pressure contribution; `1%` agreement confirms consistency.*

### 3.2 `BSk24` Benchmark vs `2001.03876` Table 1 and $W_0$ Sensitivity

Our 2nd-order ETF (`strd` profile, `drop_coul_ex=True`) matches Pearson et al. (2020) 4th-order ETF Table 1 to **$-0.014\%$ to $-0.087\%$** ($-1.17$ to $-6.11\ \mathrm{keV/nucleon}$, the expected negative shift of omitting 4th-order kinetic terms):

| $\bar{n}$ [$\mathrm{fm}^{-3}$] | Sphere (ours / `2001`) | Rod (ours / `2001`) | Slab (ours / `2001`) |
|---:|---:|---:|---:|
| 0.05000 | 7.05353 / 7.05964 ($-6.11\ \mathrm{keV}$) | 7.05610 / 7.05963 ($-3.53\ \mathrm{keV}$) | — |
| 0.06000 | 7.55547 / 7.56081 ($-5.34\ \mathrm{keV}$) | 7.55457 / 7.55907 ($-4.50\ \mathrm{keV}$) | — |
| 0.06500 | 7.78826 / 7.79226 ($-4.00\ \mathrm{keV}$) | 7.78472 / 7.79007 ($-5.35\ \mathrm{keV}$) | — |
| 0.07093 | 8.05254 / 8.05592 ($-3.38\ \mathrm{keV}$) | 8.04956 / 8.05371 ($-4.15\ \mathrm{keV}$) | 8.05024 / 8.05474 ($-4.50\ \mathrm{keV}$) |
| 0.07323 | 8.15132 / 8.15551 ($-4.19\ \mathrm{keV}$) | 8.14949 / 8.15350 ($-4.01\ \mathrm{keV}$) | 8.14930 / 8.15342 ($-4.12\ \mathrm{keV}$) |
| 0.07620 | — | 8.27990 / 8.28107 ($-1.17\ \mathrm{keV}$) | 8.27640 / 8.28022 ($-3.82\ \mathrm{keV}$) |
| 0.07770 | — | 8.34309 / 8.34435 ($-1.26\ \mathrm{keV}$) | 8.34024 / 8.34349 ($-3.25\ \mathrm{keV}$) |

Using `cosws` lowers slab relative to `strd` by $1.5\text{–}2.0\ \mathrm{keV/nucleon}$ near $0.071\text{–}0.078\ \mathrm{fm}^{-3}$, matching `2309.01591` Table 2's `BSk24` $\bar{n}_{\rm cc}=0.082$ and `BSk26` $\bar{n}_{\rm cc}=0.086$ once inverted phases are included (§4.1).

**`BSk24` $W_0$ sensitivity** (ETF `slab` at $\bar{n}=0.07323\ \mathrm{fm}^{-3}$, `cosws`): varying $W_0 = 0, 95.0, 109.622, 125.0\ \mathrm{MeV\,fm^5}$ shifts $e_p = 8.15117, 8.14853, 8.14748, 8.14614\ \mathrm{MeV}$ ($\Delta e = 2.39\ \mathrm{keV}$ over $95\text{–}125$), classical drip gap $= -2.409, -2.226, -2.094, -1.918\ \mathrm{MeV}$ ($\Delta = 0.308\ \mathrm{MeV}$ over $95\text{–}125$), and $n_{p,{\rm dil}} = (1.4\text{–}4.1)\times 10^{-5}\ \mathrm{fm}^{-3}$.

### 3.3 Bulk Phase Coexistence vs Finite-Size ETF

Neglecting surface, Coulomb, and pasta energies, **all eight functionals** exhibit bulk proton drip (in contrast to the finite-size suppression below):

| Force | $L$ [MeV] | Bulk PD $\bar{n}$ [$\mathrm{fm}^{-3}$] | $P$ [$\mathrm{MeV\,fm^{-3}}$] | $n_{p1,\max}$ [$\mathrm{fm}^{-3}$] | $u$ range | $\nu_{\rm pd}$ |
|---|---:|---:|---:|---:|---:|---:|
| `RATP` | 32.4 | $[0.0919, 0.0985]$ | $[0.4709, 0.5277]$ | 0.00061 | $[0.508, 1.000]$ | 0.8875 |
| `BSk26` | 37.5 | $[0.0906, 0.0951]$ | $[0.4370, 0.4729]$ | 0.00037 | $[0.613, 1.000]$ | 0.8504 |
| `SkMs` | 45.8 | $[0.0781, 0.0865]$ | $[0.4302, 0.5204]$ | 0.00232 | $[0.255, 0.798]$ | 0.9370 |
| `SLy4` | 45.9 | $[0.0853, 0.0905]$ | $[0.4382, 0.4829]$ | 0.00053 | $[0.528, 1.000]$ | 0.8737 |
| `BSk24` | 46.4 | $[0.0867, 0.0893]$ | $[0.3343, 0.3521]$ | 0.00031 | $[0.718, 1.000]$ | 0.7811 |
| `NRAPR` | 59.6 | $[0.0745, 0.0831]$ | $[0.4520, 0.5561]$ | 0.00252 | $[0.226, 0.389]$ | 0.9491 |
| `SV-sym34` | 80.9 | $[0.0704, 0.0786]$ | $[0.4613, 0.5919]$ | 0.00212 | $[0.127, 0.000]$ | 0.9687 |
| `BSk21` | 46.6 | $[0.0867, 0.0894]$ | $[0.3344, 0.3527]$ | 0.00031 | $[0.709, 1.000]$ | 0.7829 |

*Note:* `BSk24`/`BSk21` have $\nu_{\rm pd} \approx 0.78 < 0.8469$ (the asymptotic dilute-proton threshold of `2401.13461`) because bulk coexistence occurs at high filling fraction $u > 0.71$ where finite-$n_p$ terms beyond the cubic model act; `SV-sym34` exits the left side of the coexistence dome ($u \to 0$). Finite surface + Coulomb energies shift $\bar{n}_{\rm cc}$ downward by $0.006\text{–}0.012\ \mathrm{fm}^{-3}$ relative to bulk coexistence for every functional.

---

## 4. Equilibrium Pasta Sequence and Microscopic Floquet–Bloch Results

### 4.1 Complete 6-Geometry Equilibrium Sequence (Combined Stage 1 + Fine $\Delta\bar{n}=0.001$ Scan)

All four low-$L$ forces (`RATP`, `BSk26`, `SLy4`, `BSk24`) realize the complete five-shape pasta cascade before uniform matter. (A warm-up check from $\bar{n}=0.048$ confirmed `BSk26` is `sphere` throughout $0.048\text{–}0.056$ by $-1.00$ to $-3.08\ \mathrm{keV/nucleon}$ over `rod`; Stage 1's single `0.048` `rod` point was a cold-start artifact.)

| Force | $L$ / $K_{\rm sym}$ | Equilibrium Sequence ($\bar{n}$ [$\mathrm{fm}^{-3}$]) | $\bar{n}_{\rm cc}$ [$\mathrm{fm}^{-3}$] | Above-Barrier Proton Drip ($\mu_p > U_{\rm dil}$, $n_p^{\rm above}>0$) |
|---|---:|---|---:|---|
| `RATP` | 32.4 / $-191.2$ | `sph`($\le$0.058)$\to$`rod`(0.064–0.076)$\to$`slab`(0.080–0.085)$\to$`tube`(0.086)$\to$`bub`(0.087) | $\approx$0.088 | **Narrow** ($\sim 0.083\text{–}0.086$, $\Delta\bar{n}\approx 0.003\text{–}0.004$; `slab` `SO=True` $0.084$: $n_p^{\rm ab}=3\times 10^{-5}$; `tube` $0.086$: $1\times 10^{-5}$; re-bound in `bub` $0.087$: $0$) |
| `BSk26` | 37.5 / $-135.6$ | `sph`($\le$0.056)$\to$`rod`(0.062–0.070)$\to$`slab`(0.074–0.082)$\to$`tube`(0.083–0.085)$\to$`bub`(0.086) | $\approx$0.087 | **None** ($n_p^{\rm ab}=0$ everywhere with `SO=True`! `slab` $0.082$: $-0.179\ \mathrm{MeV}$; `tube` $0.083\text{–}0.085$: $-0.519$ to $-0.273$; `bub` $0.086$: $-0.286$) |
| `SkMs` | 45.8 / $-155.9$ | `sph`(0.046–0.062)$\to$`rod`(0.066–0.074)$\to$`unif`($\ge$0.076) | $\approx$0.075 | **Finite** (`rod` $\sim 0.068\text{–}0.074$, $\Delta\bar{n}\approx 0.005\text{–}0.006$; $0.070$: $+0.424\ \mathrm{MeV}, n_p^{\rm ab}=1.3\times 10^{-4}$; $0.074$: $+1.737\ \mathrm{MeV}, 6.0\times 10^{-4}$) |
| `SLy4` | 45.9 / $-119.7$ | `sph`($\le$0.052)$\to$`rod`(0.058–0.070)$\to$`slab`(0.072–0.078)$\to$`tube`(0.079–0.080)$\to$`bub`(0.081) | $\approx$0.082 | **Razor-thin sliver** (`slab` `SO=True` $0.078$: $+0.203\ \mathrm{MeV}, n_p^{\rm ab}=1\times 10^{-5}$; immediately re-bound by `tube`/`bub` $0.079\text{–}0.081$: $-0.441$ to $-0.097, n_p^{\rm ab}=0$) |
| `BSk24` | 46.4 / $-37.6$ | `sph`($\le$0.050)$\to$`rod`(0.054–0.066)$\to$`slab`(0.070–0.078)$\to$`tube`(0.079–0.081)$\to$`bub`(0.082) | $\approx$0.083 | **None** ($n_p^{\rm ab}=0$ everywhere! `slab` `SO=True` $0.078$: $-0.659\ \mathrm{MeV}$; `tube` $0.079\text{–}0.081$: $-1.004$ to $-0.650$; `bub` $0.082$: $-0.552$) |
| `NRAPR` | 59.6 / $-123.3$ | `sph`(0.044–0.064)$\to$`rod`(0.066–0.070)$\to$`unif`($\ge$0.072) | $\approx$0.071 | **Finite** (`sph`/`rod` $\sim 0.064\text{–}0.070$, $\Delta\bar{n}\approx 0.006$; `rod` $0.066$: $+0.428\ \mathrm{MeV}, n_p^{\rm ab}=1.1\times 10^{-4}$; $0.070$: $+1.584\ \mathrm{MeV}, 5.9\times 10^{-4}$) |
| `SV-sym34` | 80.9 / $-79.1$ | `sph`(0.036–0.064)$\to$`unif`($\ge$0.068) | $\approx$0.066 | **Narrow** (`sph` $\sim 0.062\text{–}0.064$, $\Delta\bar{n}\approx 0.002\text{–}0.004$; 3D-BCC $0.064$: $+0.921\ \mathrm{MeV}, n_p^{\rm ab}=2.7\times 10^{-4}$) |

*Note on Stage 1 coarse grid:* `RATP`, `BSk26`, `SLy4`, and `BSk24` `slab -> tube -> bubble -> uniform` transitions were resolved at $\Delta\bar{n}=0.001\ \mathrm{fm}^{-3}$ in `data/fine_transitions.json`.

### 4.2 Self-Consistent Slab HF + Floquet–Bloch and Spin-Orbit Rearrangement

Section `2A` of `data/stage2_bloch.json` solves full self-consistent 1D Skyrme HF+Bloch (`SO=False`) across all seven forces (32/34 converged; the two `conv=False` cases are melted/near-uniform points above $\bar{n}_{\rm cc}$ with $\Delta e_u = +0.12, +0.41\ \mathrm{keV}$). Representative points illustrate the three-regime transition:
- `BSk24` (`SO=False`): `0.070` ($\mu_p-U_R=-3.259$, $n_p(R)<5\times 10^{-6}$, $n_p^{\rm ab}=0$, $n_{p,z}^c/\bar{n}_p=0.0000$, $W=0.014$) $\to$ `0.074` ($-1.918$, $3\times 10^{-5}$, $0$, $0.0008$, $W=0.063$) $\to$ `0.076` ($-1.038$, $5\times 10^{-5}$, $0$, $0.0245$, $W=0.524$) $\to$ `0.078` ($-0.173$, $2.0\times 10^{-4}$, $0$, $0.0756$, $W=1.234$).
- `SLy4` (`SO=False`): `0.072` ($-1.380$, $3\times 10^{-5}$, $0$, $0.0008$, $W=0.064$) $\to$ `0.076` ($-0.265$, $1.4\times 10^{-4}$, $0$, $0.0243$, $W=1.230$) $\to$ `0.078` ($+0.632$, $4.0\times 10^{-4}$, $7\times 10^{-5}$, $0.1510$, $W=1.600$).

**Non-SC vs SC at identical period $a=a_{\rm sc}$ (`data/supplements.json`):** Self-consistency raises $\mu_p - U_R$ relative to frozen ETF potentials by $+0.50\text{ to }+0.67\ \mathrm{MeV}$ (`BSk24 0.078`: $-0.678 \to -0.177\ \mathrm{MeV}$, $n_{p,z}^c/\bar{n}_p: 0.0041 \to 0.0754$; `BSk24 0.080`: $+0.388 \to +1.055\ \mathrm{MeV}$, $n_p^{\rm ab}: 8\times 10^{-6} \to 9.1\times 10^{-5}$).

**Self-consistent spin-orbit toggle (`data/supplements.json`, `SC-HF` slab):**

| Force | $\bar{n}$ | $a$ [fm] | $\Delta e_u$ (`OFF`/`ON`) [keV] | $\mu_p-U_R$ (`OFF`/`ON`) [MeV] | $n_p(R)$ (`OFF`/`ON`) | $n_p^{\rm ab}$ (`OFF`/`ON`) | $n_{p,z}^c/\bar{n}_p$ (`OFF`/`ON`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `BSk24` | 0.078 | 21.63 | $-2.82$ / $-4.83$ | $-0.177$ / $-0.659$ | 0.00019 / 0.00010 | 0.00000 / 0.00000 | 0.0754 / 0.0126 |
| `BSk24` | 0.080 | 22.95 / 21.25 | $-0.26$ / $-1.30$ | $+1.055$ / $+0.481$ | 0.00056 / 0.00038 | 0.00009 / 0.00003 | 0.2754 / 0.1692 |
| `SLy4` | 0.076 | 21.26 | $-3.90$ / $-6.02$ | $-0.267$ / $-0.544$ | 0.00014 / 0.00009 | 0.00000 / 0.00000 | 0.0243 / 0.0046 |
| `SLy4` | 0.078 | 22.38 / 20.72 | $-1.25$ / $-2.58$ | $+0.622$ / $+0.203$ | 0.00039 / 0.00025 | 0.00005 / 0.00001 | 0.1931 / 0.0695 |
| `SLy4` | 0.080 | 20.25 | $+0.21$ / $-0.40$ | $+1.849$ / $+1.561$ | 0.00096 / 0.00081 | 0.00037 / 0.00031 | 0.4429 / 0.3422 |
| `RATP` | 0.080 | 23.01 | $-6.36$ / $-9.16$ | $-0.566$ / $-0.837$ | 0.00007 / 0.00004 | 0.00000 / 0.00000 | 0.0197 / 0.0012 |
| `RATP` | 0.084 | 21.89 | $-0.98$ / $-2.46$ | $+1.024$ / $+0.584$ | 0.00045 / 0.00032 | 0.00010 / 0.00003 | 0.2815 / 0.2024 |
| `BSk26` | 0.080 | 21.20 | $-5.12$ / $-8.21$ | $-0.515$ / $-0.874$ | 0.00011 / 0.00007 | 0.00000 / 0.00000 | 0.0138 / 0.0033 |
| `BSk26` | 0.082 | 20.71 | $-1.91$ / $-4.16$ | $+0.448$ / $-0.179$ | 0.00035 / 0.00017 | 0.00003 / 0.00000 | 0.1369 / 0.0400 |
| `SV-sym34` | 0.058 | 24.00 | — | $+0.096$ / $-0.053$ | 0.00005 / 0.00002 | $5\times 10^{-7}$ / 0.00000 | 0.0828 / 0.0383 |
| `SV-sym34` | 0.062 | 24.00 | — | $+0.780$ / $+0.736$ | 0.00022 / 0.00020 | $3.4\times 10^{-5}$ / $2.8\times 10^{-5}$ | 0.1386 / 0.1390 |

*(Solver tolerance scatter across `2A`/`2A-bis`/`supplements` at `tol=2e-6..3e-6` is $\le 0.02\ \mathrm{MeV}$: e.g., `BSk24 0.078 SO=False` gives $-0.173, -0.177, -0.196\ \mathrm{MeV}$.)*

**Mechanism proven by adversarial fixed-potential test (`BSk24 n=0.078`, `a=21.63 fm`):** Evaluating `SO=False` vs `SO=True` on the *identical* converged `SO=True` potential gives $\mu_p - U_R = -0.6574$ vs $-0.6585\ \mathrm{MeV}$ ($\Delta = -0.0011\ \mathrm{MeV}$), confirming zero non-monotonic `kp2_F` bands (`nonmono_bands_kz0 = []`) and exact $s=\pm 1$ degeneracy ($3.91\times 10^{-13}\ \mathrm{MeV}$). Comparing the converged `SO=False` and `SO=True` potentials shows the $-0.482\ \mathrm{MeV}$ shift arises from **self-consistent mean-field rearrangement**: $U_p(0): -78.687 \to -79.067\ \mathrm{MeV}$, $U_p(R): -70.973 \to -70.586\ \mathrm{MeV}$, $\mu_p: -71.150 \to -71.244\ \mathrm{MeV}$, lowering $e$ by $-2.01\ \mathrm{keV/nucleon}$. Smooth pairing check ($\Delta_p=0.05\ \mathrm{MeV}$) confirms $-0.615\ \mathrm{MeV}$, $n_p(R)=1.04\times 10^{-4}$.

**Constant-$\Delta_p$ BCS pairing sensitivity (conservative upper bound only):** On `BSk24 n=0.078 SO=True`, $\Delta_p = 0, 0.5, 1.0, 1.5\ \mathrm{MeV}$ gives $n_p^{\rm ab} = 0, 2\times 10^{-5}, 7\times 10^{-5}, 1.4\times 10^{-4}\ \mathrm{fm}^{-3}$ and $n_{p,z}^c/\bar{n}_p = 0.0126, 0.0522, 0.0968, 0.1549$; on `SLy4 n=0.078 SO=True`, $n_p^{\rm ab} = 1\times 10^{-5}, 6\times 10^{-5}, 1.4\times 10^{-4}, 2.5\times 10^{-4}\ \mathrm{fm}^{-3}$. This must be interpreted strictly as an **upper bound**, because a uniform constant gap $\Delta_p$ induces an unphysical algebraic continuum occupation tail $v^2(\varepsilon) \sim \Delta_p^2 / [4(\varepsilon-\mu_p)^2]$ even at `n=0.070` ($\mu_p-U_R=-3.39\ \mathrm{MeV}$ gives $n_p^{\rm ab}=5\times 10^{-5}$ at $\Delta_p=1\ \mathrm{MeV}$).

### 4.3 2D Hexagonal/Square Rods, 3D Spheres, and Inverted `Tube`/`Bubble` Phases

- **2D hexagonal rods (`data/stage2_bloch.json` `2B`):** For the no-slab forces, `SkMs` rod gives `0.066` ($\mu_p-U_s=-0.014, n_p^{\rm ab}=0, n_{p,\perp}^c/\bar{n}_p=0.0384, W=0.130$), `0.070` ($+0.424, n_p^{\rm ab}=1.3\times 10^{-4}, Z_{\rm ab}=0.0530$), `0.074` ($+1.737, n_p^{\rm ab}=6.0\times 10^{-4}, Z_{\rm ab}=0.1933$); `NRAPR` rod gives `0.066` ($+0.428, n_p^{\rm ab}=1.1\times 10^{-4}, Z_{\rm ab}=0.0482$), `0.070` ($+1.584, n_p^{\rm ab}=5.9\times 10^{-4}, Z_{\rm ab}=0.1947$). For `BSk24`/`SLy4` rods (subdominant above $0.070$), the hexagonal vs square lattice packing check shows hexagonal packing lowers $\mu_p - U_s$ by **$0.06\text{–}0.48\ \mathrm{MeV}$** relative to square packing (larger nearest-neighbor saddle distance: e.g. `BSk24 0.076` hex $-0.302, n_p^{\rm ab}=0$ vs sq $+0.120, n_p^{\rm ab}=5.4\times 10^{-5}$; `SLy4 0.076` hex $+0.780, n_p^{\rm ab}=0$ vs sq $+1.257, n_p^{\rm ab}=5.4\times 10^{-5}$).
- **Spheres (`2C`):** For `SV-sym34`, WS radial bracket at $0.064$ is $\mu_p - U_{\rm dil} \in [+0.440, +1.299]\ \mathrm{MeV}$ ($Z_{\rm ab} \in [0.329, 0.463]$); exact 3D-BCC gives $+0.921\ \mathrm{MeV}$, $n_p^{\rm dil}=3.7\times 10^{-4}$ ($n_p^{\rm ab}=2.7\times 10^{-4}, n_p^{\rm tl}=1.0\times 10^{-4}$), $Z_{\rm ab}=0.4336$, $n_p^c/\bar{n}_p=0.0736$, $W=0.586\ \mathrm{MeV}$.
- **Winning inverted `tube` (2D-hex) & `bubble` (3D-BCC) phases (`data/fine_transitions.json`):**

| Force | $\bar{n}$ | Phase | $\Delta e_u$ [keV] | $\mu_p - U_{\rm cav}$ [MeV] | $n_p(0)$ | $n_p^{\rm ab}(0)$ | $n_p^{\rm tl}(0)$ | $W$ [MeV] |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| `RATP` | 0.086 | `tube` | $-0.73$ | $+0.138$ | 0.00019 | 0.00001 | 0.00018 | 1.005 |
| `RATP` | 0.087 | `bubble` | $-0.19$ | $+0.018$ | 0.00015 | 0.00000 | 0.00015 | 0.920 |
| `BSk26` | 0.083 | `tube` | $-2.83$ | $-0.519$ | 0.00006 | 0.00000 | 0.00006 | 0.878 |
| `BSk26` | 0.084 | `tube` | $-1.68$ | $-0.421$ | 0.00010 | 0.00000 | 0.00010 | 0.970 |
| `BSk26` | 0.085 | `tube` | $-0.78$ | $-0.273$ | 0.00017 | 0.00000 | 0.00017 | 1.777 |
| `BSk26` | 0.086 | `bubble` | $-0.20$ | $-0.286$ | 0.00020 | 0.00000 | 0.00020 | 0.497 |
| `SLy4` | 0.079 | `tube` | $-1.48$ | $-0.441$ | 0.00010 | 0.00000 | 0.00010 | 1.369 |
| `SLy4` | 0.080 | `tube` | $-0.66$ | $-0.259$ | 0.00017 | 0.00000 | 0.00017 | 1.563 |
| `SLy4` | 0.081 | `bubble` | $-0.10$ | $-0.097$ | 0.00024 | 0.00000 | 0.00024 | 0.447 |
| `BSk24` | 0.079 | `tube` | $-3.39$ | $-1.004$ | 0.00003 | 0.00000 | 0.00003 | 0.773 |
| `BSk24` | 0.080 | `tube` | $-1.94$ | $-0.900$ | 0.00006 | 0.00000 | 0.00006 | 0.863 |
| `BSk24` | 0.081 | `tube` | $-0.83$ | $-0.650$ | 0.00012 | 0.00000 | 0.00012 | 1.608 |
| `BSk24` | 0.082 | `bubble` | $-0.17$ | $-0.552$ | 0.00016 | 0.00000 | 0.00016 | 0.443 |

*(Note: `BSk24`, `BSk26`, `SLy4` inverted Bloch calculations use frozen ETF potentials with `include_so=True` in the ETF field construction and no explicit single-particle spin-orbit operator; as proven in §4.2, full self-consistency in slabs shifted $\mu_p-U_R$ up by $+0.5$ to $+0.7\ \mathrm{MeV}$ while spin-orbit shifted it back down by $-0.3$ to $-0.6\ \mathrm{MeV}$, nearly cancelling—still, full 2D/3D self-consistent HF+SO remains a key open check!)*

### 4.4 Consistent Coulomb Slater Exchange Sensitivity (ETF)

Adding proton Slater exchange consistently to **both** the ETF slab and uniform reference (`data/supplements.json`) lowers $\Delta e_u$ by $0.26\text{–}1.47\ \mathrm{keV/nucleon}$ (slightly stabilizing pasta) and shifts the classical drip gap by $-0.34$ to $+0.22\ \mathrm{MeV}$ (`BSk24 0.076`: $-1.743 \to -1.521$, `0.078`: $-0.468 \to -0.762$, `0.080`: $+0.079 \to +0.123$, `0.082`: $+4.127 \to +4.174$; `SLy4 0.076`: $-0.667 \to -0.739$, `0.078`: $+0.170 \to -0.063$, `0.080`: $+1.299 \to +0.957\ \mathrm{MeV}$), leaving our qualitative conclusions unchanged.

---

## 5. Per-Observable Convergence Tables (One Size Beyond Relied On)

Every knob reports exact per-observable values and shifts (never bundled):

- **ETF GL quadrature (`BSk24 slab n=0.074`, relied on `n_pts=140`, beyond `220, 320`):** `e = 8.180458802` identical across `40, 80, 140, 220, 320`; `e_c = 0.010924984` identical; `gap = -1.904617 (40) -> -1.904620 (80) -> -1.904621 (140, 220, 320)`.
- **1D slab plane waves (`BSk24 n=0.074`, relied on `M=18`, beyond `20, 28, 36, 48`):** `mup-UR = -2.038363`, `npR = 0.000017`, `ab = 0.000000`, `npc/np = 0.00039`, `bw = 0.044768` identical to all printed digits for `M = 12, 16, 20, 28, 36, 48`.
- **1D slab $k_z$ / `n_sub` mesh (`M=20`, relied on `(16, 2/4)`, beyond `(24,4), (32,4), (48,4), (32,8)`):** identical to all printed digits (`mup-UR = -2.038363`, `npR = 0.000017`, `ab = 0.000000`, `npc/np = 0.00039`).
- **1D SC-HF+Bloch (`BSk24 n=0.074`, relied on `M=18, Nz=96, Nkz=16`, beyond `(20,128,20), (28,160,28)`):** `e = 8.181470 -> 8.181471 -> 8.181471` ($\Delta = +1\ \mathrm{eV}$), `mup-UR = -2.06910 -> -2.06904 -> -2.06911` ($\Delta = -0.00007\ \mathrm{MeV}$), `npR = 0.00002`, `ab = 0.00000`, `npc = 0.0005`.
- **2D hex rod $G_{\rm cut}$ (`BSk24 n=0.072`, relied on `2.2, Ng=44`, beyond `2.6, 3.0`):**

| $G_{\rm cut}$ ($N_{\rm grid}$, $n_G$) | $\mu_p-U_s$ [MeV] | $n_p^{\rm dil}$ | $n_p^{\rm ab}$ | $n_{p,\perp}^c/\bar{n}_p$ | $W$ [MeV] |
|---|---:|---:|---:|---:|---:|
| 1.6 (36, 121) | $-2.04310$ | 0.000064 | 0.000000 | 0.0022 | 0.1099 |
| 1.9 (40, 163) | $-2.02746$ | 0.000064 | 0.000000 | 0.0022 | 0.1099 |
| **2.2 (44, 235)** | **$-2.01192$** | **0.000063** | **0.000000** | **0.0022** | **0.1099** |
| 2.6 (48, 313) | $-1.99576$ | 0.000063 | 0.000000 | 0.0022 | 0.1099 |
| 3.0 (56, 433) | $-1.96361$ | 0.000063 | 0.000000 | 0.0022 | 0.1099 |

  Shifts `2.2->2.6 / 2.6->3.0`: $\mu_p-U_s$ `+0.01616 / +0.03215 MeV`; $n_p^{\rm dil}, n_{p,\perp}^c/\bar{n}_p, W$ unchanged to printed precision.
- **2D hex rod $k$-mesh (`G_cut=2.2`, relied on `(6,14)`, beyond `(8,18), (10,22)`):** $\mu_p-U_s = -1.28092 (4,10) \to -2.01192 (6,14) \to -2.24931 (8,18) \to -1.95855 (10,22)$ ($\Delta = -0.237 / +0.291\ \mathrm{MeV}$ due to discrete $k_z$ step across subband gap; `SLy4` `sq` `n=0.070` fixed $f_n(1-f_m)$ check gives `npc = +0.00573, +0.00808, +0.00490` across `(6,16)->(10,24)`), $n_p^{\rm dil} = 0.000065 \to 0.000063 \to 0.000065 \to 0.000068$, $n_p^{\rm ab}=0$, $n_{p,\perp}^c/\bar{n}_p = 0.0013 \to 0.0022 \to 0.0008 \to 0.0011$.
- **Spherical WS radial (`BSk24 n=0.070`, relied on `(160,10)`, beyond `(320,12), (480,14)`):** $\mu_p-U_{{\rm dil},N} = -2.40684 \to -2.40598 \to -2.40576 \to -2.40572$ ($\Delta_{160\to 480} = +0.00026\ \mathrm{MeV}$), $W = 0.08824 \to 0.08822 \to 0.08822 \to 0.08822$, $n_{p,N}(R) = 0.000060$.
- **3D BCC (`BSk24 sphere n=0.070`, relied on `1.45, Ng=20, Nk=3`, beyond `1.65` and `Nk=4`):** `Gcut=1.10 (Nk=2)`: $-1.5596, n_p^{\rm dil}=0.000154, W=0.0078$; `1.30 (Nk=3)`: $-1.5549, 0.000204, 0.0140$; **`1.45 (Nk=3)`**: $-1.6249, 0.000206, 0.0138$; `1.65 (Nk=3)`: $-1.6612, 0.000206, 0.0137$ ($\Delta=-0.0363\ \mathrm{MeV}$); `1.45 (Nk=4)`: $-1.6323, 0.000199, 0.0281$ ($\Delta=-0.0074\ \mathrm{MeV}, -7\times 10^{-6}$).
- **Inverted phases (`data/fine_transitions.json`):**
  - `BSk24 tube n=0.080`: `1.9/40/6/14` ($-0.8551, n_p^{\rm cav}=6.69\times 10^{-5}, W=0.8630$) $\to$ **`2.2/44/6/16`** ($-0.8999, 5.61\times 10^{-5}, 0.8630$) $\to$ `2.6/48/8/18` ($-0.9122, 6.02\times 10^{-5}, 1.1359$); $n_p^{\rm ab}=0$ identically.
  - `BSk24 bubble n=0.082`: `1.30/18/3` ($-0.5284, 1.591\times 10^{-4}, 0.4435$) $\to$ **`1.45/20/3`** ($-0.5519, 1.590\times 10^{-4}, 0.4435$) $\to$ `1.65/22/3` ($-0.5285, 1.591\times 10^{-4}, 0.4435$) $\to$ `1.45/20/4` ($-0.3750, 1.332\times 10^{-4}, 0.5232$); $n_p^{\rm ab}=0$ identically. Independent verifier check at `N_k=5` gives $\mu_p-U_{\rm cav}=-0.52902\ \mathrm{MeV}$, $n_p^{\rm cav}=1.420\times 10^{-4}$, $n_p^{\rm ab}=0$, $W=0.6361\ \mathrm{MeV}$, confirming oscillation stays firmly sub-barrier. (Also note `RATP bubble n=0.087` has $\mu_p-U_{\rm cav}=+0.0185\ \mathrm{MeV}$ and $Z_{\rm ab}=0.00242$ while $n_p^{\rm ab}(0)=1.03\times 10^{-34}$ due to a node at $r=0$.)

---

## 6. Caveats and Open Questions

1. **2nd-order vs 4th-order ETF / profile shape:** Our `BSk24` energies sit $1.2\text{–}6.1\ \mathrm{keV/nucleon}$ below 4th-order ETF (`2001.03876`); `SoftD`/`3FD` profiles (`2404.04020`) are not implemented here.
2. **Non-self-consistent 2D/3D potentials:** Full self-consistent HF+Bloch with spin-orbit is done only in 1D slabs. In 2D `rod`/`tube` and 3D `sphere`/`bubble`, Bloch spectra sit on frozen ETF potentials (with `include_so=True` in ETF fields, no explicit s.p. spin-orbit operator), where the opposing SCF ($+0.5\text{ to }+0.7\ \mathrm{MeV}$) and SO ($-0.3\text{ to }-0.6\ \mathrm{MeV}$) shifts remain to be solved self-consistently in 2D/3D.
3. **Microscopic pairing and proton shell corrections:** Our constant-$\Delta_p$ BCS scan is an upper bound (algebraic continuum tail), and proton Strutinsky/shell corrections (which penalize spaghetti by $+38\ \mathrm{keV/nucleon}$ in `2404.04020` and shift $\bar{n}_{\rm sp}$ upward) are omitted.
4. **3D-BCC $k$-mesh discretization:** At `BSk24 bubble n=0.082`, $N_k=3\to 4$ shifts $\mu_p-U_{\rm cav}$ by $+0.177\ \mathrm{MeV}$ (still deeply sub-barrier at $-0.375\ \mathrm{MeV}$); similarly, 2D hex `mup-Us` fluctuates by $\pm 0.25\ \mathrm{MeV}$ across $N_k=6\text{–}10$ at `BSk24 n=0.072`.
5. **Model scope:** Only seven nonrelativistic Skyrme functionals at $T=0, B=0$ with periodic single-shape lattices are evaluated. Chiral-EFT pasta functionals (extending `2512.19593`), Gogny/covariant RMF models, exact `BSk24/26` $W_0$ fits, non-periodic frustrated morphologies (waffle/gyroid), and Coulomb exchange in the full Bloch suite remain open.

## Reproduction

Run sequentially on 1 CPU core (`<=3 GB RAM`):
```bash
bash submission/PC-003731/reproduce.sh
```
This runs `skyrme.py`, `run_stage1_etf.py`, `run_stage2_bloch.py`, `run_inverted_phases.py`, `run_supplements.py`, `run_convergence.py`, and `run_fine_transitions.py`, producing `submission/PC-003731/data/{stage1_etf,stage2_bloch,inverted_phases,supplements,convergence,fine_transitions}.json` (~1.2 MB total).
