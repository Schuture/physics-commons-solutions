# Existence of Proton Drip in the Inner Crust of Neutron Stars (PC-003731)

## Executive Summary

We investigate whether cold ($T=0$), charge-neutral, catalyzed $\beta$-equilibrated neutron-star matter hosts a finite density interval of genuine proton drip—protons occupying the dilute inter-cluster (or intra-cavity) medium as propagating states rather than evanescent tails of cluster-localized orbitals—below the crust–core transition ($\bar{n}_{\rm cc}$). Across **seven verified Skyrme energy density functionals** spanning symmetry-energy slope $L = 32.4\text{–}80.9\ \mathrm{MeV}$ and symmetry incompressibility $K_{\rm sym} = -191.2$ to $-37.6\ \mathrm{MeV}$ (`RATP`, `BSk26`, `SkMs`, `SLy4`, `BSk24`, `NRAPR`, `SV-sym34`), we combine:

1. Exact homogeneous **bulk phase coexistence** (Maxwell equilibrium at fixed $\mu_n$, $\mu_p$, and $P$, plus the Keller et al. 2024 dilute-proton parameter $\nu$);
2. Variational **2nd-order Extended Thomas–Fermi (ETF)** optimization across all six competing geometries—`sphere` (gnocchi), `rod` (spaghetti), `slab` (lasagna), `tube` (bucatini), `bubble` (Swiss cheese), and `uniform`—with analytic profile derivatives (`cosws`, `strd`, and `softd` from Shchechilin et al. 2024), exact spectral Gauss–Legendre electrostatics, and a guaranteed-positive cavity-minimum parameterization for inverted phases (plus a fine $\Delta \bar{n} = 0.001\ \mathrm{fm}^{-3}$ transition scan for the four pasta-forming low-$L$ forces);
3. Explicit **microscopic Floquet–Bloch proton spectroscopy** in the actual geometry:
   - **Slab (1D periodic):** full **self-consistent Skyrme Hartree–Fock + Floquet–Bloch** (no density ansatz) with exact variable effective mass $B_q(z)$, exact block-diagonal spin-orbit coupling $s W_q(z) k_\perp$ (with full mean-field $-b_4 \nabla\cdot\mathbf{J} - b_4' \nabla\cdot\mathbf{J}_q$ rearrangement), exact 1D FFT Poisson Coulomb, exact piecewise-smooth $k_{\perp,F}^2(s,n,k_z)$ Gauss–Legendre quadrature, and Hellmann–Feynman transverse conduction density $n_{p,z}^c$, plus constant-$\Delta_p$ BCS upper-bound checks;
   - **Rod & Tube (2D periodic hexagonal lattice, plus square-lattice packing check):** exact 2D plane-wave Floquet–Bloch on frozen ETF potentials (`pasta2d_bloch_spectrum`) AND **full 2D periodic hexagonal self-consistent Skyrme HF + Floquet–Bloch (`SO=False`)** for winning `tube` phases (`self_consistent_tube_2d_hf`), with exact 2D FFT Poisson Coulomb, $D_6$ symmetry, above-saddle/above-cavity decomposition, bandwidths, and $f_n(1-f_m)$ effective-mass sum-rule conduction density $n_{p,\perp}^c$;
   - **Sphere & Bubble (3D):** exact radial Wigner–Seitz (WS) Neumann/Dirichlet band-edge brackets $[e_N, e_D]$ and exact 3D periodic **BCC** plane-wave Floquet–Bloch with 3D FFT Poisson Coulomb and $O_h$ IBZ reduction.

**Main findings (`verdict = "partial"`):**

- **Geometry- and interaction-dependent three-regime proton-drip progression:** Microscopic Floquet–Bloch spectroscopy separates (i) an *evanescent tail regime* ($\mu_p - U_{\rm dil} \lesssim -1.2\ \mathrm{MeV}$: $n_p^{\rm dil} \le 3\times 10^{-5}\ \mathrm{fm}^{-3}$, $n_p^{\rm above}=0$, $W \le 0.06\ \mathrm{MeV}$), (ii) a *sub-barrier tunneling Bloch band regime* ($n_p^{\rm above}=0$ still, yet finite bandwidth $W$ and Fermi-surface conduction below the classical/above-barrier threshold), and (iii) an *above-barrier percolating proton-drip regime* ($\mu_p - U_{\rm dil} > 0$ with finite $n_p^{\rm above} \approx 1\times 10^{-5}\text{–}6\times 10^{-4}\ \mathrm{fm}^{-3}$). **Broad sub-barrier tunneling bands ($W \approx 0.5\text{–}1.6\ \mathrm{MeV}$, $n_{p,z}^c/\bar{n}_p \approx 1.3\%\text{–}7.6\%$) occur specifically in 1D slabs of the four low-$L$ pasta-forming forces** (`RATP` $1.00$, `BSk26` $1.25\text{–}1.43$, `SLy4` $1.23$, `BSk24` $0.52\text{–}1.32\ \mathrm{MeV}$; plus the non-equilibrium `SkMs` slab at $0.070$, $1.60\ \mathrm{MeV}$) and in inverted `tube` phases of those four forces ($W \approx 0.77\text{–}1.78\ \mathrm{MeV}$, where conduction reflects the connected nuclear liquid). In **2D rods and 3D BCC spheres** (and stiffer-$L$ forces), sub-barrier tunneling bands near threshold are substantially narrower: `SkMs` winning `rod` has $W = 0.13\text{–}0.16\ \mathrm{MeV}$ at $\mu_p - U_s = -0.01$ to $-0.03\ \mathrm{MeV}$ ($n_{p,\perp}^c/\bar{n}_p = 3.8\%\text{–}4.1\%$, dripping by $0.067$), `NRAPR` `rod` reaches $W = 0.45\text{–}0.53\ \mathrm{MeV}$ at $-0.40$ to $-0.05\ \mathrm{MeV}$ (while auxiliary `NRAPR` slabs stay $\le 0.25\ \mathrm{MeV}$), and `SV-sym34` winning 3D-BCC `sphere` has $W = 0.09\text{–}0.14\ \mathrm{MeV}$ at $-0.53$ to $-0.18\ \mathrm{MeV}$ (dripping by $0.062$ with $W = 0.23\ \mathrm{MeV}$, and auxiliary `SV-sym34` slabs stay $\le 0.23\ \mathrm{MeV}$ in $[-1.0, +0.3]\ \mathrm{MeV}$).
- **Self-consistent spin-orbit suppression in slabs:** In all four slab-forming forces, enabling self-consistent spin-orbit lowers $\mu_p - U_R$ by **$-0.27$ to $-0.88\ \mathrm{MeV}$** and cuts $n_p^{\rm above}(R)$ by $3\text{–}5\times$ (and $n_{p,z}^c/\bar{n}_p$ by up to $16\times$). Adversarial fixed-potential checks on `BSk24` at $\bar{n}=0.078\ \mathrm{fm}^{-3}$ show **99.8% of this shift comes from self-consistent mean-field spin-orbit rearrangement** ($U_p(0)$ deepens by $-0.380\ \mathrm{MeV}$, $U_p(R)$ rises by $+0.387\ \mathrm{MeV}$, $e$ lowers by $-2.01\ \mathrm{keV/nucleon}$), while the direct operator $s W_p k_\perp$ shifts $\mu_p - U_R$ by only $-0.001\ \mathrm{MeV}$ (exact $s=\pm 1$ degeneracy to $3.91\times 10^{-13}\ \mathrm{MeV}$).
- **Interaction-dependent answer to proton drip (narrow intervals confirmed for 4 forces; undetermined near $\bar{n}_{\rm cc}$ for `BSk24`, `BSk26`, `SLy4`):**
  - **Narrow genuine above-barrier proton-drip intervals ($\Delta \bar{n} \approx 0.002\text{–}0.007\ \mathrm{fm}^{-3}$):** `RATP` ($L=32.4, K_{\rm sym}=-191.2$; $\sim 0.083\text{–}0.086\ \mathrm{fm}^{-3}$, peaking in `slab` at $0.084$ with `SO=True` $n_p^{\rm above}=3\times 10^{-5}\ \mathrm{fm}^{-3}$ and persisting in `tube` at $0.086$ with $1\times 10^{-5}$ frozen ETF and $9.6\times 10^{-5}\ \mathrm{fm}^{-3}$, $\mu_p-U_{\rm cav}=+0.647\ \mathrm{MeV}$ in 2D SC-HF `SO=False`), `SkMs` ($L=45.8, K_{\rm sym}=-155.9$, no slab; `rod` drip $\sim 0.067\text{–}0.074$, $n_p^{\rm above}=1\times 10^{-5}\text{–}6.0\times 10^{-4}\ \mathrm{fm}^{-3}$), `NRAPR` ($L=59.6$, no slab; `sphere`/`rod` drip $\sim 0.064\text{–}0.070$, $n_p^{\rm above}=3\times 10^{-5}\text{–}5.9\times 10^{-4}\ \mathrm{fm}^{-3}$), and `SV-sym34` ($L=80.9$, no pasta; `sphere` drip $\sim 0.062\text{–}0.064$, 3D-BCC $n_p^{\rm above}=1.6\text{–}2.7\times 10^{-4}\ \mathrm{fm}^{-3}$).
  - **Undetermined at the present accuracy near $\bar{n}_{\rm cc}$ (`BSk24`, `BSk26`, `SLy4`):** In our 2nd-order `cosws` ETF + Bloch baseline, inverted `tube` and `bubble` phases beat dripping `slab` phases near $\bar{n}_{\rm cc}$ (`BSk24` $0.079\text{–}0.082$, `BSk26` $0.083\text{–}0.086$, `SLy4` $0.079\text{–}0.081$) and suppress above-barrier protons inside the dilute cavity ($n_p^{\rm above}(0)=0$, leaving only a `SLy4` `0.078` `SO=True` slab sliver $n_p^{\rm above}=1\times 10^{-5}\ \mathrm{fm}^{-3}$). Even under full 2D hexagonal self-consistent HF+Bloch (`SO=False`), `tube` still beats `slab` for `BSk24` ($0.079\text{–}0.080$), `BSk26` ($0.083\text{–}0.084$), and `SLy4` ($0.079$) with sub-barrier cavity potentials ($\mu_p-U_{\rm cav}=-0.789$ to $-0.123\ \mathrm{MeV}$). **However**, the energy margins favoring `tube`/`bubble` over dripping `slab` are only **$0.02\text{–}0.48\ \mathrm{keV/nucleon}$** in `cosws` ETF, **$0.08\text{–}0.51\ \mathrm{keV/nucleon}$** in `SO=False` SC-HF, and **$0.18\text{–}0.70\ \mathrm{keV/nucleon}$** in `SoftD` ETF—smaller than the **$1\text{–}3\ \mathrm{keV/nucleon}$** uncertainties from profile shape, 4th-order ETF differential offsets (up to $2.7\ \mathrm{keV/nucleon}$), uncomputed 2D/3D self-consistent spin-orbit, and omitted proton shell/Strutinsky corrections. Moreover, `SoftD` ETF+Bloch (`BSk26 0.082` $+0.126\ \mathrm{MeV}$, `0.085` $-0.055\ \mathrm{MeV}$; `SLy4 0.080` $+0.112\ \mathrm{MeV}$, $Z_{\rm ab}=0.0126$) and `SO=False` 2D SC-HF (`BSk26 0.085` $+0.008\ \mathrm{MeV}$, `SLy4 0.080` $+0.799\ \mathrm{MeV}$, both slightly above uniform without SO) push cavity potentials near or above zero. Consequently, whether a narrow above-barrier proton-drip window exists near $\bar{n}_{\rm cc}$ for `BSk24`, `BSk26`, and `SLy4` remains **undetermined** at the present accuracy.
- **Reconciliation with Shchechilin et al. (`2309.01591`, `2404.04020`):** The apparent conflict for inverted phases (`bucatini`, `Swiss cheese`) arises primarily from a **different drip criterion**: `2309.01591` (Sec. III.2) and `2404.04020` classify protons as unbound when $\epsilon_{F,p} > U_p(\xi=R)$ at the **cell border**—which lies in the dense connected nuclear liquid for inverted phases ($\mu_p - U_p(R) = +5.62\text{ to }+8.00\ \mathrm{MeV}$ on our own winning cells, so SI corrections are dropped automatically)—whereas we test the **dilute cavity center** $U_p(\xi=0)$. For normal phases without spin-orbit, our `BSk24` `slab` ($0.078\text{–}0.079\ \mathrm{fm}^{-3}$) and `StrD` `sphere` ($0.076\text{–}0.077$ for `BSk24`, $0.078\text{–}0.080$ for `BSk26`) drip onsets closely match `2309.01591` and `2404.04020`; residual discrepancies (4th-order ETF, SI shell corrections, finite-size proton term, exact $W_0$, and 2D/3D self-consistent SO) remain unresolved and reinforce the undetermined/tentative status for `BSk24` and `BSk26`.

---

## 1. Literature Positioning

- **Pearson, Chamel & Potekhin (2020), Phys. Rev. C 101, 015802 (`2001.03876`):** 4th-order ETF calculations with `BSk24` for sphere, cylinder, and plate (`StrD` profile Eq. 5, WS Coulomb Eqs. 7–12, classical proton-drip test Eq. 6). Shows pasta eliminates spherical-cell proton drip below $\sim 0.073\ \mathrm{fm}^{-3}$, leaving at most a narrow band immediately below the crust–core transition ($\bar{n} > 0.0777\ \mathrm{fm}^{-3}$, Sec. 3.2, Table 1), and notes quantum tunneling is only mimicked semi-classically.
- **Pearson & Chamel (2022), Phys. Rev. C 105, 015803 & Shchechilin, Chamel & Pearson (2023), Paper IV (`2309.01591`):** 4th-order ETF+SI+pairing (`StrD` profile) across `BSk22`, `BSk24`, `BSk25`, `BSk26` allowing all five pasta shapes incl. bucatini and Swiss cheese. Finds spaghetti is disfavored by large positive proton shell corrections; for `BSk24` (Table 2), $\bar{n}_{\rm sp}^{\rm ETF}=0.050$, $\bar{n}_{\rm sp}^{\rm SI}=0.076$, $\bar{n}_{\rm cc}^{\rm s}=0.081$, $\bar{n}_{\rm cc}=0.082\ \mathrm{fm}^{-3}$; for `BSk26`, $\bar{n}_{\rm sp}^{\rm ETF}=0.056$, $\bar{n}_{\rm sp}^{\rm SI}=0.079$, $\bar{n}_{\rm cc}^{\rm s}=0.085$, $\bar{n}_{\rm cc}=0.086\ \mathrm{fm}^{-3}$. Drops SI corrections whenever the last occupied proton energy exceeds $U_p(\xi=R)$ at the cell border (placing bucatini and Swiss cheese in the no-SI/unbound regime, Sec. III.2).
- **Shchechilin, Chamel, Pearson, Chugunov & Potekhin (2024), Paper V (`2404.04020`):** Introduces `3FD` and `SoftD` profiles preserving lasagna–antilasagna symmetry (`BSk24` lasagna over $0.07\text{–}0.08\ \mathrm{fm}^{-3}$, interspersed by spheres near $0.075$, $\bar{n}_{\rm cc}\approx 0.082\ \mathrm{fm}^{-3}$). Reports protons become unbound (at the cell border) for all considered shapes beyond $\bar{n}_{\rm drip}\approx 0.078\ \mathrm{fm}^{-3}$ and quotes a `38.2 keV/nucleon` spaghetti SI correction at $0.065\ \mathrm{fm}^{-3}$ vs `1.4 keV/nucleon` for spheres and lasagna, using single-cell boundary conditions without spin-orbit coupling and with $M_p^* \to M_p$ compensation.
- **Shchechilin, Chamel & Chugunov (2025, `2505.18309`):** Compares pasta filling fractions between ETF and compressible liquid drop models (CLDM).
- **Keller, Hebeler, Pethick & Schwenk (2024), PRL 132, 232701 (`2401.13461`):** Bulk two-phase coexistence (neglecting surface, Coulomb, and pasta) from N$^3$LO chiral EFT; derives the analytical dilute-proton threshold parameter $\nu > 5^{3/4}/3^{5/4} \approx 0.8469$.
- **Göttling, Hoff, Hebeler & Schwenk (2026), Phys. Rev. C 113, 055804 (`2512.19593`):** Spherical CLDM ($Z=40$, no pasta, no quantum single-particle states) built on chiral EFT 2D GP EOS uncertainties. Reports proton-drip intervals $(0.077\text{–}0.088)$, $(0.068\text{–}0.082)$, and $(0.058\text{–}0.062)\ \mathrm{fm}^{-3}$ for the soft ($-\sigma$), mean, and stiff ($+\sigma$) EOSs, explicitly noting that pasta phases near the crust–core boundary may cause proton drip to be jumped over.
- **Kashiwaba & Nakatsukasa (2019), Phys. Rev. C 100, 035804 (`1904.10712`):** Self-consistent Bloch band calculation for the slab phase only with the BCPM functional, focused on neutron entrainment and explicitly neglecting spin-orbit and pairing.
- **Nakamura & Sekizawa (2026, `2605.28783`):** 3D orbital-free 2nd-order ETF-EDF (no Bloch states); used here to cross-check exact $\tau_q^{(2)}$ and $\mathbf{J}_q^{(2)}$.
- **Functional parameter/theory sources:** Chamel, Goriely & Pearson (2009, `0911.3346`, Eqs. A1, B5–B7, C1–C14), Goriely, Chamel & Pearson (2010, `1009.3840`, Table I verifying $t_2=0$, finite $t_2 x_2$ convention, and `BSk21` $W_0=109.622$, `BSk20` $W_0=110.228$), Pearson et al. (2018, `1903.04981`, Table `JL` saturation properties), `2307.16455` Table 1 (`BSk24`, `BSk26` parameters; excluded its `BSk22` row after detecting a parameter typo), Onsi et al. (2008, `0806.0296`), Dutra et al. (2012, `1202.3902`), and `o2scl` (`RATP`, `SkMs`, `SLy4`, `NRAPR`, `SV-sym34`, with `SV-sym34` $b_4 = 69.655$, $b_4' = 20.28327$).

---

## 2. Formalism and Numerical Methods

### 2.1 Generalized Skyrme EDF and Consistent Conventions

All seven functionals (plus `BSk21` as a parameter cross-check) use the generalized Skyrme functional (`0911.3346` Eq. A1) with $J^2$ terms dropped (`drop_J2=True`) and **consistent `drop_coul_ex=True`** in both inhomogeneous cells and the uniform reference (matching `2001.03876`; sensitivity to consistent `drop_coul_ex=False` is quantified in §4.6). Nucleon kinetic masses follow each functional's convention (`use_avg_mass=True` for standard Skyrme, distinct $M_n, M_p$ for `BSk`). Exact relativistic free-electron thermodynamics (`electron_thermo`, including $m_e c^2$) are used throughout. Energy per baryon $e$ is referenced to $M_n c^2$ ($e = (E_{\rm Sky}+E_C)/A + \varepsilon_e/\bar{n} - Y_p (M_n - M_p)c^2$).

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

### 2.2 2nd-Order ETF and Profile Parametrizations

We minimize $e_{\rm ETF}$ over cell radius $R$, proton fraction $Y_p$, and neutron/proton profile parameters using exact analytic 1st and 2nd derivatives of three smooth profiles on Gauss–Legendre grids (`n_pts=140`):
- `strd` (`2001.03876` Eq. 5): all derivatives vanish at $\xi=R$, kink at $\xi=0$; used for benchmarking against `2001.03876` and `2309.01591`.
- `cosws`: smooth cosine-mapped WS profile satisfying $f'(0)=f'(R)=0$ and exact lasagna–antilasagna symmetry.
- `softd` (`2404.04020` Eqs. 14 and 16): $f(\xi) = (R-\xi)^2 / [(R-\xi)^2 + ((C-R)/C)^2 \xi^2 e^{(\xi-C)/a}]$, strictly regular at $\xi=0, R$ with $f'(0)=f'(R)=0$ and exact lasagna–antilasagna symmetry (analytic 1st/2nd derivatives verified against finite differences to $3.37\times 10^{-11}$ / $2.23\times 10^{-6}$ in `data/revision_checks.json`).

Electrostatics use cached spectral Legendre-orthogonal cumulative integration matrices (`_gl_cum_matrix`, exact to $\sim 10^{-14}$). For `tube` and `bubble`, cavity densities are parameterized directly as $n_{{\rm cav},q} = b_q \bar{n}_q \in (0, \bar{n}_q)$ to guarantee strictly positive cavity densities.

### 2.3 Microscopic Floquet–Bloch Solvers and Proton-Drip Observables

1. **1D Slab (`slab_bloch_spectrum` & `self_consistent_slab_hf`):** Exact variable-$B_q(z)$ Sturm–Liouville Bloch Hamiltonian
   $$h_{k_z, k_\perp, s} = (-i\partial_z + k_z)\, B_q(z)\, (-i\partial_z + k_z) + B_q(z) k_\perp^2 + U_q(z) + s\, W_q(z)\, k_\perp,$$
   where $s=\pm 1$ labels $\sigma_y$ eigenstates, coupled to self-consistent Skyrme fields ($U_q, B_q, W_q, \mathbf{J}_q$), exact 1D FFT Poisson Coulomb, and $\beta$-equilibrium $\mu_n = \mu_p + \mu_e - (M_n - M_p)c^2$. At $\Delta_p=0$, in-plane integration uses exact piecewise-smooth $k_{\perp,F}^2(s,n,k_z)$ Gauss–Legendre quadrature. Propagating vs evanescent states are separated strictly at $z=R$: $\varepsilon > U_p(R) + B_p(R) k_\perp^2$ (above barrier) vs $\le$ (evanescent tail).
2. **2D Hexagonal / Square Rod & Tube (`pasta2d_bloch_spectrum` & `self_consistent_tube_2d_hf`):**
   - Frozen-ETF 2D plane-wave Floquet–Bloch (`pasta2d_bloch_spectrum`) on ETF profiles clamped smoothly flat beyond $R_{\rm WS}$ ($r_{\rm cl}=\min(r,R_{\rm WS})$), exact 2D FFT Poisson Coulomb, $D_6$/$D_4$ IBZ reduction, above-saddle/above-cavity cutoff $\varepsilon > U_{\rm dil} + B_{\rm dil} k_z^2$, and $f_n(1-f_m)$-reduced effective-mass sum rule for $n_{p,\perp}^c$. Note: the default production calls in `run_stage2_bloch.py`, `run_inverted_phases.py`, and `run_fine_transitions.py` construct the 2D/3D frozen-ETF nuclear potential with `include_so=False` (no $-\nabla\cdot\mathbf{J}$ term in $U_p$, and no explicit s.p. spin-orbit operator); we explicitly test `include_so=True` in the 2D ETF field construction in §4.4 and find only a $-0.011$ to $-0.017\ \mathrm{MeV}$ shift in $\mu_p - U_{\rm cav}$.
   - **Full 2D hexagonal self-consistent Skyrme HF + Floquet–Bloch (`self_consistent_tube_2d_hf`, `SO=False`):** solves BOTH neutrons and protons self-consistently on the 2D hexagonal lattice (no density ansatz) with exact piecewise-smooth $k_{z,F}(n,\mathbf{k}_\perp)$ integration, $D_6$ real-space symmetrization, exact 2D FFT Poisson Coulomb, and exact $\beta$-equilibrium, satisfying the single-particle trace identity $\sum f\varepsilon = \int (B_p \tau_p + U_p n_p)\,d^2r$ to $8.7\times 10^{-8}\text{–}4.0\times 10^{-7}$.
3. **3D Sphere & Bubble (`sphere_ws_radial_bands` & `pasta3d_bcc_bloch_spectrum`):** Cell-centered finite-volume radial Sturm–Liouville solver giving Neumann/Dirichlet WS band-edge brackets $[e_N, e_D]$, plus exact 3D BCC plane-wave Floquet–Bloch with 3D FFT Poisson Coulomb, $O_h$ IBZ reduction, saddle/cavity decomposition, and Gaussian-broadened ($\sigma_\varepsilon=0.25\ \mathrm{MeV}$) mobility $n_p^c/\bar{n}_p$. *Physical distinction:* In inverted `tube`/`bubble` phases, the dense nuclear matrix already percolates across the cell boundary $\xi=R$; genuine dilute-medium drip is measured at the dilute cavity center $\xi=0$ via $n_p(0) = n_p^{\rm above}(0) + n_p^{\rm tail}(0)$, $Z_{\rm above}$, and $\mu_p - U_{\rm cav}(0)$.

---

## 3. Benchmarks, Bulk Coexistence, and Limiting-Case Checks

### 3.1 Limiting-Case Verification Battery (`data/convergence.json` & `data/revision_checks.json`)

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
| `SoftD` analytic 1st / 2nd derivative vs FD ($h=10^{-5}$) | max abs err | $3.37\times 10^{-11}$ / $2.23\times 10^{-6}$ |
| ETF-SO mean-field $\delta E_{\rm SO}/\delta n_q$ vs FD (`BSk24`, n / p) | relerr | $4.36\times 10^{-9}$ / $4.37\times 10^{-9}$ |
| 2D-hex SC-HF trace identity $\sum f\varepsilon$ vs $\int(B_p\tau_p+U_pn_p)$ | relerr | $8.73\times 10^{-8}\text{–}4.03\times 10^{-7}$ |
| Thermodynamic pressure consistency ($\bar{n}^2 de/d\bar{n}$ vs $P_{\rm bg}+P_e$) | `SLy4` / `BSk24` | $0.273\%\text{–}0.960\%$ / $1.024\%\text{–}1.536\%$* |

*\*`P_bg + P_e` excludes the small negative surface/Coulomb cell pressure contribution; `1%` agreement confirms consistency.*

### 3.2 `BSk24` Benchmark vs `2001.03876` Table 1 and $W_0$ Sensitivity

Our 2nd-order ETF (`strd` profile, `drop_coul_ex=True`) sits $-1.17$ to $-6.11\ \mathrm{keV/nucleon}$ ($-0.014\%$ to $-0.087\%$) below Pearson et al. (2020) 4th-order ETF Table 1 (the expected negative offset from omitting 4th-order kinetic gradient terms, which differs between rod and slab by up to $2.65\ \mathrm{keV/nucleon}$ at $0.0762\ \mathrm{fm}^{-3}$):

| $\bar{n}$ [$\mathrm{fm}^{-3}$] | Sphere (ours / `2001`) | Rod (ours / `2001`) | Slab (ours / `2001`) |
|---:|---:|---:|---:|
| 0.05000 | 7.05353 / 7.05964 ($-6.11\ \mathrm{keV}$) | 7.05610 / 7.05963 ($-3.53\ \mathrm{keV}$) | — |
| 0.06000 | 7.55547 / 7.56081 ($-5.34\ \mathrm{keV}$) | 7.55457 / 7.55907 ($-4.50\ \mathrm{keV}$) | — |
| 0.06500 | 7.78826 / 7.79226 ($-4.00\ \mathrm{keV}$) | 7.78472 / 7.79007 ($-5.35\ \mathrm{keV}$) | — |
| 0.07093 | 8.05254 / 8.05592 ($-3.38\ \mathrm{keV}$) | 8.04956 / 8.05371 ($-4.15\ \mathrm{keV}$) | 8.05024 / 8.05474 ($-4.50\ \mathrm{keV}$) |
| 0.07323 | 8.15132 / 8.15551 ($-4.19\ \mathrm{keV}$) | 8.14949 / 8.15350 ($-4.01\ \mathrm{keV}$) | 8.14930 / 8.15342 ($-4.12\ \mathrm{keV}$) |
| 0.07620 | — | 8.27990 / 8.28107 ($-1.17\ \mathrm{keV}$) | 8.27640 / 8.28022 ($-3.82\ \mathrm{keV}$) |
| 0.07770 | — | 8.34309 / 8.34435 ($-1.26\ \mathrm{keV}$) | 8.34024 / 8.34349 ($-3.25\ \mathrm{keV}$) |

Using `cosws` lowers slab relative to `strd` by $1.5\text{–}2.0\ \mathrm{keV/nucleon}$ near $0.071\text{–}0.078\ \mathrm{fm}^{-3}$; the `SoftD` vs `cosws` profile comparison for `slab`/`tube`/`bubble` is quantified in §4.4.

**`BSk24` $W_0$ sensitivity** (ETF `slab` at $\bar{n}=0.07323\ \mathrm{fm}^{-3}$, `cosws`): varying $W_0 = 0, 95.0, 109.622, 125.0\ \mathrm{MeV\,fm^5}$ shifts $e_p = 8.15117, 8.14853, 8.14748, 8.14614\ \mathrm{MeV}$ ($\Delta e = 2.39\ \mathrm{keV}$ over $95\text{–}125$), classical drip gap $= -2.409, -2.226, -2.094, -1.918\ \mathrm{MeV}$ ($\Delta = 0.308\ \mathrm{MeV}$ over $95\text{–}125$), and $n_{p,{\rm dil}} = (1.4\text{–}4.1)\times 10^{-5}\ \mathrm{fm}^{-3}$.

### 3.3 Bulk Phase Coexistence vs Finite-Size ETF

Neglecting surface, Coulomb, and pasta energies, **all eight functionals** exhibit bulk proton drip:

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

Finite surface + Coulomb energies shift $\bar{n}_{\rm cc}$ downward by $0.006\text{–}0.012\ \mathrm{fm}^{-3}$ relative to bulk coexistence for every functional.

---

## 4. Equilibrium Pasta Sequence, Microscopic Bloch Results, and Uncertainty Analysis

### 4.1 Complete 6-Geometry Equilibrium Sequence (`cosws` 2nd-Order ETF Baseline + Fine $\Delta\bar{n}=0.001$ Scan)

In our `cosws` 2nd-order ETF baseline, all four low-$L$ forces (`RATP`, `BSk26`, `SLy4`, `BSk24`) realize the five-shape pasta cascade before uniform matter. (A warm-up check from $\bar{n}=0.048$ confirmed `BSk26` is `sphere` throughout $0.048\text{–}0.056$ by $-1.00$ to $-3.08\ \mathrm{keV/nucleon}$ over `rod`.)

| Force | $L$ / $K_{\rm sym}$ | Baseline ETF Sequence ($\bar{n}$ [$\mathrm{fm}^{-3}$]) | $\bar{n}_{\rm cc}$ [$\mathrm{fm}^{-3}$] | Above-Barrier Proton Drip Status ($\mu_p > U_{\rm dil}$, $n_p^{\rm above}>0$) |
|---|---:|---|---:|---|
| `RATP` | 32.4 / $-191.2$ | `sph`($\le$0.058)$\to$`rod`(0.064–0.076)$\to$`slab`(0.080–0.085)$\to$`tube`(0.086)$\to$`bub`(0.087) | $\approx$0.088 | **Narrow** ($\sim 0.083\text{–}0.086$; `slab` `SO=True` $0.084$: $n_p^{\rm ab}=3\times 10^{-5}$; `tube` $0.086$: $1\times 10^{-5}$ frozen ETF, $9.6\times 10^{-5}$ in 2D SC-HF `SO=False`; `bub` $0.087$: $\mu_p-U_{\rm cav}=+0.018\ \mathrm{MeV}$, $Z_{\rm ab}=0.0024$, node at $r=0$) |
| `BSk26` | 37.5 / $-135.6$ | `sph`($\le$0.056)$\to$`rod`(0.062–0.070)$\to$`slab`(0.074–0.082)$\to$`tube`(0.083–0.085)$\to$`bub`(0.086) | $\approx$0.087 | **Undetermined near $\bar{n}_{\rm cc}$** (`cosws` ETF+Bloch gives $0$ everywhere with `SO=True`, but `slab` drips by $0.083$ [$+0.365\ \mathrm{MeV}$, $2\times 10^{-5}$] and loses to `tube` by only $0.23\text{–}0.32\ \mathrm{keV/nuc}$ [ETF] / $0.08\text{–}0.44\ \mathrm{keV/nuc}$ [`SO=False` SC-HF]; see §4.4) |
| `SkMs` | 45.8 / $-155.9$ | `sph`(0.046–0.062)$\to$`rod`(0.066–0.074)$\to$`unif`($\ge$0.076) | $\approx$0.075 | **Finite** (`rod` $\sim 0.067\text{–}0.074$, $\Delta\bar{n}\approx 0.007$; $0.067$: $+0.066\ \mathrm{MeV}, 1\times 10^{-5}$; $0.070$: $+0.424\ \mathrm{MeV}, 1.3\times 10^{-4}$; $0.074$: $+1.737\ \mathrm{MeV}, 6.0\times 10^{-4}$) |
| `SLy4` | 45.9 / $-119.7$ | `sph`($\le$0.052)$\to$`rod`(0.058–0.070)$\to$`slab`(0.072–0.078)$\to$`tube`(0.079–0.080)$\to$`bub`(0.081) | $\approx$0.082 | **Undetermined near $\bar{n}_{\rm cc}$** (`slab` `SO=True` has small signal at $0.078$ [$+0.203\ \mathrm{MeV}$, $1\times 10^{-5}$] and strong drip at $0.079$ [$+0.747\ \mathrm{MeV}$, $1.2\times 10^{-4}$], beating/losing to `tube` by only $0.02\text{–}0.16\ \mathrm{keV/nuc}$ [ETF] / $0.29\ \mathrm{keV/nuc}$ [`SO=False` SC-HF]; `SoftD` `0.080` `bub` gives $+0.112\ \mathrm{MeV}$; see §4.4) |
| `BSk24` | 46.4 / $-37.6$ | `sph`($\le$0.050)$\to$`rod`(0.054–0.066)$\to$`slab`(0.070–0.078)$\to$`tube`(0.079–0.081)$\to$`bub`(0.082) | $\approx$0.083 | **Undetermined near $\bar{n}_{\rm cc}$** (`cosws` & `SoftD` inverted phases stay sub-barrier in ETF+Bloch and `SO=False` 2D SC-HF, but `slab` drips by $0.080$ with `SO=True` [$+0.481\ \mathrm{MeV}$, $3\times 10^{-5}$] and $0.079$ without SO [$+0.450\ \mathrm{MeV}$, $2\times 10^{-5}$], and loses to `tube` by only $0.34\text{–}0.51\ \mathrm{keV/nuc}$; see §4.4–4.5) |
| `NRAPR` | 59.6 / $-123.3$ | `sph`(0.044–0.064)$\to$`rod`(0.066–0.070)$\to$`unif`($\ge$0.072) | $\approx$0.071 | **Finite** (`sph`/`rod` $\sim 0.064\text{–}0.070$, $\Delta\bar{n}\approx 0.006$; `rod` $0.064$: $+0.245\ \mathrm{MeV}, 3\times 10^{-5}$; $0.066$: $+0.428\ \mathrm{MeV}, 1.1\times 10^{-4}$; $0.070$: $+1.584\ \mathrm{MeV}, 5.9\times 10^{-4}$) |
| `SV-sym34` | 80.9 / $-79.1$ | `sph`(0.036–0.064)$\to$`unif`($\ge$0.068) | $\approx$0.066 | **Narrow** (`sph` $\sim 0.062\text{–}0.064$, $\Delta\bar{n}\approx 0.002\text{–}0.004$; 3D-BCC $0.062$: $+0.173\ \mathrm{MeV}, 1.6\times 10^{-4}$; $0.064$: $+0.921\ \mathrm{MeV}, 2.7\times 10^{-4}$) |

### 4.2 Self-Consistent Slab HF + Floquet–Bloch and Spin-Orbit Rearrangement

Section `2A` of `data/stage2_bloch.json`, `data/supplements.json`, and `data/revision_checks.json` (`sc_slab_transitions`) solve full self-consistent 1D Skyrme HF+Bloch across all seven forces. In the low-$L$ slab-forming forces, broad sub-barrier tunneling bands ($W \approx 0.5\text{–}1.6\ \mathrm{MeV}$, $n_{p,z}^c/\bar{n}_p \approx 1.3\%\text{–}7.6\%$) appear with $n_p^{\rm above}=0$:
- `BSk24` (`SO=False`): `0.070` ($\mu_p-U_R=-3.259$, $n_p^{\rm ab}=0$, $W=0.014$) $\to$ `0.074` ($-1.918$, $0$, $W=0.063$) $\to$ `0.076` ($-1.038$, $0$, $n_{p,z}^c/\bar{n}_p=0.0245$, $W=0.524$) $\to$ `0.078` ($-0.173$, $0$, $0.0756$, $W=1.234$) $\to$ `0.079` ($+0.450$, $2\times 10^{-5}$, $0.1747$, $W=1.496$).
- `SLy4` (`SO=False`): `0.072` ($-1.380$, $0$, $W=0.064$) $\to$ `0.076` ($-0.265$, $0$, $0.0243$, $W=1.230$) $\to$ `0.078` ($+0.632$, $7\times 10^{-5}$, $0.1510$, $W=1.600$).

**Self-consistent spin-orbit toggle (`data/supplements.json` & `data/revision_checks.json`, `SC-HF` slab):**

| Force | $\bar{n}$ | $a$ [fm] | $\Delta e_u$ (`OFF`/`ON`) [keV] | $\mu_p-U_R$ (`OFF`/`ON`) [MeV] | $n_p(R)$ (`OFF`/`ON`) | $n_p^{\rm ab}$ (`OFF`/`ON`) | $n_{p,z}^c/\bar{n}_p$ (`OFF`/`ON`) | $W$ (`OFF`/`ON`) [MeV] |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `BSk24` | 0.078 | 21.63 | $-2.82$ / $-4.83$ | $-0.177$ / $-0.659$ | 0.00019 / 0.00010 | 0.00000 / 0.00000 | 0.0754 / 0.0126 | 1.232 / 1.100 |
| `BSk24` | 0.079 | 21.27 | $-1.26$ / $-2.82$ | $+0.450$ / $-0.115$ | 0.00036 / 0.00020 | 0.00002 / 0.00000 | 0.1747 / 0.0608 | 1.496 / 1.321 |
| `BSk24` | 0.080 | 22.95 / 21.25 | $-0.26$ / $-1.30$ | $+1.055$ / $+0.481$ | 0.00056 / 0.00038 | 0.00009 / 0.00003 | 0.2754 / 0.1692 | 1.263 / 1.477 |
| `SLy4` | 0.076 | 21.26 | $-3.90$ / $-6.02$ | $-0.267$ / $-0.544$ | 0.00014 / 0.00009 | 0.00000 / 0.00000 | 0.0243 / 0.0046 | 1.229 / 0.163 |
| `SLy4` | 0.078 | 22.38 / 20.72 | $-1.25$ / $-2.58$ | $+0.622$ / $+0.203$ | 0.00039 / 0.00025 | 0.00005 / 0.00001 | 0.1931 / 0.0695 | 1.178 / 1.459 |
| `SLy4` | 0.079 | 20.48 | $-0.33$ / $-1.31$ | $+1.033$ / $+0.747$ | 0.00057 / 0.00045 | 0.00022 / 0.00012 | 0.2288 / 0.1616 | 1.779 / 1.678 |
| `SLy4` | 0.080 | 20.25 | $+0.21$ / $-0.40$ | $+1.849$ / $+1.561$ | 0.00096 / 0.00081 | 0.00037 / 0.00031 | 0.4429 / 0.3422 | 2.109 / 2.003 |
| `RATP` | 0.080 | 23.01 | $-6.36$ / $-9.16$ | $-0.566$ / $-0.837$ | 0.00007 / 0.00004 | 0.00000 / 0.00000 | 0.0197 / 0.0012 | 1.001 / 0.084 |
| `RATP` | 0.084 | 21.89 | $-0.98$ / $-2.46$ | $+1.024$ / $+0.584$ | 0.00045 / 0.00032 | 0.00010 / 0.00003 | 0.2815 / 0.2024 | 1.644 / 1.500 |
| `BSk26` | 0.080 | 21.20 | $-5.12$ / $-8.21$ | $-0.515$ / $-0.874$ | 0.00011 / 0.00007 | 0.00000 / 0.00000 | 0.0138 / 0.0033 | 1.248 / 0.146 |
| `BSk26` | 0.082 | 20.71 | $-1.91$ / $-4.16$ | $+0.448$ / $-0.179$ | 0.00035 / 0.00017 | 0.00003 / 0.00000 | 0.1369 / 0.0400 | 1.627 / 1.433 |
| `BSk26` | 0.083 | 20.35 | $-0.77$ / $-2.48$ | $+0.964$ / $+0.365$ | 0.00052 / 0.00032 | 0.00017 / 0.00002 | 0.2239 / 0.1085 | 1.886 / 1.694 |
| `BSk26` | 0.084 | 20.31 | $-0.03$ / $-1.25$ | $+1.803$ / $+0.920$ | 0.00086 / 0.00051 | 0.00036 / 0.00014 | 0.4121 / 0.2120 | 2.168 / 1.855 |

**Mechanism (`data/supplements.json` & `data/revision_checks.json` `bsk24_slab_sc_so_decomp`):** On the identical converged `SO=True` potential at `BSk24 n=0.078`, toggling the direct operator $s W_p k_\perp$ shifts $\mu_p - U_R$ by only $-0.0011\ \mathrm{MeV}$ ($-0.6574 \to -0.6585\ \mathrm{MeV}$), confirming **99.8% comes from self-consistent mean-field rearrangement**. Furthermore, because the `cosws` ETF baseline already includes ETF spin-orbit, frozen-ETF Bloch matches `SC-HF (SO=True)` closely (`BSk24 0.078`: $-0.529$ vs $-0.636\ \mathrm{MeV}$, $n_n(R)=0.0648$ vs $0.0645$; `0.080`: $+0.435$ vs $+0.523\ \mathrm{MeV}$, $n_n(R)=0.0677$ vs $0.0678$), whereas dropping spin-orbit in `SC-HF (SO=False)` softens the surface ($n_n(R)$ rises to $0.0652$ / $0.0689$), deepening $U_p(R)$ by $-0.37$ to $-0.55\ \mathrm{MeV}$ and raising $\mu_p - U_R$ by $+0.46$ to $+0.60\ \mathrm{MeV}$.

**Constant-$\Delta_p$ BCS pairing sensitivity (conservative upper bound only):** On `BSk24 n=0.078 SO=True`, $\Delta_p = 0, 0.5, 1.0, 1.5\ \mathrm{MeV}$ gives $n_p^{\rm ab} = 0, 2\times 10^{-5}, 7\times 10^{-5}, 1.4\times 10^{-4}\ \mathrm{fm}^{-3}$; on `SLy4 n=0.078 SO=True`, $1\times 10^{-5}, 6\times 10^{-5}, 1.4\times 10^{-4}, 2.5\times 10^{-4}\ \mathrm{fm}^{-3}$. This is strictly an upper bound because constant $\Delta_p$ creates an algebraic $v^2(\varepsilon) \sim \Delta_p^2 / [4(\varepsilon-\mu_p)^2]$ continuum tail even far below drip.

### 4.3 2D Rods, 3D Spheres, and Geometry-Dependent Threshold Bandwidths

Threshold scans (`data/stage2_bloch.json` and `data/revision_checks.json` `threshold_bandwidths`) clarify why broad $0.5\text{–}1.6\ \mathrm{MeV}$ sub-barrier tunneling bands are specific to 1D slabs (and inverted tubes) of the low-$L$ pasta-forming forces, whereas 2D rods and 3D spheres of the stiffer-$L$ / non-slab forces have much narrower bands right up to above-barrier onset:

| Force | Phase (Winning) | $\bar{n}$ [$\mathrm{fm}^{-3}$] | $\mu_p - U_{\rm dil}$ [MeV] | $n_p^{\rm dil}$ [$\mathrm{fm}^{-3}$] | $n_p^{\rm ab}$ [$\mathrm{fm}^{-3}$] | $W$ [MeV] | $n_p^c/\bar{n}_p$ |
|---|---|---:|---:|---:|---:|---:|---:|
| `SkMs` | `rod` (2D-hex) | 0.066 | $-0.027$ | 0.00014 | 0.00000 | **0.159** | 0.0408 |
| `SkMs` | `rod` (2D-hex) | 0.067 | $+0.066$ | 0.00018 | 0.00001 | 0.241 | 0.0465 |
| `SkMs` | `rod` (2D-hex) | 0.068 | $+0.185$ | 0.00020 | 0.00004 | 0.224 | 0.0580 |
| `SkMs` | `rod` (2D-hex) | 0.070 | $+0.424$ | 0.00028 | 0.00013 | 0.354 | 0.0766 |
| `NRAPR` | `rod` (2D-hex) | 0.062 | $-0.136$ | 0.00003 | 0.00000 | **0.531** | 0.0255 |
| `NRAPR` | `rod` (2D-hex) | 0.063 | $-0.053$ | 0.00009 | 0.00000 | **0.506** | 0.0336 |
| `NRAPR` | `rod` (2D-hex) | 0.064 | $+0.245$ | 0.00019 | 0.00003 | 0.177 | 0.0488 |
| `NRAPR` | `rod` (2D-hex) | 0.066 | $+0.428$ | 0.00026 | 0.00011 | 0.293 | 0.0727 |
| `SV-sym34` | `sphere` (3D-BCC) | 0.058 | $-1.293$ | 0.00003 | 0.00000 | 0.028 | 0.0022 |
| `SV-sym34` | `sphere` (3D-BCC) | 0.060 | $-0.527$ | 0.00013 | 0.00000 | **0.092** | 0.0067 |
| `SV-sym34` | `sphere` (3D-BCC) | 0.061 | $-0.179$ | 0.00018 | 0.00000 | **0.139** | 0.0121 |
| `SV-sym34` | `sphere` (3D-BCC) | 0.062 | $+0.173$ | 0.00026 | 0.00016 | 0.225 | 0.0233 |
| `SV-sym34` | `sphere` (3D-BCC) | 0.064 | $+0.921$ | 0.00037 | 0.00027 | 0.586 | 0.0736 |

*(In auxiliary non-winning slabs, `NRAPR` has $W = 0.076\text{–}0.249\ \mathrm{MeV}$ in $[-0.45, +0.10]\ \mathrm{MeV}$ and `SV-sym34` has $W = 0.225\text{–}0.232\ \mathrm{MeV}$ in $[-0.11, +0.24]\ \mathrm{MeV}$; only `SkMs` auxiliary slab at `0.070` reaches $1.60\ \mathrm{MeV}$. On the Stage 1 `cosws` rod profile, `SkMs` at `0.066` gave $\mu_p-U_s=-0.014\ \mathrm{MeV}, W=0.130\ \mathrm{MeV}$; fresh warm-started optimization gives $-0.027\ \mathrm{MeV}, W=0.159\ \mathrm{MeV}$.)*

Hexagonal vs square rod packing (`data/stage2_bloch.json`): hexagonal packing lowers $\mu_p - U_s$ by $0.06\text{–}0.48\ \mathrm{MeV}$ relative to square packing (`BSk24 0.076`: hex $-0.302, n_p^{\rm ab}=0$ vs sq $+0.120, 5.4\times 10^{-5}$).

### 4.4 Inverted `Tube`/`Bubble` Phases: Profile Sensitivity (`SoftD` vs `cosws`) and 2D Self-Consistent HF+Bloch

In our `cosws` 2nd-order ETF baseline (`data/fine_transitions.json`), `tube` and `bubble` phases narrowly beat dripping `slab` phases near $\bar{n}_{\rm cc}$ and keep protons below the dilute-cavity barrier $U_{\rm cav} = U_p(0)$:

| Force | $\bar{n}$ | ETF `cosws` Winner ($\Delta e_{\rm slab - win}$) | Frozen-ETF Bloch (`cosws`) $\mu_p-U_{\rm cav}$ ($n_p^{\rm ab}(0)$) | **2D-Hex SC-HF `tube` (`SO=False`)** $\Delta e_u$ (vs SC `slab`), $\mu_p-U_{\rm cav}$ ($n_p^{\rm ab}(0)$) | **`SoftD` ETF Winner** ($\Delta e_{\rm slab - win}$), Bloch $\mu_p-U_{\rm cav}$ ($Z_{\rm ab}$) |
|---|---:|---|---:|---:|---:|
| `BSk24` | 0.079 | `tube` ($+0.38\ \mathrm{keV}$) | $-1.004$ ($0$) | $-1.62$ (vs $-1.26$), $-0.789$ ($0$) | `tube` ($+0.35\ \mathrm{keV}$), $-0.753$ ($0$) |
| `BSk24` | 0.080 | `tube` ($+0.42\ \mathrm{keV}$) | $-0.900$ ($0$) | $-0.61$ (vs $-0.26$), $-0.625$ ($0$)* | `bubble` ($+0.70\ \mathrm{keV}$), $-0.831$ ($0$) |
| `BSk24` | 0.081 | `tube` ($+0.48\ \mathrm{keV}$) | $-0.650$ ($0$) | $-0.08$ (slab $>0$), $-0.206$ ($0$) | `bubble` ($+1.35\ \mathrm{keV}$), $-0.476$ ($0$) |
| `BSk24` | 0.082 | `bubble` ($+0.64\ \mathrm{keV}$) | $-0.552$ ($0$) | *(3D bubble not SC)* | `uniform` (`bub` $+0.04\ \mathrm{keV}$) |
| `BSk26` | 0.083 | `tube` ($+0.29\ \mathrm{keV}$) | $-0.519$ ($0$) | $-0.85$ (vs $-0.77$), $-0.314$ ($0$) | `bubble` ($+0.21\ \mathrm{keV}$), $-0.114$ ($0$) |
| `BSk26` | 0.084 | `tube` ($+0.23\ \mathrm{keV}$) | $-0.421$ ($0$) | $-0.47$ (vs $-0.03$), $-0.158$ ($0$) | `tube` ($+0.35\ \mathrm{keV}$), $-0.334$ ($0$) |
| `BSk26` | 0.085 | `tube` ($+0.32\ \mathrm{keV}$) | $-0.273$ ($0$) | $+0.26$ (above unif), $+0.008$ ($3\times 10^{-6}$) | `bubble` ($+0.37\ \mathrm{keV}$), $-0.055$ ($0$) |
| `BSk26` | 0.086 | `bubble` ($+1.91\ \mathrm{keV}$) | $-0.286$ ($0$) | *(3D bubble not SC)* | `uniform` (`bub` $+0.02\ \mathrm{keV}$) |
| `SLy4` | 0.079 | `tube` ($+0.02\ \mathrm{keV}$) | $-0.441$ ($0$) | $-0.62$ (vs $-0.33$), $-0.123$ ($0$) | `tube` ($+0.18\ \mathrm{keV}$), $-0.198$ ($0$) |
| `SLy4` | 0.080 | `tube` ($+0.16\ \mathrm{keV}$) | $-0.259$ ($0$) | $+0.16$ (above unif), $+0.799$ ($1.1\times 10^{-4}$) | `bubble` ($+0.21\ \mathrm{keV}$), $+0.112$ ($Z_{\rm ab}=0.0126$) |
| `SLy4` | 0.081 | `bubble` ($+0.41\ \mathrm{keV}$) | $-0.097$ ($0$) | *(3D bubble not SC)* | `uniform` (`bub` $+0.06\ \mathrm{keV}$) |
| `RATP` | 0.086 | `tube` ($+0.13\ \mathrm{keV}$) | $+0.138$ ($1\times 10^{-5}$) | $-0.11$, $+0.647$ ($9.6\times 10^{-5}$) | — |

*\*Higher-cutoff 2D SC-HF check on `BSk24 n=0.080` (`G_cut=2.0, N_grid=36, N_k=5, nG=187`): $\Delta e_u = -0.77\ \mathrm{keV/nucleon}$, $\mu_p-U_{\rm cav} = -0.622\ \mathrm{MeV}$ ($\Delta = +0.003\ \mathrm{MeV}$), $n_p^{\rm cav}=9.0\times 10^{-5}$, $n_p^{\rm ab}=0$. Also `BSk26 SoftD n=0.082` `tube` beats `slab` ($-2.51$ vs $-1.76\ \mathrm{keV}$) with $\mu_p-U_{\rm cav}=+0.126\ \mathrm{MeV}$, $Z_{\rm ab}=2.7\times 10^{-4}$. Including `include_so=True` in the 2D frozen-ETF field construction shifts `tube` $\mu_p-U_{\rm cav}$ by only $-0.011$ to $-0.017\ \mathrm{MeV}$ (`data/revision_checks.json`).*

**Why above-barrier proton drip is undetermined for `BSk24`, `BSk26`, and `SLy4`:**
1. **Sub-keV phase margins vs keV-scale model uncertainties:** Across `cosws` ETF (`0.02–0.48 keV/nuc`), `SO=False` SC-HF (`0.08–0.51 keV/nuc`), and `SoftD` ETF (`0.18–0.70 keV/nuc`), inverted phases beat dripping slabs by far less than the uncertainties from profile shape ($0.5\text{–}2.0\ \mathrm{keV/nuc}$ absolute, $0.2\text{–}0.8\ \mathrm{keV/nuc}$ relative and shifting $\bar{n}_{\rm cc}$ by $0.001\ \mathrm{fm}^{-3}$), 4th-order ETF differential shifts (up to $2.7\ \mathrm{keV/nuc}$ between rod and slab in §3.2), uncomputed 2D/3D self-consistent spin-orbit ($1.0\text{–}3.1\ \mathrm{keV/nuc}$ in slabs), and omitted proton shell/Strutinsky corrections ($\sim 1.4\ \mathrm{keV/nuc}$ in lasagna, up to $-6\ \mathrm{keV/nuc}$ in spheres).
2. **Sensitivity of cavity binding to profile and self-consistency (plus ETF spin-orbit mean-field rearrangement):** While `BSk24` `tube` stays sub-barrier in both `SoftD` and `SO=False` 2D SC-HF ($-0.83$ to $-0.21\ \mathrm{MeV}$), `BSk26` and `SLy4` inverted cavities move onto or above the barrier under `SoftD` (`BSk26 0.082` $+0.126$, `0.085` $-0.055$; `SLy4 0.080` $+0.112\ \mathrm{MeV}$, $Z_{\rm ab}=0.0126$) and `SO=False` 2D SC-HF (`BSk26 0.085` $+0.008$, `SLy4 0.080` $+0.799\ \mathrm{MeV}$, both $+0.16\text{–}0.26\ \mathrm{keV/nuc}$ above uniform without SO). To test whether restoring spin-orbit surface binding alters these conclusions in 2D, we also added the variationally consistent semiclassical ETF spin-orbit functional $\Delta \mathcal{E}_{\rm SO}^{\rm ETF} = -\frac{1}{2}\sum_q (n_q/B_q)|\mathbf{W}_q|^2$ (verified against FD $\delta E/\delta n_q$ to $4.4\times 10^{-9}$ and benchmarked in 1D `BSk24` slabs against exact `SO=True` SC-HF to $0.03\text{–}0.05\ \mathrm{keV/nucleon}$) to `self_consistent_tube_2d_hf` (`data/revision_checks.json` `sc_tube_2d_hf_so_etf`):
   - `BSk24`: `0.079` $\Delta e_u = -3.02\ \mathrm{keV/nuc}$ (vs `SO=True` slab $-2.82$, margin **$0.20\ \mathrm{keV/nuc}$**), $\mu_p-U_{\rm cav} = -0.959\ \mathrm{MeV}$ ($0$); `0.080`: $-1.53$ (vs $-1.30$, margin **$0.23\ \mathrm{keV/nuc}$**), $-0.749\ \mathrm{MeV}$ ($0$); `0.081`: $-0.75$, $-0.416\ \mathrm{MeV}$ ($0$).
   - `BSk26`: `0.083` $-2.32\ \mathrm{keV/nuc}$ (**loses to `SO=True` dripping slab $-2.48\ \mathrm{keV/nuc}$ by $0.16\ \mathrm{keV/nuc}$!**), $-0.548\ \mathrm{MeV}$ ($0$); `0.084`: $-1.53$ (vs $-1.25$, margin **$0.28\ \mathrm{keV/nuc}$**), $-0.332\ \mathrm{MeV}$ ($0$); `0.085`: re-bound below uniform at $-0.65\ \mathrm{keV/nuc}$ and below barrier at $-0.096\ \mathrm{MeV}$ ($0$).
   - `SLy4`: `0.079` $-1.34\ \mathrm{keV/nuc}$ (vs `SO=True` slab $-1.31$, degenerate within **$0.03\ \mathrm{keV/nuc}$**!), $-0.206\ \mathrm{MeV}$ ($0$); `0.080`: $-0.30\ \mathrm{keV/nuc}$ (**loses to `SO=True` dripping slab $-0.40\ \mathrm{keV/nuc}$ by $0.10\ \mathrm{keV/nuc}$**, and $\mu_p-U_{\rm cav}=+0.230\ \mathrm{MeV}$!).
   Thus restoring mean-field spin-orbit keeps `BSk24`/`BSk26` `tube` cavities sub-barrier, yet the `tube`-vs-`slab` margins remain only $0.03\text{–}0.28\ \mathrm{keV/nucleon}$—and both `BSk26 0.083` and `SLy4 0.080` actually reverse in favor of dripping slabs—confirming that drip near $\bar{n}_{\rm cc}$ is undetermined at present accuracy.

### 4.5 Comparison with Shchechilin et al. (`2309.01591`, `2404.04020`)

Our baseline ETF+Bloch result for `BSk24` and `BSk26` differs in wording from `2309.01591` (Sec. III.2, stating pasta appears only beyond proton drip for `BSk24` and `BSk26` and placing bucatini and Swiss cheese in that regime) and `2404.04020` (Sec. III, finding unbound protons for all considered `BSk24` shapes beyond $\sim 0.078\ \mathrm{fm}^{-3}$). Direct checks (`data/revision_checks.json`) identify three specific causes, plus remaining unresolved differences:

1. **Cell-border vs cavity-center criterion for inverted phases (primary cause for bucatini and Swiss cheese):** `2309.01591` (Sec. III.2) and `2404.04020` (Sec. I) define protons as unbound when the last occupied single-particle energy exceeds the proton potential **at the border of the WS cell**, $\epsilon_{F,p} > U_p(\xi = R)$, and drop SI shell corrections whenever that holds. In `bucatini` and `Swiss cheese`, $\xi = R$ lies inside the **dense connected nuclear liquid** (potential minimum), whereas the dilute neutron cavity is at $\xi = 0$. Evaluated on our own winning `cosws` `tube` and `bubble` cells (`cell_border_vs_cavity`), $\mu_p - U_p(\xi=R) = +5.62\text{ to }+6.95\ \mathrm{MeV}$ (`BSk24`), $+6.39\text{ to }+7.92\ \mathrm{MeV}$ (`BSk26`), $+5.62\text{ to }+6.50\ \mathrm{MeV}$ (`SLy4`), and $+7.16\text{ to }+8.00\ \mathrm{MeV}$ (`RATP`)—so protons are **always** unbound across the cell border (explaining why `2309.01591` explicitly drops SI corrections for bucatini and Swiss cheese), even while remaining below the **dilute cavity center** barrier $\mu_p - U_p(\xi=0) = -1.00\text{ to }-0.10\ \mathrm{MeV}$ (`BSk24`, `BSk26`, `SLy4`). Consistent with this, Fig. 4 of `2404.04020` shows vanishing $n_p(r=0)$ in `BSk24` bucatini and Swiss cheese at $0.074\ \mathrm{fm}^{-3}$.
2. **Normal-phase drip onset (`spheres` and `lasagna`) without spin-orbit:** `2404.04020` solves single-cell HF **without spin-orbit** (and with $M_p^* \to M_p$ compensation) and finds `BSk24` `lasagna` remains bound at $0.078\ \mathrm{fm}^{-3}$ and crosses drip just above $0.078\ \mathrm{fm}^{-3}$. Our `BSk24` `SO=False` SC-HF `slab` matches this closely: bound at $0.078$ ($\mu_p-U_R=-0.177\ \mathrm{MeV}$) and above-barrier at $0.079\ \mathrm{fm}^{-3}$ ($+0.450\ \mathrm{MeV}$, $n_p^{\rm ab}=2\times 10^{-5}$), with self-consistent spin-orbit shifting onset upward to $0.079\text{–}0.080\ \mathrm{fm}^{-3}$ (`0.079` $-0.115$, `0.080` $+0.481\ \mathrm{MeV}$).
3. **Role of `StrD` profile and direct proton Strutinsky shell corrections (`e_SI`):** In `2309.01591`, `StrD` penalizes `lasagna` by $3\text{–}5\ \mathrm{keV/nucleon}$ (eliminating lasagna for `BSk24`), while negative proton SI shell corrections stabilize `spheres` down to $-6\ \mathrm{keV/nucleon}$ until spheres reach proton drip ($\bar{n}_{\rm sp}^{\rm SI}=0.076$ for `BSk24`, $0.079$ for `BSk26`, Table 2), where SI is dropped and inverted phases immediately win. Testing `StrD` spheres in our code (`strd_sphere_drip_check`) gives classical/WS-Dirichlet drip onset right at $0.076\text{–}0.077$ for `BSk24` (`0.076`: gap $-0.07$, `WS_D` $-0.851$; `0.077`: gap $+0.37$, `WS_D` $+0.546\ \mathrm{MeV}$) and $0.078\text{–}0.080$ for `BSk26` (`WS_D` $+0.369/+0.387$, gap $+0.69$ at $0.080$), closely tracking `2309.01591` Table 2. Direct evaluation of the proton Strutinsky integral $e_{\rm SI} = E_p^{\rm SI}/A$ (Eq. 10 of `2309.01591`, `data/revision_checks.json` `strutinsky_si`) on our `cosws` profiles further shows: (i) for slabs, $e_{\rm SI} = +1.40, +0.84, +0.47\ \mathrm{keV/nucleon}$ for `BSk24` (`0.074, 0.076, 0.078`) and $+1.24, +0.72, +0.42\ \mathrm{keV/nucleon}$ for `BSk26` (`0.078, 0.080, 0.082`)—matching `2404.04020`'s $1.4\ \mathrm{keV/nucleon}$ scale and exceeding our $0.03\text{–}0.48\ \mathrm{keV/nucleon}$ `slab`-vs-`tube` margins; and (ii) for spheres near drip, single-cell Neumann vs Dirichlet boundary conditions split $e_{\rm SI}$ wildly (`BSk24 0.076`: $[-2.53, +3.65]$, `0.078`: $[-5.99, +6.75]$; `BSk26 0.080`: $[-3.11, +8.44]\ \mathrm{keV/nucleon}$), illustrating the strong sensitivity of single-cell ETFSI shell corrections to boundary conditions once proton bands broaden near drip.
4. **Remaining unresolved differences:** Our 2nd-order ETF omits 4th-order gradient terms, proton SI shell corrections, the proton finite-size term ($t_{0,p} = -4.8\ \mathrm{MeV}$ used in `2309.01591`), and exact published `BSk24`/`BSk26` $W_0$ values, while `2309.01591`/`2404.04020` omit Bloch band structure, self-consistency, and spin-orbit in the proton Schrödinger equation. Because neither framework simultaneously includes all these ingredients in 2D/3D, whether dilute-cavity drip occurs near $\bar{n}_{\rm cc}$ for `BSk24` and `BSk26` remains unresolved and any no-drip baseline finding is tentative.

### 4.6 Consistent Coulomb Slater Exchange Sensitivity (ETF)

Adding proton Slater exchange consistently to **both** the ETF slab and uniform reference (`data/supplements.json`) lowers $\Delta e_u$ by $0.26\text{–}1.47\ \mathrm{keV/nucleon}$ and shifts the classical drip gap by $-0.34$ to $+0.22\ \mathrm{MeV}$ (`BSk24 0.076`: $-1.743 \to -1.521$, `0.078`: $-0.468 \to -0.762$, `0.080`: $+0.079 \to +0.123$; `SLy4 0.076`: $-0.667 \to -0.739$, `0.078`: $+0.170 \to -0.063$, `0.080`: $+1.299 \to +0.957\ \mathrm{MeV}$), leaving qualitative conclusions unchanged.

---

## 5. Per-Observable Convergence Tables (One Size Beyond Relied On)

- **ETF GL quadrature (`BSk24 slab n=0.074`, relied on `n_pts=140`, beyond `220, 320`):** `e = 8.180458802` identical across `40..320`; `e_c = 0.010924984` identical; `gap = -1.904617 (40) -> -1.904620 (80) -> -1.904621 (140, 220, 320)`.
- **1D slab plane waves (`BSk24 n=0.074`, relied on `M=18`, beyond `20, 28, 36, 48`):** `mup-UR = -2.038363`, `npR = 0.000017`, `ab = 0.000000`, `npc/np = 0.00039`, `bw = 0.044768` identical to all printed digits for `M = 12..48`.
- **1D slab $k_z$ / `n_sub` mesh (`M=20`, relied on `(16, 2/4)`, beyond `(24,4), (32,4), (48,4), (32,8)`):** identical to all printed digits.
- **1D SC-HF+Bloch (`BSk24 n=0.074`, relied on `M=18, Nz=96, Nkz=16`, beyond `(20,128,20), (28,160,28)`):** `e = 8.181470 -> 8.181471 -> 8.181471` ($\Delta = +1\ \mathrm{eV}$), `mup-UR = -2.06910 -> -2.06904 -> -2.06911` ($\Delta = -0.00007\ \mathrm{MeV}$), `npR = 0.00002`, `ab = 0.00000`, `npc = 0.0005`.
- **2D hex rod $G_{\rm cut}$ (`BSk24 n=0.072`, relied on `2.2, Ng=44`, beyond `2.6, 3.0`):**

| $G_{\rm cut}$ ($N_{\rm grid}$, $n_G$) | $\mu_p-U_s$ [MeV] | $n_p^{\rm dil}$ | $n_p^{\rm ab}$ | $n_{p,\perp}^c/\bar{n}_p$ | $W$ [MeV] |
|---|---:|---:|---:|---:|---:|
| 1.6 (36, 121) | $-2.04310$ | 0.000064 | 0.000000 | 0.0022 | 0.1099 |
| 1.9 (40, 163) | $-2.02746$ | 0.000064 | 0.000000 | 0.0022 | 0.1099 |
| **2.2 (44, 235)** | **$-2.01192$** | **0.000063** | **0.000000** | **0.0022** | **0.1099** |
| 2.6 (48, 313) | $-1.99576$ | 0.000063 | 0.000000 | 0.0022 | 0.1099 |
| 3.0 (56, 433) | $-1.96361$ | 0.000063 | 0.000000 | 0.0022 | 0.1099 |

- **2D hex rod $k$-mesh (`G_cut=2.2`, relied on `(6,14)`, beyond `(8,18), (10,22)`):** $\mu_p-U_s = -1.28092 (4,10) \to -2.01192 (6,14) \to -2.24931 (8,18) \to -1.95855 (10,22)$, $n_p^{\rm dil} = 0.000065 \to 0.000063 \to 0.000065 \to 0.000068$, $n_p^{\rm ab}=0$.
- **2D hex SC-HF `tube` (`BSk24 n=0.080`, `SO=False`, relied on `1.8/32/4`, beyond `2.0/36/5`):** `1.8/32/4 (nG=151)` $\Delta e_u = -0.605\ \mathrm{keV}$, $\mu_p-U_{\rm cav} = -0.6250\ \mathrm{MeV}$, $n_p^{\rm cav}=9.33\times 10^{-5}$, $n_p^{\rm ab}=0$ $\to$ `2.0/36/5 (nG=187)` $\Delta e_u = -0.774\ \mathrm{keV}$, $\mu_p-U_{\rm cav} = -0.6217\ \mathrm{MeV}$ ($\Delta=+0.0033\ \mathrm{MeV}$), $n_p^{\rm cav}=9.01\times 10^{-5}$, $n_p^{\rm ab}=0$.
- **Spherical WS radial (`BSk24 n=0.070`, relied on `(160,10)`, beyond `(320,12), (480,14)`):** $\mu_p-U_{{\rm dil},N} = -2.40684 \to -2.40598 \to -2.40576 \to -2.40572$ ($\Delta_{160\to 480} = +0.00026\ \mathrm{MeV}$), $W = 0.08822$.
- **3D BCC (`BSk24 sphere n=0.070`, relied on `1.45, Ng=20, Nk=3`, beyond `1.65` and `Nk=4`):** `1.45 (Nk=3)` $-1.6249\ \mathrm{MeV}$ $\to$ `1.65 (Nk=3)` $-1.6612$ ($\Delta=-0.0363\ \mathrm{MeV}$); `1.45 (Nk=4)` $-1.6323$ ($\Delta=-0.0074\ \mathrm{MeV}$).
- **Frozen-ETF inverted phases (`data/fine_transitions.json`):**
  - `BSk24 tube n=0.080`: `1.9/40/6/14` ($-0.8551$) $\to$ **`2.2/44/6/16`** ($-0.8999, 5.61\times 10^{-5}$) $\to$ `2.6/48/8/18` ($-0.9122, 6.02\times 10^{-5}$); $n_p^{\rm ab}=0$.
  - `BSk24 bubble n=0.082`: `1.30/18/3` ($-0.5284$) $\to$ **`1.45/20/3`** ($-0.5519, 1.590\times 10^{-4}$) $\to$ `1.65/22/3` ($-0.5285, 1.591\times 10^{-4}$) $\to$ `1.45/20/4` ($-0.3750, 1.332\times 10^{-4}$) $\to$ `1.45/20/5` (`data/revision_checks.json`: $-0.5290, 1.420\times 10^{-4}, W=0.6361$); $n_p^{\rm ab}=0$ throughout.

---

## 6. Caveats and Open Questions

1. **Sub-keV pasta phase competition and 4th-order ETF / SI corrections:** For `BSk24`, `BSk26`, and `SLy4`, inverted phases beat dripping slabs by only $0.02\text{–}0.70\ \mathrm{keV/nucleon}$, smaller than 4th-order ETF differential shifts (up to $2.7\ \mathrm{keV/nucleon}$), profile differences ($0.5\text{–}2.0\ \mathrm{keV/nucleon}$), and omitted proton shell/Strutinsky corrections ($\sim 1.4\ \mathrm{keV/nucleon}$ in lasagna, up to $-6\ \mathrm{keV/nucleon}$ in spheres, $+38\ \mathrm{keV/nucleon}$ in spaghetti).
2. **2D/3D self-consistent spin-orbit and 3D self-consistent bubbles:** Full self-consistent HF+Bloch with spin-orbit is implemented in 1D slabs, and full 2D hexagonal SC-HF+Bloch (`SO=False`) is implemented for `tube` phases, while 2D/3D self-consistent spin-orbit and 3D self-consistent `bubble`/`sphere` HFB+Bloch remain open.
3. **Microscopic pairing and BZ discretization:** Constant-$\Delta_p$ BCS gives only an upper bound (algebraic continuum tail); state-dependent HFB pairing, finer 3D BCC $k$-meshes, and consistent Coulomb exchange inside the full Bloch suite remain open.
4. **Model scope:** Only seven nonrelativistic Skyrme functionals at $T=0, B=0$ with periodic single-shape lattices are evaluated. Chiral-EFT pasta functionals (extending `2512.19593`), Gogny/covariant RMF models, exact published `BSk24/26` $W_0$ and finite-size proton parameters, and non-periodic frustrated morphologies (waffle/gyroid) remain open.

## Reproduction

Run sequentially on 1 CPU core (`<=3 GB RAM`):
```bash
bash reproduce.sh
```
This runs `skyrme.py`, `run_stage1_etf.py`, `run_stage2_bloch.py`, `run_inverted_phases.py`, `run_supplements.py`, `run_convergence.py`, `run_fine_transitions.py`, and `run_revision_checks.py`, producing `data/{stage1_etf,stage2_bloch,inverted_phases,supplements,convergence,fine_transitions,revision_checks}.json` (~1.3 MB total).
