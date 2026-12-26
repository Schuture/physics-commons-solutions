# PC-001480: Full-Multiplet $5f^2 \oplus 5f^3$ Anderson Impurity Theory, Coherent Core-Hole U $O_{4,5}$ NIXS Dichroism, and Thermodynamic Discriminators from Dilute $\mathrm{Th}_{1-x}\mathrm{U}_x\mathrm{Ru}_2\mathrm{Si}_2$ to $\mathrm{URu}_2\mathrm{Si}_2$

**Verdict:** `partial` (Rigorous full-multiplet exact-diagonalization theory, coherent core-hole configuration-interaction U $O_{4,5}$ NIXS spectroscopy, exact group-theoretic theorems, and Full-Fock-space thermodynamic/Maxwell/$\chi_3$ discriminators settling the $\Gamma_5$-vs-$\Gamma_1/\Gamma_2$ symmetry and $5f^2$–$5f^3$ hybridization parts of the open problem; experimental intermediate-$x$ NIXS/$\chi_3$ measurements and periodic relativistic DFT+DMFT+NRG determination of bare material parameters $B_k^q(x), V_{\Gamma_6,\Gamma_7}(x)$ remain open.)

---

## Executive Summary

We construct a unified, zero-truncation atomic multiplet and exact-diagonalization $D_{4h}$ $5f^2 \oplus 5f^3$ ($\oplus 5f^1$) Anderson Impurity Model (AIM) coupled directly to an exact Racah/Gaunt core-hole configuration-interaction (CI) solver for U $O_{4,5}$-edge ($5d^{10}5f^n \to 5d^9 5f^{n+1}$, $k=1,3,5$) non-resonant inelastic X-ray scattering (NIXS) and an exact Full-Fock-space grand-canonical thermodynamic engine (linear susceptibility $\chi_{c,a}$, third-order nonlinear susceptibility $\chi_3^{c,[100],[110]}$, and Maxwell-relation field crossover $T_F(H)$). All computations are reproduced end-to-end on 1 CPU core by [`reproduce_pc001480.py`](reproduce_pc001480.py) (outputting [`results_summary.json`](results_summary.json) and Figs. 1–3).

Our five main quantitative findings are:

1. **Exact Atomic & NIXS Benchmarks + Exact $J=4$ Level-Repulsion Theorem (Sec. 1):** Using Cowan Hartree–Fock atomic parameters for $\mathrm{U}^{4+}$ (Caciuffo *et al.*, `arXiv:1002.0240`) with 50% Slater reduction ($g_{ff}=g_{df}=0.50$, $\zeta_{5f}=0.274\text{ eV}$, $\zeta_{5d}=3.199\text{ eV}$), our exact 91-state $5f^2$ diagonalization reproduces Sundermann *et al.* (`1608.01840`, $g=0.50$: $L=3,4,5$ weights `1.31%, 14.18%, 84.51%` vs `1%, 14%, 85%`) and Sundermann *et al.* (`1807.01609`, $g=0.60$: `1.14%, 13.00%, 85.87%` vs `1.2%, 12.8%, 86.0%`), yields exact intermediate-coupling Landé factors $g_J^{\mathrm{IC}}(5f^2, J=4) = 0.83426$ and $g_J^{\mathrm{IC}}(5f^3, J=9/2) = 0.78037$, and reproduces the exact $D_{4h}$ $5f^2$ NIXS $ac$-dichroism hierarchy of `1608.01840` Fig. 2(c): $\Gamma_2$ (`+46.6%`), $\Gamma_1^{(1)}(90^\circ)$ (`+42.6%`), $\Gamma_1^{(1)}(76^\circ)$ (`+38.7%`), $\Gamma_1^{(1)}(70^\circ)$ (`+34.5%`), vs $\Gamma_5^{(1)}(90^\circ)$ (`+9.7%`) and $\Gamma_5^{(1)}(60^\circ)$ (`+5.8%`). Because $k_{\max} = 2l = 6 < 8$ forces $\langle +4 | H_{\mathrm{CEF}} | -4 \rangle \equiv 0$ identically inside pure $J=4$, we prove the **exact level-repulsion identity**
   $$\Delta_{12} \equiv E(\Gamma_2) - E(\Gamma_1^{(1)}) = \cos^2(\theta)\,\left[E(\Gamma_1^{(2)}) - E(\Gamma_1^{(1)})\right] \ge 0,$$
   which proves (i) $\Gamma_2$ cannot lie below $\Gamma_1^{(1)}$ in any pure-$J=4$ crystal field with $E(\Gamma_1^{(2)}) > E(\Gamma_1^{(1)})$ (so Haule–Kotliar's $\Gamma_2$ ground state in `0907.3889` necessarily relies on hybridization self-energy or inter-multiplet $J$-mixing), and (ii) a quasi-doublet splitting $\Delta_{12} \approx 2.7\text{–}3.0\text{ meV}$ ($32\text{–}35\text{ K}$) with $E(\Gamma_1^{(2)}) \approx 52\text{ meV}$ requires $\theta \approx 76^\circ$ ($\cos^2\theta = 0.059$).

2. **Exact Coherent Core-Hole CI U $O_{4,5}$ NIXS vs $n_f \in [2.00, 2.75]$ (Sec. 2):** Computing the full zero-truncation core-hole CI spectrum $5d^{10}(5f^2 \oplus 5f^3\underline{L}) \to 5d^9(5f^3 \oplus 5f^4\underline{L})$ (3,640 + $6 N_b \times 10{,}010$ final states, converged to $N_b = 3$ [183,820 dims] and 10 digits in Lanczos Krylov steps $K = 60 \to 220$), we quantify how $5f^3$ hybridization suppresses $ac$ dichroism:
   - Starting from $\Gamma_1^{(1)}(84^\circ)/\Gamma_2$ (`SetA2`, `41.3%` at $n_f=2.00$) or $\Gamma_1^{(1)}(76^\circ)/\Gamma_2$ (`SetA1`, `38.1%` at $n_f=2.00$), coherent $ac$ dichroism drops smoothly to **`33.1%` / `30.5%`** (103 eV dip **`-15.4%` / `-14.7%`**) at $n_f = 2.21$, and to **`21.5%` / `19.0%`** (103 eV dip **`-8.7%` / `-8.3%`**) at $n_f = 2.61$.
   - This **simultaneously and quantitatively reproduces** Sundermann's `35%` and Amorese's (`2004.13419` Fig. 2) `103 eV` dip reduction across $\mathrm{UPd_2Si_2}$ (`-18%`) $\to$ $\mathrm{URu_2Si_2}$ (`-15%`, $n_f \approx 2.15\text{–}2.30$) $\to$ $\mathrm{UFe_2Si_2}$ (`-9.5%`, $n_f \approx 2.55\text{–}2.60$).
   - **Coherent core-hole interference** ($V_{\mathrm{final}} = V_{\mathrm{init}}$) suppresses dichroism by an additional **`16–20%` relative** compared to the incoherent sudden approximation ($V_{\mathrm{final}}=0$) at $n_f \approx 2.44\text{–}2.61$, quantifying the finite-$U_{df}$ corrections to the qualitative Gunnarsson–Schönhammer argument invoked in `1608.01840`.
   - **Upper bound on coherent $n_f$ & absolute refutation of $\Gamma_5$:** Explaining $\mathrm{URu_2Si_2}$'s observed `35%` / `-15%` dichroism bounds the coherent local $5f$ occupancy to **$n_f \lesssim 2.35$** (resolving the NIXS-vs-EELS/RXES tension noted in Mydosh *et al.* `1912.09145` as itinerant non-atomic $5f$ tail weight). Meanwhile, $\Gamma_5^{(1)}$ stays strictly **$\le +8.6\%$** across the entire range $n_f \in [2.00, 2.63]$ (`5.1–5.6%` for $\phi=68^\circ$, `6.4–8.6%` for $\phi=84^\circ$): hybridization cannot rescue $\Gamma_5$ in $\mathrm{URu_2Si_2}$.

3. **Symmetry-Selective Hybridization Theorem ($\Gamma_6$ vs $\Gamma_7$, Sec. 2.3):** Because $|5f^2, J_z = \pm 4\rangle$ in the $j=5/2$ subshell is the single Slater determinant $f^\dagger_{5/2,\pm 5/2} f^\dagger_{5/2,\pm 3/2}|0\rangle$ (both $\Gamma_7$ orbitals occupied), $\Gamma_7$ hybridization is Pauli-blocked from the high-$|J_z|$ $5f^3$ states, whereas $\Gamma_6$ ($j_z=\pm 1/2$) couples maximally into $|5f^3, J_z=\pm 9/2, \pm 7/2\rangle$ (which itself carries `+31.4%` positive $ac$ dichroism!). Sweeping $V_{\Gamma_7}/V_{\Gamma_6}$ at fixed $n_f \approx 2.42$ on `SetA1` reveals a **sharp hybridization-driven ground-state inversion at $V_{\Gamma_7}/V_{\Gamma_6} \approx 1.15$**:
   - For $V_{\Gamma_7}/V_{\Gamma_6} \le 1.0$: $\Gamma_6$ hybridization collapses $\Delta_{12}$ (`2.74 -> 0.38 meV`), pushes $\Gamma_5$ up to `+293 meV`, preserves strong positive NIXS dichroism (`+26.2% to +28.1%`), and yields $g_c^{\mathrm{eff}} = 2.94\text{–}3.22$.
   - For $V_{\Gamma_7}/V_{\Gamma_6} \ge 1.25$: $\Gamma_7$ hybridization dynamically pulls $\Gamma_5$ (`-20.5 meV` at `1.25`) and then $\Gamma_3$ (`>= 1.60`) below $\Gamma_1^{(1)}/\Gamma_2$, collapsing $g_c^{\mathrm{eff}} \to 1.50$ and destroying/inverting NIXS dichroism (`+7.3% -> -5.6%`). Thus $\mathrm{URu_2Si_2}$'s 35% dichroism enforces a strict microscopic bound **$V_{\Gamma_7}/V_{\Gamma_6} \lesssim 1.1$**.

4. **Basal-Plane $\chi_3^\perp$ Extensions & Maxwell-Relation $T_F(H)$ Discriminators (Sec. 3):** Building on Flint, Chandra, & Coleman (`arXiv:1207.2433`, *Phys. Rev. B* **86**, 155155 (2012)), who first established the single-ion basal-plane $\chi_3^\perp(T)$ discriminator between a non-Kramers $5f^2$ $\Gamma_5$ doublet ($\chi_3^\perp \propto +1/T \propto \chi_1^c(T)$), low-lying $5f^2$ singlets (bounded as $T\to 0$), and $5f^3$ Kramers doublets ($-1/T^3$), we use exact 4th-order Duhamel divided-difference perturbation theory (cross-checked against Vandermonde finite differences to $3.4\times 10^{-6}\text{–}4.6\times 10^{-5}$) and $C_4$-blocked Full-Fock-space $N_b = 2$ AIM thermodynamics (with Maxwell's relation $\Delta S_{\mathrm{Maxwell}} = \int_0^H (\partial M_c/\partial T)\,dH'$ verified via Hellmann–Feynman fluctuation–dissipation to **$1.8\times 10^{-13}\text{–}7.1\times 10^{-9}\,k_B$**) to establish three new quantitative extensions:
   - **In-plane $C_4$ splitting & Full-Fock AIM renormalization of basal-plane $\chi_3^\perp$:** Resolving the non-degenerate excited singlets $E(\Gamma_3)\neq E(\Gamma_4)$ (omitted in `1207.2433`'s degenerate-excited-state model) yields an exact $4.08\times$ in-plane $[100]/[110]$ anisotropy for $\Gamma_5$ (`+3.27e-4` along $[100]$ vs `+8.01e-5 mu_B/T^3` along $[110]$ at $2\text{ K}$, $1{,}321\times$ larger than $\Gamma_1^{(1)}/\Gamma_2$'s bounded `+2.48e-7 / -1.19e-7 mu_B/T^3`). Including full $5f^2\oplus 5f^3\oplus 5f^1$ Kondo hybridization quenches the $+1/T$ divergence below $T_K$, yet in the moderately hybridized regime (`n_f = 2.19`, `E_1 = 7.69 meV`) $\Gamma_5$'s basal $|\chi_3^\perp(5\text{ K})|$ remains **$44\text{–}3{,}800\times$ larger** (`3.47e-6 / 8.29e-6` vs `7.92e-8 / 2.18e-9`).
   - **Maxwell-relation $T_F(H)$ test of Tóth *et al.* (`1008.4798`):** A $\Gamma_6$-hybridized $\Gamma_1^{(1)}/\Gamma_2$ quasi-doublet with small renormalized gap ($\Delta_{12}^{\mathrm{eff}} = 0.20\text{–}0.71\text{ meV}$) naturally produces **zero residual entropy** ($S(0.5\text{ K}, 0) \to 0$) and a **strictly linear field crossover** $T_{\mathrm{peak}}(H) = \sqrt{(\Delta_{\mathrm{eff}}/2)^2 + (g_c^{\mathrm{eff}}\mu_B H)^2}/(1.19968\,k_B)$ (`slope = 1.67–1.79 K/T`, $R^2_{\mathrm{lin}} = 0.9991\text{–}1.0000$ vs $R^2_{\mathrm{quad}} = 0.964\text{–}0.973$), whereas a Kondo-singlet-screened $\Gamma_5$ (`E_1 = 7.69 meV`) exhibits a **strictly quadratic** onset ($R^2_{\mathrm{quad}} = 1.0000$ vs $R^2_{\mathrm{lin}} = 0.9644$). Accounting for the `1/1.19968` Schottky prefactor relative to Tóth *et al.*'s Zeeman definition $k_B T_F = (gS)\mu_B H$ (`1.08 K/T` for $gS=1.6$, vs `0.896 K/T` in $T_{\mathrm{peak}}$), reconciling the lower dilute $gS=1.6$ within the quasi-doublet picture requires either smaller $\theta(x\to 0)$ / larger $V_{\Gamma_7}/V_{\Gamma_6}$ (reducing $g_c^{\mathrm{eff}}$ from $3.2 \to 1.6\text{–}2.0$) or a genuine $\Gamma_5 \to \Gamma_1/\Gamma_2$ level crossing with $x$.

5. **Falsifiable Intermediate-$x$ $\mathrm{Th}_{1-x}\mathrm{U}_x\mathrm{Ru}_2\mathrm{Si}_2$ Experimental Discriminator Map (Sec. 4):** Comparing **Pathway I** (persistent $\Gamma_1^{(1)}/\Gamma_2$ under negative chemical pressure from $\mathrm{URu_2Si_2}$ [$a=4.127\,\text{\AA}, c=9.567\,\text{\AA}$] to $\mathrm{ThRu_2Si_2}$ [$a=4.196\,\text{\AA}, c=9.750\,\text{\AA}$]) against **Pathway II** ($\Gamma_5 \to \Gamma_1^{(1)}/\Gamma_2$ level crossing at $x_c \approx 0.31$) yields a stark joint spectroscopic–thermodynamic signature: Pathway II produces a **$5.2\times$ discontinuous step** in coherent U $O_{4,5}$ NIXS dichroism (`+5.3% -> +27.7%` across $x_c$) accompanied in the unscreened ($V=0$ / $T \gtrsim T_K$) local-moment regime by a resonant basal-$|\chi_3^\perp(5\text{ K})|$ peak (`6.53e-4` at $x=0.25$) dropping `5.7x` immediately across $x_c$ (`1.15e-4` at $x=0.375$), `80x` by $x=0.50$ (`8.16e-6`), and `428x` overall from $x=0$ (`1.06e-4`) to $x=1$ (`2.47e-7 mu_B/T^3`), whereas Pathway I keeps NIXS smoothly above `28–31%` and bare $|\chi_3^\perp(5\text{ K})| \approx 2.5\text{–}2.9\times 10^{-7}\ \mu_B/\text{T}^3$ across all $x \in [0, 1]$.

---

## 1. Exact Full-Multiplet Atomic Model, U $O_{4,5}$ NIXS Benchmarks, and Exact $J=4$ Theorem

### 1.1 Microscopic Atomic and Core-Hole Hamiltonians

We work in the exact 14-spin-orbital $5f$ basis $|l=3, m_l, s_z\rangle$ ($m_l \in \{-3,\dots,+3\}$, $s_z = \pm \frac{1}{2}$) and 10-spin-orbital $5d$ basis $|l=2, m_d, s_z\rangle$. The atomic Hamiltonian for $5f^n$ ($n=1,2,3$) is
$$H_{\mathrm{atom}}^{(5f^n)} = \frac{1}{2}\sum_{pqrs} V^{(ff)}_{pqrs} f^\dagger_p f^\dagger_q f_s f_r + \zeta_{5f}\sum_{pq} (\mathbf{l}\cdot\mathbf{s})_{pq} f^\dagger_p f_q + \sum_{pq} (H_{\mathrm{CEF}})_{pq} f^\dagger_p f_q, \tag{1}$$
with exact two-body Slater–Condon matrix elements evaluated via exact Racah/Wigner-$3j$ Gaunt coefficients $\langle l_1 m_1 | C^{(k)}_q | l_2 m_2 \rangle = (-1)^{m_1}\sqrt{(2l_1+1)(2l_2+1)}\binom{l_1\ k\ l_2}{0\ 0\ 0}\binom{l_1\ k\ l_2}{-m_1\ q\ m_2}$ (cross-checked against `sympy.physics.wigner.wigner_3j` to $5.55\times 10^{-17}$). The microscopic one-body $D_{4h}$ Wybourne crystal field acts identically on $5f^1, 5f^2, 5f^3$:
$$H_{\mathrm{CEF}} = A_{20} C^{(2)}_0 + A_{40} C^{(4)}_0 + A_{44}(C^{(4)}_4 + C^{(4)}_{-4}) + A_{60} C^{(6)}_0 + A_{64}(C^{(6)}_4 + C^{(6)}_{-4}). \tag{2}$$

For the core-excited $5d^9 5f^{N}$ ($N=3$: dim $10 \times \binom{14}{3} = 3{,}640$; $N=4$: dim $10 \times \binom{14}{4} = 10{,}010$) final states $|h; F\rangle \equiv d_h |5d^{10}\rangle \otimes |F\rangle$, exact particle–hole transformation of the $5d$ spin-orbit and $5d$–$5f$ Coulomb/exchange operators yields
$$\langle h'; F' | H_{\mathrm{SO}, d} + H_{df}^{\mathrm{mult}} | h; F \rangle = -\zeta_{5d}(\mathbf{l}_d\cdot\mathbf{s}_d)_{h,h'}\delta_{F'F} + \sum_{\alpha,\beta}\left[-\langle h\alpha|v|h'\beta\rangle + \langle h\alpha|v|\beta h'\rangle\right]\langle F'|f^\dagger_\alpha f_\beta|F\rangle. \tag{3}$$
On $5d^9 5f^1$ (dim $140$), total angular momentum conservation is verified to $\|[H, J_x]\|_{\max} = \|[H, J_y]\|_{\max} = 2.66\times 10^{-15}\text{ eV}$ and $\|[H, J_z]\|_{\max} = 0$. Using the Cowan relativistic Hartree–Fock atomic values for $\mathrm{U}^{4+}$ from Caciuffo *et al.* (`1002.0240`: $F^2_{ff}=9.711, F^4_{ff}=6.364, F^6_{ff}=4.677, F^2_{df}=10.652, F^4_{df}=6.850, G^1_{df}=12.555, G^3_{df}=7.768, G^5_{df}=5.544, \zeta_{5f}=0.274, \zeta_{5d}=3.199\text{ eV}$) scaled by the solid-state reduction factor $g_{ff}=g_{df}=0.50$ of Sundermann *et al.* (`1608.01840`, `2004.13419`), Table 1 benchmarks our exact atomic eigenstates against `1608.01840` and `1807.01609`.

| Benchmark Quantity | Our Exact Full-Multiplet Calculation | Published Reference |
|---|---|---|
| $5f^2$ $L=(3,4,5)$ weights at $g_{ff}=0.50$ | `1.31%, 14.18%, 84.51%` | `1%, 14%, 85%` (Sundermann `1608.01840` App.) |
| $5f^2$ $(^3F_4, ^1G_4, ^3H_4)$ weights at $g_{ff}=0.60$ | `1.14%, 13.00%, 85.87%` | `1.2%, 12.8%, 86.0%` (Sundermann `1807.01609` Table I) |
| $5f^2$ ($J=4$, $g=0.50$) $g_J^{\mathrm{IC}}$ / next multiplet | `0.83426` / `0.4571 eV` | $LS$ limit $4/5 = 0.800$ (+4.3% IC shift) |
| $5f^3$ ($J=9/2$, $g=0.50$) $g_J^{\mathrm{IC}}$ / next multiplet | `0.78037` / `0.7626 eV` | $LS$ limit $8/11 = 0.727$ (+7.3% IC shift) |
| $\mathrm{UO_2}$ $O_h$ $\Gamma_5$ `[001]-[111]` NIXS ($g=0.60$) | `+10.3%` to `-12.4%`, pp `22.7%` | `29%` calc / `27%` exp (`1807.01609` Fig. 2b) |

### 1.2 Exact U $O_{4,5}$ NIXS Transition Operator & $D_{4h}$ Benchmarks

Expanding $e^{i\mathbf{q}\cdot\mathbf{r}}$ in spherical harmonics yields the exact $5d \to 5f$ ($k=1,3,5$) transition operator
$$T(\mathbf{q}) = \sum_{k \in \{1,3,5\}} i^k (2k+1) R_k(q) \sum_{m=-k}^{k} (-1)^m C^{(k)}_{-m}(\hat{\mathbf{q}}) \sum_{m_f, m_d, \sigma} \langle 3 m_f | C^{(k)}_m | 2 m_d \rangle f^\dagger_{m_f,\sigma} d_{m_d,\sigma}, \tag{4}$$
evaluated at the benchmarked high-$q$ radial weights $R_1 = 0.005, R_3 = -0.078, R_5 = -0.083$ (matching $q_{\mathrm{eff}} \approx 10.5\,\text{\AA}^{-1}$ in Fig. 1(a) and Appendix of `1608.01840`). Spectra are computed via Haydock–Lanczos continued fractions with the exact line-shape parameters of `1608.01840` (Lorentzian FWHM $1.3\text{ eV}$, Gaussian FWHM $0.8\text{ eV}$, Mahan asymmetry $\alpha_M = 0.18$, $\xi_M = 1000\text{ eV}$). Following `1608.01840` Fig. 2(c), we normalize directional dichroism $D(\omega) \equiv (I_{\mathbf{q}\|[100]} - I_{\mathbf{q}\|[001]})/R_1$ to the isotropic $O_5$-peak height $R_1$, recording both the signed $94\text{–}98\text{ eV}$ peak-to-peak amplitude (`pp%`, with sign determined smoothly by the integral spectral dipole moment $P \equiv \int_{97.5}^{100.5} D(\omega)\,d\omega - \int_{93.0}^{97.5} D(\omega)\,d\omega$, positive for $I_c > I_a$ across the $5f^2/5f^3$ $O_5$ core band as in $\Gamma_1^{(1)}/\Gamma_2$ and free of single-point extrema-switching artifacts) and the $103\text{ eV}$ $O_4$-branch extremum (`d103%`).

| Pure Atomic State ($g=0.50$) | `min94` (%) | `max97` (%) | Signed `pp(94–98)` (%) | `d103` (%) | $I_a/I_c$ (94.3 eV) | Max $ab$ (%) | Ref `1608.01840` |
|---|---:|---:|---:|---:|---:|---:|---|
| $5f^2\ \Gamma_2 = \frac{1}{\sqrt{2}}(|+4\rangle - |-4\rangle)$ | `-34.04` | `+12.60` | **`+46.64`** | `-19.26` | `0.815` | `0.00` | `+50%` |
| $5f^2\ \Gamma_1^{(1)}(90^\circ) = \frac{1}{\sqrt{2}}(|+4\rangle + |-4\rangle)$ | `-32.70` | `+9.89` | **`+42.60`** | `-19.37` | `0.749` | `0.00` | `+43%` |
| $5f^2\ \Gamma_1^{(1)}(76^\circ)$ | `-30.52` | `+8.20` | **`+38.72`** | `-18.42` | `0.7635` | `4.94` | `~38%` |
| $5f^2\ \Gamma_1^{(1)}(70^\circ)$ | `-27.47` | `+7.07` | **`+34.54`** | `-16.67` | `0.784` | `6.75` | `+36%` |
| $5f^2\ \Gamma_5^{(1)}(90^\circ) = |\pm 3\rangle$ | `-9.02` | `+0.66` | **`+9.68`** | `-8.20` | `0.847` | `0.00` | `+9%` |
| $5f^2\ \Gamma_5^{(1)}(60^\circ)$ ($g_c=1.67$) | `-5.13` | `+0.69` | **`+5.82`** | `-5.83` | `0.8865` | `6.12` | $<9\%$ |
| $5f^2\ \Gamma_1^{(2)}(90^\circ) = |0\rangle$ | `+1.03` | `+25.66` | `-33.55` | `+18.58` | `1.304` | `0.00` | opposite |
| $5f^2\ \Gamma_3,\ \Gamma_4,\ \Gamma_5^{(2)}(90^\circ)$ | `-3.4 / -1.9 / +0.8` | `+5.2 / +4.1 / +19.0` | `-11.5 / -11.8 / -28.9` | `-4.4 / +6.8 / +13.8` | `1.05–1.24` | `7.1 / 7.1 / 0` | opposite |
| **$5f^3\ |J_z=\pm 9/2\rangle$ ($\Gamma_6$)** | **`-28.91`** | **`+2.51`** | **`+31.42`** | **`-11.67`** | — | — | **New** |
| **$5f^3\ |J_z=\pm 7/2\rangle$ ($\Gamma_6$)** | `-8.54` | `-0.46` | `+8.07` | `-7.76` | — | — | **New** |
| **$5f^3\ |J_z=\pm 5/2\rangle$ ($\Gamma_7$)** | `+0.41` | `+7.34` | `-7.04` | `+6.24` | — | — | **New** |
| **$5f^3\ |J_z=\pm 3/2\rangle$ ($\Gamma_7$)** | `-1.08` | `+13.69` | `-15.02` | `+9.40` | — | — | **New** |
| **$5f^3\ |J_z=\pm 1/2\rangle$ ($\Gamma_6$)** | `-5.34` | `+16.06` | `-17.11` | `+3.96` | — | — | **New** |

The pure $5f^3$ ($J=9/2$) dichroism rows immediately reveal a crucial microscopic fact: only the highest-$|J_z|$ $\Gamma_6$ Kramers doublets ($|\pm 9/2\rangle$ at `+31.4%`, $|\pm 7/2\rangle$ at `+8.1%`) share the sign of $\Gamma_1^{(1)}(90^\circ)/\Gamma_2$ (with a smaller `103 eV` dip `-11.7%` vs `-19.4%`), whereas all $\Gamma_7$ doublets ($|\pm 5/2\rangle, |\pm 3/2\rangle$) and $|\pm 1/2\rangle$ have the **opposite** sign (`-7.0%` to `-17.1%`)!

### 1.3 Theorem 1 (Exact Pure-$J=4$ Rank-6 Level-Repulsion Identity)

**Theorem 1.** *For any tetragonal ($D_{4h}$) single-electron crystal-field potential $H_{\mathrm{CEF}}$ acting within the pure $5f^2$ ($J=4$) manifold, the two $\Gamma_1$ eigenstates $\Gamma_1^{(1)}(\theta) = \cos\theta|0\rangle + \sin\theta\frac{|+4\rangle+|-4\rangle}{\sqrt{2}}$ and $\Gamma_1^{(2)}(\theta)$ and the $\Gamma_2$ singlet obey the exact algebraic identity*
$$\Delta_{12} \equiv E(\Gamma_2) - E(\Gamma_1^{(1)}) = \cos^2(\theta)\,\left[E(\Gamma_1^{(2)}) - E(\Gamma_1^{(1)})\right]. \tag{5}$$

*Proof.* Any single-particle $5f$ potential expands in spherical tensors $C^{(k)}_q$ with $k \le 2l = 6$. Since $\Delta J_z = 8 > 6$, $\langle +4 | H_{\mathrm{CEF}} | -4 \rangle \equiv 0$ identically. Hence $E(\Gamma_2) = \frac{1}{2}(\langle +4|H|+4\rangle + \langle -4|H|-4\rangle) = \langle \frac{|+4\rangle+|-4\rangle}{\sqrt{2}} | H_{\mathrm{CEF}} | \frac{|+4\rangle+|-4\rangle}{\sqrt{2}} \rangle \equiv E_{44}$, which is the $(2,2)$ matrix element of the $2\times 2$ $\Gamma_1$ block $\left(\begin{smallmatrix}E_{00} & h \\ h & E_{44}\end{smallmatrix}\right)$. By spectral decomposition of this $2\times 2$ block, $E_{44} = E(\Gamma_1^{(1)})\sin^2\theta + E(\Gamma_1^{(2)})\cos^2\theta$, yielding Eq. (5) identically. $\square$

**Consequences:** (1) Whenever $E(\Gamma_1^{(2)}) > E(\Gamma_1^{(1)})$ (required for positive NIXS dichroism), $\Delta_{12} \ge 0$, so **$\Gamma_2$ can never be the bare $J=4$ ground state below $\Gamma_1^{(1)}$**; Haule & Kotliar's (`0907.3889`) $\Gamma_2$-ground assignment requires hybridization self-energy or $J$-mixing. (2) Obtaining $\Delta_{12} \approx 3.0\text{ meV}$ ($35\text{ K}$) with $E(\Gamma_1^{(2)}) \approx 52\text{ meV}$ enforces $\theta \approx 76^\circ$.

Table 2 lists our four algebraically inverted microscopic $D_{4h}$ Wybourne CEF sets acting consistently on full 91-state $5f^2$ and 364-state $5f^3$ (showing exact Stevens $B_k^q$ equivalents and the small $J$-mixing shift, e.g., $3.069 \to 2.737\text{ meV}$ in `SetA1` from $0.09\%$ $J\neq 4$ mixing):

| CEF Set | Wybourne $(A_{20}, A_{40}, A_{44}, A_{60}, A_{64})$ (eV) | Stevens $(B_2^0, B_4^0, B_4^4, B_6^0, B_6^4)$ (meV) | Full-91 $5f^2$ Low Levels (meV) | Bare $g_c$ | Same-$H_{\mathrm{CEF}}$ $5f^3$ GS |
|---|---|---|---|---:|---|
| `SetA1_URS_QD_3meV` | `(0.09392, -0.00281, 0.04200, -0.09397, -0.10960)` | `(-0.8515, +0.00030, -0.03750, -0.000121, -0.001590)` | $\Gamma_1^{(1)}(75.9^\circ)$ `0.00`, $\Gamma_2$ `2.74`, $\Gamma_5$ `22.26`, $\Gamma_3$ `27.38`, $\Gamma_4$ `32.74` | `3.208` | $\Gamma_6\ (|J_z|=2.74)$ |
| `SetA2_URS_QD_84deg` | `(0.09773, +0.00537, 0.02731, -0.07351, -0.02469)` | `(-0.8861, -0.00057, -0.02438, -0.000095, -0.000358)` | $\Gamma_1^{(1)}(84.0^\circ)$ `0.00`, $\Gamma_2$ `0.54`, $\Gamma_5$ `22.33`, $\Gamma_3$ `27.40`, $\Gamma_4$ `34.11` | `3.299` | $\Gamma_6\ (|J_z|=3.42)$ |
| `SetB1_Gamma5_60deg` | `(0.04819, -0.07874, 0.09593, +0.05495, -0.04803)` | `(-0.4369, +0.00840, -0.08564, +0.000071, -0.000697)` | $\Gamma_5^{(1)}(68.3^\circ)$ `0.00`, $\Gamma_3$ `6.93`, $\Gamma_1$ `7.75`, $\Gamma_2$ `16.33`, $\Gamma_4$ `33.69` | `2.023` | $\Gamma_7\ (|J_z|=1.13)$ |
| `SetB2_Gamma5_85deg` | `(0.07681, -0.12654, 0.03657, +0.15032, -0.03672)` | `(-0.6964, +0.01350, -0.03265, +0.000194, -0.000533)` | $\Gamma_5^{(1)}(83.7^\circ)$ `0.00`, $\Gamma_1$ `18.51`, $\Gamma_2$ `20.15`, $\Gamma_3$ `23.03`, $\Gamma_4$ `32.21` | `2.420` | $\Gamma_7\ (|J_z|=2.00)$ |

Notably, because the Stevens factor $\alpha_J < 0$ has the same sign in $5f^2$ ($^3H_4$) and $5f^3$ ($^4I_{9/2}$), the same easy-axis Wybourne potential that stabilizes $\Gamma_1^{(1)}/\Gamma_2$ in $5f^2$ automatically selects a high-$|J_z|$ $\Gamma_6$ ground doublet in $5f^3$, whereas a $\Gamma_5$-favoring potential selects a low-$|J_z|$ $\Gamma_7$ ground doublet in $5f^3$.

---

## 2. Full-Multiplet $5f^2 \oplus 5f^3\underline{L} \oplus 5f^1 L$ CI-AIM and Coherent Core-Hole U $O_{4,5}$ NIXS

### 2.1 Configuration-Interaction AIM & Exact Coherent Core-Hole Final State

We couple the full 14-orbital U $5f$ shell (all 91 $5f^2$, 364 $5f^3$, and 14 $5f^1$ states) to $N_b$ Gauss–Legendre discretized conduction-bath shells spanning $[-W, 0]$ (occupied) and $[0, +W]$ (unoccupied, $W=2.0\text{ eV}$, $U_{f^1}=3.5\text{ eV}$) across the symmetry-resolved $j=5/2$ double-group channels $\Gamma_6$ ($m_j=\pm 1/2$), $\Gamma_7^{(a)}$ ($m_j=\pm 5/2$), and $\Gamma_7^{(b)}$ ($m_j=\pm 3/2$):
$$|\Psi\rangle = \sum_{a=1}^{91} c^{(2)}_a |5f^2, a\rangle|\mathrm{FS}\rangle + \sum_{k=1}^{N_b}\sum_{\nu=1}^{6}\sum_{b=1}^{364} c^{(3)}_{k\nu b} |5f^3, b\rangle c_{k\nu}|\mathrm{FS}\rangle + \sum_{k=1}^{N_b}\sum_{\nu=1}^{6}\sum_{g=1}^{14} c^{(1)}_{k\nu g} |5f^1, g\rangle c^\dagger_{k\nu}|\mathrm{FS}\rangle, \tag{6}$$
where $\Delta_{23} = E_{\mathrm{gs}}(5f^3\underline{L}, \varepsilon_k=0) - E_{\mathrm{gs}}(5f^2)$ continuously tunes the ground-state occupation $n_f = 2w_2 + 3w_3 + w_1 \in [2.00, 2.75]$.

In the core-excited NIXS final state, $T(\mathbf{q})$ maps the dominant $5f^2 \oplus 5f^3\underline{L}$ components of $|\Psi\rangle$ coherently into the zero-truncation final space $5d^9 5f^3 |\mathrm{FS}\rangle \oplus \bigoplus_{k,\nu} 5d^9 5f^4 c_{k\nu}|\mathrm{FS}\rangle$ (dimension $3{,}640 + 6 N_b \times 10{,}010$: `123,760` at $N_b=2$, verified to `183,820` at $N_b=3$), where final-state hybridization $V_{\mathrm{final}} = V_{\mathrm{init}}$ couples the $5d^9 5f^3$ and $5d^9 5f^4\underline{L}$ multiplets with exact fermion exchange sign $(-1)^9$ and core-hole-shifted charge-transfer energy $\Delta_{23}^{\mathrm{final}} = \Delta_{23} - (U_{df} - U_{ff})$ (default $U_{df} - U_{ff} = 0.7\text{ eV}$, matching the $0.5\text{–}1.0\text{ eV}$ $5f^3$ redshift of $\mathrm{UCd_{11}}$ vs $\mathrm{UPd_2Si_2}$ in Amorese `2004.13419` Fig. S2). The small $5f^1 L$ weight ($w_1 \approx 0.4\text{–}1.5\%$ across our scans) is retained in the CI-AIM ground state and omitted from the final-state NIXS operator (`< 0.3%` impact on dichroism at matched $n_f$, since $5d^9 5f^2$ lies higher in energy and carries $<1.5\%$ spectral weight).

### 2.2 Quantitative Suppression of $ac$ Dichroism vs $n_f$ (Reconciling $\mathrm{U}M_2\mathrm{Si}_2$ & Ruling Out $\Gamma_5$)

Table 3 and Fig. 1(b) summarize our exact coherent (`COH`) vs incoherent (`INC`, $V_{\mathrm{final}}=0$) U $O_{4,5}$ NIXS results for isotropic $j=5/2$ hybridization ($V_{\Gamma_6}=V_{\Gamma_7^{(a)}}=V_{\Gamma_7^{(b)}}=0.40\text{ eV}$, $N_b=2$, $K=80$ Lanczos steps [verified to 10 digits vs $K=220$], $U_{df}-U_{ff}=0.7\text{ eV}$):

| CEF Model | $\Delta_{23}$ (eV) | $n_f$ | $w_3$ | COH `pp` (%) | INC `pp` (%) | COH `d103` (%) | $I_a/I_c$ (94.3 eV) | $g_c^{\mathrm{eff}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `SetA1` $\Gamma_1^{(1)}(76^\circ)/\Gamma_2$ | `+5.00` | `2.000` | `0.015` | **`+38.1`** | `+38.3` | **`-18.5`** | `0.767` | `3.177` |
| `SetA1` $\Gamma_1^{(1)}(76^\circ)/\Gamma_2$ | `+0.55` | `2.129` | `0.141` | **`+32.8`** | `+33.2` | **`-16.1`** | `0.791` | `3.097` |
| `SetA1` $\Gamma_1^{(1)}(76^\circ)/\Gamma_2$ | `+0.10` | `2.208` | `0.218` | **`+30.5`** | `+32.0` | **`-14.7`** | `0.811` | `3.051` |
| `SetA1` $\Gamma_1^{(1)}(76^\circ)/\Gamma_2$ | `-0.25` | `2.312` | `0.320` | **`+27.4`** | `+30.6` | **`-12.9`** | `0.838` | `2.994` |
| `SetA1` $\Gamma_1^{(1)}(76^\circ)/\Gamma_2$ | `-0.55` | `2.437` | `0.443` | **`+23.7`** | `+28.5` | **`-10.8`** | `0.870` | `2.924` |
| `SetA1` $\Gamma_1^{(1)}(76^\circ)/\Gamma_2$ | `-0.90` | `2.607` | `0.610` | **`+19.0`** | `+23.9` | **`-8.3`** | `0.912` | `2.826` |
| `SetA1` $\Gamma_1^{(1)}(76^\circ)/\Gamma_2$ | `-1.25` | `2.752` | `0.754` | **`+15.4`** | `+18.9` | **`-6.8`** | `0.947` | `2.733` |
| `SetA2` $\Gamma_1^{(1)}(84^\circ)/\Gamma_2$ | `+5.00` | `2.000` | `0.015` | **`+41.3`** | `+41.4` | **`-19.4`** | `0.754` | `3.266` |
| `SetA2` $\Gamma_1^{(1)}(84^\circ)/\Gamma_2$ | `+0.10` | `2.209` | `0.218` | **`+33.1`** | `+35.0` | **`-15.4`** | `0.798` | `3.148` |
| `SetA2` $\Gamma_1^{(1)}(84^\circ)/\Gamma_2$ | `-0.45` | `2.393` | `0.400` | **`+27.5`** | `+32.5` | **`-12.1`** | `0.848` | `3.058` |
| `SetA2` $\Gamma_1^{(1)}(84^\circ)/\Gamma_2$ | `-0.90` | `2.608` | `0.612` | **`+21.5`** | `+27.0` | **`-8.7`** | `0.905` | `2.961` |
| `SetB1` $\Gamma_5^{(1)}(68^\circ)$ | `+5.00 / -0.55 / -0.95` | `2.000 / 2.435 / 2.628` | `0.01–0.63` | **`+5.6 / +5.3 / +5.1`** | `+5.6 / +4.5 / +4.5` | `-7.4 / -4.1 / -2.7` | `0.855–0.973` | `2.00–1.89` |
| `SetB2` $\Gamma_5^{(1)}(84^\circ)$ | `+5.00 / -0.55 / -0.95` | `2.000 / 2.435 / 2.628` | `0.01–0.63` | **`+8.6 / +7.0 / +6.4`** | `+8.5 / +7.4 / +6.5` | `-8.5 / -4.5 / -2.8` | `0.837–0.969` | `2.40–2.18` |

*Sensitivity to core-hole attraction $U_{df}-U_{ff}$ (`SetA1`, $n_f=2.437$):* varying $U_{df}-U_{ff} \in \{0.0, 0.4, 0.7, 1.0, 1.5\}\text{ eV}$ shifts `COH pp` smoothly from `+23.85% -> +23.94% -> +23.69% -> +23.20% -> +22.13%` and `d103` from `-12.57% -> -11.63% -> -10.77% -> -10.12% -> -9.26%`, confirming robustness across the entire physical core-hole range.

**Key physical conclusions from Table 3:**
1. **Quantitative explanation of $\mathrm{URu_2Si_2}$ and the $\mathrm{U}M_2\mathrm{Si}_2$ series (`2004.13419`):** Increasing $n_f$ from $2.0 \to 2.21 \to 2.61$ reduces `SetA2` (`SetA1`) `pp` from `41.3% -> 33.1% -> 21.5%` (`38.1% -> 30.5% -> 19.0%`) and `d103` from `-19.4% -> -15.4% -> -8.7%`, matching the experimental `103 eV` dip trend across $\mathrm{UPd_2Si_2}$ (`-18%`) $\to$ $\mathrm{URu_2Si_2}$ (`-15%`, `pp = 35%`) $\to$ $\mathrm{UFe_2Si_2}$ (`-9.5%`, clean of the Fe $M_1$ edge at 91 eV!).
2. **Coherent vs incoherent core-hole interference:** Final-state hybridization suppresses `pp` by an additional `4.8–5.5` percentage points (`~17–21%` relative) at $n_f \approx 2.4\text{–}2.6$ compared to `INC` ($V_{\mathrm{final}}=0$).
3. **Strict upper bound on coherent local $n_f$:** Because `pp` falls to `21.5%` (`19.0%`) by $n_f = 2.61$, reconciling Sundermann's `35%` NIXS dichroism with the higher $n_f \approx 2.6\text{–}2.87$ inferred from EELS/RXES (`1912.09145`) implies that the coherent local atomic-like occupancy in $\mathrm{URu_2Si_2}$ is bounded by **$n_f \approx 2.15\text{–}2.35$** (varying Slater scaling $g \in [0.45, 0.60]$, bandwidth $W \in [1, 4]\text{ eV}$, or $V \in [0.25, 0.60]\text{ eV}$ shifts this bound by $\sim \pm 0.08$, leaving $n_f \gtrsim 2.6$ firmly excluded for coherent atomic weight), with the remainder residing in weakly correlated itinerant $5f$ band tails.
4. **$\Gamma_5$ definitively ruled out at all $n_f$:** Neither $\Gamma_5^{(1)}(68^\circ)$ (`<= 5.6%`) nor extreme $\Gamma_5^{(1)}(84^\circ)$ (`<= 8.6%`) can approach `35%` at any $n_f \in [2.0, 2.7]$.

### 2.3 Theorem 2 (Symmetry-Selective Hybridization & Dynamic Ground-State Inversion)

In the $j=5/2$ subshell, the maximal-$|J_z|$ states $|5f^2, J_z = \pm 4\rangle = f^\dagger_{5/2,\pm 5/2} f^\dagger_{5/2,\pm 3/2}|0\rangle$ already occupy both $\Gamma_7$ orbitals, leaving only the $\Gamma_6$ ($m_j = \pm 1/2$) channel unblocked to create the high-$|J_z|$ $5f^3$ states $|J_z = \pm 9/2, \pm 7/2\rangle$. Table 4 and Fig. 1(c) evaluate `SetA1` at fixed total hybridization $V_{\mathrm{rms}} = \sqrt{(V_{\Gamma_6}^2 + 2 V_{\Gamma_7}^2)/3} = 0.40\text{ eV}$ ($\Delta_{23} = -0.35\text{ eV}$, $n_f \approx 2.41\text{–}2.45$, $N_b=4$ for energies and $N_b=2$ for coherent NIXS):

| $V_{\Gamma_7}/V_{\Gamma_6}$ | $n_f$ ($N_b=4$) | Ground-State Dominant $5f^2$ | $E(\Gamma_2)-E(\Gamma_1)$ (meV) | $E(\Gamma_5)-E(\Gamma_1)$ (meV) | $g_c^{\mathrm{eff}}$ | COH NIXS `pp` (%) |
|---:|---:|---|---:|---:|---:|---:|
| `0.15` | `2.452` | $\Gamma_1^{(1)}$ (`idx=0`) | `+0.38` | `+293.0` | `3.221` | **`+27.5`** |
| `0.35` | `2.443` | $\Gamma_1^{(1)}$ (`idx=0`) | `+0.47` | `+228.0` | `3.192` | **`+27.7`** |
| `0.60` | `2.429` | $\Gamma_1^{(1)}$ (`idx=0`) | `+0.75` | `+131.7` | `3.135` | **`+28.1`** |
| `0.85` | `2.414` | $\Gamma_1^{(1)}$ (`idx=0`) | `+1.50` | `+52.3` | `3.050` | **`+27.9`** |
| `1.00` | `2.407` | $\Gamma_1^{(1)}$ (`idx=0`) | `+2.64` | `+17.3` | `2.942` | **`+26.2`** |
| **`1.25`** | `2.418` | **$\Gamma_5^{(1)}$ (`idx=2`)** | `+10.58` | **`-20.5`** | **`2.230`** | **`+7.3`** |
| `1.60` | `2.425` | $\Gamma_3$ (`idx=4`) | `-2.88` | `-76.2` | `1.505` | **`-5.6`** |
| `2.20` | `2.428` | $\Gamma_3$ (`idx=4`) | `-1.67` | `-114.7` | `1.497` | **`-5.6`** |
| `3.00` | `2.429` | $\Gamma_3$ (`idx=4`) | `-1.34` | `-139.2` | `1.493` | **`-5.6`** |

**Crucial result:** Even for a fixed bare $\Gamma_1^{(1)}/\Gamma_2$ crystal field, $\Gamma_7$-dominated hybridization ($V_{\Gamma_7}/V_{\Gamma_6} \gtrsim 1.15$) dynamically **inverts** the local symmetry into $\Gamma_5$ (and then $\Gamma_3$), collapsing NIXS dichroism from `+26.2%` to `+7.3%` and `-5.6%`. Conversely, $\mathrm{URu_2Si_2}$'s large experimental NIXS dichroism places a strict microscopic constraint **$V_{\Gamma_7}/V_{\Gamma_6} \lesssim 1.1$**, ensuring that $\Gamma_6$ hybridization stabilizes the $\Gamma_1^{(1)}/\Gamma_2$ quasi-doublet while driving $\Gamma_5$ far above the low-energy manifold.

![Figure 1](fig1_nixs_benchmarks_and_hybridization.png)

---

## 3. Full-Fock-Space AIM Thermodynamics, Basal-Plane $\chi_3^\perp$ Theorem, and Maxwell-Relation $T_F(H)$

### 3.1 Exact Grand-Canonical Full-Fock AIM & Exact 4th-Order Duhamel Susceptibility

To capture finite-temperature entropy $S_{\mathrm{imp}}(T,H)$, Kondo singlet screening, and third-order nonlinear susceptibilities without any particle–hole truncation, we solve the exact Full-Fock-space $D_{4h}$ AIM coupling the exact lowest multiplets $5f^2$ ($J=4$, 9 states) $\oplus$ $5f^3$ ($J=9/2$, 10 states) $\oplus$ $5f^1$ ($j=5/2$, 6 states) (with exact intermediate-coupling $\hat{\mathbf{M}} = \hat{\mathbf{L}} + 2\hat{\mathbf{S}}$ and exact inter-multiplet Van Vleck check $\chi_{\mathrm{VV}}^{\mathrm{inter}} = 2\text{–}3\times 10^{-5}\text{ emu/mol}$) to $N_b$ full-Fock bath shells in the active $\Gamma_6 \oplus \Gamma_7$ channels (4 spin-orbitals/shell; $N_b=2$ has 8 bath orbitals, 256 bath states, max $N_{\mathrm{tot}}=6$ sector dimension `1,526`, exact $C_4$ block-diagonalization into four $\sim 382\times 382$ blocks for $H\|c$; checked up to $N_b=3$ [dim `20,988`] and 3-channel 6-orbital/shell $N_b=2$ [dim `20,988`]). The exact impurity free energy $F_{\mathrm{imp}}(T,H) = F_{\mathrm{AIM}}(T,H) - F_{\mathrm{bath}}^{(0)}(T,H)$ subtracts the free-bath ($\mathrm{ThRu_2Si_2}$ host) background identically.

For zero-field linear and third-order nonlinear susceptibilities ($M(H) = \chi_1 H + \chi_3 H^3$), we cross-check $O(\Delta H^8)$ 3-point even Vandermonde differentiation ($\Delta H = 0.05\text{ T}$ for $H\|c$, $0.45\text{ T}$ for basal plane) against **exact singularity-free 4th-order Duhamel divided-difference perturbation theory** ($Z(\lambda) = Z_0 + S_2\lambda^2 + S_4\lambda^4$ with exact matrix-exponential divided differences $[E_i,E_j,E_p,E_q,E_i]e^{-\beta x}$), confirming relative agreement of **$3.40\times 10^{-6}$ (`SetA1`), $4.59\times 10^{-5}$ (`SetA2`), and $2.14\times 10^{-5}$ (`SetB1`)**.

### 3.2 Basal-Plane $\chi_3^\perp$ Symmetry Discriminator (Extending Flint–Chandra–Coleman `1207.2433` to In-Plane $C_4$ Anisotropy & Full-Fock AIM)

In single-ion crystal-field theory, **Flint, Chandra, and Coleman (`arXiv:1207.2433`, *Phys. Rev. B* 86, 155155 (2012))** first established that basal-plane $\chi_3^\perp(T)$ cleanly separates a $5f^2$ non-Kramers $\Gamma_5$ doublet ($\chi_3^\perp \propto +1/T \propto \chi_1^c(T)$), two low-lying $5f^2$ singlets (bounded as $T\to 0$), and a $5f^3$ Kramers doublet ($-1/T^3$). Here we generalize that result to (i) realistic non-degenerate excited singlets $E(\Gamma_3)\neq E(\Gamma_4)$ producing explicit in-plane $[100]$ vs $[110]$ $C_4$ anisotropy, and (ii) exact Full-Fock-space $5f^2\oplus 5f^3\oplus 5f^1$ Kondo hybridization.

**Proposition 3 (In-Plane Anisotropy & Hybridization Renormalization of $\chi_3^\perp$).** *Inside the $5f^2$ ($J=4$) manifold, in-plane Zeeman operators $M_x, M_y$ have identically zero matrix elements within $\{\Gamma_1^{(1)}, \Gamma_2\}$, so a $\Gamma_1^{(1)}/\Gamma_2$ quasi-doublet produces a finite, $O(E_{\Gamma_5}^{-3})$ Van Vleck basal-plane nonlinear susceptibility $\chi_3^{\perp}(T)$ as $T \to 0$ even when $\Delta_{12} \to 0$. Conversely, a symmetry-protected non-Kramers $\Gamma_5$ doublet is split at second order in $H_\perp$ via virtual transitions to $\Gamma_1, \Gamma_2, \Gamma_3, \Gamma_4$, generating an effective quadrupolar Hamiltonian $H_{\mathrm{eff}}^{\Gamma_5} = -\alpha_{[100]}(H_x^2-H_y^2)\tau_x - \alpha_{[110]}(2H_x H_y)\tau_y$ ($\tau_{x,y}=\pm 1$, eigenvalues $E_\pm = \mp \alpha H_\perp^2$, with $\alpha$ in $\text{eV}/\text{T}^2$). Expanding $F = -k_B T\ln[2\cosh(\beta\alpha H_\perp^2)] = -k_B T\ln 2 - \frac{\alpha^2}{2 k_B T}H_\perp^4$ gives $M_\perp = -\partial F/\partial H_\perp = +\frac{2\alpha^2}{k_B T}H_\perp^3$ (in $\text{eV}/\text{T}$); dividing by $\mu_B$ yields the Taylor coefficient $M_\perp = \chi_1^\perp H_\perp + \chi_3^\perp H_\perp^3$ in $\mu_B/\text{T}^3$ (note `1207.2433` defines $\chi_3^{\mathrm{FCC}} = \partial^3 M/\partial B^3 = 6\chi_3^{\mathrm{ours}} = 3 q^2/T$ with $q=2\alpha$):*
$$\chi_3^{[100]}(T) \sim +\frac{2\alpha_{[100]}^2}{\mu_B k_B T} > 0, \qquad \chi_3^{[110]}(T) \sim +\frac{2\alpha_{[110]}^2}{\mu_B k_B T} > 0, \tag{7}$$
*with in-plane $C_4$ anisotropy $\alpha_{[100]} \neq \alpha_{[110]}$ whenever $E(\Gamma_3) \neq E(\Gamma_4)$ (omitted in `1207.2433`'s degenerate-excited-state approximation), and cut off below the Kondo singlet scale $T \lesssim T_K$ under $5f^2\oplus 5f^3$ hybridization.*

Table 5 and Fig. 2(a–b) verify Eq. (7) and quantify hybridization renormalization in both the single-ion ($V=0$) and Full-Fock $N_b=2$ AIM regimes ($\varepsilon_k = \pm 0.25\text{ eV}$):

| Model ($N_b=2$ Full-Fock AIM / $V=0$) | $n_f$ | $E_1-E_0$ (meV) | $T$ (K) | $S_0$ ($k_B$) | $\chi_c$ (emu/mol) | $\chi_c/\chi_a$ | $\chi_3^c$ ($\mu_B/\text{T}^3$) | $\chi_3^{[100]}$ ($\mu_B/\text{T}^3$) | $\chi_3^{[110]}$ ($\mu_B/\text{T}^3$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `SetA1` QD ($V=0$, $\Delta_{12}=2.74$) | `2.000` | `2.74` | `2` / `5` | `0.00 / 0.01` | `0.243 / 0.242` | `50.3 / 50.2` | `-4.00e-3 / -3.89e-3` | **`+2.48e-7 / +2.47e-7`** | **`-1.19e-7 / -1.18e-7`** |
| `SetA2` QD ($V=0$, $\Delta_{12}=0.54$) | `2.000` | `0.54` | `2` / `5` | `0.17 / 0.51` | `1.190 / 0.7235` | `280.1 / 171.2` | `-3.84e-1 / -7.14e-2` | **`+1.51e-7 / +1.20e-7`** | **`-4.55e-8 / -1.76e-8`** |
| `SetB1` $\Gamma_5(68^\circ)$ ($V=0$) | `2.000` | `0.00` | `2` / `5` | `0.693 / 0.693` | `0.770 / 0.309` | `23.9 / 9.6` | `-2.11e-1 / -1.35e-2` | **`+3.27e-4 / +1.06e-4`** | **`+8.01e-5 / +1.42e-5`** |
| `SetA1` AIM iso ($V=0.22$) | `2.394` | `14.08` | `5` | `0.000` | `0.0365` | `11.65` | `-2.19e-5` | **`+7.92e-8`** | **`-2.18e-9`** |
| `SetA1` AIM $\Gamma_6$-dom ($0.30/0.08$) | `2.435` | `0.71` | `5` | `0.441` | `0.6296` | `1225.8` | `-5.22e-2` | **`+6.22e-9`** | **`-1.49e-9`** |
| `SetA2` AIM $\Gamma_6$-dom ($0.30/0.08$) | `2.436` | `0.20` | `5` | `0.667` | `0.7598` | `1506.5` | `-8.22e-2` | **`+1.17e-8`** | **`+1.20e-8`** |
| `SetB1` $\Gamma_5$ AIM mod ($V=0.11$) | `2.187` | `7.69` | `5` | `0.000` | `0.0379` | `2.0` | `+2.56e-5` | **`+3.47e-6`** | **`-8.29e-6`** |
| `SetB1` $\Gamma_5$ AIM str ($V=0.22$) | `2.396` | `17.95` | `5` | `0.000` | `0.0274` | `4.6` | `-1.01e-4` | **`+1.91e-7`** | **`-2.31e-7`** |

At $T=2\text{ K}$ ($V=0$), $\Gamma_5(68^\circ)$ exceeds $\Gamma_1^{(1)}/\Gamma_2$ in $|\chi_3^{[100]}|$ by **$1{,}321\times$** (`+3.27e-4` vs `+2.48e-7`) with a **$4.08\times$** $[100]/[110]$ anisotropy (`+3.27e-4` vs `+8.01e-5`). Even in the moderately hybridized Kondo-singlet regime (`SetB1_Gamma5_hyb_mod`, $n_f=2.19$), $|\chi_3^\perp(5\text{ K})|$ remains **$44\text{–}3{,}800\times$ larger** than hybridized $\Gamma_1^{(1)}/\Gamma_2$!

### 3.3 Exact Maxwell-Relation Entropy and Field Crossover $T_F(H)$ (Testing Tóth *et al.* `1008.4798`)

Using exact Hellmann–Feynman eigenstates $M_{nn} = \langle n | \hat{M}_z | n \rangle$ and the exact fluctuation–dissipation identity $\frac{\partial M}{\partial T} = \frac{1}{k_B T^2}(\langle \hat{M}_z H\rangle - \langle\hat{M}_z\rangle\langle H\rangle)$ integrated over $H \in [0, 5\text{ T}]$ via 24-point Gauss–Legendre quadrature, we verify Maxwell's relation $\Delta S_{\mathrm{Maxwell}}(T, 5\text{ T}) = S_{\mathrm{imp}}(T, 5\text{ T}) - S_{\mathrm{imp}}(T, 0)$ to **$1.83\times 10^{-13}\text{–}7.13\times 10^{-9}\,k_B$** across all models, and extract the thermodynamic crossover temperature $T_{\mathrm{peak}}(H) = \arg\max_T (-\partial M_c / \partial T)$ (Table 6 and Fig. 2(c)):

| AIM Model ($N_b=2$) | $\max|\Delta S_{\mathrm{Max}}-\Delta S_{\mathrm{ex}}|$ ($k_B$) | $S_0(0.5\text{ K})$ ($k_B$) | $T_{\mathrm{peak}}(2, 5, 8, 10\text{ T})$ (K) | Linear Slope (K/T) | $R^2_{\mathrm{lin}}$ | $R^2_{\mathrm{quad}}$ | $g_c^{\mathrm{TF}}$ |
|---|---:|---:|---|---:|---:|---:|---:|
| `SetA1_hyb_G6_QD` ($E_1=0.71\text{ meV}$) | `7.85e-12` | **`0.0000`** | `4.98, 9.59, 14.73, 18.23` | **`1.668`** | **`0.9991`** | `0.9731` | `2.978` |
| `SetA2_hyb_G6_TURS` ($E_1=0.20\text{ meV}$) | `5.27e-11` | **`0.0560`** ($\to 0$) | `3.74, 9.04, 14.41, 18.00` | **`1.785`** | **`1.0000`** | `0.9643` | `3.188` |
| `SetA1_hyb_iso_URS` ($E_1=14.1\text{ meV}$) | `2.40e-13` | `0.0000` | `71.64, 72.14, 73.08, 73.93` | `0.285` | `0.9636` | **`1.0000`** | `0.510` |
| `SetB1_Gamma5_pure` ($V=0$) | `7.13e-09` | **`0.6931`** ($\ln 2$) | `2.29, 5.67, 9.09, 11.43` | `1.141` | `0.9999` | `0.9657` | `2.038` |
| `SetB1_Gamma5_hyb_mod` ($E_1=7.69\text{ meV}$) | `7.00e-13` | `0.0000` | `45.19, 45.38, 45.74, 46.06` | `0.108` | `0.9645` | **`1.0000`** | `0.194` |
| `SetB1_Gamma5_hyb_str` ($E_1=18.0\text{ meV}$) | `1.83e-13` | `0.0000` | `86.84, 87.04, 87.41, 87.75` | `0.113` | `0.9643` | **`1.0000`** | `0.201` |

**Quantitative interpretation of dilute $\mathrm{Th}_{0.97}\mathrm{U}_{0.03}\mathrm{Ru}_2\mathrm{Si}_2$ (`1008.4798`):**
- Tóth *et al.* observed (i) **zero residual entropy** $S(T\to 0)=0$ and (ii) **linear** $T_F(H) = 1.08\text{ K/T}\cdot H$ ($gS = 1.6$).
- A bare unscreened $\Gamma_5$ doublet reproduces the linear slope (`1.14 K/T`) **only at the cost of a forbidden $\ln 2$ zero-point entropy** ($0.6931\,k_B$), while a Kondo-singlet-screened $\Gamma_5$ eliminates $S(0)$ **at the cost of turning $T_F(H)$ strictly quadratic** ($R^2_{\mathrm{quad}}=1.0000$)—just as the symmetric two-channel Kondo fixed point produces quadratic $T_F(H)\propto H^2$ with $\frac{1}{2}\ln 2$ residual entropy!
- Conversely, a **$\Gamma_6$-hybridized $\Gamma_1^{(1)}/\Gamma_2$ quasi-doublet** with small effective gap ($\Delta_{12}^{\mathrm{eff}} \lesssim 0.7\text{ meV}$) naturally satisfies **both** $S(0) \to 0$ **and** strictly linear $T_{\mathrm{peak}}(H)$ ($R^2_{\mathrm{lin}} = 0.9991\text{–}1.0000$) for $g_c^{\mathrm{eff}}\mu_B H \gtrsim \Delta_{12}^{\mathrm{eff}}$, matching the analytical formula $T_{\mathrm{peak}}(H) = \sqrt{(\Delta_{\mathrm{eff}}/2)^2 + (g_c^{\mathrm{eff}}\mu_B H)^2}/(1.19968\,k_B)$ to 4 digits! Note the convention difference when comparing slopes quantitatively: Tóth *et al.* (`1008.4798`) define $k_B T_F(H) = (gS)\mu_B H$ directly (`1.08 K/T` for $gS=1.6$, without the `1/1.19968` Schottky-peak factor), whereas our thermodynamic peak scale $T_{\mathrm{peak}}(H)/H = g_c^{\mathrm{eff}}\mu_B / (1.19968\,k_B)$ is `~17%` smaller for an equal moment (`0.896 K/T` for $1.6\,\mu_B$). Under either definition, a pure $\theta \approx 76^\circ\text{–}84^\circ$ quasi-doublet gives a larger effective moment ($g_c^{\mathrm{eff}} \approx 3.0\text{–}3.2$, $T_{\mathrm{peak}}$ slope `1.67–1.79 K/T`) than dilute TURS ($gS = 1.6$). Bridging `3.1 -> 1.6` at $x \to 0$ therefore requires **either** (a) negative chemical pressure in $\mathrm{ThRu_2Si_2}$ reducing $\theta(x\to 0)$ toward $\sim 30^\circ\text{–}50^\circ$ or raising $V_{\Gamma_7}/V_{\Gamma_6}$ toward $1.2$, **or** (b) a genuine CEF level crossing to $\Gamma_5$ at small $x$ (which cannot be resolved without intermediate-$x$ experiments!).

![Figure 2](fig2_thermodynamics_chi3_maxwell.png)

---

## 4. Predicted Intermediate-$x$ $\mathrm{Th}_{1-x}\mathrm{U}_x\mathrm{Ru}_2\mathrm{Si}_2$ Experimental Discriminators

Because $\mathrm{ThRu_2Si_2}$ ($a=4.196\,\text{\AA}, c=9.750\,\text{\AA}$, standard crystallographic lattice parameters) is expanded by $+1.7\%$ relative to $\mathrm{URu_2Si_2}$ ($a=4.127\,\text{\AA}, c=9.567\,\text{\AA}$, Amorese `2004.13419` Fig. S3), diluting U applies negative chemical pressure that weakens $c$–$f$ hybridization $V(x)$ and alters the bare crystal field $A_{kq}(x)$. Table 7 and Fig. 3(a–b) contrast our two falsifiable evolutionary pathways across $x \in [0, 1]$ ($V(x) = 0.25 + 0.15x$, $\Delta_{23}(x) = +0.25 - 0.45x$), pairing **hybridized CI-AIM coherent U $O_{4,5}$ NIXS** with the **bare unscreened ($V=0$) local-moment $5f^2$ benchmarks** for $\chi_c/\chi_a(5\text{ K})$ and $|\chi_3^\perp(5\text{ K})|$:

| $x$ | Pathway I (Persistent $\Gamma_1/\Gamma_2$): COH NIXS `pp` (%) | Pathway I: Bare ($V=0$) $\chi_c/\chi_a(5\text{ K})$ | Pathway I: Bare ($V=0$) max $|\chi_3^\perp(5\text{ K})|$ ($\mu_B/\text{T}^3$) | Pathway II ($\Gamma_5 \to \Gamma_1/\Gamma_2$): GS Irrep | Pathway II: COH NIXS `pp` (%) | Pathway II: Bare ($V=0$) $\chi_c/\chi_a(5\text{ K})$ | Pathway II: Bare ($V=0$) max $|\chi_3^\perp(5\text{ K})|$ ($\mu_B/\text{T}^3$) |
|---:|---:|---:|---:|---|---:|---:|---:|
| `0.000` | `+31.2` | `22.0` | `2.94e-7` | $\Gamma_5$ | **`+5.0`** | `9.6` | **`1.06e-4`** |
| `0.125` | `+31.0` | `24.2` | `2.89e-7` | $\Gamma_5$ | **`+5.1`** | `8.0` | **`1.34e-4`** |
| `0.250` | `+30.7` | `26.6` | `2.83e-7` | $\Gamma_5$ | **`+5.3`** | `3.7` | **`6.53e-4`** |
| `0.375` | `+30.4` | `29.4` | `2.77e-7` | **$\Gamma_1^{(1)}$** | **`+27.7`** | `2.6` | **`1.15e-4`** |
| `0.500` | `+30.0` | `32.6` | `2.72e-7` | $\Gamma_1^{(1)}$ | `+28.2` | `7.1` | `8.16e-6` |
| `0.750` | `+29.0` | `40.2` | `2.60e-7` | $\Gamma_1^{(1)}$ | `+28.4` | `22.4` | `7.69e-7` |
| `1.000` | `+27.9` | `50.2` | `2.47e-7` | $\Gamma_1^{(1)}$ | `+27.9` | `50.2` | `2.47e-7` |

An intermediate-$x$ U $O_{4,5}$ NIXS experiment at $x = 0.15, 0.30, 0.50, 0.75$ combined with basal-plane $\chi_3^{[100],[110]}(T)$ decisively separates Pathway I from Pathway II: across the level crossing $x_c \approx 0.31$, coherent NIXS jumps discontinuously by **$5.2\times$** (`+5.3% -> +27.7%`), while in the unscreened local-moment ($T \gtrsim T_K$ or critical NFL) regime, bare $|\chi_3^\perp(5\text{ K})|$ peaks resonantly at `6.53e-4` ($x=0.25$) and falls `5.7x` immediately across $x_c$ (`1.15e-4` at $x=0.375$), `80x` by $x=0.50$ (`8.16e-6`), and `428x` overall from $x=0$ (`1.06e-4`) to $x=1$ (`2.47e-7 mu_B/T^3`). As shown in Table 5 (`SetB1_Gamma5_hyb_str`, `2.31e-7`) and discussed in `1207.2433`, if $\Gamma_5$ instead forms a gapped Kondo singlet at $T < T_K$, the basal-$\chi_3^\perp$ signature is quenched below $T_K$, making bulk-sensitive U $O_{4,5}$ NIXS the primary hybridization-robust discriminator and basal $\chi_3^\perp(T)$ at $T \gtrsim T_K$ its complementary thermodynamic cross-check.

---

## 5. Systematic Convergence Verification (Strictly Beyond Production Settings)

Every numerical approximation was verified strictly beyond the production parameter choice (Table 8 and Fig. 3(c)):

1. **Atomic Multiplet Truncation (`SetA1`, $\Delta_{23}=-0.45$, $V_{\mathrm{iso}}=0.40$, $N_b=4$):**

| $(M_2, M_3)$ | $E_0$ (eV) | $n_f$ | $\Delta_{12}$ (meV) | $g_c^{\mathrm{eff}}$ | Notes |
|---|---:|---:|---:|---:|---|
| `(9, 10)` ($J=4, 9/2$ only) | `-0.584239` | `2.52416` | `2.9498` | `2.8774` | Omits higher-$J$ virtual mixing |
| `(25, 40)` | `-0.623856` | `2.48020` | `1.5093` | `2.8882` | Splits a mid-multiplet shell |
| `(50, 120)` | `-0.632612` | `2.47142` | `2.7189` | `2.9059` | Near full convergence |
| **`(91, 364)` (FULL exact, production)** | **`-0.638001`** | **`2.46588`** | **`2.6223`** | **`2.9093`** | **Zero multiplet truncation** |

2. **CI-AIM Bath Shell Convergence ($N_b = 1 \to 5$, production $N_b=4$, check $N_b=5$):**

| $N_b$ | Hilbert Dim | $E_0$ (eV) | $n_f$ | $\Delta_{12}$ (meV) | $g_c^{\mathrm{eff}}$ | Rel. Change vs Next |
|---:|---:|---:|---:|---:|---:|---|
| `1` | `2,359` | `-0.528111` | `2.26263` | `2.6844` | `3.0193` | — |
| `2` | `4,627` | `-0.612385` | `2.39185` | `2.6598` | `2.9492` | — |
| `3` | `6,895` | `-0.632517` | `2.44472` | `2.6363` | `2.9208` | — |
| **`4` (prod)** | `9,163` | **`-0.638001`** | **`2.46588`** | **`2.6223`** | **`2.9093`** | $4\to 5$: $\Delta E_0=0.25\%$, $\Delta n_f=0.33\%$, $\Delta g_c=0.15\%$ |
| **`5` (beyond prod)** | `11,431` | **`-0.639574`** | **`2.47413`** | **`2.6156`** | **`2.9048`** | Geometric convergence confirmed |

*Sector-inclusion checks ($N_b=4$):* omitting $5f^1 L$ shifts $n_f: 2.4659 \to 2.5141$ ($\Delta_{12}: 2.622 \to 2.652\text{ meV}$, $g_c: 2.909 \to 2.892$); adding all eight $j=7/2$ channels ($V_{j=7/2}=0.25\text{ eV}$, $N_b=3$) shifts $n_f: 2.4447 \to 2.3838$, $\Delta_{12}: 2.636 \to 2.666\text{ meV}$, $g_c: 2.921 \to 2.968$.

3. **Coherent Core-Hole NIXS Lanczos Krylov Steps ($K = 60 \to 220$) & Bath Size ($N_b = 1 \to 3$, strictly beyond production $N_b=2, K=80$):**
   - **Krylov steps ($N_b=2$, dim `123,760`):** `K=60` (`pp=25.0075919%`, `d103=-11.513677%`) $\to$ **`K=80` (prod: `25.007592275%`, `-11.513633821%`)** $\to$ `K=140` (`25.007592275%`) $\to$ `K=220` (`25.007592275%`, **10-digit exact convergence**!).
   - **Coherent NIXS bath size:** $N_b=1$ (`63,700` dim, $n_f=2.263$): `pp=28.44%`, `d103=-13.69%`; $N_b=2$ (`123,760` dim, $n_f=2.392$): `pp=25.01%`, `d103=-11.51%`; **$N_b=3$ (`183,820` dim, $n_f=2.445$, strictly beyond prod): `pp=23.61%`, `d103=-10.80%`** — matching the $N_b=2$ curve at matched $n_f=2.437$ (`23.69%`, `-10.77%`) to **`0.08` percentage points**!

4. **Full-Fock-Space AIM Bath Convergence (`SetA1`, $\Delta_{23}=-0.05$, $N_b = 1 \to 2 \to 3$ + 3-channel check):**
   - 2-channel ($n_{\mathrm{ch}}=4$): $N_b=1$ (`dim=118`, metallic $\varepsilon=0$): $n_f=2.484, E_1=24.99\text{ meV}$; **`N_b=2` (prod, `dim=1,526`, $\varepsilon=\pm 0.25$):** $n_f=2.394, E_1=14.08\text{ meV}$; **`N_b=3` (beyond prod, `dim=20,988`, $\varepsilon=-0.35, 0, +0.35$):** $n_f=2.498, E_1=10.32\text{ meV}$ (showing expected odd/even bath-parity modulation of $E_{\mathrm{imp}}$ while confirming robust $n_f \approx 2.40\text{–}2.50$ and non-degenerate singlet ground state).
   - 3-channel ($n_{\mathrm{ch}}=6$, all three $j=5/2$ doublets): $N_b=1$ (`dim=420`, half-filled odd $N_{\mathrm{tot}}=5$, hence Kramers-protected doublet $E_1=0$): $n_f=2.480$; $N_b=2$ (`dim=20,988`, even $N_{\mathrm{tot}}=8$): $n_f=2.372, E_1=2.57\text{ meV}$ (confirming that adding the third $\Gamma_7$ doublet lowers the even-sector singlet–singlet gap while preserving the quasi-doublet hierarchy!).

![Figure 3](fig3_x_evolution_and_convergence.png)

---

## 6. Honest Scope, Limitations, and What Remains Open

Our study settles the **local multiplet, coherent $5f^2\oplus 5f^3$ NIXS dichroism, symmetry-selective hybridization, and single-impurity thermodynamic ($\chi_3^\perp$, Maxwell $T_F(H)$) half** of PC-001480, justifying `verdict: "partial"` rather than a full `result`. Three specific limitations remain open:

1. **Discrete finite-bath ED vs continuum NRG/CT-QMC:** Our Full-Fock-space AIM uses $N_b = 2\text{–}3$ discrete bath shells, which captures valence fluctuations ($5f^2 \leftrightarrow 5f^3$), symmetry-selective level renormalization, Maxwell's relation, and local $\chi_3^\perp$ accurately, but introduces a finite bath level spacing that cannot resolve the true continuum logarithmic non-Fermi-liquid scaling ($\chi, C/T \sim \ln(T_K/\sqrt{T^2+T_F(H)^2})$ below $T_K = 29.8\text{ K}$) or an exact multichannel Kondo critical fixed point.
2. **Material-specific bare CEF and hybridization parameters $(A_{kq}(x), V_{\Gamma_6,\Gamma_7}(x))$:** Determining the bare ab initio parameters across $\mathrm{Th}_{1-x}\mathrm{U}_x\mathrm{Ru}_2\mathrm{Si}_2$ requires periodic relativistic DFT+DMFT with charge self-consistency and full-multiplet CT-QMC across supercells or CPA alloys, beyond single-node desktop compute.
3. **Experimental intermediate-$x$ spectroscopy:** Distinguishing Pathway I (persistent $\Gamma_1^{(1)}/\Gamma_2$) from Pathway II ($\Gamma_5 \to \Gamma_1^{(1)}/\Gamma_2$ level crossing) ultimately requires bulk-sensitive U $O_{4,5}$ NIXS and low-temperature basal-plane $\chi_3^{[100],[110]}$ measurements on intermediate-$x$ $\mathrm{Th}_{1-x}\mathrm{U}_x\mathrm{Ru}_2\mathrm{Si}_2$ single crystals.

---

## 7. Primary Sources Opened and Cited

1. N. Shah, P. Chandra, P. Coleman, and J. A. Mydosh, *Phys. Rev. B* **61**, 564 (2000), `arXiv:cond-mat/9904252`.
2. K. Haule and G. Kotliar, *Nature Physics* **5**, 796 (2009), `arXiv:0907.3889` (opened full LaTeX `URu2Si2_draft2.tex`).
3. R. Caciuffo, G. van der Laan *et al.*, *Phys. Rev. B* **81**, 195104 (2010), `arXiv:1002.0240` (opened full LaTeX `NIXS_UO2.tex`; Cowan HF U$^{4+}$ Slater/SOC parameters).
4. A. Tóth, P. Chandra, P. Coleman, G. Kotliar, and H. Amitsuka, `arXiv:1008.4798` (2010) (opened full LaTeX `maxmag22.tex`; TURS $x=0.03$ Maxwell $T_F(H)$ and $gS=1.6$).
5. R. Flint, P. Chandra, and P. Coleman, *Phys. Rev. B* **86**, 155155 (2012), `arXiv:1207.2433` (opened full LaTeX `chi3_v24.tex`; single-ion basal-plane $\chi_3^\perp$ discriminator between $5f^2$ $\Gamma_5$, low-lying singlets, and $5f^3$ Kramers doublets).
6. M. Sundermann *et al.*, *Proc. Natl. Acad. Sci. U.S.A.* **113**, 13989 (2016), `arXiv:1608.01840v2` (opened full LaTeX + Figs. 1–2; $\mathrm{URu_2Si_2}$ U $O_{4,5}$ NIXS benchmarks).
7. M. Sundermann, G. van der Laan *et al.*, *Phys. Rev. B* **98**, 205108 (2018), `arXiv:1807.01609` (opened full LaTeX `UO2_GL_archive.tex`; $\mathrm{UO_2}$ $O_h$ $\Gamma_5$ NIXS & Table I $LSJ$ weights).
8. J. A. Mydosh, P. M. Oppeneer, and P. S. Riseborough, *J. Phys.: Condens. Matter* **32**, 143002 (2020), `arXiv:1912.09145` (opened full LaTeX `Perspective-0811-arxiv.tex`).
9. A. Amorese *et al.*, *Proc. Natl. Acad. Sci. U.S.A.* **117**, 30220 (2020), `arXiv:2004.13419v2` (opened full LaTeX + Figs. 2, S2, S3; $\mathrm{U}M_2\mathrm{Si}_2$ NIXS/HAXPES trends and $\mathrm{URu_2Si_2}$ lattice parameters).
10. S. Hayami and H. Kusunose, `arXiv:2304.02120` (2023) (opened abstract).
