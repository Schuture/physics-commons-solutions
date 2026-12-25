# Layer-number limit of quarter-metal superconductivity in rhombohedral graphene (PC-013944)

**Recommended verdict:** `partial` (answers the acoustic-phonon / SWMc + Hartree version of the question posed in `arXiv:2512.23790` across $n = 4\text{--}40$, establishes the finite-thickness optimum at $n = 6\text{--}9$ and the exact large-$n$ plateau vs $1/n$ dichotomy, and cross-checks static RPA Kohn–Luttinger pairing through $n=16$; leaves open true $T_c^{\max}(n)$ under vertex corrections, full Hartree–Fock / competing orders, dynamical Coulomb screening, and experimental confirmation for $n > 6$).

---

## 1. Executive Summary

We evaluate the layer-number dependence of maximal superconductivity emerging from a single-flavor (spin- and valley-polarized) quarter-metal (QM) conduction band in rhombohedral (ABC-stacked) $n$-layer graphene across $n = 4\text{--}12, 16, 20, 26, 32, 40$, combining:
1. Exact reproduction of `arXiv:2512.23790` (*Phys. Rev. Lett.* **137**, 026001 (2026); DOI `10.1103/dcn2-lc8k`) Table S1, Figs. 1–4, and Fig. S1 orientation/peaks.
2. Vectorized $2n\times 2n$ Slonczewski–Weiss–McClure (SWMc) continuum $k\cdot p$ bands (`arXiv:2211.02492`, *Phys. Rev. B* **107**, 104502 (2023)) with self-consistent layer-resolved dual-gate Hartree screening (4-flavor valence-band background + 1-flavor doped density $n_e$).
3. Four-tier pairing hierarchy:
   - **Tier 1:** Direct extension of `2512.23790`'s circular-FS frequency-dependent acoustic-phonon linearized gap equation (LGE), both without and with normal-state Eliashberg quasiparticle renormalization $Z(\omega_n)$.
   - **Tier 2:** Realistic trigonally warped symmetrized pair Fermi contour(s) $\bar{\xi}_{\mathbf{k}} = \frac{1}{2}(\xi_{\mathbf{k}} + \xi_{-\mathbf{k}}) = 0$ with exact $D_{C_3}$-covariant gauge Bloch form factors $\mathcal{F}_{\mathbf{k},\mathbf{k}'} = \langle u_{\mathbf{k}} | u_{\mathbf{k}'} \rangle$, trigonal-warping pair-breaking mismatch $\delta_{\mathbf{k}} = \frac{1}{2}(\xi_{\mathbf{k}} - \xi_{-\mathbf{k}})$, static digamma BCS equation, and full $(\mathbf{k}, \omega_n)$ dynamical phonon LGE (with and without $Z(\omega_n)$).
   - **Tier 3:** Finite center-of-mass momentum $\mathbf{Q} \neq 0$ rescue check against trigonal-warping pair breaking.
   - **Tier 4:** Static RPA-screened Coulomb (Kohn–Luttinger) cross-check with full Bloch form factors ($d_M = 30\text{ nm}$, $\epsilon = 5$).
4. Acoustic-phonon coupling scaling bracket: surface-localized constant monolayer $g_0 = 0.474\text{ eV}\cdot\text{nm}^2$, intermediate $g_0(4/n)^{1/2}$ (reflecting the $\approx 2\times$ DFT coupling reduction from $n=3$ to $n=6$ noted in `arXiv:2610.18286`), and bulk-diluted $g_0(4/n)$ and $g_0/n$.

### Core Findings

1. **Finite-thickness optimum across $n = 6\text{--}9$ (with sharp VHS sensitivity through $n=12$) under every tested model:**
   - **Tier 1 (circular LGE, full $Z(\omega_n)$, constant $g_0$):** $\max_{D_0, n_e} T_c$ rises from $875.9\text{ mK}$ ($n=4$) to a peak of **$7652.5\text{ mK}$ ($n=9$)**, then drops steeply to $1120.0\text{ mK}$ ($n=10$), $270.1\text{ mK}$ ($n=12$), and **$0\text{ mK}$** ($< 2.2\times 10^{-4}\Omega_0$, $n=16, 20$). Under $g_0(4/n)$: peaks at $3211.5\text{ mK}$ ($n=9$), drops to $75.0\text{ mK}$ ($n=10$), $0\text{ mK}$ ($n\ge 12$). Under $g_0/n$: nonzero only at $n=4$ ($15.4$), $n=6$ ($113.9$), and $n=9$ ($94.6\text{ mK}$).
   - **Tier 2 (realistic Bloch + trigonal warping + dynamical LGE + full $Z(\omega_n)$ at $T = 0.1\text{ K}$, $m=+1$):** $\mu_Z(0.1\text{ K})$ at `best_gapped` peaks at **$n=8$** ($\mathbf{1.217}$, interpolated $T_c^Z \approx 702\text{ mK}$ for constant $g_0$; $0.850$ for $4g_0/n$), with $n=6$ giving $0.949$ ($T_c^Z \approx 52\text{ mK}$), then falls to $0.678$ ($n=10$), $0.666$ ($n=12$), $0.458$ ($n=16$), and $0.437$ ($n=20$ clean damped, at $(1.0, 2.10)$). Under $4g_0/n$: drops monotonically from $0.850$ ($n=8$) to $0.336$ ($n=10$), $0.272$ ($n=12$), $0.133$ ($n=16$), and $0.101$ ($n=20$).
   - **Tier 4 (static RPA Kohn–Luttinger, $m=-1$):** Peaks at **$n=8$** ($\lambda_{\mathrm{KL}} = \mathbf{0.3415}$), dropping through $n=10$ ($0.3171$), $n=12$ ($0.1634$), and $n=16$ ($0.0711$ at $(0.8, 0.15)$; $0.0379$ at $(1.5, 0.85)$). *(Caveat: static RPA omits dynamical screening, cf. `arXiv:2612.15749` and `PC-013945`'s converged `n=12, D_0=0.8, n_e=1.7` `KL-dyn` `m=0` candidate with $\lambda = 0.84\text{--}0.96$.)*
   - **Cross-check with `PC-013945` (sharp VHS sensitivity):** Hartree potentials agree to ~1% (`118.0–124.3` vs `117.2–127.2 meV` at `n=12, D_0=0.8, n_e=1.30`), but our coarse `n_e` grid `[1.00, 1.20, 1.45]` stepped over the narrow `mixed_c1_p6` VHS/Lifshitz spike at `(12, 0.8, 1.30)` found by `PC-013945` ($\mu_Z = 1.146, T_c^Z = 2445\text{ mK}$). Likewise, `verifier-2`'s independent check at `(8, 1.0, 1.45)` hits a sharper 3-pocket VHS ($\rho = 40.31, \lambda_0 = 5.212$ vs our `2.377`). Thus the peak regime spans narrow VHS features across $n=6\text{--}12$ rather than being strictly isolated to $n=8\text{--}9$.

2. **Refinement and partial falsification of the naive $\exp(-\mathcal{B}k_F^2)$ collapse argument:**
   - **Analytic chiral-limit saturation:** At fixed $k_F < k^* \equiv \gamma_1/v_0 = 0.5754\text{ nm}^{-1}$ ($r = v_0 k_F/\gamma_1 < 1$), the exact chiral-limit Berry curvature $\mathcal{B}_N(k_F)k_F^2$ does **not** diverge as $N\to\infty$; it saturates to $2r^2/(1-r^2)^2$ (verified numerically at $(D_0=0.8, n_e=0.55)$: $\overline{\mathcal{B}k^2}_{\mathrm{sp}} = 0.63\text{--}0.66$ for $n=10\text{--}32$ vs analytic $0.67$). It diverges as $(N^2-1)/6$ only right on the ring $r = 1$.
   - **Why $\overline{\mathcal{B}k^2}_{\mathrm{sp}}$ still grows for $n \ge 12$ at larger $n_e$:** Under self-consistent Hartree screening at $D_0 = 1.0\text{ V/nm}$, the active top-surface potential drop saturates ($V_{\mathrm{top}} = u_0 - u_1 \to 15.6\text{--}18.2\text{ meV}$ at $n=40$), while the outer Fermi contour edge pushes past $k^*$ ($r_{\max} = 0.478 \to 0.648\text{--}0.691\text{ nm}^{-1}$ from $n=8$ to $n=40$), driving $\overline{\mathcal{B}k^2}_{\mathrm{sp}}$ to $39.1\text{--}96.8$ ($n=20\text{--}40$ at $n_e=0.85\times 10^{12}\text{ cm}^{-2}$).
   - **Large-$n$ dichotomy ($n = 20, 26, 32, 40$, clean damped Hartree):** Despite $\overline{\mathcal{B}k^2}_{\mathrm{sp}} \sim 31\text{--}97$, the full-Bloch pairing strength does **not** decay as $\exp(-\overline{\mathcal{B}k^2}_{\mathrm{sp}})$:
     - With **constant surface-localized $g_0$**, $\lambda_0$ **plateaus** at a finite surface-state value: $0.141, 0.140, 0.141, 0.141$ at $(1.0, 0.85)$ and $0.239, 0.186, 0.158, 0.144$ at $(1.0, 2.10)$ for $n = 20, 26, 32, 40$ (dynamical $\mu_Z(0.1\text{ K}) \approx 0.37\text{--}0.51$), sustained by the inner contour region ($r \approx 0.24\text{--}0.39\text{ nm}^{-1}$) where Berry curvature remains moderate. However, the direct band gap closes linearly toward zero ($90.5 \to 17.2\text{ meV}$ from $n=8$ to $n=40$ at $D_0=1.0\text{ V/nm}$), terminating the gapped single-surface QM phase near $n \approx 50$ unless higher $D_0$ is applied.
     - With **bulk-diluted coupling $g(n) = g_0(4/n)$**, $\lambda_0(n)$ decays cleanly as $O(1/n) \to 0$ ($0.289 \to 0.076 \to 0.041 \to 0.028 \to 0.022 \to 0.018 \to 0.014$ at $n=8..40$, $\mu_Z(0.1\text{ K}) = 0.353 \to 0.048$), extinguishing quarter-metal SC strictly at finite $n$.

3. **Minor caveat on `results_scan.json` at $n=20$:** Anderson mixing in `run_scan_fast.py` hit unscreened high-$V_{\mathrm{top}}$ fixed points for 33/77 points at $n=20$ (leaving 44 converged rows, 7 gapped) and at $n=32, 40$ in `followup_13944.py`. An explicit audit verified **zero** spurious fixed points for $n=6\text{--}16$ (and physical values for $n=4, 5$). All $n=20, 26, 32, 40$ claims above use the clean damped-mixing runs (`fix_n20_and_surface.py`, saved in `results_n20_surface_clean.json`, 100% converged to $< 2\times 10^{-5}\text{ eV}$).

---

## 2. Models, Conventions, and Exact Verification of `arXiv:2512.23790`

### 2.1 Continuum SWMc Hamiltonian & Dual-Gate Hartree Electrostatics
From Ghazaryan, Holder, Berg, Serbyn (`arXiv:2211.02492`, *Phys. Rev. B* **107**, 104502 (2023)), in the layer–sublattice basis $(A_1, B_1, \dots, A_n, B_n)$:
- $\gamma_0 = 3.1$, $\gamma_1 = 0.38$, $\gamma_2 = -0.015$, $\gamma_3 = -0.29$, $\gamma_4 = -0.141$, $\delta = 0.0105\text{ eV}$; $a = 0.246\text{ nm}$; $v_i = \frac{\sqrt{3}}{2} a \gamma_i$ ($v_0 = 0.6604\text{ eV}\cdot\text{nm}$, $k^* = \gamma_1/v_0 = 0.5754\text{ nm}^{-1}$).
- Non-dimer outer sites $A_1, B_n$ have $\delta = 0$; all others have $\delta$.
- Sign convention matching `2512.23790` Fig. S1 (positive $\mathcal{B} > 0$, contour indentation on $+k_x$, lobes at $\pm 60^\circ, 180^\circ$): $\tau = -1$ ($\pi = -k_x + ik_y$), $u_l = V_z(\frac{n-1}{2} - l)$ (with $u_0 > u_{n-1}$, so the active conduction band resides on layer $l=0$, $A_1$ sublattice: `stop(k=0) = 1.000`, `stop(k=0.2) = 0.885` for $n=4, 8, 12, 16, 20$).
- Dual-gate Hartree ($d_{\mathrm{il}} = 0.335\text{ nm}$, $\epsilon_r = 4.0$, $e/\epsilon_0 = 18.095128\text{ V}\cdot\text{nm}$, 4-flavor valence-band background + 1-flavor doped $n_e$, subtracting the $D_0 = 0, n_e = 0$ intrinsic density):
  $$E_{l,l+1}^{\mathrm{signed}} = \frac{1}{\epsilon_r}\left[-D_0 + \frac{e}{2\epsilon_0}\left(\sum_{m>l}\delta n_m - \sum_{m\le l}\delta n_m\right)\right], \qquad u_{l+1} - u_l = e d_{\mathrm{il}} E_{l,l+1}^{\mathrm{signed}}.$$
- Phonon parameters (`2512.23790`): $g_0 = 0.474\text{ eV}\cdot\text{nm}^2$, $\hbar v_s = 13.1642\text{ meV}\cdot\text{nm}$ ($v_s = 2\times 10^6\text{ cm/s}$), $\Omega_0 = \sqrt{2} \hbar v_s k_F$.
- Berry curvature and quantum metric: $\mathcal{Q}_{ij} = \langle \partial_i u | (1 - |u\rangle\langle u|) | \partial_j u \rangle$, $g_{ij} = \operatorname{Re}\mathcal{Q}_{ij}$, $\mathcal{B}(\mathbf{k}) = \Omega_{xy}(\mathbf{k}) = -2\operatorname{Im}\mathcal{Q}_{xy}(\mathbf{k})$.

### 2.2 Benchmarks Reproducing `arXiv:2512.23790` (`benchmarks_2512.json`)
Using exact even-frequency parity reduction plus symmetric FFT Toeplitz+Hankel matvec (`eigsh`):

| Test | Parameters | Computed | Published (`2512.23790`) | $|$Diff$|$ |
|---|---|---:|---:|---:|
| Table S1 | $L=1, \mathcal{B}=0, T=10^{-3}\Omega_0, N=800/1600/2400/3200/4000$ | `3.25305/3.24390/3.24324/3.24311/3.24307` | `3.25304/3.24390/3.24324/3.24310/3.24306` | $\le 7.5\times 10^{-6}$ |
| Table S1 | $L=1, \mathcal{B}=0, T=5\times 10^{-4}\Omega_0, N=2000/4000/6000/8000$ | `2.93708/2.93299/2.93270/2.93264` | `2.93708/2.93299/2.93269/2.93263` | $\le 7.1\times 10^{-6}$ |
| Table S1 | $L=1, \mathcal{B}=0, T=10^{-4}\Omega_0, N=8000/16000/24000/32000$ | `2.43802/2.42887/2.42824/2.42811` | `2.43802/2.42887/2.42824/2.42811` | $\le 3.5\times 10^{-6}$ |
| Fig. 1 | $\mathcal{B}=0, T_c=10^{-3}\Omega_0, L=1/3/5$ | `3.24307 / 11.04390 / 20.31239` | `3.2431 / 11.0439 / 20.3124` | $\le 3.3\times 10^{-5}$ |
| Fig. 3 | $L=1, T_c=10^{-3}\Omega_0, \mathcal{B}k_F^2=0/0.2/0.4/0.6$ | `3.24307/1.34678/0.75909/0.58877` | `3.2431/1.3468/0.7591/0.5888` | $\le 3.3\times 10^{-5}$ |
| Fig. 2 | $L=1, \mathcal{B}=0, T\in[10^{-4},3\times 10^{-3}]\Omega_0$ slope | `-21.53` | `≈ -20.7` | — |
| Fig. 4 | $\lambda=1$: $L=1$ peak ($\mathcal{B}k_F^2=1.0$); $L=3$ ($3.0$); $L=5$ ($5.0$) | `1.63e-2 / 1.53e-3 / 3.34e-4` | `~1.7e-2 / ~1.7e-3 / ~3.5e-4` | crossings `~2.46, ~4.48` (ref `2.5, 4.5`) |
| Fig. S1 | $n=4/5/6$: $\max(\mathcal{B}k^2)$ and $\overline{\mathcal{B}k^2}_{\mathrm{sp}}$ | max `4.07/6.12/8.51`; avg `0.446/0.703/1.299` | colorbar `4/6/8`; avg `0.47/1.14/1.5` | contour orientation exact |

*Code sanity checks:* $Z_{\mathrm{full}}(\omega_0) = 1.92828$ vs exact $1 + \lambda e^{-x}I_0(x) = 1.93152$ ($\lambda=2, x=1, T=10^{-3}\Omega_0$); $D_{C_3} H(\mathbf{k}) D_{C_3}^\dagger = H(C_3\mathbf{k})$ to $2.22\times 10^{-16}$; full unprojected minus $\max_m \lambda_m$ equals $3.47\times 10^{-18}$ (chiral) and $2.78\times 10^{-17}$ (realistic); random-gauge invariance diff $= 0.00$.

---

## 3. Main Results

### 3.1 Tier 1: Circular-FS Phonon LGE Across $n = 4\text{--}20$ (with and without full $Z(\omega_n)$)
Scan grid: $D_0 \in \{0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.5\}\text{ V/nm}$, $n_e \in \{0.15, 0.25, 0.40, 0.55, 0.70, 0.85, 1.00, 1.20, 1.45, 1.75, 2.10\}\times 10^{12}\text{ cm}^{-2}$, restricted to gapped QM states ($\Delta_{\mathrm{dir}} > 2\text{ meV}$, $E_F - E_{\mathrm{VBM}} > 2\text{ meV}$). True single-particle FS $\rho_0$ and $\overline{\mathcal{B}k^2}_{\mathrm{sp}}$ are used.

| $n$ | Gapped / Single | $T_1(g_0)$ no-$Z$ (mK) | $T_1^Z(g_0)$ full $Z$ (mK) | Opt $(D_0, n_e, L, \overline{\mathcal{B}k^2}, \lambda)$ | $T_1^Z(g_0\sqrt{4/n})$ (mK) | $T_1^Z(4g_0/n)$ (mK) | $T_1^Z(g_0/n)$ (mK) |
|---:|---:|---:|---:|---|---:|---:|---:|
| 4 | 73 / 60 | 5276.9 | 875.9 | (1.2, 0.40, $L=1$, 1.05, 1.83) | 875.9 | 875.9 | 15.4 |
| 5 | 66 / 48 | 9782.5 | 900.7 | (1.0, 0.55, $L=1$, 0.70, 2.54) | 774.0 | 656.2 | 0.0 |
| 6 | 61 / 39 | 105911.6 | 2502.9 | (1.0, 0.85, $L=1$, 2.05, 4.33) | 1917.2 | 1598.3 | 113.9 |
| 7 | 58 / 33 | 105911.6 | 3050.9 | (1.0, 0.85, $L=1$, 1.68, 3.66) | 2090.3 | 1313.9 | 0.0 |
| 8 | 51 / 23 | 125841.7 | 4088.3 | (1.0, 1.20, $L=1$, 1.82, 4.53) | 2651.4 | 1522.8 | 0.0 |
| 9 | 51 / 22 | 138330.5 | **7652.5** | (1.0, 1.45, $L=1$, 1.62, 6.71) | **5245.6** | **3211.5** | 94.6 |
| 10 | 50 / 21 | 4261.8 | 1120.0 | (1.0, 1.75, $L=3$, 2.92, 2.72) | 378.6 | 75.0 | 0.0 |
| 12 | 45 / 15 | 847.9 | 270.1 | (1.0, 2.10, $L=3$, 4.31, 1.97) | 30.0 | 0.0 | 0.0 |
| 16 | 43 / 13 | 104.4 | 0.0 | (none $\ge 2.2\times 10^{-4}\Omega_0$) | 0.0 | 0.0 | 0.0 |
| 20 | 7 / 7* | 0.0 | 0.0 | (see Sec. 3.3 damped check) | 0.0 | 0.0 | 0.0 |

*(Note: $T_1^Z$ evaluates full $Z(\omega_n)$ on the top 5 candidates per $n$ ranked by $T_1(g_0)$ and $\rho_0$. Unrenormalized $T_1(g_0) > 10^5\text{ mK}$ at $n=6\text{--}9$ is an artifact of $\lambda = 3.7\text{--}6.7$ without $Z(\omega_n)$.)*

### 3.2 Tier 2 & Tier 4: Realistic Bloch Form Factors, Trigonal Warping, Dynamical LGE, and RPA KL
Static BCS eigenvalues $\lambda_0(g_0)$ and exact digamma $T_c$ (with trigonal-warping mismatch $\delta_{\mathbf{k}}$), dynamical $(\mathbf{k},\omega_n)$ phonon LGE with full $Z(\omega_n)$ at $T = 0.1\text{ K}$ ($m=+1$ wins every row), and static RPA Kohn–Luttinger $\lambda_{\mathrm{KL}}$ ($d_M = 30\text{ nm}, \epsilon = 5$, $m=-1$ wins every row):

| $n$ | Best gapped $(D_0, n_e, \text{topo})$ | $\lambda_0(g_0)$ | $\mu_Z(0.1\text{ K}, g_0)$ | $\mu_Z(0.1\text{ K}, 4g_0/n)$ | $T_c^Z$ est. ($g_0$) | Best single-FS $\lambda_0$ / $T_c^{\mathrm{stat}}$ | $\lambda_{\mathrm{KL}}$ ($m=-1$) |
|---:|---|---:|---:|---:|---:|---|---:|
| 4 | (1.2, 0.25, multi/flower) | 0.474 | 0.677 | 0.677 | $<50\text{ mK}$ | 0.188 / 0.0 mK | 0.1252 (0.2,0.15) |
| 5 | (1.2, 0.40, annular) | 0.475 | — | — | — | 0.211 / 0.0 mK | — |
| 6 | (1.0, 0.70, multi/flower) | 1.275 | 0.949 | 0.776 | $\approx 52\text{ mK}$ | 0.250 / 75.6 mK | 0.1933 (0.8,0.85) |
| 7 | (1.0, 1.00, multi/flower) | 1.049 | — | — | — | 0.273 / 30.7 mK | — |
| 8 | (1.0, 1.45, multi/flower) | 2.377 | **1.217** | **0.850** | **$\approx 702\text{ mK}$** | 0.285 / 65.3 mK | **0.3415** (0.8,0.85) |
| 9 | (1.0, 1.75, multi/flower) | 7.441† | — | — | — | 0.288 / 32.0 mK | — |
| 10 | (1.0, 1.75, multi/flower) | 0.712 | 0.678 | 0.336 | $<50\text{ mK}$ | 0.278 / 2.9 mK | 0.3171 (0.8,1.20) |
| 12 | (1.0, 2.10, multi/flower) | 0.659 | 0.666 | 0.272 | $<50\text{ mK}$ | 0.226 / 83.4 mK | 0.1634 (0.8,0.70) |
| 16 | (1.0, 2.10, multi/flower) | 0.319 | 0.458 | 0.133 | $<50\text{ mK}$ | 0.157 / 0.0 mK | 0.0711 (0.8,0.15)‡ |
| 20* | (1.0, 2.10, multi/flower) | 0.239 | 0.437 | 0.101 | $<50\text{ mK}$ | 0.119 / 0.0 mK | — |

*(† $n=9$ at $(1.0, 1.75)$ hits a sharp VHS saddle-point spike $\rho_{\mathrm{pair}} = 54.8\text{ eV}^{-1}\text{nm}^{-2}$. The `Best single-FS` column filters by true single-particle topology `sp_topo == "single"` and reports `max lam0` and `max Tc_stat` independently across that subset: at $n=6$, `0.250` occurs at `(0.8, 0.55)` (`Tc=1.4 mK`) while `75.6 mK` occurs at `(0.8, 0.85)`; at $n=12$, `0.226` occurs at `(0.8, 1.2)` (`Tc=0.0 mK`) while `83.4 mK` occurs at `(0.8, 0.7)`. Filtering instead by symmetrized pair-contour `topology == "single"` also includes $n=5$ at `(1.0, 0.55)`: $\lambda_0 = 0.294, T_c^{\mathrm{stat}} = 1640.5\text{ mK}$. ‡ Also checked at $(16, 1.5, 0.85)$: $\lambda_{\mathrm{KL}} = 0.0379$. \* Clean damped-Hartree $n=20$ from `results_n20_surface_clean.json`; dynamical+`Z` at `0.1 K` uses `Nh=220` cap, giving `mu_Z=0.437` vs `0.441` at `Nh=180`. Note `dyn_Tc_brackets` used `n_omega_cap=280` yielding `mu_Z(0.1K) = 0.644 (n=4), 0.891 (n=6), 1.165 (n=8), 0.655 (n=10), 0.637 (n=12)` — small shifts of 3–6% vs `n_omega_cap=180`, confirming the same peak at $n=8$!)*

- **Tier 3 finite-$\mathbf{Q}$ check** (`Q_x \in \{0, \pm 0.005, \pm 0.01, \pm 0.02, \pm 0.04, \pm 0.07\}\text{ nm}^{-1}$ at $n=4, 6, 8, 10, 12, 16$): **$\mathbf{Q} = 0$ won at every single tested point** (zero rescue of trigonal-warping pair breaking within this scan).
- **High-$D_0$ / low-$n_e$ stress test** ($D_0 \in \{1.5, 2.0, 2.5\}\text{ V/nm}$, $n_e \in \{0.05..2.10\}\times 10^{12}\text{ cm}^{-2}$ for $n = 10, 12, 16, 20, 26$; ~20–22 gapped points per $n$): **every point gave $T_1 = T_1^Z = T_2 = 0\text{ mK}$**, with peak $\lambda_0(g_0) = 0.059$ ($n=10$), $0.203$ ($n=12$), $0.035$ ($n=16$), $0.014$ ($n=20$), and $0.000$ ($n=26$). Thus the $n \ge 10$ suppression is **not** a $D_0 \le 1.5\text{ V/nm}$ domain-boundary artifact.
- **Bare linear potential check ($V_z = 35\text{ meV}$, no Hartree screening):** Peaks at $n=6$ ($\lambda_0 = 0.574$, $T_c^{\mathrm{stat}} = 17.1\text{ K}$), then collapses for $n=8\text{--}20$ ($\lambda_0 \le 0.101$, $T_c^{\mathrm{stat}} = 0.0\text{ mK}$).

### 3.3 Clean Damped-Hartree Thick-Stack Limit ($n = 8\text{--}40$, `results_n20_surface_clean.json`)

| $(D_0, n_e)$ | $n$ | $V_{\mathrm{top}}$ (meV) | Gap (meV) | $r_{\min}\text{--}r_{\max}$ ($\text{nm}^{-1}$) | $\overline{\mathcal{B}k^2}_{\mathrm{sp}}$ | $\lambda_0(g_0)$ | $\mu_Z(0.1\text{ K}, g_0)$ | $\lambda_0(4g_0/n)$ | $\mu_Z(0.1\text{ K}, 4g_0/n)$ |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|
| (1.0, 0.85) | 8 | 30.1 | 90.5 | 0.151–0.478 | 3.08 | 0.577 | 0.593 | 0.289 | 0.353 |
| (1.0, 0.85) | 12 | 24.1 | 73.6 | 0.185–0.559 | 11.14 | 0.229 | 0.333 | 0.076 | 0.133 |
| (1.0, 0.85) | 16 | 21.4 | 59.8 | 0.215–0.596 | 22.72 | 0.163 | 0.322 | 0.041 | 0.097 |
| (1.0, 0.85) | 20 | 20.0 | 48.4 | 0.236–0.612 | 39.14 | 0.141 | 0.377 | 0.028 | 0.092 |
| (1.0, 0.85) | 26 | 19.1 | 36.2 | 0.256–0.633 | 49.62 | 0.140 | 0.455 | 0.022 | 0.087 |
| (1.0, 0.85) | 32 | 18.5 | 25.9 | 0.268–0.631 | 64.20 | 0.141 | 0.445 | 0.018 | 0.067 |
| (1.0, 0.85) | 40 | 18.2 | 17.2 | 0.275–0.648 | 96.84 | 0.141 | 0.414 | 0.014 | 0.048 |
| (1.0, 2.10) | 12 | 22.5 | 78.4 | 0.294–0.627 | 4.35 | 0.657 | 0.660 | 0.219 | 0.270 |
| (1.0, 2.10) | 16 | 19.2 | 61.8 | 0.321–0.655 | 7.79 | 0.320 | 0.460 | 0.080 | 0.134 |
| (1.0, 2.10) | 20 | 17.7 | 48.7 | 0.344–0.670 | 12.85 | 0.239 | 0.441 | 0.048 | 0.101 |
| (1.0, 2.10) | 26 | 16.5 | 36.9 | 0.367–0.679 | 21.46 | 0.186 | 0.513 | 0.029 | 0.089 |
| (1.0, 2.10) | 32 | 15.9 | 26.4 | 0.384–0.684 | 28.68 | 0.158 | 0.502 | 0.020 | 0.070 |
| (1.0, 2.10) | 40 | 15.6 | 17.1 | 0.392–0.691 | 30.62 | 0.144 | 0.368 | 0.014 | 0.040 |

*Key insight:* Under constant $g_0$, full-Bloch $\lambda_0$ plateaus near $0.140\text{--}0.144$ (contrasting sharply with the naive $\exp(-\overline{\mathcal{B}k^2}_{\mathrm{sp}})$ suppression!), while under bulk $g_0(4/n)$ it drops monotonically as $1/n \to 0$. At fixed $(D_0=1.0, n_e=0.85)$, $k_{\min}$ along $k_x$ remains at $0.000\text{ nm}^{-1}$ (`stop(0)=1.000`), while trigonal warping and band flattening spread the multi-pocket/annular contour's outer edge out to $r_{\max} = 0.648\text{--}0.691\text{ nm}^{-1}$ (past $k^* = 0.5754\text{ nm}^{-1}$) and linearly close the direct gap ($90.5 \to 17.2\text{ meV}$, extrapolating to semimetallic overlap near $n \approx 50$).

![PC-013944 Summary Plot](summary_PC013944.png)

---

## 4. Convergence & Sensitivity Checks (`results_convergence.json`)

- **Hartree $k$-grid & UV cutoff ($D_0=0.8, n_e=0.8\times 10^{12}$):**
  - $n=8$: `(1.6, 28, 10, 8)` $\to V_{\mathrm{outer}}=107.822, V_{\mathrm{surf}}=30.311, \text{gap}=56.522\text{ meV}$; `(1.6, 44, 16, 12)` $\to 107.823, 30.316, 56.291$; `(2.2, 54, 26, 18)` $\to 107.089, 30.053, 55.730$ ($<0.9\%$ shift).
  - $n=12$: `(1.6, 28, 10, 8)` $\to 106.816, 33.027, 35.537$; `(1.6, 44, 16, 12)` $\to 106.816, 33.036, 35.205$; `(2.2, 54, 26, 18)` $\to 106.129, 32.739, 34.797$ ($<0.9\%$ shift).
- **FS angular mesh ($n_\theta = 48, 72, 108, 144$):**
  - $n=6$ ($0.8, 0.8$): $\rho = 1.3675, 1.3674, 1.3675, 1.3675$; $\lambda_0(1) = 0.1875$ (identical to 4 digits).
  - $n=10$ ($1.0, 0.85$): $\rho = 5.2999, 5.3022, 5.2610, 5.3181$; $\lambda_0(1) = 0.4012, 0.4004, 0.3973, 0.4018$; $T_c = 1277, 1140, 1065, 1096\text{ mK}$ ($\sim 4\%$ spread in $T_c$ from contour sampling near warping lobes).
- **Dynamical Matsubara cutoff ($n=8, T=0.2\text{ meV}, \Lambda/\Omega_0 = 3.5, 5.5, 8.0, 11.0$):** $\mu = 0.71875, 0.71877, 0.71878, 0.71878$ (converged to $10^{-5}$ for $\Lambda/\Omega_0 \ge 5.5$).
- **Dielectric background $\epsilon_r = 2.5, 4.0, 5.5$ ($D_0=0.8, n_e=0.8$):** Lower $\epsilon_r$ increases $V_{\mathrm{surf}}$ and gap ($n=8$: `gap = 71.39/56.38/46.21 meV`, `Tc_static = 14420/15.0/0.0 mK`; $n=12$: `45.85/35.30/28.24 meV`, `Tc_static = 4.0/0.0/0.0 mK`), preserving the sharp suppression from $n=8$ to $n=12$.

---

## 5. Limitations & Open Questions

1. **Acoustic-phonon coupling scaling $g(n)$:** Whether the active surface mode couples with $g(n) \approx g_0$ (leading to a finite-surface-state tail $\lambda_0 \approx 0.14$ until the gap closes) or $g(n) \propto 1/n$ (leading to strict $1/n \to 0$ extinction) cannot be decided from continuum $k\cdot p$ alone; `arXiv:2610.18286` finds a $\sim 2\times$ DFT reduction in $V_{\mathrm{eph}}$ from $n=3$ to $n=6$.
2. **Migdal vertex corrections & strong coupling:** Near flat-band optima $v_F \lesssim v_s$ and $\lambda \sim 1\text{--}7$, invalidating Migdal's theorem; quantitative $T_c$ values in mK are model-scale estimates, not rigorous predictions.
3. **Full Hartree–Fock / Stoner / competing orders:** We assume a single-flavor QM ground state whenever $\Delta_{\mathrm{dir}} > 2\text{ meV}$ and $E_F - E_{\mathrm{VBM}} > 2\text{ meV}$. Experimentally, $n > 6$ stacks frequently favor half-metallic (`2605.17890`), dual-surface semimetallic (`2507.18598`), unpolarized/spin-transition (`2511.17423`), or valley-imbalanced (`2611.31861`) parent states rather than pure single-flavor QM.
4. **Dynamical Coulomb screening & odd-frequency admixture:** Tier 4 checks static RPA KL only (omitting dynamical screening, cf. `arXiv:2612.15749` showing dynamical Coulomb chirality reversal in $n=4$, and `PC-013945`'s converged `n=12, D_0=0.8, n_e=1.7` `KL-dyn` `m=0` pocket with $\lambda = 0.84\text{--}0.96$), and when $\delta_{\mathbf{k}} \neq 0$, our even-frequency projection omits small odd-frequency even-momentum admixtures.
5. **Note on `V_surf_meV` field in `swmc_hartree.py`:** In saved JSONs, `V_surf_meV = u[-2] - u[-1]` records the opposite (valence-side, layer `n-1`) interlayer drop (`41.2–55.7 meV`), while `V_top_meV = u[0] - u[1]` (`15.6–18.2 meV` at `n=40`, Table 3.3) records the active conduction-band top-surface drop (`stop = 0.885` at `k=0.2`). Comment in `swmc_hartree.py` updated to make this explicit.

---

## 6. Literature Opened & Checked (No Missed Solution Through Dec 25, 2026)

- `arXiv:2512.23790` (Chou, Zhu, Sau, Das Sarma, *PRL* **137**, 026001 (2026), DOI `10.1103/dcn2-lc8k`; LaTeX + `Fig4.pdf` + `S1.pdf` opened).
- `arXiv:2607.06520` (Hua et al., Jul 2026; PDF opened: R6G $n=6$ QM/QM′ SC quartet, $T_c \sim 100\text{ mK}$, no $n>6$).
- `arXiv:2211.02492` (Ghazaryan, Holder, Berg, Serbyn, *PRB* **107**, 104502 (2023); LaTeX opened: SWMc parameters).
- All 8 OpenAlex citations to `W7163358129` (`10.1103/dcn2-lc8k`) checked, incl. `arXiv:2610.18286` (Sourounis & Oppeneer, Oct 2026; $s$-wave ME $n=3\text{--}6$, LaTeX opened), `arXiv:2612.15749` (Chou & Das Sarma, Dec 9, 2026; dynamical Coulomb RPA $n=4$ + ideal circular model, LaTeX opened), `arXiv:2610.14480` (Primeau, Zhang, Lin, Oct 2026; static RPA KL $n=4$, LaTeX opened), `arXiv:2611.23232` (Zhao, Chou, Das Sarma, Nov 2026; VHS CDW/PDW RG, abs opened), `arXiv:2610.27134` (abs opened), and `10.1103/ybwy-f53n` (*PRL* **137**, 266003, Dec 24, 2026).
- Thick-stack experiments: `arXiv:2605.17890` (R7G half-metal, abs opened), `arXiv:2507.18598` (R8G/hBN-R7G dual-surface semimetal, abs opened), `arXiv:2511.17423` ($N\approx 13$ unpolarized side of spin transitions, abs opened; note a search snippet misattributed `2611.17423`, verified exoplanets), `arXiv:2611.31861` (hBN-R17G valley-imbalanced spin-polarized, abs opened).

---

## 7. Files & Reproduction Commands

All code and JSON data reside in `submission/PC-013944/`:
- `benchmarks_2512.py` $\to$ `benchmarks_2512.json`
- `swmc_hartree.py`, `pairing_solver.py` (core libraries)
- `run_scan_fast.py` $\to$ `checkpoints/n_*.json`, `results_scan.json`, `results_dynamical.json`, convergence logs
- `followup_13944.py` $\to$ `results_followup.json`
- `fix_n20_and_surface.py` $\to$ `results_n20_surface_clean.json`
- `analyze_and_plot.py` $\to$ `summary_PC013944.png`

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-013944/benchmarks_2512.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-013944/run_scan_fast.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-013944/followup_13944.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-013944/fix_n20_and_surface.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-013944/analyze_and_plot.py
```
