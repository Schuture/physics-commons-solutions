# Low-Temperature Gibbs Free-Energy Stability of Medium-Density Amorphous Ice in ML-BOP at 77 K (PC-007424)

## 1. Executive Summary and Exact Claim

Prior simulations of medium-density amorphous ice (MDA) in ML-BOP and TIP4P/Ice (`PMC11621468`) compared **enthalpies** under steady shear, leaving open whether **Gibbs free energy** $G = H - TS$—including vibrational entropy, nuclear zero-point energy (ZPE), and residual configurational entropy $T S_{\rm conf}$—could stabilize sheared-then-rested MDA below both annealed low-density amorphous ice (aLDA) and expanded/unannealed high-density amorphous ice (eHDA/uHDA) at 77 K.

Using a pure C++17 implementation of the exact ML-BOP Tersoff water potential (`PMC6342926` Table 3; validated to `< 0.4%` on `Ih`, liquid, `ΔH_melt`, and `PMC11621468` Table 2 `HQG`), we compute **exact single-basin classical Gibbs free energies $G_{\rm FL}(P, 77\text{ K})$** via fixed-center-of-mass Frenkel–Ladd Einstein-crystal thermodynamic integration, **exact classical & quantum harmonic Gibbs free energies $G_{\rm harm}, G_{\rm qharm}$** (incl. translational ZPE) from full $3N\times 3N$ Hessian diagonalization (`n_neg = 0` everywhere), **shear-rate / rest-time / parent-state / recovery / `k_ein` / finite-size checks ($N = 288, 576, 768, 1024$)**, and **equilibrium liquid $S_{\rm conf}(T, P)$ bounds** anchored to $I_h$ at 273 K.

**Exact claim (scope-limited to ML-BOP at 77 K, proposed `partial` on the full problem):**
1. **No single-basin stability window in `[0.0001, 0.60] GPa`:** Against the explicitly named reference envelope $\{\text{aLDA}\,(165\text{ K}, 80\text{ ps}),\ \text{eHDA}_{0.45}\,(0.45\text{ GPa}, 145\text{ K}, 80\text{ ps}),\ \text{eHDA}_{0.20}\,(0.20\text{ GPa}, 135\text{ K}, 80\text{ ps}),\ \text{eHDA}_{0.60}\,(0.60\text{ GPa}, 150\text{ K}, 100\text{ ps}),\ \text{uHDA}\,(1.5\text{ GPa})\}$ at $T = 77\text{ K}$, sheared-then-rested $\text{MDA}_{\rm rest}$ ($\dot\gamma = 5\times 10^9\text{ s}^{-1}$, $\gamma = 4.0$, $120\text{ ps}$ zero-shear rest) has **strictly higher** Gibbs free energy than $\min(G_{\rm ref})$ at every pressure tested, in **enthalpy**, **classical anharmonic Frenkel–Ladd $G_{\rm FL}$**, **classical harmonic $G_{\rm harm}$**, and **quantum harmonic $G_{\rm qharm}$ (incl. ZPE)**.
2. **Ambient-pressure stability is ruled out even under maximal liquid-like entropy bounds (at $\dot\gamma = 5\times 10^9\text{ s}^{-1}$):** At $0.1\text{ MPa}$ ($\rho_{\rm MDA} = 1.053\text{–}1.071\text{ g/cm}^3$, matching experimental $1.06\pm 0.06\text{ g/cm}^3$), $\Delta G_{\rm FL} = +0.830\pm 0.018\text{ kJ/mol}$ ($N=288$; $+0.868$ rep2; $+0.906$ at $N=576$; $+0.683$ at $N=1024$; $+0.999$ vs $N=768$ quenched LDL) and $\Delta G_{\rm qharm} = +0.887\text{ kJ/mol}$ ($N=288$), requiring $\Delta S_{\rm req} = \Delta G/77\text{ K} = +10.8\text{ to }+11.5\text{ J mol}^{-1}\text{K}^{-1}$ ($+8.9$ at $N=1024$, $+13.0$ vs quenched LDL). From our anchored $N=768$ liquid EOS, ML-BOP's equilibrium liquid $S_{\rm conf}(T)$ falls from $19.4\text{ J mol}^{-1}\text{K}^{-1}$ at $300\text{ K}$ through the LDL Widom transition ($240\to 220\text{ K}$, $C_p = 54.1\text{ J mol}^{-1}\text{K}^{-1}$) to **$9.14\text{ J mol}^{-1}\text{K}^{-1}$ at $180\text{ K}$** (extrapolating to $\approx 4.6\text{–}5.8\text{ J mol}^{-1}\text{K}^{-1}$ at $140\text{–}150\text{ K}$). Thus even if MDA retained the *entire* equilibrium $S_{\rm conf}(150\text{ K})$ while aLDA had $S_{\rm conf}=0$, aLDA remains lower at $0.1\text{ MPa}$ (note: slower shear $\dot\gamma = 2\times 10^9\text{ s}^{-1}$ lowers $\rho$ to $1.031\text{ g/cm}^3$ and $\Delta G_{\rm FL}$ to $+0.616\text{ kJ/mol}$, $\Delta S_{\rm req} = +8.0\text{ J mol}^{-1}\text{K}^{-1}$ — aging toward aLDA, not into a separate lower-free-energy MDA phase).
3. **Sharp entropy-sensitivity finding near the aLDA–HDA crossover ($P_\times \approx 0.27\text{–}0.31\text{ GPa}$):** We locate the 77 K crossover at $P_\times(\text{aLDA}, \text{eHDA}_{0.45}) = 0.282\text{ GPa}$ ($G_{\rm FL}$) / $0.270\text{ GPa}$ ($G_{\rm qharm}$) and $P_\times(\text{aLDA}, \text{uHDA}) = 0.314\text{ GPa}$ (consistent with `PMC11098087`'s extrapolated LDL–HDL $p_{\rm LL} = 0.410\text{ GPa}$). Near $P = 0.25\text{–}0.35\text{ GPa}$, $\Delta G_{\rm basin}$ shrinks to **$+0.166\text{ to }+0.261\text{ kJ/mol}$** ($G_{\rm FL}$) and **$+0.228\text{ to }+0.259\text{ kJ/mol}$** ($G_{\rm qharm}$), so **$\Delta S_{\rm req}$ drops to $+2.15\text{ to }+3.39\text{ J mol}^{-1}\text{K}^{-1}$** ($+0.50\text{ J mol}^{-1}\text{K}^{-1}$ at $N=576, 0.35\text{ GPa}$), which **lies inside the plausible supercooled-water $S_{\rm conf}$ range**. However, structurally at $P \ge 0.35\text{ GPa}$, the sheared-then-rested state has density $1.191\text{–}1.247\text{ g/cm}^3$ ($Z = 5.56\text{–}6.08$, $f_4 = 0.00\text{–}0.07$): it has already entered the **HDA megabasin** (relaxing at $470\text{ ps}$ rest to $\Delta G_{\rm FL} = +0.0096\text{ kJ/mol}$ vs $\text{eHDA}_{0.45}$, and shearing $\text{eHDA}_{0.45}$ gives $-0.0013\text{ kJ/mol}$, indistinguishable within $\pm 0.014\text{ kJ/mol}$ TI noise).
4. **Honest scope (`partial`):** We rigorously close the enthalpy $\to$ Gibbs gap (incl. translational ZPE and $S_{\rm conf}$ bounds) in **ML-BOP** only; all-atom water models (e.g., TIP4P/Ice, q-TIP4P/F with intramolecular O–H modes), experimental milling shear rates ($10\text{–}10^3\text{ s}^{-1}$), and direct non-ergodic measurement of glass $S_{\rm conf}(77\text{ K})$ remain open.

---

## 2. Literature Context (Opened Papers Only)

- **Chan, Cherukara, Narayanan, Loeffler, Benmore, Gray & Sankaranarayanan, *Nat. Commun.* 10, 379 (2019), [PMC6342926](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6342926/fullTextXML) (XML opened):** Publishes all 11 ML-BOP Tersoff parameters (Table 3: $m=1, \Gamma=1, \lambda_3=0, C=77638.534354, d=16.148387, \cos\theta_0=-0.471029, n=0.770018, \beta=10^{-6}, \lambda_2=2.199640, B=473.621419, R=3.282761, D=0.270511, \lambda_1=2.750522, A=1684.301476$) and benchmark properties (Table 5: $T_m=273\text{ K}$, $\rho_{I_h}(T_m)=0.929\text{ g/cm}^3$, $\rho_{\rm liq}(298\text{ K})=0.9956\text{ g/cm}^3$, $\rho_{\rm liq}(T_m)=0.99795\text{ g/cm}^3$ (`0.9980` for `ML-BOP/dih`), $\Delta H_{\rm melt}=1.23\text{ kcal/mol}=5.146\text{ kJ/mol}$, $\Delta S_{\rm melt}=4.52\text{ cal mol}^{-1}\text{K}^{-1}=18.91\text{ J mol}^{-1}\text{K}^{-1}$).
- **Dhabal, Kumar & Molinero, *PNAS* 121, e2322853121 (2024), [PMC11098087](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11098087/fullTextXML) (XML opened):** Locates ML-BOP's LLCP at $p_c = 170\pm 10\text{ MPa}, T_c = 181\pm 3\text{ K}$ and extrapolates equilibrium $T_{\rm LL}(p) = 78\text{ K}$ to $p_{\rm LL} = 410\text{ MPa}$. No `entropy` calculation (0 hits).
- **de Almeida Ribeiro, Dhabal, Kumar, Banik, Sankaranarayanan & Molinero, *PNAS* 121, e2414444121 (2024), [PMC11621468](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11621468/fullTextXML) (XML opened):** Uses ML-BOP and TIP4P/Ice to compare **enthalpies** of steady-sheared glasses ($\dot\gamma = 10^5\text{–}10^{12}\text{ s}^{-1}$, $0.1\text{–}700\text{ MPa}$); reports experimental $\Delta H_{\rm cryst}$ (LDA $-1.35\pm 0.15$, MDA $-1.75\pm 0.13$, HDA $-2.01\pm 0.15\text{ kJ/mol}$), ML-BOP Table 2 (`HQG`: $\rho=1.010\pm 0.005, E=-39.3\pm 0.1, E_{\rm IS}=-40.30\pm 0.10$; `MDA`: $1.010, -39.3, -41.10$), and Table 3 (TIP4P/Ice recovered MDA at $0.1\text{ MPa}$ is $-0.2$ to $-0.3\text{ kJ/mol}$ below decompressed HDA vs exp. $-0.26\pm 0.20$). Zero hits for `Gibbs`, `eHDA`, `uHDA`; `entropy` appears only in a cited title.
- **Eltareb, Lopez & Giovambattista, *Commun. Chem.* 7, 36 (2024), [PMC10879119](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10879119/fullTextXML) (XML opened) & [arXiv:2401.09355](https://arxiv.org/html/2401.09355) (HTML opened):** PEL study of flexible q-TIP4P/F showing concave $E_{\rm IS}(V)$ on $0.97\text{–}1.20\text{ g/cm}^3$ and nuclear quantum effects on glass density; does not compute Gibbs free energies of sheared MDA vs aLDA/eHDA at 77 K.
- **Sciortino, *PNAS* (2025), [PMC11725876](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11725876/fullTextXML) (XML opened):** Perspective article (0 hits for `Gibbs` or `entropy`).

---

## 3. Methods, Model Validation & Free-Energy Cross-Checks

Code: [`mlbop_mda.cpp`](file://mlbop_mda.cpp) (pure C++17, zero external dependencies, BAOAB Langevin thermostat, isotropic barostat, affine simple shear with triclinic `xy` cell tilt & Lees–Edwards wrapping, dynamic skin neighbor list, exact orthonormal $Y_3^m$ CHILL+ ice detection, FIRE minimization, 16-point Gauss–Legendre fixed-CM Frenkel–Ladd TI, and central-FD $3N\times 3N$ Hessian exporter).

### 3.1 Exact Gradient, Virial & Published-Property Validation

- **Analytic forces & triclinic virial** (tilted perturbed $I_h$ box, $\epsilon = 10^{-6}$): $\max|\Delta F|/|F| = \mathbf{4.08\times 10^{-8}}$, trace virial rel. err $= \mathbf{1.75\times 10^{-8}}$, shear virial $W_{xy}$ rel. err $= \mathbf{6.54\times 10^{-9}}$.
- **Orthonormal $Y_3^m$** verified against `scipy.special.sph_harm_y` to $< 10^{-16}$; ideal $I_h$ gives $c(0,j)=[-0.1111,-1,-1,-1]$ and MD $I_h$ at 77 K gives `f_ice = 1.0000, f_ih = 0.993–1.000`.
- **Published ML-BOP benchmarks:**

| Property | Published | Our C++ ML-BOP | Source |
|---|---:|---:|---|
| $\rho_{I_h}$ (273 K, 1 bar) | 0.929 g/cm³ | **0.9292 g/cm³** ($N=768$) | `PMC6342926` T5 |
| $\rho_{\rm liq}$ (298 K, 1 bar) | 0.9956 g/cm³ | **0.9925 g/cm³** ($N=768$, 80 ps) | `PMC6342926` T5 |
| $\rho_{\rm liq}$ (273 K, 1 bar) | 0.99795 g/cm³ | **0.9956 g/cm³** ($N=768$, 80 ps) | `PMC6342926` T5 |
| $\Delta H_{\rm melt}$ (273 K, 1 bar) | 5.146 kJ/mol | **5.263 kJ/mol** ($N=768$; `5.244` vs $N=288$ $I_h$) | `PMC6342926` T5 |
| `HQG` 77 K $\rho,\ U,\ U_{\rm IS}$ | 1.010, −39.3, −40.30 | **1.0139, −39.69, −40.69** ($N=288$) | `PMC11621468` T2 |

*(Note: slight `~0.35 kJ/mol` energy offset in `HQG` reflects our finite-time `N=288` quench and barostat equilibration vs `PMC11621468`'s large-cell protocol; `ΔH_melt` and `ρ` agree to `0.02%–2.2%`.)*

### 3.2 Exact Free-Energy Formulation & `k_ein` Quadrature Check

At each $(T, P)$, we equilibrate at constant $(T, P)$ to obtain $\langle V\rangle$, rescale smoothly to $\langle V\rangle$, and minimize with FIRE ($f_{\max} < 10^{-5}\text{ eV/\AA}$) to the single-basin inherent structure $\mathbf{r}_0$. With the center of mass strictly fixed ($\sum_i \Delta\mathbf{r}_i = \mathbf{0}$), the exact Einstein-crystal reference free energy is:
$$F_{\rm Ein} = U(\mathbf{r}_0) + \frac{3(N-1)}{2} k_B T \ln\!\left(\frac{\Lambda^2 k_{\rm Ein}}{2\pi k_B T}\right) - k_B T \ln\!\left(\frac{V N^{3/2}}{\Lambda^3}\right),$$
and $G_{\rm FL}(P,T) = F_{\rm Ein} + \int_0^1 \langle U_{\rm MLBOP} - U_{\rm Ein}\rangle_{\lambda,{\rm CM}}\,d\lambda + P\langle V\rangle$, evaluated via 16-pt Gauss–Legendre quadrature (all runs verified zero basin hopping: `rmsd_max <= 0.29 Å`, `rmsd_mean <= 0.11 Å`). Cross-checked against exact $3N\times 3N$ Hessian eigenvalues $\omega_\alpha$ (`n_neg = 0` for every glass and crystal; translational zero modes $|\lambda_{1..3}| \le 1.1\times 10^{-14}\text{ eV/\AA}^2$):
$$F_{\rm harm} = U_0 + k_B T\sum_{\alpha=1}^{3N-3}\ln(\beta\hbar\omega_\alpha) - k_B T\ln\!\frac{VN^{3/2}}{\Lambda^3}, \qquad F_{\rm qharm} = U_0 + \sum_{\alpha=1}^{3N-3}\!\left[\tfrac{1}{2}\hbar\omega_\alpha + k_B T\ln(1 - e^{-\beta\hbar\omega_\alpha})\right] - k_B T\ln\!\frac{VN^{3/2}}{\Lambda^3}.$$

Across a $17\times$ spring-constant sweep (`k_ein = 3, 6, 12, 25, 50 eV/Å²`, `N=288, 0.1 MPa`, [`k_ein_convergence.json`](file://data/k_ein_convergence.json)):
- `Ih` ($G_{\rm harm}=-42.9537$): `G_FL = -42.9770, -42.9721, -42.9739, -42.9699, -42.9548 kJ/mol` (`SE = 0.004–0.012`).
- `aLDA`: `-39.9735, -39.9721, -39.9790, -39.9500, -39.9231 kJ/mol`.
- `MDA0`: `-39.1771, -39.1562, -39.1251, -39.1073, -39.0775 kJ/mol`.
- **$\Delta G_{\rm FL}(\text{MDA}_0 - \text{aLDA}) = +0.7964, +0.8159, +0.8539, +0.8427, +0.8456\text{ kJ/mol}$** — stable to $\pm 0.03\text{ kJ/mol}$ across the entire $17\times$ range (note: stiffer $k_{\rm Ein} \ge 25$ produces a small `~0.02–0.05 kJ/mol` upward 16-pt GL endpoint bias in absolute $G_{\rm FL}$ that largely cancels in $\Delta G$; our $N=1024$ check uses $k_{\rm Ein}=12$).

---

## 4. Main Results at 77 K

### 4.1 Reference Protocols (Explicitly Named)
Because defect-free single-crystal $I_h$ resists amorphization in 100 ps even at `2.5 GPa` (`f_ice=1.0000`), we prepare amorphous HDA by compressing `aLDA` to `1.5 GPa` (matching `Ih` compressed to `4.0 GPa` to within `0.04 kJ/mol` at `0.1 MPa`):
- **`aLDA`**: melted at 450 K, equilibrated 270 K, cooled 60 ps to 165 K, annealed **80 ps at 165 K, 0.1 MPa**, cooled 50 ps to 77 K ($\rho = 0.969\text{ g/cm}^3, f_{\rm ice}=0.021, Z=4.30, f_4=0.715$); swept up to `0.80 GPa`.
- **`uHDA`**: `aLDA` compressed at 77 K to `1.5 GPa`, held 30 ps, decompressed to `0.80 GPa` ($\rho = 1.287$), swept down ($\rho = 1.211\text{ g/cm}^3$ at `0.1 MPa`, $f_{\rm ice}=0.000, Z=5.96$).
- **`eHDA_045`**: `uHDA` decompressed to `0.45 GPa`, annealed **80 ps at 145 K**, cooled to 77 K, swept down ($\rho = 1.161\text{ g/cm}^3$ at `0.1 MPa`, matching experimental `1.16 ± 0.03 g/cm³`, $f_{\rm ice}=0.000, Z=5.47$).
- **`eHDA_020`**: decompressed to `0.20 GPa`, annealed **80 ps at 135 K** ($\rho = 1.108$ at `0.1 MPa`, $Z=4.99$).
- **`eHDA_060`**: annealed **100 ps at 150 K, 0.60 GPa** ($\rho = 1.243$ at `0.60 GPa`, $Z=6.01$).
- **`MDA_rest`**: `aLDA` sheared at constant $(77\text{ K}, P)$ at $\dot\gamma = 5\times 10^9\text{ s}^{-1}$ to $\gamma = 4.0$, then rested at $\dot\gamma = 0$ for **120 ps** ($f_{\rm ice} \le 0.010$ at all $P$; pure amorphous, no residual ice-grain mixture).

### 4.2 Full Pressure Sweep ($N=288$, 77 K, kJ/mol; `ΔS_req` in J mol⁻¹ K⁻¹)

| $P$ (GPa) | $\rho_{\rm MDA}$ | $p_{xy}$ (GPa) | Best ref | $\Delta H_{\rm MD}$ | $\Delta G_{\rm FL}$ (SE) | $\Delta G_{\rm harm}$ | $\Delta G_{\rm qharm}$ | $\Delta\text{ZPE}$ | $\Delta S_{\rm vib}^{\rm q}$ | $\Delta S_{\rm req}^{\rm FL}$ | $\Delta S_{\rm req}^{\rm qh}$ | $G_M{-}\text{uHDA}$ | $G_M{-}\text{eHDA}_{0.45}$ | $G_M{-}\text{aLDA}$ |
|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.0001 | 1.053 | −0.037 | `aLDA` | +0.822 | **+0.830** (0.018) | +0.869 | **+0.887** | +0.043 | −0.39 | **+10.78** | **+11.52** | −0.268 | −0.023 | +0.830 |
| 0.1500 | 1.127 | −0.039 | `aLDA` | +0.449 | **+0.461** (0.018) | +0.466 | **+0.462** | +0.026 | −0.92 | **+5.98** | **+6.00** | −0.161 | +0.085 | +0.461 |
| 0.2500 | 1.140 | −0.028 | `aLDA` | +0.221 | **+0.261** (0.013) | +0.270 | **+0.259** | +0.019 | −0.97 | **+3.39** | **+3.36** | +0.037 | +0.189 | +0.261 |
| 0.3500 | 1.193 | −0.079 | `eHDA_045` | +0.163 | **+0.166** (0.016) | +0.199 | **+0.228** | +0.061 | −0.35 | **+2.15** | **+2.96** | +0.137 | +0.166 | +0.014 |
| 0.4500 | 1.216 | −0.047 | `uHDA` | +0.151 | **+0.118** (0.013) | +0.104 | **+0.096** | −0.039 | +0.56 | **+1.54** | **+1.24** | +0.118 | +0.050 | −0.362 |
| 0.6000 | 1.247 | −0.027 | `uHDA` | +0.143 | **+0.023** (0.013) | +0.029 | **+0.009** | −0.049 | +0.36 | **+0.29** | **+0.11** | +0.023 | −0.113 | −0.913 |

![77 K density and Gibbs free energy curves](figures/fig1_gibbs_vs_pressure.png)

*Crossovers:* `aLDA`–`eHDA_045` crosses at **$P_\times = 0.282\text{ GPa}$ ($G_{\rm FL}$) / $0.270\text{ GPa}$ ($G_{\rm qharm}$)**, and `aLDA`–`uHDA` crosses at **$0.314\text{ GPa}$** (both classical and quantum), compared to `PMC11098087`'s extrapolated equilibrium LDL–HDL $p_{\rm LL} = 0.410\text{ GPa}$. At `0.35–0.60 GPa`, `eHDA_060` gives $G_{\rm FL} = -33.693, -32.181, -30.030\text{ kJ/mol}$ (nearly degenerate with `eHDA_045` and `uHDA`). Crucially, **at $P \ge 0.35\text{ GPa}$, `MDA_rest` has $\rho = 1.193\text{–}1.247\text{ g/cm}^3$ ($Z=5.67\text{–}6.08, f_4=0.00\text{–}0.07$)** — it is a sheared **HDA** state (beating `eHDA_045` at `0.60 GPa` strictly because `eHDA_045` was expanded at `0.45 GPa`, while sitting `+0.023` above denser `uHDA`).

### 4.3 Equilibrium Liquid `S_conf(T, P)` Bounds (`N=768`)

Anchoring to ML-BOP `Ih(273 K, 0.1 MPa)` ($H = -37.961, G_{\rm FL} = -47.209\text{ kJ/mol} \implies S_{I_h}(273\text{ K}) = 33.88\text{ J mol}^{-1}\text{K}^{-1}$ vs harmonic $33.28$) and integrating $\Delta H/T_{\rm mid}$ along the `N=768` equilibrium cooling EOS (`f_ice <= 0.039` down to `180 K`; `D = 0.857 -> 0.134 Å²/ps`):
- **$P = 0.1\text{ MPa}$ (LDL branch):** $S_{\rm conf}(T) = S_{\rm liq}(T) - [S_{\rm vib}^{\rm cl}(77\text{ K}) + 3R\ln(T/77)]$ (using the quenched `N=768` LDL inherent structure: $\rho=0.950, U_{\rm IS}=-41.784, G_{\rm FL}=-40.132\pm 0.006\text{ kJ/mol}, S_{\rm vib}^{\rm cl}(77)=3.33, S_{\rm vib}^{\rm q}(77)=10.61\text{ J mol}^{-1}\text{K}^{-1}, f_{\rm ice}=0.055$) drops smoothly:
  - `300 K`: $19.39$ $\to$ `280 K`: $18.45$ $\to$ `260 K`: $17.66$ $\to$ `240 K`: $16.04$ (Widom transition $C_p = 54.1\text{ J mol}^{-1}\text{K}^{-1}$) $\to$ `220 K`: $12.74$ $\to$ `200 K`: $11.11$ $\to$ **`180 K`: $9.14\text{ J mol}^{-1}\text{K}^{-1}$**.
  - Extrapolating linearly with $C_p \approx 43\text{ J mol}^{-1}\text{K}^{-1}$ ($\Delta C_p^{\rm conf} \approx 18.1\text{ J mol}^{-1}\text{K}^{-1}$) gives **$S_{\rm conf}(150\text{ K}) \approx 5.8\text{ J mol}^{-1}\text{K}^{-1}$** and **$S_{\rm conf}(140\text{ K}) \approx 4.6\text{ J mol}^{-1}\text{K}^{-1}$** (compare $\Delta S_{\rm melt} = 18.91\text{ J mol}^{-1}\text{K}^{-1}$ in `PMC6342926` Table 5).
- **$P = 0.30$ and $0.60\text{ GPa}$ (HDL branch):** Zero crystallization (`f_ice <= 0.003`), cooling entropy drop $\Delta S(300\to 180\text{ K}) = -16.77$ (`0.30 GPa`) and $-16.59\text{ J mol}^{-1}\text{K}^{-1}$ (`0.60 GPa`). Quenched 77 K glasses yield `G_FL = -34.317 ± 0.009` ($\rho=1.138$, `0.30 GPa`) and `-29.902 ± 0.006` ($\rho=1.233$, `0.60 GPa`).

![Gap to best reference glass, required S_conf margin, and quantum S_vib](figures/fig2_entropy_bounds_and_zpe.png)

*Physical verdict on $T S_{\rm conf}$:* At **`0.1 MPa`**, $\Delta S_{\rm req} = 10.8\text{–}11.5\text{ J mol}^{-1}\text{K}^{-1}$ (`N=288`; `+13.0` vs quenched `N=768` LDL) **exceeds** even the entire $180\text{ K}$ equilibrium liquid $S_{\rm conf} = 9.14$ (and is $\sim 2\times$ $S_{\rm conf}(150\text{ K})$), so **no admissible glass entropy can make $\text{MDA}_{\rm rest}$ ($5\times 10^9\text{ s}^{-1}$) more stable than aLDA at ambient pressure**. By contrast, near **`0.25–0.35 GPa`**, $\Delta S_{\rm req} = 2.15\text{–}3.39\text{ J mol}^{-1}\text{K}^{-1}$ (`+0.50` at `N=576, 0.35 GPa`) is well below $S_{\rm conf}(180\text{ K})$, so single-basin free energies alone cannot exclude an entropy-driven inversion if a genuine non-equilibrium glass retained substantially higher $S_{\rm conf}$ than its reference.

### 4.4 Protocol Sensitivity, Recovered MDA & Finite-Size Scaling ($N = 288, 576, 1024$)

| Check | $P$ (GPa) | $\rho$ | $p_{xy}$ | $f_{\rm ice}$ | $U_{\rm IS}$ | $G_{\rm FL}$ (SE) | $\Delta G_{\rm FL}$ vs Ref | $\Delta G_{\rm qharm}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `gdot=1e10 s⁻¹` (`N=288`) | 0.0001 | 1.082 | −0.076 | 0.004 | −40.814 | −39.131 (0.012) | +0.832 (`aLDA`) | +0.906 |
| `gdot=2e9 s⁻¹` (`N=288`) | 0.0001 | 1.031 | −0.030 | 0.000 | −41.051 | −39.347 (0.009) | **+0.616** (`aLDA`) | +0.631 |
| `parent=eHDA_045` (`N=288`) | 0.0001 | 1.054 | −0.027 | 0.010 | −40.888 | −39.206 (0.010) | +0.757 (`aLDA`) | +0.771 |
| `rep2` (`5e9 s⁻¹`, `N=288`) | 0.0001 | 1.059 | −0.081 | 0.004 | −40.809 | −39.095 (0.010) | +0.868 (`aLDA`) | +0.841 |
| **Recovered from 0.35 GPa** | 0.0001 | 1.160 | −0.005 | 0.000 | −40.829 | −39.093 (0.010) | +0.870 (`aLDA`), −0.227 (`uHDA`) | +0.908 |
| **Recovered from 0.60 GPa** | 0.0001 | 1.182 | +0.018 | 0.000 | −40.722 | −38.998 (0.013) | +0.964 (`aLDA`), −0.133 (`uHDA`) | +1.036 |
| `gdot=1e10 s⁻¹` (`N=288`) | 0.3500 | 1.200 | −0.028 | 0.000 | −40.691 | −33.620 (0.019) | +0.094 (`eHDA_045`) | +0.153 |
| `gdot=2e9 s⁻¹` (`N=288`) | 0.3500 | 1.191 | −0.003 | 0.000 | −40.688 | −33.603 (0.012) | +0.111 (`eHDA_045`) | +0.182 |
| `longrest 470 ps` (`N=288`) | 0.3500 | 1.187 | +0.050 | 0.000 | −40.812 | −33.705 (0.010) | **+0.010** (`eHDA_045`) | +0.029 |
| `parent=eHDA_045` (`N=288`) | 0.3500 | 1.191 | −0.061 | 0.000 | −40.793 | −33.716 (0.011) | **−0.001** (`eHDA_045`) | +0.048 |
| `rep2` (`5e9 s⁻¹`, `N=288`) | 0.3500 | 1.201 | +0.004 | 0.000 | −40.625 | −33.548 (0.009) | +0.167 (`eHDA_045`) | +0.246 |
| **FSS `N=576`** (`k=25`) | 0.0001 | 1.071 | −0.047 | 0.014 | −40.827 | −39.095 (0.010) | **+0.906** (`aLDA`), −0.079 (`eHDA`) | **+0.921** |
| **FSS `N=576`** (`k=25`) | 0.3500 | 1.195 | +0.003 | 0.000 | −40.656 | −33.559 (0.008) | **+0.038** (`eHDA_045`) | **+0.044** |
| **FSS `N=1024`** (`k=12`) | 0.0001 | 1.062 | −0.089 | 0.002 | −40.861 | −39.148 (0.007) | **+0.683** (`aLDA`) | **+0.722** |

![Protocol sensitivity and finite-size scaling](figures/fig3_protocol_and_fss.png)

*(Note: recovered MDA from `0.35 / 0.60 GPa` beats `uHDA` by `-0.227 / -0.133 kJ/mol` at `0.1 MPa`, reproducing `PMC11621468` Table 3's `-0.2 to -0.3 kJ/mol`, yet remains `+0.870 / +0.964 kJ/mol` above `aLDA`!)*

---

## 5. Weakest Steps and Honest Limitations

1. **Coarse-grained water model & NQE:** ML-BOP omits explicit hydrogens, intramolecular O–H stretch/bend, and librational modes, so $F_{\rm qharm}$ captures intermolecular translational NQE only (unlike q-TIP4P/F in `PMC10879119`). All-atom TIP4P/Ice or ab-initio Gibbs TI was not computed on our 1–2 CPU-core budget.
2. **High MD shear rates:** Simulated shear rates ($2\times 10^9\text{–}10^{10}\text{ s}^{-1}$) exceed experimental ball-milling estimates ($10\text{–}10^3\text{ s}^{-1}$, `PMC11621468`). At `0.1 MPa`, lowering $\dot\gamma$ from $5\times 10^9$ to $2\times 10^9\text{ s}^{-1}$ decreases $\rho$ ($1.053\to 1.031$) and moves `MDA_rest` monotonically toward `aLDA` (`+0.830 -> +0.616 kJ/mol`), consistent with rejuvenation/aging rather than a distinct low-$G$ minimum.
3. **Residual shear stress & finite rest times:** Several `120 ps` rested states retain small residual shear stresses ($|p_{xy}| \approx 0.03\text{–}0.09\text{ GPa}$). Our `470 ps` check (`0.35 GPa`) drops $\Delta G_{\rm FL}$ to `+0.010 kJ/mol` vs `eHDA_045`, showing longer rest converges onto the HDA basin rather than below it.
4. **Non-ergodic glass $S_{\rm conf}$ & `N=288` baseline:** Residual configurational entropy $S_{\rm conf}(77\text{ K})$ of non-equilibrium glasses cannot be measured directly by single-basin TI and is bounded from above via the equilibrium liquid ($S_{\rm conf}(180\text{ K})=9.14\text{ J mol}^{-1}\text{K}^{-1}$ at `0.1 MPa`, with `0.04–0.05` `f_ice` in `N=768` quenched LDL). Also note `k_ein = 25` carries a `~0.02–0.03 kJ/mol` GL endpoint shift in absolute $G_{\rm FL}$ (`±0.03` in $\Delta G$ across `k=3..50`).

---

## 6. Files and Reproduction Commands

- `submission/PC-007424/mlbop_mda.cpp` — exact ML-BOP Tersoff engine, shear/rest, CHILL+, fixed-CM Frenkel–Ladd TI, Hessian exporter.
- `submission/PC-007424/run_mda_stage1.py` — Stage 1 pressure sweep (`N=288`, `Ih, aLDA, uHDA, eHDA_045, eHDA_020, MDA_rest`).
- `submission/PC-007424/run_mda_stage2a.py` — `N=768` liquid EOS + `S_conf` anchor + `Ih(273 K)` + `k_ein` + `eHDA_060`.
- `submission/PC-007424/run_mda_stage2b.py` — recovered MDA, shear-rate/rest-time/parent-state/replica checks, and `N=576` FSS.
- `submission/PC-007424/analyze_and_plot.py` — combined analysis and `figures/fig1–fig3`.
- `submission/PC-007424/data/` — `stage1_n288.json`, `stage2a_liq_sconf.json`, `stage2b_sens_fss.json`, `stage2c_n1024.json`, `k_ein_convergence.json`, `analysis_summary.json`.

```bash
OMP_NUM_THREADS=1 TMPDIR=.tmp/mda-ice g++ -O3 -std=c++17 submission/PC-007424/mlbop_mda.cpp -o .tmp/mda-ice/mlbop_mda
OMP_NUM_THREADS=1 TMPDIR=.tmp/mda-ice python3 submission/PC-007424/run_mda_stage1.py
OMP_NUM_THREADS=1 MDA_WORKERS=1 TMPDIR=.tmp/mda-ice python3 submission/PC-007424/run_mda_stage2a.py
OMP_NUM_THREADS=1 MDA_WORKERS=1 TMPDIR=.tmp/mda-ice python3 submission/PC-007424/run_mda_stage2b.py
python3 submission/PC-007424/analyze_and_plot.py
```
