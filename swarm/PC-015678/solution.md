# PC-015678: Nonlocal Penetration Depth of Clean Sr$_2$RuO$_4$ with Mixed Horizontal and Vertical Gap Nodes

## 1. Executive Summary and Verdict

**Verdict: `result`**

Using a converged 3D $k_z$-warped three-band ($\alpha, \beta, \gamma$) tight-binding model of $\text{Sr}_2\text{RuO}_4$ calibrated to ARPES Fermi surfaces and Fermi velocities (Røising, Kreisel, and Andersen, PRB 110, 094511 (2024) [arXiv:2404.19365] with interlayer warping terms from Jerzembeck et al.), we compute the exact clean-limit Matsubara nonlocal electromagnetic kernel $\tilde{K}_{xx}(\tilde{q}_y; T)$ and in-plane penetration depth shift $\Delta\lambda(T)/\lambda_0$ down to $0.04\,T_c$ for both specular and diffuse boundary conditions, with self-consistent zero-temperature Pippard renormalization fixing $\lambda(0) = 134.0\text{ nm}$. We compare all calculations quantitatively against the digitized high-purity single-crystal data of Landaeta et al. (PRB 110, L100503 (2024) [arXiv:2312.05129], $T_c = 1.5\text{ K}$, $\kappa_0 = 1.92$) and cross-check low-energy quasiparticle density of states (DOS) slopes against NishiZaki et al. (2000) specific heat ($C_s(T) = 52.7\,T^2\text{ mJ mol}^{-1}\text{ K}^{-3}$, $\Delta_{\rm eff}^{\rm SH} \approx 0.204\text{ meV}$).

### Main Conclusions

1. **Exact analytical classification of mixed nodes (specular and diffuse):**
   - For a horizontal line node on a cylindrical Fermi surface, we prove the exact identity $I(y) = \frac{4}{\pi}\int_{\arcsin y}^{\pi/2}\cos^2\theta\sqrt{1 - y^2/\sin^2\theta}\,d\theta = (1-y)^2$, confirming Eq. (S23) of arXiv:2312.05129.
   - Diffuse boundary scattering suppresses the leading low-$T$ Kosztin–Leggett vertical-node coefficient by an **exact factor of $1/2$**: $\frac{\pi\sqrt{2}}{6}\kappa_0(k_BT/\Delta_0)^2$ (diffuse) vs $\frac{\pi\sqrt{2}}{3}\kappa_0(k_BT/\Delta_0)^2$ (specular).
   - **Nonlocal regularization dichotomy for crossing nodes:** Although $B_{1g}\times H$ ($\cos 2\theta \sin(k_z/2)$) and $B_{2g}\times H$ ($\sin 2\theta \sin(k_z/2)$) share the exact same local DOS $\rho(\omega)/\rho_F \simeq \frac{2}{\pi}\frac{\omega}{\Delta_0}\ln(16\Delta_0/\omega)$, their nonlocal kernels diverge sharply:
     - $B_{1g}\times H$ (crossing at $\theta = \pi/4$, where $v_{F,y}\neq 0$): nonlocality suppresses the crossing contribution to $q^{-2}$, eliminating the putative double logarithm and leaving a single log, $\lim_{T\to 0}\Delta\lambda^{(B_{1g}\times H)}/\Delta\lambda^{(H)} = 1 + 1/\sqrt{2} \approx 1.7071$ (numerically `1.8506` at $T = 0.005\,T_c$; kernel ratio collapses from `4.245` at $\tilde{q}=0$ to `1.038` at $\tilde{q}=1$).
     - $B_{2g}\times H$ (crossing at $\theta = 0$, where $v_{F,y}=0$, $\alpha=0$): the crossing remains unprotected from nonlocality (kernel ratio explodes from `4.245` at $\tilde{q}=0$ to `60.496` at $\tilde{q}=1$), yielding a nearly $T$-linear response ($p_{\rm eff} = 1.05\text{–}1.12$). Likewise, nematic $E_g$ $d_{yz}$ ($\mathbf{j}\parallel\hat{y}$) remains strictly $T$-linear ($p_{\rm eff} = 1.00$).

2. **Which mixed vertical+horizontal node structures are compatible with Landaeta et al. (primary specular BC, $T/T_c \le 0.50$, $N=20$, baseline $\sigma_i = \sqrt{0.005^2 + (0.05 y_i)^2}$, joint SH window $\Delta_{\rm eff}^{\rm SH} \in [0.174, 0.234]\text{ meV}$)?**
   - **Sheet-weight orthogonality** drives the selection: $(\alpha,\beta,\gamma)$ carry **DOS fractions $(15.0\%, 24.9\%, 60.1\%)$** but **superfluid fractions $(23.2\%, 46.9\%, 29.9\%)$**. Because the $\gamma$-sheet Van Hove velocity minimum ($v_F \approx 0.22\text{ eV\AA}$) sits at the gapped antinode of $B_{1g}$ $\cos 2\theta$, $\Delta_{\rm eff}^{\rm SH}$ is **10.0% larger** for pure vertical nodes than for horizontal nodes at equal $\Delta_0$ (`0.2750` vs `0.2493` meV at $\Delta_0=0.250$ meV).
   - **Compatible (broadly):** **Band-selective `VVH`** (vertical on $\alpha,\beta$; horizontal on $\gamma$). *Symmetry note:* `VVH` (like `HVH` and `VHH`) is a **phenomenological band-selective / multi-component node topology, not a single $D_{4h}$/$I4/mmm$ irreducible representation** ($\cos 2\theta$ is $\sigma_h$-even while $\sin(k_z/2)$ is $\sigma_h$-odd, and a single $B_{1g}$ irrep enforces vertical nodes on $\gamma$ as well). Equal-gap $\Delta_0 = 0.26\text{ meV}$ yields $\chi^2_\nu = 0.57$, $\chi^2_{0.3} = 0.55$, tight-noise $\chi^2_{\rm tight}=1.61$, $R_{0.1/0.4} = 1.013$, $p_{\rm eff} = 1.92$, $\Delta_{\rm eff}^{\rm SH} = 0.233\text{ meV}$. STM-motivated `VVH` $(0.35, 0.35, 0.175)\text{ meV}$ gives $\chi^2_\nu = 1.11$, $\Delta_{\rm eff}^{\rm SH} = 0.203\text{ meV}$ (matching NishiZaki `0.204` meV to $0.5\%$). In the 3D grid $(\Delta_\alpha,\Delta_\beta,\Delta_\gamma)\in[0.15,0.40]^3\text{ meV}$, **32/343** points satisfy both $\chi^2_\nu \le 1.5$ and SH (best: `(0.35, 0.26, 0.22)`, $\chi^2_\nu = 0.55$, $\Delta_{\rm eff}^{\rm SH} = 0.221\text{ meV}$).
   - **Marginally compatible:** `HVH` ($\alpha,\gamma$ horizontal, $\beta$ vertical): 1/121 in the 2D $(\Delta_V,\Delta_H)$ map satisfies both $\chi^2_\nu \le 1.5$ and SH (`dV=0.35, dH=0.22`, $\chi^2_\nu = 1.07$, $R_{0.1/0.4} = 1.365$, $p_{\rm eff}=1.69$, $\Delta_{\rm eff}^{\rm SH}=0.230\text{ meV}$). Mild $k_z$-modulation of $B_{1g}$ without true horizontal nodes ($\cos 2\theta(1+r\cos k_z)/(1+|r|)$ for $r\le 0.30$, $\chi^2_\nu=1.37$, or deep-minimum floor $\epsilon_z=0.50$, $\chi^2_\nu=0.64$) also fits.
   - **Excluded jointly under specular BC:** `HVV` fits $\Delta\lambda$ alone ($\chi^2_\nu = 0.67$ at `(0.35, 0.26, 0.26)`) because $\alpha$ carries only $23\%$ of superfluid weight, **but 0/121 (2D) and 0/343 (3D) satisfy specific heat simultaneously** (best SH-compatible 3D point has $\chi^2_\nu = 8.29$). `VHV` (0/121, 0/343), `HHV` (0/121, 0/343), and `VHH` (0/121) fail jointly.
   - **Disfavored / excluded (all-sheet crossing & $E_g$ states, specular BC):** Pure horizontal `H_3b_sin2` (best $\chi^2_\nu=2.04$, $R_{0.1/0.4}=1.755$, $p_{\rm eff}=1.55$), chiral $E_g$ $d_{xz}+id_{yz}$ (best $\chi^2_\nu=4.04$, $\Delta_0=0.45$, $\Delta_{\rm eff}^{\rm SH}=0.346$), $B_{1g}\times H$ crossing states (best in catalog at $\Delta_0=0.60\text{ meV}$: single-plane proxy $\cos 2\theta\sin(k_z/2)$ gives $\chi^2_\nu=3.97$ with $\Delta_{\rm eff}^{\rm SH}=0.184\text{ meV}$ inside SH; exact bct-periodic $\cos 2\theta\sin k_z$ gives $\chi^2_\nu=4.07$, $\Delta_{\rm eff}^{\rm SH}=0.184\text{ meV}$; $\cos 2\theta\cos(k_z/2)$ gives $4.12$; `0.55 meV` gives $4.63$, or $3.39$ with free offset $|\delta_0|\le 0.004$; $(d+ig)\cos(k_z/2)$ gives $4.75$), accidental horizontal crossing $B_{1g}(1+r\cos k_z)/(1+|r|)$ ($\chi^2_\nu=10.63$ at $r=1.0$ quadratic touching with $p_{\rm eff}=1.17$, $D_{\rm SH}=0.116$; $\chi^2_\nu=4.54$ at $r=1.5$ split linear crossings with $p_{\rm eff}=2.00$, $D_{\rm SH}=0.262$, tested up to $\Delta_0=1.25\text{ meV}$), $B_{2g}$ interlayer $\sin(k_x/2)\sin(k_y/2)\cos(k_z/2)$ ($\chi^2_\nu\ge 58.5$), nematic $E_g$ $d_{xz}$ ($\chi^2_\nu\ge 9.60$), $d_{xz}+d_{yz}$ ($\chi^2_\nu=56.85$), $d_{yz}$ ($\chi^2_\nu\ge 107.15$), and $s'+iE_g$ point nodes ($\chi^2_\nu=13.1\text{–}21.9$, $p_{\rm eff}=2.29\text{–}2.38$).

3. **Critical boundary-condition sensitivity (FIB-milled ~100 nm amorphous layer):**
   Landaeta et al. report an amorphous layer of thickness $\sim 100\text{ nm} \approx \lambda_0$ on their FIB-milled sphere. Under **diffuse** scattering, the published specular baseline `V_Roising` $(0.35, 0.35, 0.175)$ **fails** ($\chi^2_\nu = 9.11$) because diffuse scattering halves the screening suppression. By contrast, `DIFF_VVH_0228` ($\chi^2_\nu=0.52$, $\Delta_{\rm eff}^{\rm SH}=0.204$), `DIFF_HVH` ($\chi^2_\nu=0.49$, $\Delta_{\rm eff}^{\rm SH}=0.214$), `DIFF_VHH` ($\chi^2_\nu=0.89$, $\Delta_{\rm eff}^{\rm SH}=0.225$), and `DIFF_V_0228` ($\chi^2_\nu=0.64$, $\Delta_{\rm eff}^{\rm SH}=0.251$) all fit simultaneously — while **all-sheet crossing, chiral $E_g$, and nematic $E_g$ states remain disfavored/excluded** (`DIFF B1g×H`: $\chi^2_\nu\ge 2.43$, $\Delta_{\rm eff}^{\rm SH}=0.145$; `DIFF Eg_chiral`: $\chi^2_\nu\ge 2.44$, $\Delta_{\rm eff}^{\rm SH}=0.288$; `DIFF Eg_nem_dxz`: $\ge 7.73$; `DIFF B2g_bct`: $\ge 10.39$; `DIFF Eg_nem_dyz`: $\ge 48.93$).

---

## 2. Literature Audit and Novelty (through Late 2026)

We opened and read the arXiv LaTeX sources (and extracted vector PDF figures where needed) for all listed references, plus searched journals/arXiv through December 2026:

- **Landaeta et al., PRB 110, L100503 (2024) [arXiv:2312.05129]:** Extracts $H_{c1}(T)$, $H_{c2}(T)$, $\lambda_0 = 134\text{ nm}$, $\xi_0 = 70\text{ nm}$, $\kappa_0 = 1.92$ on a $470\,\mu\text{m}$ FIB-milled sphere down to $0.04\,T_c$. Compares single-band cylindrical vertical-only and horizontal-only nonlocal curves (specular BC, $K(q;0)=1$). Explicitly leaves open: *"For mixed order parameters with both types of node, explicit calculations of $\Delta\lambda/\lambda_0$ would be required to determine whether or not the predictions are compatible within experimental error with our data."*
- **Røising, Kreisel, and Andersen, PRB 110, 094511 (2024) [arXiv:2404.19365]:** Builds a three-band tight-binding model (with $k_z$-warping terms $t_7, t_{15}, t_{16}$ taken from Jerzembeck et al., though fixing $k_z=0$ in all calculations) and evaluates two 2D $B_{1g}$ vertical-node gaps. Does **not** evaluate horizontal or mixed vertical+horizontal nodes, diffuse BC, or specific-heat cross-checks.
- **Yakovlev, Kartsonas, and Sonier, arXiv:2501.14876 (2025):** Reanalyzes $\mu\text{SR}$ vortex-state data; reconciles datasets with limiting $\lambda_{ab}\propto T^2$ and notes uncertainties in absolute $\lambda_{ab}$ extraction from an atypical square vortex lattice. No mixed-node nonlocal calculation.
- **Csire et al., arXiv:2604.06706 (resubmitted Dec 2026):** Directional soft point-contact Andreev-reflection spectroscopy finding a zero-bias conductance peak on $(001)$ surfaces and gapped spectra along $[100]/[110]$, arguing for inter-orbital pairing with a **horizontal line node at $k_z=0$** (possibly coexisting with in-plane gap anisotropy or vertical line nodes). Makes the present mixed-node penetration-depth test directly timely.
- **Mueller et al., PRB 110, L100502 (2024):** Scanning SQUID under uniaxial strain across the Van Hove singularity; observes $T^2$ response consistent with nonlocal effects; no mixed-node nonlocal calculation.
- **Kusunose and Sigrist, EPL 60, 281 (2002) [cond-mat/0205050]:** Analytical/multigap horizontal-node penetration depth showing $T^2\ln T$ in the London limit and orbital-dependent superconductivity; does not treat realistic 3D mixed vertical+horizontal topologies against Landaeta et al.'s clean-limit data.
- **No published paper** through late 2026 reports the 3D multiband nonlocal penetration depth calculation for mixed vertical+horizontal line-node topologies in $\text{Sr}_2\text{RuO}_4$ or the crossing-node nonlocal regularization dichotomy established here.

*Minor errata observed in opened references:*
1. In arXiv:2404.19365 Eq. (1), the second denominator factor reads $\tilde{q}^2 + 1 + \delta\tilde{K}(\tilde{q};T)$ instead of the exact $\tilde{q}^2 + \tilde{K}(\tilde{q};0) + \delta\tilde{K}(\tilde{q};T) = \tilde{q}^2 + \tilde{K}(\tilde{q};T)$; Eq. (1) text also writes $\tanh(1.74\sqrt{T/T_c - 1})$ instead of $\tanh(1.74\sqrt{T_c/T - 1})$. Moreover, Tables I–II report DFT-scale hoppings whose dimensionless $|\nabla_{\mathbf{k}}\xi|$ (in meV) equals the ARPES Fermi velocities plotted in Fig. 2 (in eV·Å) directly—i.e., dividing Tables I–II by $Z^{-1} = a = 3.869\,\text{\AA}$ reproduces Fig. 2 ($v_\beta(0)=0.791$, $v_\gamma(0)=0.228$, $\bar{v}_F=0.496$ vs reported `0.498` eV·Å), Sommerfeld $\gamma_{\rm SH} = 38.9\text{ mJ mol}^{-1}\text{ K}^{-2}$, and dHvA masses $(4.0, 6.5, 15.7)\,m_e$.
2. In arXiv:2312.05129 `FIG4.pdf`, panel (b) matches Eq. (S26) to RMS $8\times 10^{-5}$, whereas panel (c) plots noticeably steeper/higher curves (`hc = 0.0870` vs `hb = 0.0469` at $T/T_c = 0.20$; `vc = 0.0348` vs `vb = 0.0300`). In SI, using $\alpha = 52.7\text{ mJ mol}^{-1}\text{ K}^{-3}$ and $\gamma = 37.5\text{ mJ mol}^{-1}\text{ K}^{-2}$ gives $\frac{27\zeta(3)}{\pi^2}\frac{\gamma}{\alpha} = 2.340\text{ K} = 0.2016\text{ meV}$ ($2\Delta_0/k_BT_c = 3.12$, quoted as `3.16` $\leftrightarrow 0.2042\text{ meV}$ in SI).

---

## 3. Formalism and Exact Analytical Results

### 3.1 Multiband Nonlocal Electromagnetic Kernel

For a magnetic field $\mathbf{B}\parallel\hat{z}$ decaying along $y>0$ with screening current $\mathbf{j}\parallel\hat{x}$ ($\mathbf{q} = q_y\hat{y}$), the clean-limit dimensionless Matsubara kernel (normalized so $\tilde{K}(0;0)=1$) is
$$\tilde{K}(\tilde{q}; T) = 2\pi k_B T \sum_{n=0}^{\infty} \left\langle \frac{v_{F,x}^2}{\langle v_{F,x}^2\rangle_{\rm FS}} \frac{|\Delta_{\mathbf{k}}(T)|^2}{\sqrt{\omega_n^2 + |\Delta_{\mathbf{k}}(T)|^2}\left(\omega_n^2 + |\Delta_{\mathbf{k}}(T)|^2 + \alpha_{\mathbf{k}}^2\right)} \right\rangle_{\rm FS},$$
where $\omega_n = \pi k_B T (2n+1)$, $\alpha_{\mathbf{k}} = \frac{1}{2}\tilde{q}|v_{F,y}(\mathbf{k})|/\lambda_L$ (with $\tilde{q} = q_y\lambda_L$, $v_F$ in $\text{meV\AA}$, $\lambda_L$ in $\text{\AA}$), and $\langle A \rangle_{\rm FS} = \rho_F^{-1}\sum_{b\in\{\alpha,\beta,\gamma\}}\int_{S_{F,b}} \frac{dS}{(2\pi)^3 v_F(\mathbf{k})} A(\mathbf{k})$. The analytic $T=0$ kernel is
$$\tilde{K}(\tilde{q}; 0) = \left\langle \frac{v_{F,x}^2}{\langle v_{F,x}^2\rangle_{\rm FS}} \frac{\mathrm{arsinh}(\alpha_{\mathbf{k}}/|\Delta_{\mathbf{k}}(0)|)}{(\alpha_{\mathbf{k}}/|\Delta_{\mathbf{k}}(0)|)\sqrt{1+(\alpha_{\mathbf{k}}/|\Delta_{\mathbf{k}}(0)|)^2}} \right\rangle_{\rm FS}.$$
The penetration depth obeys
$$\frac{\lambda_{\rm spec}(T)}{\lambda_L} = \frac{2}{\pi}\int_0^\infty \frac{d\tilde{q}}{\tilde{q}^2 + \tilde{K}(\tilde{q};T)}, \qquad \frac{\lambda_{\rm diff}(T)}{\lambda_L} = \frac{\pi}{\int_0^\infty \ln\!\left(1 + \tilde{K}(\tilde{q};T)/\tilde{q}^2\right) d\tilde{q}}.$$
For specular BC, $\Delta\lambda/\lambda_L$ is evaluated directly via the difference integral $\frac{2}{\pi}\int_0^\infty \frac{\tilde{K}_0-\tilde{K}_T}{(\tilde{q}^2+\tilde{K}_0)(\tilde{q}^2+\tilde{K}_T)}d\tilde{q}$, canceling UV truncation error to $O(\delta\tilde{K}/q_{\max}^3)$. Crucially, $\lambda_L$ is solved **self-consistently** so that $\lambda(0) = \lambda_L \cdot r_0(\lambda_L) = 134.0\text{ nm}$ (where $r_0 \approx 1.077\text{–}1.128$ is the $T=0$ Pippard renormalization), and we report the exact ratio $\Delta\lambda(T)/\lambda(0) = r_0^{-1}[\lambda(T)-\lambda(0)]/\lambda_L$.

The gap temperature dependence uses $\Delta_b(\mathbf{k},T) = \Delta_b(\mathbf{k},0)\tanh(1.74\sqrt{T_c/T - 1})$. Note that the unrenormalized London penetration depth computed directly from the ARPES-scaled TB model is $\lambda_{0,\rm bare} = 94.4\text{ nm}$ (factor $(134/94.4)^2 = 2.01$ below $134\text{ nm}$, reflecting Fermi-liquid current-vertex renormalization $1+F_1^s/3$ not captured in single-particle $v_F$); we therefore fix experimental $\lambda(0)=134.0\text{ nm}$ as input and also test $\alpha_{\rm scale} = 1.547$ (Røising Eq. (2) convention using $\kappa_0=1.92$, $\Delta_0=0.35\text{ meV}$).

### 3.2 Proof of the Horizontal-Node Kernel Identity $I(y) = (1-y)^2$

In the linearized horizontal-node kernel on a cylinder, averaging over azimuthal angle $\theta$ produces
$$I(y) = \frac{4}{\pi}\int_{\arcsin y}^{\pi/2} \cos^2\theta \sqrt{1 - \frac{y^2}{\sin^2\theta}}\,d\theta = \frac{2}{\pi}\int_{y^2}^1 \frac{\sqrt{(1-t)(t-y^2)}}{t}\,dt \quad (t = \sin^2\theta).$$
Taking the branch of $f(z) = \sqrt{(z-1)(z-y^2)}/z$ behaving as $+1$ at $z\to\infty$ (so $f(0) = -y$ and $f(z) = 1 - \frac{1+y^2}{2z} + O(z^{-2})$), a dogbone contour around $[y^2, 1]$ gives
$$I(y) = 2\left(\frac{1+y^2}{2} - y\right) = (1-y)^2, \qquad \forall\, y\in[0,1]. \quad \blacksquare$$
This yields Landaeta Eq. (S23) $F_h(z) = 1 - \frac{\pi z}{2\ln 2}\int_0^1 dy\,f(\frac{\pi}{2}yz)(1-y)^2$ with large-$z$ expansion $F_h(z) = \frac{\pi}{3\ln 2}z^{-1} - \frac{6\zeta(3)}{\pi^2\ln 2}z^{-2} + O(e^{-\pi z/2})$.

### 3.3 Exact Low-$T$ Asymptotics: Specular vs Diffuse and the Crossing-Node Dichotomy

For a single-band cylinder with $\kappa_0 = \lambda_0/\xi_0$ and $\xi_0 = v_F/(\pi\Delta_0)$:

| Topology | Specular $\Delta\lambda(T)/\lambda_0$ ($T\ll T^*=\Delta_0/\kappa_0$) | Diffuse / Specular ($T\to 0$) |
|---|---|---|
| Vertical $B_{1g}$ ($\cos 2\theta$) | $\frac{\pi\sqrt{2}}{3}\kappa_0\left(\frac{k_BT}{\Delta_0}\right)^2 \approx 1.4810\,\kappa_0\left(\frac{k_BT}{\Delta_0}\right)^2$ | **$1/2$** (exact) |
| Horizontal ($\sin(k_z/2)$) | $\frac{4}{3}\kappa_0\left(\frac{k_BT}{\Delta_0}\right)^2\left[\ln\frac{\Delta_0}{\kappa_0 k_BT} + C_{\rm s}\right]$ | $\to 1/2$ (slow log shift) |
| Crossing $B_{1g}\times H$ ($\cos 2\theta\sin(k_z/2)$) | $\left(\frac{4}{3}+\frac{2\sqrt{2}}{3}\right)\kappa_0\left(\frac{k_BT}{\Delta_0}\right)^2\ln\!\left(\frac{C\Delta_0}{k_BT}\right)$ (**no double log!**) | $\to 1/2$ |
| Crossing $B_{2g}\times H$ ($\sin 2\theta\sin(k_z/2)$) | Unprotected at $\theta=0$ ($\alpha=0$): $\sim \frac{k_BT}{\Delta_0}\ln\frac{\Delta_0}{k_BT}$ | remains $\sim T\ln(1/T)$ |

*Mechanism of the $B_{1g}\times H$ vs $B_{2g}\times H$ dichotomy:* Both have identical local DOS $\rho(\omega)/\rho_F \simeq \frac{2}{\pi}\frac{\omega}{\Delta_0}\ln(16\Delta_0/\omega)$. On the ultra-fine circular cylinder (`build_ultra_fine_cyl_for_asymp(gl=10)`, $0.004\text{-rad}$ node brackets, $\Delta_0 = 0.5\times 3.53\,k_BT_c = 0.2281\text{ meV}$, $\kappa_0 = 1.92$, $\lambda_0 = 134.0\text{ nm}$, `n_mats_min=120`, `n_mats_factor=16.0`, `gap_temp_factor(0.01)`), at $\tilde{q}=0$ and $T=0.01\,T_c$, both give $-\delta\tilde{K}/(-\delta\tilde{K}_H) = 4.2449$. However, the Kusunose–Sigrist $q^{-1}$ tail originates at $\theta \approx 0$, where $v_{F,y} = 0$ ($\alpha = 0$). For $B_{1g}\times H$, $|\cos 2\theta|=1$ at $\theta=0$ while the crossing point sits at $\theta=\pi/4$ ($v_{F,y}\neq 0$), so nonlocality suppresses the crossing singularity to $q^{-2}$: $-\delta\tilde{K}_{B_{1g}\times H}/(-\delta\tilde{K}_H)$ collapses from `4.2449` ($\tilde{q}=0$) to `1.0379` ($\tilde{q}=1.0$; `1.0614` at $\tilde{q}=5.0$), yielding a single log with limiting ratio $\Delta\lambda^{(B_{1g}\times H)}/\Delta\lambda^{(H)} \to 1 + 1/\sqrt{2} = 1.7071$ (`1.8506` numerically at $T=0.005\,T_c$, consistent with $\ln(\Delta_0/T)/\ln(T^*/T) = 1.125$). For $B_{2g}\times H$, the crossing sits *at* $\theta=0$ ($\alpha=0$), so $-\delta\tilde{K}_{B_{2g}\times H}/(-\delta\tilde{K}_H)$ **explodes** from `4.2449` ($\tilde{q}=0$) to `60.4962` ($\tilde{q}=1.0$; `44.2519` at $\tilde{q}=5.0$).

---

## 4. Data Extraction, Tight-Binding Benchmark, and Validation

### 4.1 Vector PDF Extraction (`extract_data.py` $\to$ `data_extracted.json`)
- Extracted Landaeta et al. data from `2312.05129/FIG4.pdf` panels (b) and (c) ($T/T_c \le 0.50$, $N=20$) and panel (a) ($T/T_c > 0.50$, shift $\Delta y_{a\to b} = +0.001322$, std $=0.000294$), total $N=32$ points over $T/T_c \in [0.0363, 0.8685]$. Cross-checked against Røising et al.'s replotted Landaeta markers in `2404.19365/PenetrationDepths.pdf`: $n=23$ overlapping points agree with mean diff `-0.00113`, max $|\text{diff}| = 0.00419$.
- Empirical noise in Landaeta data ($T/T_c \le 0.50$, $N=20$): linear-in-$T^2$ fit gives slope `0.8794`, intercept `-0.00107`, RMS `0.00577`; quadratic-in-$T^2$ RMS `0.00459`. Throughout this report, $\chi^2_\nu$ denotes the mean squared standardized residual $\frac{1}{N}\sum_{i=1}^{N}[(y_i^{\rm mod}-y_i^{\rm exp})/\sigma_i]^2$ (dividing by $N$, e.g. $20$ for $T/T_c\le 0.50$ and $14$ for $T/T_c\le 0.305$ including `0.3013`, rather than $N-k$ with $k=1,2,3$ fitted gap amplitudes). We adopt three error models:
  - **Baseline:** $\sigma_i = \sqrt{0.005^2 + (0.05\,y_i)^2}$ (empirical scatter + $5\%$ $\lambda_0$ uncertainty).
  - **Tight:** $\sigma_i = 0.004$ (pure statistical scatter floor).
  - **Conservative:** $\sigma_i = \sqrt{0.006^2 + (0.10\,y_i)^2}$.
- Normalization-independent experimental diagnostics: $R_{0.1/0.4} \equiv [\Delta\lambda/T^2]_{0.10}/[\Delta\lambda/T^2]_{0.40} = 1.168 \pm 0.436$; effective power-law exponent $p_{\rm eff} = 1.653$ on $[0.045, 0.305]$ (MC $1.634\pm 0.332$ at $\sigma=0.004$), `1.776` on $[0.075, 0.305]$, `1.987` on $[0.095, 0.405]$, `2.228` on $[0.120, 0.450]$.

### 4.2 Tight-Binding Normal-State Properties

| Model | $\bar{v}_F$ [eV·Å] | $\gamma_{\rm SH}$ [mJ/(mol·K$^2$)] | $\lambda_{0,\rm bare}$ [nm] | DOS $(\alpha,\beta,\gamma)$ | Superfluid $(\alpha,\beta,\gamma)$ | $\langle|u_{xy}|^2\rangle$ |
|---|---|---|---|---|---|---|
| 2D ($k_z=0$) | `0.4961` | `38.66` | `93.7` | `(15.16, 24.85, 59.99)%` | `(22.27, 47.95, 29.79)%` | `(0.162, 0.266, 0.864)` |
| 3D ($k_z$-warped) | `0.4916` | `38.87` | `94.4` | `(15.01, 24.90, 60.09)%` | `(23.18, 46.87, 29.95)%` | `(0.168, 0.216, 0.868)` |

Band-averaged velocities (3D): $\bar{v}_\alpha=0.655$, $\bar{v}_\beta=0.722$, $\bar{v}_\gamma=0.355\text{ eV\AA}$; cyclotron masses (2D): $m^* = (3.98, 6.52, 15.73)\,m_e$ (matching dHvA $(3.3, 7.0, 16.0)\,m_e$).

### 4.3 Benchmark Reproduction and Limiting Cases
- **Landaeta Fig. 4(b):** vertical (`n=94`) `max|diff| = 0.00017`, `rms = 0.00008`; horizontal (`n=54`) `max|diff| = 0.00023`, `rms = 0.00008`.
- **Røising Fig. 4(c) ($n=25$, $T/T_c = 0.05\text{–}0.80$):** `Conv A` ($\lambda_L = 134\text{ nm}$ fixed, exact $v_{F,y}$, $w_k$) gives `rms = 0.01012`, `max = 0.01777`; `Conv B` ($\alpha_{\rm scale} = 1.547$) gives `rms = 0.01906`, `max = 0.03502`. (Note: replacing exact $\tilde{K}(\tilde{q};0)$ by $1$ worsens `rms` to `0.0676`.)
- **Exact analytic $\tilde{K}(\tilde{q};0)$ vs Matsubara sum ($T=0.005\,T_c$, $\tilde{q}=0\text{–}1000$):** `max|diff| = 6.28e-7`.
- **Local $T$-linear limit ($n_\theta = 2048$):** numerical/exact-local ratio = `0.99957` ($0.02\,T_c$), `0.99979` ($0.04\,T_c$), `0.99996` ($0.06\,T_c$), `1.00000` ($0.10\,T_c$).
- **Nonlocal KL vertical ($\tilde{K}_0=1$ vs Eq. S26):** ratio = `0.9993` ($0.02\,T_c$), `1.0031` ($0.04\,T_c$), `1.0126` ($0.08\,T_c$). Ultra-fine `q`-grid vs closed-form $\frac{\pi\sqrt{2}}{3}\kappa_0(k_BT/\Delta_0)^2$: `0.9469` ($0.005\,T_c$), `0.9761` ($0.010\,T_c$), `0.9723` ($0.020\,T_c$), with diffuse/specular = `0.4767, 0.4960, 0.5023`.
- **DOS slope calibration (`compute_dos_slope` at $0.04\,T_c$):** normal state `3.28986813` vs $\pi^2/3 = 3.28986813$ (exact); single-band analytical line node `implied D_eff/D0 = 0.99767`; 3D FS at $\Delta_0=0.2500\text{ meV}$ yields `0.2493` meV (horizontal) and `0.2750` meV (vertical, $+10.0\%$ Van Hove effect on $\gamma$).

---

## 5. Convergence Tables (with One Refinement Beyond Production)

Graded composite Gauss–Legendre panels (12 panels on $k_z\in[0,2\pi]$ clustered within $0.08\text{ rad}$ of $0,\pi/2,\pi,3\pi/2,2\pi$; 6 panels on $\theta\in[0,\pi/2]$ clustered within $0.08\text{ rad}$ of $0,\pi/4,\pi/2$). Production scans use `GL_6x6` (`q4000_n140`, `nmf=8`); headline models are verified at `GL_8x8` (`q8000_n200`, `nmf=12`); `GL_12x12` (`q40000_n320`, `nmf=32`) provides one refinement beyond.

### 5.1 Fermi-Surface Mesh Convergence (3D warped, specular, $T/T_c \in [0.04, 0.10, 0.20, 0.40, 0.50]$)

| Mesh | $N_{\rm tot}$ | `V_R` max$|\Delta - \text{GL12}|$ | `VVH` max$|\Delta - \text{GL12}|$ | `VxH` max$|\Delta - \text{GL12}|$ |
|---|---|---|---|---|
| `GL_4x4` | 3,456 | `2.69e-04` | `3.13e-04` | `4.34e-04` |
| `GL_6x6` (scans) | 7,776 | `9.88e-06` | `1.15e-05` | `2.38e-05` |
| `GL_8x8` (headline) | 13,824 | `4.89e-07` | `2.46e-06` | `4.68e-06` |
| `GL_12x12` (ref) | 31,104 | `0.00` | `0.00` | `0.00` |
| `Unif_128x64` (x-check) | 24,576 | `8.78e-04` | `6.70e-04` | `1.66e-03` |

### 5.2 Wavevector $(q_{\max}, n_q)$ and Matsubara Cutoff Convergence (`GL_8x8`)

| Config | `VVH` spec max$|\Delta|$ | `VVH` diff max$|\Delta|$ | `VxH` spec max$|\Delta|$ | `VxH` diff max$|\Delta|$ |
|---|---|---|---|---|
| `q500_n100` | `1.77e-07` | `1.24e-04` | `2.56e-07` | `1.87e-04` |
| `q2000_n140` | `1.05e-07` | `5.74e-05` | `1.34e-07` | `8.69e-05` |
| `q4000_n180` | `3.34e-08` | `2.96e-05` | `4.41e-08` | `4.47e-05` |
| `q8000_n200` | `1.42e-08` | `2.14e-05` | `1.76e-08` | `3.24e-05` |
| `q20000_n260` | `2.62e-09` | `7.09e-06` | `2.89e-09` | `1.07e-05` |
| `q40000_n320` (ref) | `0.00` | `0.00` | `0.00` | `0.00` |

Matsubara cutoff (`VVH`, `GL_8x8`, `q8000_n200` vs `nmf=32`, `n_mats_min=40`): `nmf=4`: `1.03e-04`; `nmf=8`: `1.81e-05` (used in `run_mixed_nodes.py` scans); `nmf=12`: `3.54e-06` (used in `GL_8x8` headline checks); `nmf=20`: `4.24e-07`. All numerical errors are $>100\times$ smaller than experimental uncertainty ($\sim 5\times 10^{-3}$).

**Self-consistent $\lambda_L$ vs fixed $\lambda_L=134\text{ nm}$:** `V_R`: $\lambda_L = 123.15\text{ nm}$ ($r_0 = 1.0881$, max shift `0.00439`); `VVH`: `124.47 nm` ($r_0 = 1.0766$, shift `0.00360`); `VxH`: `118.85 nm` ($r_0 = 1.1275$, shift `0.00920`).

---

## 6. Main Quantitative Results

### 6.1 Headline Models Verified at `GL_8x8`, `q8000_n200`, `nmf=12` (Self-Consistent $\lambda(0)=134.0\text{ nm}$)

| Model (BC) | $\lambda_L$ [nm] | $\chi^2_\nu$ ($\le 0.5$) | $\chi^2_{\rm off}$ ($|\delta_0|\le .004$) | $\chi^2_\nu$ ($\le 0.3$) | $\chi^2_{\rm tight}$ | $R_{0.1/0.4}$ | $p_{\rm eff}$ | $D_{\rm SH}$ [meV] | Bon. RMS |
|---|---|---|---|---|---|---|---|---|---|
| `V_Roising` (spec) | 123.15 | **0.97** | 0.95 | 0.59 | 4.40 | 1.028 | 2.01 | 0.267 | 0.0612 |
| `V_eq_028` (spec) | 123.70 | **0.78** | 0.62 | 0.46 | 3.41 | 0.923 | 2.06 | 0.308 | 0.0624 |
| `H_eq_030` (spec) | 127.33 | 2.04 | 1.90 | 1.56 | 8.34 | 1.755 | 1.55 | 0.299 | 0.0632 |
| `VVH_eq_026` (spec) | 124.75 | **0.57** | 0.57 | 0.55 | **1.61** | **1.013** | **1.92** | **0.233** | **0.0543** |
| `VVH_STM` (spec) | 124.83 | **1.11** | 1.08 | 0.50 | 5.73 | 1.172 | 1.83 | **0.203** | 0.0636 |
| `VVH_3Dbest` `(0.35,0.26,0.22)` | 124.68 | **0.55** | 0.55 | 0.53 | **1.60** | 1.047 | 1.89 | **0.221** | 0.0561 |
| `HVH_best` `(0.22,0.35,0.22)` | 125.48 | **1.07** | 0.87 | 1.15 | 2.62 | 1.365 | 1.69 | **0.230** | 0.0547 |
| `HVV_026_035` `(0.35,0.26,0.26)` | 124.08 | 0.67 | 0.66 | 0.62 | 2.03 | 1.110 | 1.88 | 0.314 | 0.0570 |
| `Eg_chiral_045` (spec) | 127.65 | 4.04 | 3.94 | 0.81 | 24.50 | 1.782 | 1.55 | 0.346 | 0.0761 |
| `VxH_055` (spec) | 122.49 | 4.63 | 3.39 | 5.24 | 11.84 | 1.911 | 1.60 | 0.171 | 0.0547 |

*(Note: in the finer catalog grid of Sec. 6.2, `B1g_x_sinkz2_060` at $\Delta_0=0.60\text{ meV}$ slightly improves over `0.55 meV` to $\chi^2_\nu=3.97$ with $D_{\rm SH}=0.184\text{ meV}$ inside the SH window.)*
| `DIFF_VVH_0228` (diff) | 112.86 | **0.52** | 0.39 | 0.49 | **1.78** | 0.783 | 2.03 | **0.204** | 0.0572 |
| `DIFF_V_0228` (diff) | 111.38 | **0.64** | 0.48 | 0.59 | 2.35 | 0.667 | 2.20 | 0.251 | 0.0557 |
| `DIFF_H_026` (diff) | 115.43 | 1.01 | 0.99 | 0.80 | 3.82 | 1.428 | 1.66 | 0.260 | 0.0605 |

### 6.2 Full Catalog Highlights (3D Warped, Specular unless `DIFF_`/`AS155_`; see `mixed_nodes_results.json` & `followup_results.json`)

- **3D $k_z$-warping check** ($\Delta_0 = 0.35\text{ meV}$, pure H): `H_3b_sin2` ($k_z=0$ node): $\chi^2_\nu=6.87$; `H_3b_cos2` ($k_z=\pi$ node, zero warping): $\chi^2_\nu=6.10$; `H_3b_sin`: $\chi^2_\nu=6.46$; `H_3b_sin2_cyl`: $\chi^2_\nu=7.08$. Difference in $\Delta\lambda/\lambda_0$ is $\le 0.003$.
- **All 6 band-selective partitions (2D $(\Delta_V,\Delta_H)\in[0.15,0.85]^2$ & 3D $[0.15,0.40]^3$, specular vs diffuse):**
  - Specular 2D (`121` pts): `VVH`: 11 ok, **5 +SH**; `HVH`: 9 ok, **1 +SH**; `HVV`: 8 ok, **0 +SH**; `VHV`: 4 ok, **0 +SH**; `VHH`: 3 ok, **0 +SH**; `HHV`: 0 ok, **0 +SH**.
  - Specular 3D (`343` pts, $\Delta_b\le 0.40\text{ meV}$): `VVH`: 64 ok, **32 +SH**; `HVV`: 50 ok, **0 +SH** (best SH-ok $\chi^2_\nu=8.29$); `VHV`: 21 ok, **0 +SH** ($\ge 15.52$); `HHV`: 0 ok, **0 +SH** ($\ge 35.76$).
  - Diffuse 2D (`16` pts in $\{0.18,0.22,0.26,0.35\}^2$): `VVH`: **3 +SH** (best `0.22,0.26`: $\chi^2_\nu=0.57, D_{\rm SH}=0.214$); `HVH`: **3 +SH** (`0.26,0.22`: $\chi^2_\nu=0.49, D_{\rm SH}=0.214$); `VHH`: **2 +SH** (`0.35,0.22`: $\chi^2_\nu=0.89, D_{\rm SH}=0.225$); `HVV`: **0 +SH** ($\ge 6.49$); `VHV`: **0 +SH** ($\ge 21.10$); `HHV`: **0 +SH** ($\ge 59.56$).
  - Note also hybrid `Mix_VV_VxH_045` ($\alpha,\beta$ V `0.30`, $\gamma$ crossing `0.55`): $\chi^2_\nu = 2.24$, $\chi^2_{0.3} = 0.46$, $D_{\rm SH} = 0.216$.
- **Symmetry-allowed crossing & $E_g$ states (optimal $\Delta_0$):**
  *(Bct-periodicity note: `cos(2θ)sin(k_z/2)` and `cos(2θ)cos(k_z/2)` flip sign under the $I4/mmm$ bct shift $(k_x,k_y,k_z)\to(k_x+2\pi,k_y,k_z+2\pi)$ and serve here as single-plane proxies; the exact bct-periodic $B_{1g}$ crossing state is `cos(2θ)sin(k_z)` (`B1g_x_sinkz_060`), while `eg_nematic_dxz`, `s_plus_i_eg_chiral`, and `b2g_bct_interlayer` are exact bct-periodic irreps.)*
  - `B1g_x_sinkz2` ($\cos 2\theta \sin(k_z/2)$, single-plane proxy): catalog best at $\Delta_0=0.60\text{ meV}$ gives $\chi^2_\nu=3.97$, $D_{\rm SH}=0.184$ (inside SH); `opt_1d` (`0.55 meV`, skipped `0.60`) gave $4.63$ ($3.39$ with free offset $|\delta_0|\le 0.004$), $D_{\rm SH}=0.171$; diff best $\Delta_0=0.45$, $\chi^2_\nu=2.43$, $D_{\rm SH}=0.145$; `AS155` best $\Delta_0=0.55$, $\chi^2_\nu=3.52$.
  - `B1g_x_sinkz` ($\cos 2\theta \sin k_z$, exact bct-periodic $B_{1g}$) & `B1g_x_coskz2` ($\cos 2\theta \cos(k_z/2)$, proxy): at $\Delta_0=0.60\text{ meV}$, $\chi^2_\nu=4.07$ ($D_{\rm SH}=0.184$) and $4.12$ ($D_{\rm SH}=0.184$), respectively.
  - `d_ig_H` (`0.35/0.60`): $\chi^2_\nu = 42.61 / 4.75$.
  - `B2g_bct` ($\sin(k_x/2)\sin(k_y/2)\cos(k_z/2)$): spec $\ge 58.50$ (`0.60`), diff $\ge 10.39$ (`0.85`, $R_{0.1/0.4}=3.48$, $p_{\rm eff}=1.05$).
  - `Eg_chiral` ($d_{xz}+id_{yz}$): spec best $\Delta_0=0.45$, $\chi^2_\nu=4.04$, $D_{\rm SH}=0.342$; diff best $\Delta_0=0.38$, $\chi^2_\nu=2.44$, $D_{\rm SH}=0.288$.
  - `Eg_nem_dxz`: spec best $\Delta_0=0.85$, $\chi^2_\nu=9.60$, $D_{\rm SH}=0.094$; diff best $\Delta_0=0.55$, $\chi^2_\nu=7.73$.
  - `Eg_nem_dyz` ($\mathbf{j}\parallel\hat{y}$): spec best $\Delta_0=1.05$, $\chi^2_\nu=107.15$, $p_{\rm eff}=1.00$; diff $\ge 48.93$, $p_{\rm eff}=1.01$.
  - `Eg_nem_11` (`0.45`, uniform $128\times 48$): $\chi^2_\nu = 56.85$, $R_{0.1/0.4}=1.925$.
  - `s_prime_iEg` ($r_{eg}=0.5/1.0$): $\chi^2_\nu = 21.86 / 13.14$, $p_{\rm eff}=2.38/2.29$, $D_{\rm SH}=0.551/1.083$.
- **Smooth interpolation $B_{1g}(1+r\cos k_z)/(1+|r|)$ and deep minimum $\cos 2\theta(\epsilon_z + (1-\epsilon_z)|\sin(k_z/2)|)$ (optimal $\Delta_0$):**
  - `B1g_mod` (note non-monotonic dip from `r=0.50` to `r=0.70` reflects coarse discrete `D` grid spacing): $r=0.00$: `0.78` (`0.28`); $r=0.30$: `1.37` (`0.35`); $r=0.50$: `2.68` (`0.52`); $r=0.70$: `1.60` (`0.65`, $2\Delta_0/k_BT_c=10.1$); $r=0.85$: `4.82` (`1.00`); $r=1.00$ (quadratic horizontal touching): `10.63` (`1.25`, $p_{\rm eff}=1.17$, $D_{\rm SH}=0.116$); $r=1.50$ (two split linear crossings): `4.54` (`1.25`, $p_{\rm eff}=2.00$, $D_{\rm SH}=0.262$).
  - `NearH`: $\epsilon_z=0.50$: `0.64` (`0.35`); $\epsilon_z=0.30$: `3.05` (`0.45`); $\epsilon_z=0.15$: `2.04` (`0.45`); $\epsilon_z=0.10$: `2.58` (`0.55`); $\epsilon_z=0.05$: `2.91` (`0.55`); $\epsilon_z=0.02$: `4.05` (`0.55`).
- **Nonlocal $\alpha$-scale sensitivity (`alpha_scale=1.547`):** `V_3b` best `1.43` (`0.26`), `H_3b_sin2` best `1.56` (`0.26`), `VVH` best `1.80` (`0.26`), `B1g×H` best `3.52` (`0.55`).

Summary plots are in [summary_mixed_nodes.png](file://summary_mixed_nodes.png).

---

## 7. Weakest Steps, Scope Limits, and Open Questions

1. **Surface boundary condition uncertainty (most important physical caveat):** Landaeta et al. note a $\sim 100\text{ nm}$ amorphous surface layer on their FIB-milled sphere. Because specular vs diffuse scattering shifts the nonlocal response by a factor of $\sim 1.6\text{–}2.0$, determining the true specularity parameter $p\in[0,1]$ is essential to separate `V_Roising` (works only if $p\approx 1$) from `VVH/HVH/VHH` at BCS-scale gaps (favored if $p\approx 0$).
2. **Clean-limit, symmetry, and single-particle assumptions:** Band-selective `VVH` (`HVH`, `VHH`) is a phenomenological multi-component node topology rather than a single $D_{4h}$/$I4/mmm$ irreducible representation (`cos 2theta` is $\sigma_h$-even while `sin(kz/2)` is $\sigma_h$-odd; a single $B_{1g}$ irrep also enforces vertical nodes on $\gamma$). We omit impurity scattering ($\Gamma \to 0$; Landaeta estimate $T^*_{\rm imp}\le 0.05\,T_c$), strong-coupling/anisotropic $\Delta(T)$ deviations from the BCS $\tanh$ form, orbital/inter-orbital pairing matrix elements beyond effective band gaps $\Delta_b(\mathbf{k})$ (Suh et al. 2020; Csire et al. 2026), and Fermi-liquid backflow ($F_1^s$ / Landau-parameter renormalization explaining $\lambda_{0,\rm bare}=94.4$ vs $134\text{ nm}$). Also, the experimental `data_extracted.json` lacks published per-point error bars, so $\sigma_i$ is inferred empirically from scatter and $\pm 5\%$ $\lambda_0$ uncertainty; the normalization-independent shape ratio $R_{0.1/0.4}$ still carries a large error bar ($\pm 0.436$) because of scatter at $T/T_c \le 0.08$.
3. **What remains open:** (i) Direct measurement of the surface specularity parameter $p$ on high-purity crystals (and comparison of FIB sphere vs as-grown/cleaved surfaces); (ii) higher-precision $\Delta\lambda(T)/\lambda_0$ at $0.02\text{–}0.15\,T_c$ (error $<0.001$) to cleanly separate `VVH` ($R_{0.1/0.4}=1.01\text{–}1.17$) from `V` ($0.92\text{–}1.03$) and `H` ($1.43\text{–}1.76$); (iii) microscopic multi-orbital inter-orbital $E_g$ calculations (including both intra- and inter-band anomalous Green's functions in the current vertex, beyond the band-projected effective-gap approximation) and joint fitting against directional Andreev reflection (arXiv:2604.06706), thermal conductivity, and specific heat under uniaxial strain.

---

## 8. Reproducibility

All code and small data files live in `submission/PC-015678/`:
- `extract_data.py` $\to$ `data_extracted.json` (53 KB; pre-extracted from arXiv:2312.05129 & 2404.19365 PDFs)
- `nonlocal_sro.py`: core 3D TB model, graded GL FS quadrature, exact $\tilde{K}_0$, Matsubara $\tilde{K}_T$, specular/diffuse BC, gap library
- `run_benchmarks.py`: reproduces Landaeta Fig. 4(b), Røising Fig. 4(c), local/KL/KS limits
- `run_convergence.py` $\to$ `convergence_data.json` (13 KB)
- `run_mixed_nodes.py` $\to$ `mixed_nodes_results.json` (453 KB)
- `run_followup.py` $\to$ `followup_results.json` (19 KB)
- `make_figures.py` $\to$ `summary_mixed_nodes.png` (358 KB)

Reproduction command (1 CPU core, `<300 MB` RAM, total runtime `~23 min`):
```bash
bash submission/PC-015678/reproduce_all.sh
```
