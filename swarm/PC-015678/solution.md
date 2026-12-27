# PC-015678: Nonlocal Penetration Depth of Clean Sr$_2$RuO$_4$ with Mixed Horizontal and Vertical Gap Nodes

## 1. Executive Summary and Verdict

**Verdict: `result`**

Using a converged 3D $k_z$-warped three-band ($\alpha, \beta, \gamma$) tight-binding model of $\text{Sr}_2\text{RuO}_4$ calibrated to ARPES Fermi surfaces and Fermi velocities (Røising, Kreisel, and Andersen, PRB 110, 094511 (2024) [arXiv:2404.19365] with interlayer warping terms from Jerzembeck et al.), we compute the exact clean-limit Matsubara nonlocal electromagnetic kernel $\tilde{K}_{xx}(\tilde{q}_y; T)$ and in-plane penetration depth shift $\Delta\lambda(T)/\lambda_0$ down to $0.04\,T_c$ for both specular and diffuse boundary conditions, with self-consistent zero-temperature Pippard renormalization fixing $\lambda(0) = 134.0\text{ nm}$. We compare all calculations quantitatively against the digitized high-purity single-crystal data of Landaeta et al. (PRB 110, L100503 (2024) [arXiv:2312.05129], $T_c = 1.5\text{ K}$, $\kappa_0 = 1.92$) on a unified 15-point temperature grid over $T/T_c \in [0.04, 0.50]$ (matching direct evaluation at the experimental temperatures to $\le 0.007$ in $\chi^2/N$) and cross-check low-energy quasiparticle density of states (DOS) slopes against NishiZaki et al. (2000) specific heat ($C_s(T) = 52.7\,T^2\text{ mJ mol}^{-1}\text{ K}^{-3}$, $\Delta_{\rm eff}^{\rm SH} \approx 0.204\text{ meV}$).

### Main Conclusions

1. **Exact analytical classification of mixed nodes (specular and diffuse):**
   - For a horizontal line node on a cylindrical Fermi surface, we prove the exact identity $I(y) = \frac{4}{\pi}\int_{\arcsin y}^{\pi/2}\cos^2\theta\sqrt{1 - y^2/\sin^2\theta}\,d\theta = (1-y)^2$, confirming Eq. (S23) of arXiv:2312.05129.
   - Diffuse boundary scattering suppresses the leading low-$T$ Kosztin–Leggett vertical-node coefficient by an **exact factor of $1/2$**: $\frac{\pi\sqrt{2}}{6}\kappa_0(k_BT/\Delta_0)^2$ (diffuse) vs $\frac{\pi\sqrt{2}}{3}\kappa_0(k_BT/\Delta_0)^2$ (specular).
   - **Nonlocal regularization dichotomy for crossing nodes:** Although $B_{1g}\times H$ ($\cos 2\theta \sin(k_z/2)$ or $\cos 2\theta \cos k_z$) and $B_{2g}\times H$ ($\sin 2\theta \sin(k_z/2)$) share the same local DOS $\rho(\omega)/\rho_F \simeq \frac{2}{\pi}\frac{\omega}{\Delta_0}\ln(16\Delta_0/\omega)$, their nonlocal kernels diverge sharply:
     - $B_{1g}\times H$ (crossing at $\theta = \pi/4$, where $v_{F,y}\neq 0$): nonlocality suppresses the crossing contribution to $q^{-2}$, eliminating the putative double logarithm and leaving a single log, $\lim_{T\to 0}\Delta\lambda^{(B_{1g}\times H)}/\Delta\lambda^{(H)} = 1 + 1/\sqrt{2} \approx 1.7071$ (numerically `1.887` at $T = 0.005\,T_c$; kernel ratio collapses from `4.245` at $\tilde{q}=0$ to `1.038` at $\tilde{q}=1$).
     - $B_{2g}\times H$ (crossing at $\theta = 0$, where $v_{F,y}=0$, $\alpha=0$): the crossing remains unprotected from nonlocality (kernel ratio explodes from `4.245` at $\tilde{q}=0$ to `60.496` at $\tilde{q}=1$), yielding a nearly $T$-linear response ($p_{\rm eff} = 1.05\text{–}1.12$). Likewise, nematic $E_g$ $d_{yz}$ ($\mathbf{j}\parallel\hat{y}$) remains strictly $T$-linear ($p_{\rm eff} = 1.00$).

2. **Which mixed vertical+horizontal node structures are compatible with Landaeta et al. (primary specular BC, $T/T_c \le 0.50$, $N=20$)?**
   - **Joint-fit rule:** Throughout this work, a model or parameter grid point is classified as a *joint fit* if and only if it satisfies **both** (i) $\chi^2/N \le 1.5$ on the $N = 20$ digitized Landaeta et al. points at $T/T_c \le 0.50$, where $\chi^2/N \equiv \frac{1}{N}\sum_{i=1}^{N}[(y_i^{\rm mod}-y_i^{\rm exp})/\sigma_i]^2$ (dividing by $N=20$, not $N-k$, and treating the baseline errors $\sigma_i = \sqrt{0.005^2 + (0.05\,y_i^{\rm exp})^2}$ as independent from point to point), and (ii) the specific-heat window $\Delta_{\rm eff}^{\rm SH} \in [0.174, 0.234]\text{ meV}$ ($\pm 0.030\text{ meV} \approx \pm 15\%$ around NishiZaki et al.'s $0.204\text{ meV}$). In the tables below, $\chi^2_\nu$ denotes this $\chi^2/N$.
   - **Sheet-weight orthogonality** drives the selection: $(\alpha,\beta,\gamma)$ carry **DOS fractions $(15.0\%, 24.9\%, 60.1\%)$** but **superfluid fractions $(23.2\%, 46.9\%, 29.9\%)$**. Because the $\gamma$-sheet Van Hove velocity minimum ($v_F \approx 0.22\text{ eV\AA}$) sits at the gapped antinode of $B_{1g}$ $\cos 2\theta$, $\Delta_{\rm eff}^{\rm SH}$ is **10.0% larger** for pure vertical nodes than for horizontal nodes at equal $\Delta_0$ (`0.2750` vs `0.2493` meV at $\Delta_0=0.250$ meV). Consequently, every specularly compatible mixed structure places either a horizontal node or a crossing node on the DOS-dominant $\gamma$ sheet.
   - **Compatible — band-selective partitions with a horizontal node on $\gamma$ (`VVH`, `HVH`, and narrowly `VHH`):** *Symmetry note:* these band-selective partitions are **phenomenological multi-component node topologies, not a single $D_{4h}$/$I4/mmm$ irreducible representation** ($\cos 2\theta$ is $\sigma_h$-even while $\sin(k_z/2)$ is $\sigma_h$-odd, and a single $B_{1g}$ irrep enforces vertical nodes on $\gamma$ as well). When all three sheet gaps $(\Delta_\alpha,\Delta_\beta,\Delta_\gamma)$ are scanned independently over $[0.15, 0.40]^3\text{ meV}$ (both the original 7-point $343$-point grid and a refined 10-point $1000$-point grid including $0.20\text{ meV}$):
     - **`VVH`** (vertical on $\alpha,\beta$; horizontal on $\gamma$, **broadest compatibility**): `32/343` (`121/1000`) joint fits. Equal-gap $\Delta_0 = 0.26\text{ meV}$ yields $\chi^2/N = 0.52$, $\chi^2_{0.3} = 0.50$, tight-noise $\chi^2_{\rm tight} = 1.53$, $R_{0.1/0.4} = 1.013$, $p_{\rm eff} = 1.92$, $\Delta_{\rm eff}^{\rm SH} = 0.233\text{ meV}$ (`GL_8x8`). STM-motivated `VVH` $(0.35, 0.35, 0.175)\text{ meV}$ gives $\chi^2/N = 1.10$, $\Delta_{\rm eff}^{\rm SH} = 0.203\text{ meV}$ (matching NishiZaki `0.204` meV to $0.5\%$). Best 3D joint fit: `(0.30, 0.26, 0.24)` meV ($\chi^2/N = 0.50$, $\Delta_{\rm eff}^{\rm SH} = 0.228\text{ meV}$; 7-pt grid best `(0.35, 0.26, 0.22)` gives $\chi^2/N = 0.52$, $\Delta_{\rm eff}^{\rm SH} = 0.221\text{ meV}$). Survives stricter cuts (`93/1000` at $\le 1.2$; `101/1000` at $\chi^2/(N-3)\le 1.5$) and correlated $5\%$ scale errors (`153/1000`, best $\chi^2_{\rm corr}/N = 0.93$, `0.95` at `(0.30, 0.26, 0.24)`).
     - **`HVH`** ($\alpha,\gamma$ horizontal, $\beta$ vertical, **substantially compatible** once $\Delta_\alpha$ and $\Delta_\gamma$ vary independently): although constrained 2D $(\Delta_V,\Delta_H)$ scans find only `1/121` joint fit (`(0.22, 0.35, 0.22)`, $\chi^2/N = 1.01$, $\Delta_{\rm eff}^{\rm SH} = 0.230\text{ meV}$), the independent 3D scan finds **`13/343` (`45/1000`)** joint fits — best at `(0.40, 0.26, 0.22)` meV with $\chi^2/N = 0.71$, $\chi^2_{0.3} = 0.66$, $\chi^2_{\rm tight} = 2.16$, $R_{0.1/0.4} = 1.222$, $p_{\rm eff} = 1.77$, $\Delta_{\rm eff}^{\rm SH} = 0.230\text{ meV}$ (`GL_8x8`; `0.229 meV` at `GL_6x6`). Raising $\Delta_\alpha$ above $\Delta_\gamma$ suppresses $\alpha$'s low-$T$ horizontal-node excess while $\gamma$ sets the specific heat and vertical $\beta$ carries $46.9\%$ of the superfluid stiffness. Also survives stricter cuts (`31/1000` at $\le 1.2$; `37/1000` at $\chi^2/(N-3)\le 1.5$) and correlated $5\%$ scale errors (`25/1000`, best $\chi^2_{\rm corr}/N = 1.22$).
     - **`VHH`** ($\alpha$ vertical, $\beta,\gamma$ horizontal, **narrowly compatible under the baseline rule — depends on the cut and independent-error assumption**): `0/121` in 2D and `0/343` on the coarse 7-pt grid (which omitted $0.20\text{ meV}$), and only **`3/1000` (exact self-consistent: `3/1000`, all at $\Delta_\gamma = 0.20\text{ meV}$ with $\chi^2/N = 1.41\text{–}1.48$)** on the refined 10-pt grid — best at `(0.26, 0.40, 0.20)` meV with $\chi^2/N = 1.40$ (`GL_8x8`; `1.41` at `GL_6x6`; `1.40` direct at $T_{\rm exp}$), $\chi^2_{0.3} = 1.38$, $\chi^2_{\rm tight} = 4.36$, $R_{0.1/0.4} = 1.464$, $p_{\rm eff} = 1.68$, $\Delta_{\rm eff}^{\rm SH} = 0.228\text{ meV}$. Compatibility requires a $\sim 2:1$ hierarchy $\Delta_\beta / \Delta_\gamma$ so $\beta$'s horizontal node does not overshoot low-$T$ curvature. Crucially, this narrow verdict **depends both on the $\chi^2/N \le 1.5$ cut and on treating errors as independent from point to point** (Sec. 6.3): `VHH` drops to `0/1000` under a tighter cut ($\chi^2/N \le 1.2$), under degrees-of-freedom normalization $\chi^2/(N-3) \le 1.5$ (best `1.65`), or when the $5\%$ $\lambda_0$-normalization uncertainty is treated as a common correlated scale error ($\chi^2_{\rm corr}/N \ge 2.24$; `2.32` at `(0.26, 0.40, 0.20)`, `2.48` scale-profiled, `1.78` with added $\rho=0.3$ AR(1) scatter), reflecting systematic low-$T$/high-$T$ residual structure ($DW = 0.62$, lag-1 correlation $\rho_1 = +0.66$, 5 sign runs in 20 points).
   - **Compatible — single-irrep even-parity $B_{1g}$ partial-sheet crossing states (`VVX` and `XVX`):** Putting $\cos 2\theta$ on $\alpha,\beta$ and $\cos 2\theta \cos k_z$ on $\gamma$ (`VVX`) preserves a **single exact bct-periodic even-parity $B_{1g}$ symmetry** across all three sheets (unlike band-selective `VVH`/`HVH`/`VHH`). Because crossing nodes on $\gamma$ enhance the low-energy DOS, `VVX` fits both observables broadly across $\Delta_\gamma \in [0.40, 0.75]\text{ meV}$ (`108/1400` joint fits on $\Delta_{\alpha,\beta}\in[0.15,0.40]$, $\Delta_\gamma\in[0.15,1.20]\text{ meV}$, and `13/600` even with all gaps $\le 0.40\text{ meV}$):
     - Best at `(0.28, 0.24, 0.70)` meV: $\chi^2/N = 0.67$, $\chi^2_{0.3} = 0.62$, $\chi^2_{\rm tight} = 2.02$, $R_{0.1/0.4} = 1.064$, $p_{\rm eff} = 1.93$, $\Delta_{\rm eff}^{\rm SH} = 0.227\text{ meV}$ (`GL_8x8`). Survives stricter cuts (`74/1400` at $\le 1.2$; `83/1400` at $\chi^2/(N-3)\le 1.5$) and correlated $5\%$ scale errors (`66/1400`, best $\chi^2_{\rm corr}/N = 1.16$, `1.18` at `(0.28, 0.24, 0.70)`).
     - NishiZaki-matched `(0.28, 0.26, 0.55)` meV: $\chi^2/N = 0.77$, $\Delta_{\rm eff}^{\rm SH} = 0.206\text{ meV}$ ($\chi^2_{\rm corr}/N = 1.33$).
     - Moderate all-$\le 0.40\text{ meV}$ point `(0.40, 0.26, 0.40)` meV: $\chi^2/N = 1.04$, $\Delta_{\rm eff}^{\rm SH} = 0.180\text{ meV}$ (though `0/600` under correlated $5\%$ scale errors, $\chi^2_{\rm corr}/N \ge 1.73$).
     - Two-sheet crossing on $\alpha,\gamma$ with vertical $\beta$ (`XVX`) also admits joint fits at larger gaps under the baseline independent-error rule (`53/1960`, best `(0.75, 0.22, 0.85)`: $\chi^2/N = 1.07$, $\Delta_{\rm eff}^{\rm SH} = 0.231\text{ meV}$; `0/1960` under correlated $5\%$ scale errors, $\chi^2_{\rm corr}/N \ge 1.80$), whereas `XVV`, `VXV`, `VXX`, and `XXV` have `0` joint fits under specular BC ($\chi^2/N \ge 1.92\text{–}2.67$).
     - Mild $k_z$-modulation of $B_{1g}$ without true horizontal nodes ($\cos 2\theta(1+r\cos k_z)/(1+|r|)$ for $r\le 0.30$, $\chi^2_\nu=1.28$, or deep-minimum floor $\epsilon_z=0.50$, $\chi^2_\nu=0.63$) also fits $\Delta\lambda$ alone (though with $D_{\rm SH} \approx 0.28\text{–}0.30\text{ meV}$ above the SH window).
   - **Excluded jointly under specular BC (on the grids scanned):**
     - The three band-selective partitions with pure **vertical nodes on $\gamma$**: `HVV` fits $\Delta\lambda$ alone ($\chi^2_\nu = 0.63$ at `(0.35, 0.26, 0.26)`) because $\alpha$ carries only $23\%$ of superfluid weight, **but `0/121` (2D), `0/343` (7-pt 3D), and `0/1000` (10-pt 3D) satisfy specific heat simultaneously** (best SH-compatible point has $\chi^2_\nu = 7.80$). `VHV` (`0/121`, `0/1000`, $\ge 15.03$) and `HHV` (`0/121`, `0/1000`, $\ge 35.15$) also fail jointly.
     - **All-sheet crossing states** (crossing on all three sheets), pure horizontal, and $E_g$/$B_{2g}$/$s'+iE_g$ states: pure horizontal `H_3b_sin2` (best $\chi^2_\nu=2.02$, $R_{0.1/0.4}=1.755$, $p_{\rm eff}=1.55$), chiral $E_g$ $d_{xz}+id_{yz}$ (best $\chi^2_\nu=4.07$, $\Delta_0=0.45$, $\Delta_{\rm eff}^{\rm SH}=0.346$), all-sheet crossing states — including exact bct-periodic even-parity $B_{1g}$ $\cos 2\theta \cos k_z$ (`XXX`), which has **`0/2744` fits even with independent per-sheet gaps up to $1.20\text{ meV}$** (best `(0.75, 0.45, 0.85)`: $\chi^2_\nu = 3.97$ at `GL_8x8`, $\Delta_{\rm eff}^{\rm SH} = 0.200\text{ meV}$; equal-gap `0.60 meV`: $\chi^2_\nu = 4.03$, $\Delta_{\rm eff}^{\rm SH} = 0.184\text{ meV}$), exact bct-periodic odd-parity $B_{2u}$ $\cos 2\theta \sin k_z$ (`4.07`), single-plane proxies $\cos 2\theta \sin(k_z/2)$ (`3.97` at `0.60`, `4.58` at `0.55` or `3.35` with free offset $|\delta_0|\le 0.004$) and $\cos 2\theta \cos(k_z/2)$ (`4.12`), $(d+ig)\cos(k_z/2)$ (`4.75`), accidental all-sheet crossing $B_{1g}(1+r\cos k_z)/(1+|r|)$ (`10.63` at $r=1.0$ quadratic touching; `4.52` at $r=1.5$ split linear crossings, tested up to $\Delta_0=1.25\text{ meV}$), $B_{2g}$ interlayer $\sin(k_x/2)\sin(k_y/2)\cos(k_z/2)$ ($\chi^2_\nu\ge 58.50$), nematic $E_g$ $d_{xz}$ ($\chi^2_\nu\ge 9.60$), $d_{xz}+d_{yz}$ (`56.85`), $d_{yz}$ ($\ge 107.00$), and $s'+iE_g$ point nodes (`13.14–21.86`, $p_{\rm eff}=2.29\text{–}2.38$).

3. **Critical boundary-condition sensitivity (FIB-milled ~100 nm amorphous layer):**
   Landaeta et al. report an amorphous layer of thickness $\sim 100\text{ nm} \approx \lambda_0$ on their FIB-milled sphere. Under **diffuse** scattering, the published specular baseline `V_Roising` $(0.35, 0.35, 0.175)$ **fails** ($\chi^2_\nu = 9.11$) because diffuse scattering halves the screening suppression.
   - On the 2D $(\Delta_V,\Delta_H)$ diffuse grid (`4×4`), `VVH` (`3/16`, `0.56`), `HVH` ($\alpha,\gamma$-horizontal, `3/16`, `0.47`), and **`VHH` ($\alpha$-only-vertical, `2/16`, `0.82`)** fit jointly, while `HVV`, `VHV`, and `HHV` ($\gamma$-only-vertical) have `0/16` joint fits.
   - When per-sheet gaps vary independently on the 3D `[0.15, 0.40]^3` diffuse grid (`1000` pts), `VVH` (`195/1000`, `0.42`), `HVH` (`190/1000`, `0.39`), `VHH` (`122/1000`, `0.58`), `HVV` (`19/1000`, best `(0.35, 0.26, 0.15)`: $\chi^2_\nu = 0.48$, $D_{\rm SH} = 0.231$), and marginally `VHV` (`1/1000` at `(0.22, 0.35, 0.15)`: $\chi^2_\nu = 1.06$, $D_{\rm SH} = 0.234$) all admit joint fits, as do partial-sheet single-$B_{1g}$ crossing states (`DIFF VVX`: `125/1400`, best `(0.20, 0.24, 0.45)`: $\chi^2_\nu = 0.41$, $D_{\rm SH} = 0.174$; `XVV`, `VXV`, `XVX`, `VXX`, `XXV` also pass).
   - By contrast, **`HHV` ($\gamma$-only-vertical: `0/1000`, $\chi^2_\nu \ge 7.39$)** and **all-sheet crossing, chiral $E_g$, nematic $E_g$, and $B_{2g}$ interlayer states remain excluded/disfavored** even under diffuse scattering (`DIFF XXX` all-sheet crossing: `0/2744`, $\chi^2_\nu \ge 2.53$ with SH; equal-gap `B1g_x_coskz`: `2.47`, `B1g_x_sinkz2`: `2.40`; `DIFF Eg_chiral`: `2.47`; `DIFF Eg_nem_dxz`: `7.71`; `DIFF B2g_bct`: `10.38`; `DIFF Eg_nem_dyz`: `48.84`).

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
For specular BC, $\Delta\lambda/\lambda_L$ is evaluated directly via the difference integral $\frac{2}{\pi}\int_0^\infty \frac{\tilde{K}_0-\tilde{K}_T}{(\tilde{q}^2+\tilde{K}_0)(\tilde{q}^2+\tilde{K}_T)}d\tilde{q}$, canceling UV truncation error to $O(\delta\tilde{K}/q_{\max}^3)$. Crucially, $\lambda_L$ is solved **self-consistently** so that $\lambda(0) = \lambda_L \cdot r_0(\lambda_L) = 134.0\text{ nm}$ (where $r_0 \approx 1.074\text{–}1.128$ is the $T=0$ Pippard renormalization), and we report the exact ratio $\Delta\lambda(T)/\lambda(0) = r_0^{-1}[\lambda(T)-\lambda(0)]/\lambda_L$.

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

*Mechanism of the $B_{1g}\times H$ vs $B_{2g}\times H$ dichotomy:* Both have identical local DOS $\rho(\omega)/\rho_F \simeq \frac{2}{\pi}\frac{\omega}{\Delta_0}\ln(16\Delta_0/\omega)$. On the ultra-fine circular cylinder (`build_ultra_fine_cyl_for_asymp(gl=10)`, $0.004\text{-rad}$ node brackets, $\Delta_0 = 0.5\times 3.53\,k_BT_c = 0.2281\text{ meV}$, $\kappa_0 = 1.92$, $\lambda_0 = 134.0\text{ nm}$, `n_mats_min=120`, `n_mats_factor=16.0`, `gap_temp_factor(0.01)`), at $\tilde{q}=0$ and $T=0.01\,T_c$, both give $-\delta\tilde{K}/(-\delta\tilde{K}_H) = 4.2449$. However, the Kusunose–Sigrist $q^{-1}$ tail originates at $\theta \approx 0$, where $v_{F,y} = 0$ ($\alpha = 0$). For $B_{1g}\times H$, $|\cos 2\theta|=1$ at $\theta=0$ while the crossing point sits at $\theta=\pi/4$ ($v_{F,y}\neq 0$), so nonlocality suppresses the crossing singularity to $q^{-2}$: $-\delta\tilde{K}_{B_{1g}\times H}/(-\delta\tilde{K}_H)$ collapses from `4.2449` ($\tilde{q}=0$) to `1.0379` ($\tilde{q}=1.0$; `1.0614` at $\tilde{q}=5.0$), yielding a single log with limiting ratio $\Delta\lambda^{(B_{1g}\times H)}/\Delta\lambda^{(H)} \to 1 + 1/\sqrt{2} = 1.7071$ (`1.887` numerically at $T=0.005\,T_c$, consistent with $\ln(\Delta_0/T)/\ln(T^*/T) = 1.125$). For $B_{2g}\times H$, the crossing sits *at* $\theta=0$ ($\alpha=0$), so $-\delta\tilde{K}_{B_{2g}\times H}/(-\delta\tilde{K}_H)$ **explodes** from `4.2449` ($\tilde{q}=0$) to `60.4962` ($\tilde{q}=1.0$; `44.2519` at $\tilde{q}=5.0$).

---

## 4. Data Extraction, Tight-Binding Benchmark, and Validation

### 4.1 Vector PDF Extraction (`extract_data.py` $\to$ `data_extracted.json`)
- Extracted Landaeta et al. data from `2312.05129/FIG4.pdf` panels (b) and (c) ($T/T_c \le 0.50$, $N=20$) and panel (a) ($T/T_c > 0.50$, shift $\Delta y_{a\to b} = +0.001322$, std $=0.000294$), total $N=32$ points over $T/T_c \in [0.0363, 0.8685]$. Cross-checked against Røising et al.'s replotted Landaeta markers in `2404.19365/PenetrationDepths.pdf`: $n=23$ overlapping points agree with mean diff `-0.00113`, max $|\text{diff}| = 0.00419$.
- Empirical noise in Landaeta data ($T/T_c \le 0.50$, $N=20$): linear-in-$T^2$ fit gives slope `0.8794`, intercept `-0.00107`, RMS `0.00577`; quadratic-in-$T^2$ RMS `0.00459`. Throughout this report, $\chi^2/N$ (abbreviated $\chi^2_\nu$ in compact tables) denotes the mean squared standardized residual $\frac{1}{N}\sum_{i=1}^{N}[(y_i^{\rm mod}-y_i^{\rm exp})/\sigma_i]^2$ dividing by $N$ (e.g. $20$ for $T/T_c\le 0.50$ and $14$ for $T/T_c\le 0.305$ including `0.3013`, rather than $N-k$ with $k=1,2,3$ fitted gap amplitudes). **Joint-fit definition:** a parameter point is counted as a *joint fit* if and only if $\chi^2/N \le 1.5$ ($N=20$, $T/T_c \le 0.50$, baseline point-by-point independent error model) **and** $\Delta_{\rm eff}^{\rm SH} \in [0.174, 0.234]\text{ meV}$. All catalog, scan, and `GL_8x8` headline evaluations use the unified 15-point temperature grid `t_eval[:15]` on $[0.04, 0.50]$ (direct evaluation at the exact 20 experimental temperatures at `GL_8x8` matches the 15-pt grid to $|\Delta(\chi^2/N)| \le 0.0064$, i.e. $\le 0.007$: `VVH_3Dbest10` `0.5005` vs `0.4970`, `HVH_3Dbest` `0.7051` vs `0.7055`, `VHH_3Dbest` `1.3984` vs `1.4048`, `VVX_B1g_070` `0.6731` vs `0.6713`). We adopt three diagonal error models and additionally test correlated-error and degrees-of-freedom alternatives (Sec. 6.3):
  - **Baseline (point-by-point independent):** $\sigma_i = \sqrt{0.005^2 + (0.05\,y_i)^2}$ (empirical scatter + $5\%$ $\lambda_0$ uncertainty treated independently at each point).
  - **Tight:** $\sigma_i = 0.004$ (pure statistical scatter floor).
  - **Conservative:** $\sigma_i = \sqrt{0.006^2 + (0.10\,y_i)^2}$.
  - **Correlated-error & DOF sensitivity checks (Sec. 6.3):** (i) DOF-adjusted $\chi^2/(N-3)$ ($N-3=17$ for 3D per-sheet scans); (ii) rank-1 correlated $5\%$ $\lambda_0$-scale covariance $\Sigma_{ij} = 0.005^2\delta_{ij} + (0.05\,y_i)(0.05\,y_j)$ ($\chi^2_{\rm corr}/N$); (iii) exact multiplicative scale-profiled $\chi^2_{\rm prof}/N = \frac{1}{N}\min_{\delta_\lambda}[\sum_i(((1+\delta_\lambda)y_i^{\rm mod}-y_i^{\rm exp})/0.005)^2 + (\delta_\lambda/0.05)^2]$; (iv) combined AR(1) scatter ($\rho=0.3$) plus correlated $5\%$ scale ($\chi^2_{\rm corr+AR}/N$); and (v) AR(1)-correlated baseline $\Sigma_{ij} = \sigma_i\sigma_j\rho^{|i-j|}$ ($\rho = 0.3, 0.5$).
- Normalization-independent experimental diagnostics: $R_{0.1/0.4} \equiv [\Delta\lambda/T^2]_{0.10}/[\Delta\lambda/T^2]_{0.40} = 1.168 \pm 0.436$; effective power-law exponent $p_{\rm eff} = 1.653$ on $[0.045, 0.305]$ (MC $1.634\pm 0.332$ at $\sigma=0.004$), `1.776` on $[0.075, 0.305]$, `1.987` on $[0.095, 0.405]$, `2.228` on $[0.120, 0.450]$.

### 4.2 Tight-Binding Normal-State Properties

| Model | $\bar{v}_F$ [eV·Å] | $\gamma_{\rm SH}$ [mJ/(mol·K$^2$)] | $\lambda_{0,\rm bare}$ [nm] | DOS $(\alpha,\beta,\gamma)$ | Superfluid $(\alpha,\beta,\gamma)$ | $\langle|u_{xy}|^2\rangle$ |
|---|---|---|---|---|---|---|
| 2D ($k_z=0$) | `0.4961` | `38.66` | `93.7` | `(15.16, 24.85, 59.99)%` | `(22.27, 47.95, 29.79)%` | `(0.162, 0.266, 0.864)` |
| 3D ($k_z$-warped) | `0.4916` | `38.87` | `94.4` | `(15.01, 24.90, 60.09)%` | `(23.18, 46.87, 29.95)%` | `(0.168, 0.216, 0.868)` |

Band-averaged velocities (3D): $\bar{v}_\alpha=0.655$, $\bar{v}_\beta=0.722$, $\bar{v}_\gamma=0.355\text{ eV\AA}$; cyclotron masses (2D): $m^* = (3.98, 6.52, 15.73)\,m_e$ (matching dHvA $(3.3, 7.0, 16.0)\,m_e$).

### 4.3 Benchmark Reproduction and Limiting Cases
- **Landaeta Fig. 4(b):** vertical (`n=94`) `max|diff| = 0.00017`, `rms = 0.00008`; horizontal (`n=54`) `max|diff| = 0.00023`, `rms = 0.00008`.
- **Røising Fig. 4(c) ($n=25$, $T/T_c = 0.05\text{–}0.80$):** `Conv A` ($\lambda_L = 134\text{ nm}$ fixed, exact $v_{F,y}$, $w_k$) gives `rms = 0.01039`, `max = 0.01845`; `Conv B` ($\alpha_{\rm scale} = 1.547$) gives `rms = 0.01877`, `max = 0.03457`. (Note: replacing exact $\tilde{K}(\tilde{q};0)$ by $1$ worsens `rms` to `0.0704`.)
- **Exact analytic $\tilde{K}(\tilde{q};0)$ vs Matsubara sum ($T=0.005\,T_c$, $\tilde{q}=0\text{–}1000$):** `max|diff| = 6.28e-7`.
- **Local $T$-linear limit ($n_\theta = 2048$):** numerical/exact-local ratio = `0.99957` ($0.02\,T_c$), `0.99979` ($0.04\,T_c$), `0.99996` ($0.06\,T_c$), `1.00000` ($0.10\,T_c$).
- **Nonlocal KL vertical ($\tilde{K}_0=1$ vs Eq. S26):** ratio = `0.9993` ($0.02\,T_c$), `1.0031` ($0.04\,T_c$), `1.0126` ($0.08\,T_c$). Ultra-fine `q`-grid vs closed-form $\frac{\pi\sqrt{2}}{3}\kappa_0(k_BT/\Delta_0)^2$: `0.9511` ($0.010\,T_c$), `0.9660` ($0.020\,T_c$), with diffuse/specular = `0.4833, 0.4993, 0.5067` at $0.01, 0.02, 0.04\,T_c$.
- **DOS slope calibration (`compute_dos_slope` at $0.04\,T_c$):** normal state `3.28986813` vs $\pi^2/3 = 3.28986813$ (exact); single-band analytical line node `implied D_eff/D0 = 0.99767`; 3D FS at $\Delta_0=0.2500\text{ meV}$ yields `0.2493` meV (horizontal) and `0.2750` meV (vertical, $+10.0\%$ Van Hove effect on $\gamma$).

---

## 5. Convergence Tables (with One Refinement Beyond Production)

Graded composite Gauss–Legendre panels (12 panels on $k_z\in[0,2\pi]$ clustered within $0.08\text{ rad}$ of $0,\pi/2,\pi,3\pi/2,2\pi$; 6 panels on $\theta\in[0,\pi/2]$ clustered within $0.08\text{ rad}$ of $0,\pi/4,\pi/2$). Production scans use `GL_6x6` (`q4000_n140`, `nmf=8`); headline models are verified at `GL_8x8` (`q8000_n200`, `nmf=12`); `GL_12x12` (`q40000_n320`, `nmf=32`) provides one refinement beyond.

### 5.1 Fermi-Surface Mesh Convergence (3D warped, specular, $T/T_c \in [0.04, 0.10, 0.20, 0.40, 0.50]$)

| Mesh | $N_{\rm tot}$ | `V_R` max$|\Delta - \text{GL12}|$ | `VVH` max$|\Delta - \text{GL12}|$ | `VxH` max$|\Delta - \text{GL12}|$ | `VVX` max$|\Delta - \text{GL12}|$ |
|---|---|---|---|---|---|
| `GL_4x4` | 3,456 | `2.69e-04` | `3.13e-04` | `4.34e-04` | `3.86e-04` |
| `GL_6x6` (scans) | 7,776 | `9.88e-06` | `1.15e-05` | `2.38e-05` | `2.50e-05` |
| `GL_8x8` (headline) | 13,824 | `4.89e-07` | `2.46e-06` | `4.68e-06` | `6.43e-06` |
| `GL_12x12` (ref) | 31,104 | `0.00` | `0.00` | `0.00` | `0.00` |
| `Unif_128x64` (x-check) | 24,576 | `8.78e-04` | `6.70e-04` | `1.66e-03` | `1.68e-03` |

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

**Self-consistent $\lambda_L$ vs fixed $\lambda_L=134\text{ nm}$:** `V_R`: $\lambda_L = 123.15\text{ nm}$ ($r_0 = 1.0881$, max shift `0.00439`); `VVH`: `124.47 nm` ($r_0 = 1.0766$, shift `0.00360`); `VxH`: `118.85 nm` ($r_0 = 1.1275$, shift `0.00920`); `VVX`: `123.51 nm` ($r_0 = 1.0849$, shift `0.00406`).

---

## 6. Main Quantitative Results

### 6.1 Headline Models Verified at `GL_8x8`, `q8000_n200`, `nmf=12` (Self-Consistent $\lambda(0)=134.0\text{ nm}$, 15-pt Grid)

| Model (BC) | $\lambda_L$ [nm] | $\chi^2_\nu$ ($\le 0.5$) | $\chi^2_{\rm off}$ ($|\delta_0|\le .004$) | $\chi^2_\nu$ ($\le 0.3$) | $\chi^2_{\rm tight}$ | $R_{0.1/0.4}$ | $p_{\rm eff}$ | $D_{\rm SH}$ [meV] | Bon. RMS |
|---|---|---|---|---|---|---|---|---|---|
| `V_Roising` `(0.35,0.35,0.175)` (spec) | 123.15 | **0.95** | 0.92 | 0.54 | 4.46 | 1.028 | 2.01 | 0.267 | 0.0614 |
| `V_eq_028` (spec) | 123.70 | **0.78** | 0.61 | 0.43 | 3.53 | 0.923 | 2.06 | 0.308 | 0.0628 |
| `H_eq_030` (spec) | 127.33 | 2.02 | 1.90 | 1.50 | 8.47 | 1.755 | 1.55 | 0.299 | 0.0635 |
| `VVH_eq_026` (spec) | 124.75 | **0.52** | 0.52 | 0.50 | **1.53** | **1.013** | **1.92** | **0.233** | **0.0546** |
| `VVH_STM` `(0.35,0.35,0.175)` (spec) | 124.83 | **1.10** | 1.07 | 0.46 | 5.84 | 1.172 | 1.83 | **0.203** | 0.0639 |
| `VVH_3Dbest` `(0.35,0.26,0.22)` (spec) | 124.68 | **0.52** | 0.52 | 0.48 | **1.57** | 1.047 | 1.89 | **0.221** | 0.0564 |
| `VVH_3Dbest10` `(0.30,0.26,0.24)` (spec) | 124.73 | **0.50** | 0.50 | 0.46 | **1.51** | 1.030 | 1.90 | **0.228** | 0.0562 |
| `HVH_best` 2D `(0.22,0.35,0.22)` (spec) | 125.48 | **1.01** | 0.83 | 1.08 | 2.56 | 1.365 | 1.69 | **0.230** | 0.0550 |
| `HVH_3Dbest` `(0.40,0.26,0.22)` (spec) | 125.34 | **0.71** | 0.68 | 0.66 | 2.16 | 1.222 | 1.77 | **0.230** | 0.0570 |
| `VHH_3Dbest` `(0.26,0.40,0.20)` (spec) | 126.26 | **1.40** | 1.21 | 1.38 | 4.36 | 1.464 | 1.68 | **0.228** | 0.0575 |
| `HVV_026_035` `(0.35,0.26,0.26)` (spec) | 124.08 | 0.63 | 0.63 | 0.57 | 2.02 | 1.110 | 1.88 | 0.314 | 0.0574 |
| `VVX_B1g_070` `(0.28,0.24,0.70)` (spec) | 123.51 | **0.67** | 0.67 | 0.62 | 2.02 | 1.064 | 1.93 | **0.227** | 0.0565 |
| `VVX_B1g_055` `(0.28,0.26,0.55)` (spec) | 123.14 | **0.77** | 0.75 | 0.75 | 2.26 | 1.142 | 1.88 | **0.206** | 0.0564 |
| `VVX_B1g_040` `(0.40,0.26,0.40)` (spec) | 122.68 | **1.04** | 0.97 | 0.98 | 3.25 | 1.265 | 1.81 | **0.180** | 0.0573 |
| `XVX_B1g` `(0.75,0.22,0.85)` (spec) | 123.77 | **1.07** | 1.04 | 0.88 | 3.96 | 1.217 | 1.84 | **0.231** | 0.0585 |
| `XXX_B1g_060` `(0.60,0.60,0.60)` (spec) | 123.07 | 4.03 | 3.55 | 3.28 | 16.60 | 1.947 | 1.59 | 0.184 | 0.0643 |
| `XXX_B1g_3Dbest` `(0.75,0.45,0.85)` (spec) | 123.30 | 3.97 | 3.43 | 3.37 | 15.70 | 1.932 | 1.59 | 0.200 | 0.0634 |
| `Eg_chiral_045` (spec) | 127.65 | 4.07 | 3.97 | 0.78 | 24.80 | 1.782 | 1.55 | 0.346 | 0.0763 |
| `VxH_055` proxy (spec) | 122.49 | 4.58 | 3.35 | 5.17 | 11.81 | 1.911 | 1.60 | 0.171 | 0.0549 |
| `DIFF_VVH_0228` (diff) | 112.86 | **0.50** | 0.35 | 0.47 | **1.75** | 0.783 | 2.04 | **0.204** | 0.0576 |
| `DIFF_HVH_2D` `(0.22,0.26,0.22)` (diff) | 113.70 | **0.48** | 0.43 | 0.35 | 1.83 | 1.058 | 1.82 | **0.215** | 0.0596 |
| `DIFF_VHH_2D` `(0.35,0.22,0.22)` (diff) | 114.01 | **0.82** | 0.68 | 0.87 | 2.03 | 1.268 | 1.73 | **0.226** | 0.0533 |
| `DIFF_VHH_3D` `(0.22,0.28,0.22)` (diff) | 114.31 | **0.58** | 0.56 | 0.57 | **1.68** | 1.194 | 1.77 | **0.222** | 0.0561 |
| `DIFF_HVV_3D` `(0.35,0.26,0.15)` (diff) | 111.85 | **0.48** | 0.45 | 0.40 | **1.64** | 0.916 | 1.99 | **0.231** | 0.0578 |
| `DIFF_VVX_045` `(0.20,0.24,0.45)` (diff) | 111.27 | **0.41** | 0.37 | 0.37 | **1.35** | 0.881 | 1.99 | **0.174** | 0.0570 |
| `DIFF_V_0228` (diff) | 111.38 | **0.62** | 0.43 | 0.58 | 2.27 | 0.667 | 2.20 | 0.251 | 0.0561 |
| `DIFF_H_026` (diff) | 115.43 | 0.99 | 0.97 | 0.75 | 3.90 | 1.428 | 1.66 | 0.260 | 0.0608 |

*(Note: at `GL_6x6`, `VHH_3Dbest` `(0.26,0.40,0.20)` gives $\chi^2_\nu=1.41$, $D_{\rm SH}=0.228\text{ meV}$; `HVH_3Dbest` `(0.40,0.26,0.22)` gives $\chi^2_\nu=0.71$, $D_{\rm SH}=0.229\text{ meV}$; `VVX_B1g_070` `(0.28,0.24,0.70)` gives $\chi^2_\nu=0.67$, $D_{\rm SH}=0.227\text{ meV}$.)*

### 6.2 Full Catalog Highlights (3D Warped, Specular unless `DIFF_`/`AS155_`; see `mixed_nodes_results.json` & `followup_results.json`)

- **3D $k_z$-warping check** ($\Delta_0 = 0.35\text{ meV}$, pure H): `H_3b_sin2` ($k_z=0$ node): $\chi^2_\nu=6.87$; `H_3b_cos2` ($k_z=\pi$ node, zero warping): $\chi^2_\nu=6.10$; `H_3b_sin`: $\chi^2_\nu=6.46$; `H_3b_sin2_cyl`: $\chi^2_\nu=7.08$. Difference in $\Delta\lambda/\lambda_0$ is $\le 0.003$.
- **All 6 band-selective partitions (2D $(\Delta_V,\Delta_H)\in[0.15,0.85]^2$ & independent 3D $[0.15,0.40]^3$, specular vs diffuse):**
  - Specular 2D (`121` pts): `VVH`: 11 ok, **5 +SH**; `HVH`: 9 ok, **1 +SH**; `HVV`: 9 ok, **0 +SH**; `VHV`: 4 ok, **0 +SH**; `VHH`: 4 ok, **0 +SH**; `HHV`: 0 ok, **0 +SH**.
  - Specular 3D original 7-pt grid (`[0.15,0.18,0.22,0.26,0.30,0.35,0.40]^3`, `343` pts, all 6 partitions): `VVH`: 66 ok, **32 +SH** (best `(0.35,0.26,0.22)`, $\chi^2_\nu=0.51$, $D_{\rm SH}=0.220$); `HVH`: 48 ok, **13 +SH** (best `(0.40,0.26,0.22)`, $\chi^2_\nu=0.71$, $D_{\rm SH}=0.229$); `VHH`: 17 ok, 0 +SH (omits `0.20`; best SH-ok `(0.30,0.40,0.18)`, $\chi^2_\nu=1.61$); `HVV`: 51 ok, **0 +SH** ($\ge 7.80$); `VHV`: 24 ok, **0 +SH** ($\ge 15.03$); `HHV`: 0 ok, **0 +SH** ($\ge 35.15$).
  - Specular 3D refined 10-pt grid (`[0.15,0.18,0.20,0.22,0.24,0.26,0.28,0.30,0.35,0.40]^3`, `1000` pts, all 6 partitions):
    - `VVH`: 236 ok, **121 +SH** (exact self-consistent best `(0.30,0.26,0.24)`: $\chi^2_\nu=0.50$, $D_{\rm SH}=0.227$);
    - `HVH`: 176 ok, **45 +SH** (best `(0.40,0.26,0.22)`: $\chi^2_\nu=0.71$, $D_{\rm SH}=0.229$);
    - `VHH`: 66 ok, **3 +SH (exact self-consistent: 3)** (best `(0.26,0.40,0.20)`: $\chi^2_\nu=1.41$, $D_{\rm SH}=0.228$);
    - `HVV`: 179 ok, **0 +SH** ($\ge 7.80$); `VHV`: 85 ok, **0 +SH** ($\ge 15.03$); `HHV`: 0 ok, **0 +SH** ($\ge 35.15$).
  - Diffuse 2D (`16` pts in $\{0.18,0.22,0.26,0.35\}^2$): `VVH`: **3 +SH** (`0.22,0.26`: $\chi^2_\nu=0.56, D_{\rm SH}=0.214$); `HVH`: **3 +SH** (`0.26,0.22`: $\chi^2_\nu=0.47, D_{\rm SH}=0.214$); `VHH` ($\alpha$-only-vertical): **2 +SH** (`0.35,0.22`: $\chi^2_\nu=0.82, D_{\rm SH}=0.225$); `HVV`: **0 +SH** ($\ge 6.27$); `VHV`: **0 +SH** ($\ge 20.65$); `HHV` ($\gamma$-only-vertical): **0 +SH** ($\ge 58.72$).
  - Diffuse 3D refined 10-pt grid (`1000` pts, all 6 partitions): `VVH`: **195 +SH** (`(0.35,0.22,0.18)`, $\chi^2_\nu=0.42, D_{\rm SH}=0.187$); `HVH`: **190 +SH** (`(0.22,0.22,0.28)`, $\chi^2_\nu=0.39, D_{\rm SH}=0.231$); `VHH`: **122 +SH** (`(0.22,0.28,0.22)`, $\chi^2_\nu=0.58, D_{\rm SH}=0.221$); `HVV`: **19 +SH** (`(0.35,0.26,0.15)`, $\chi^2_\nu=0.48, D_{\rm SH}=0.230$); `VHV`: **1 +SH (exact: 1)** (`(0.22,0.35,0.15)`, $\chi^2_\nu=1.06, D_{\rm SH}=0.234$); `HHV` ($\gamma$-only-vertical): **0 +SH** ($\ge 7.39$).
- **Single-irrep even-parity $B_{1g}$ partial- vs all-sheet crossing states (`V` = $\cos 2\theta$, `X` = $\cos 2\theta \cos k_z$; $\Delta_V\in[0.15,0.40]$, $\Delta_X\in[0.15,1.20]\text{ meV}$):**
  - *Specular BC:*
    - `VVX` (crossing on $\gamma$ only): **108/1400 +SH** (best `(0.28,0.24,0.70)`: $\chi^2_\nu=0.67$, $D_{\rm SH}=0.227$); joint fits span $\Delta_\gamma \in [0.40, 0.75]\text{ meV}$ (`dg=0.40`: 13 +SH, best `(0.40,0.26,0.40)` $\chi^2_\nu=1.04, D_{\rm SH}=0.181$; `dg=0.45`: 19 +SH, `(0.35,0.26,0.45)` $0.92, 0.191$; `dg=0.55`: 22 +SH, `(0.28,0.26,0.55)` $0.78, 0.207$; `dg=0.65`: 22 +SH, `(0.30,0.24,0.65)` $0.70, 0.222$; `dg=0.70`: 20 +SH, `(0.28,0.24,0.70)` $0.67, 0.227$; `dg=0.75`: 12 +SH, `(0.26,0.24,0.75)` $0.68, 0.232$; `0` for $\Delta_\gamma\le 0.35$ or $\ge 0.85$).
    - `XVX` (crossing on $\alpha,\gamma$; vertical on $\beta$): **53/1960 +SH** (best `(0.75,0.22,0.85)`: $\chi^2_\nu=1.08$, $D_{\rm SH}=0.232$).
    - `XVV`, `VXV`, `VXX`, `XXV`: **0 +SH** (best SH-ok $\chi^2_\nu = 1.92, 2.25, 2.32, 2.67$).
    - `XXX` (all three sheets crossing): **0/2744 ok, 0 +SH** (best `(0.75,0.45,0.85)`: $\chi^2_\nu=3.99$ at `GL_6x6`, `3.97` at `GL_8x8`, $D_{\rm SH}=0.200$).
  - *Diffuse BC:* `VVX` (`125/1400`, best `(0.20,0.24,0.45)`: $\chi^2_\nu=0.42, D_{\rm SH}=0.174$), `XVV` (`183/1400`, `0.41`), `VXV` (`180/1400`, `0.68`), `XVX` (`123/1960`, `0.55`), `VXX` (`23/1960`, `1.22`), and `XXV` (`18/1960`, `1.38`) all admit joint fits, while **`XXX` (all three sheets crossing) has `0/2744` ok, `0` +SH** (best SH-ok `(0.40,0.35,1.00)`: $\chi^2_\nu=2.53, D_{\rm SH}=0.174$).
- **All-sheet crossing & $E_g$ states (equal-gap optimal $\Delta_0$):**
  *(Symmetry & bct-periodicity note: `cos(2θ)cos(k_z)` (`B1g_x_coskz_060`) is the exact bct-periodic even-parity spin-singlet $B_{1g}$ crossing state; `cos(2θ)sin(k_z)` (`B1g_x_sinkz_060`) is exact bct-periodic odd-parity $B_{2u}$ ($\sigma_h$-odd, $I$-odd); `cos(2θ)sin(k_z/2)` and `cos(2θ)cos(k_z/2)` flip sign under the $I4/mmm$ bct shift $(k_x,k_y,k_z)\to(k_x+2\pi,k_y,k_z+2\pi)$ and serve as single-plane proxies; `eg_nematic_dxz`, `s_plus_i_eg_chiral`, and `b2g_bct_interlayer` are exact bct-periodic irreps.)*
  - `B1g_x_coskz` ($\cos 2\theta \cos k_z$, exact bct-periodic even-parity $B_{1g}$): equal `0.60 meV` gives $\chi^2_\nu=4.06$ (`4.03` at `GL_8x8`), $D_{\rm SH}=0.184$; diffuse best $\Delta_0=0.45$, $\chi^2_\nu=2.47$, $D_{\rm SH}=0.146$.
  - `B1g_x_sinkz` ($\cos 2\theta \sin k_z$, exact bct-periodic odd-parity $B_{2u}$) & proxies `B1g_x_sinkz2`, `B1g_x_coskz2`: at $\Delta_0=0.60\text{ meV}$, $\chi^2_\nu=4.07$, `3.97`, and `4.12` ($D_{\rm SH}=0.184$), respectively; diffuse `B1g_x_sinkz2` best $\Delta_0=0.45$, $\chi^2_\nu=2.40$, $D_{\rm SH}=0.145$; `AS155` best $\Delta_0=0.55$, $\chi^2_\nu=3.52$.
  - `d_ig_H` (`0.35/0.60`): $\chi^2_\nu = 42.61 / 4.75$.
  - `B2g_bct` ($\sin(k_x/2)\sin(k_y/2)\cos(k_z/2)$): spec $\ge 58.50$ (`0.60`), diff $\ge 10.38$ (`0.85`, $R_{0.1/0.4}=3.48$, $p_{\rm eff}=1.05$).
  - `Eg_chiral` ($d_{xz}+id_{yz}$): spec best $\Delta_0=0.45$, $\chi^2_\nu=4.07$, $D_{\rm SH}=0.342$; diff best $\Delta_0=0.38$, $\chi^2_\nu=2.47$, $D_{\rm SH}=0.288$.
  - `Eg_nem_dxz`: spec best $\Delta_0=0.85$, $\chi^2_\nu=9.61$, $D_{\rm SH}=0.094$; diff best $\Delta_0=0.55$, $\chi^2_\nu=7.71$.
  - `Eg_nem_dyz` ($\mathbf{j}\parallel\hat{y}$): spec best $\Delta_0=1.05$, $\chi^2_\nu=107.00$, $p_{\rm eff}=1.00$; diff $\ge 48.84$, $p_{\rm eff}=1.01$.
  - `Eg_nem_11` (`0.45`, uniform $128\times 48$): $\chi^2_\nu = 56.85$, $R_{0.1/0.4}=1.925$.
  - `s_prime_iEg` ($r_{eg}=0.5/1.0$): $\chi^2_\nu = 21.86 / 13.14$, $p_{\rm eff}=2.38/2.29$, $D_{\rm SH}=0.551/1.083$.
- **Smooth interpolation $B_{1g}(1+r\cos k_z)/(1+|r|)$ and deep minimum $\cos 2\theta(\epsilon_z + (1-\epsilon_z)|\sin(k_z/2)|)$ (all-sheet, optimal $\Delta_0$):**
  - `B1g_mod` (non-monotonic dip from `r=0.50` to `r=0.70` reflects coarse discrete `D` grid spacing): $r=0.00$: `0.78` (`0.28`); $r=0.30$: `1.28` (`0.35`); $r=0.50$: `2.70` (`0.52`); $r=0.70$: `1.58` (`0.65`, $2\Delta_0/k_BT_c=10.1$); $r=0.85$: `4.80` (`0.80`); $r=1.00$ (quadratic horizontal touching): `10.63` (`1.25`, $p_{\rm eff}=1.17$, $D_{\rm SH}=0.116$); $r=1.50$ (two split linear crossings): `4.52` (`1.25`, $p_{\rm eff}=1.99$, $D_{\rm SH}=0.262$).
  - `NearH`: $\epsilon_z=0.50$: `0.63` (`0.35`); $\epsilon_z=0.30$: `3.08` (`0.45`); $\epsilon_z=0.15$: `1.97` (`0.45`); $\epsilon_z=0.10$: `2.58` (`0.55`); $\epsilon_z=0.05$: `2.88` (`0.55`); $\epsilon_z=0.02$: `4.00` (`0.55`).
- **Nonlocal $\alpha$-scale sensitivity (`alpha_scale=1.547`):** `V_3b` best `1.48` (`0.26`), `H_3b_sin2` best `1.49` (`0.26`), `VVH` best `1.85` (`0.26`), `B1g×H` best `3.52` (`0.55`).

### 6.3 Sensitivity of Joint-Fit Verdicts to the $\chi^2/N$ Cut, Degrees of Freedom, and Correlated Errors

Because the baseline joint-fit rule uses $\chi^2/N \le 1.5$ ($N=20$, not $N-k$) with point-by-point independent errors $\sigma_i = \sqrt{0.005^2 + (0.05\,y_i)^2}$ together with $\Delta_{\rm eff}^{\rm SH} \in [0.174, 0.234]\text{ meV}$, we test how every 3D partition behaves when varying the cut ($\le 1.0, 1.2, 1.5, 2.0$), normalizing by $N - 3 = 17$ degrees of freedom ($\chi^2/17 \le 1.5$), or relaxing error independence (`mixed_nodes_results.json`, `followup_results.json`).

**Exact specular `VHH` joint-fit pocket (all 3 passing points out of 1000 on $[0.15, 0.40]^3\text{ meV}$, exact self-consistent $\lambda_L$ at `GL_6x6`):**
1. `(0.26, 0.40, 0.20)` meV: $\chi^2/N = 1.406$ (`1.405` at `GL_8x8`, `1.398` direct at $T_{\rm exp}$), $\chi^2/17 = 1.654$, $\chi^2_{\rm corr}/N = 2.325$ (`2.324` at `GL_8x8`), $\chi^2_{\rm prof}/N = 2.485$, $\chi^2_{\rm corr+AR}/N = 1.779$, $D_{\rm SH} = 0.228\text{ meV}$.
2. `(0.28, 0.40, 0.20)` meV: $\chi^2/N = 1.457$, $\chi^2/17 = 1.715$, $\chi^2_{\rm corr}/N = 2.333$, $\chi^2_{\rm prof}/N = 2.632$, $\chi^2_{\rm corr+AR}/N = 1.783$, $D_{\rm SH} = 0.231\text{ meV}$.
3. `(0.30, 0.35, 0.20)` meV: $\chi^2/N = 1.483$, $\chi^2/17 = 1.745$, $\chi^2_{\rm corr}/N = 2.346$, $\chi^2_{\rm prof}/N = 2.417$, $\chi^2_{\rm corr+AR}/N = 1.804$, $D_{\rm SH} = 0.228\text{ meV}$.

**3D Specular Joint-Fit Counts ($D_{\rm SH} \in [0.174, 0.234]\text{ meV}$) Across Cuts and Error Models:**

| Partition (grid) | $\le 1.0$ | $\le 1.2$ | $\le 1.5$ (base) | $\le 2.0$ | $\chi^2/17 \le 1.5$ | $\chi^2_{\rm corr}/N \le 1.5$ | $\chi^2_{\rm prof}/N \le 1.5$ | $\chi^2_{\rm corr+AR}/N \le 1.5$ | Best $\chi^2/N$ (exact) | Best $\chi^2_{\rm corr}/N$ (exact) |
|---|---|---|---|---|---|---|---|---|---|---|
| `VVH` (1000) | 74 | 93 | **121** | 146 | 101 | 153 | 198 | 136 | **0.50** | **0.93** `(0.28,0.26,0.26)` |
| `HVH` (1000) | 17 | 31 | **45** | 68 | 37 | 25 | 53 | 41 | **0.71** | **1.22** `(0.40,0.26,0.22)` |
| `VHH` (1000) | **0** | **0** | **3** | 19 | **0** | **0** | **0** | **0** | **1.41** (`1.40` `GL_8`) | **2.24** `(0.24,0.35,0.22)` |
| `HVV` / `VHV` / `HHV` (1000) | 0 | 0 | **0** | 0 | 0 | 0 | 0 | 0 | `7.80 / 15.03 / 35.15` | `3.50 / 6.22 / 11.32` |
| `VVX` (1400) | 43 | 74 | **108** | 149 | 83 | 66 | 81 | 100 | **0.67** | **1.16** `(0.26,0.24,0.75)` |
| `VVX` ($\le 0.40$, 600) | 0 | 5 | **13** | 22 | 8 | **0** | **0** | 2 | **1.04** | `1.73` `(0.30,0.28,0.40)` |
| `XVX` (1960) | 0 | 12 | **53** | 133 | 24 | **0** | **0** | 2 | **1.08** (`1.07` `GL_8`) | `1.80` `(1.20,0.22,0.70)` |
| `XVV` / `VXV` / `VXX` / `XXV` | 0 | 0 | **0** | 1 / 0 / 0 / 0 | 0 | 0 | 0 | 0 | `1.92–2.67` | `2.44–4.53` |
| `XXX` (2744) | 0 | 0 | **0** | 0 | 0 | 0 | 0 | 0 | `3.99` (`3.97` `GL_8`) | `5.91` `(1.20,0.55,0.85)` |

**Headline `GL_8x8` Correlated-Error, $p$-Value & Residual-Structure Diagnostics ($N=20$, $T/T_c \le 0.50$):**

| Headline Model (`GL_8x8`) | $\chi^2/N$ | $\chi^2/17$ ($p_{17}$) | $\chi^2_{\rm corr}/N$ ($p_{{\rm c},17}$) | $\chi^2_{\rm prof}/N$ | $\chi^2_{\rm prof+off}/N$ | $\chi^2_{\rm corr+AR}/N$ | $DW$ | $\rho_1$ | Runs ($p_{\le}$) |
|---|---|---|---|---|---|---|---|---|---|
| *Empirical quad-in-$T^2$ fit* | *0.39* | — | *0.84* | — | — | — | *2.02* | *`-0.06`* | *10* |
| `VVH_3Dbest10` `(0.30,0.26,0.24)` | **0.50** | **0.58** (`0.906`) | **0.95** (`0.333`) | **0.96** | **0.96** | **1.10** | 1.60 | `+0.17` | 8 (`0.208`) |
| `VVH_eq_026` `(0.26,0.26,0.26)` | **0.52** | **0.62** (`0.883`) | **0.96** (`0.313`) | **0.95** | **0.95** | **1.13** | 1.54 | `+0.19` | 8 (`0.208`) |
| `VVX_B1g_070` `(0.28,0.24,0.70)` | **0.67** | **0.79** (`0.707`) | **1.18** (`0.133`) | **1.22** | **1.19** | **1.17** | 1.20 | `+0.39` | 3 (`0.0002`) |
| `HVH_3Dbest` `(0.40,0.26,0.22)` | **0.71** | **0.83** (`0.659`) | **1.22** (`0.107`) | **1.27** | **1.20** | **1.20** | 1.15 | `+0.41` | 9 (`0.242`) |
| `XVX_B1g` `(0.75,0.22,0.85)` | **1.07** | **1.26** (`0.205`) | 1.86 (`0.003`) | 2.03 | 1.86 | 1.51 | 0.78 | `+0.60` | 7 (`0.055`) |
| `VHH_3Dbest` `(0.26,0.40,0.20)` | **1.40** | 1.65 (`0.044`) | 2.32 (`0.0001`) | 2.48 | 2.07 | 1.78 | **0.62** | **`+0.66`** | **5 (`0.0063`)** |
| `H_eq_030` `(0.30,0.30,0.30)` | 2.02 | 2.38 (`0.001`) | 2.92 (`<1e-4`) | 3.44 | 2.78 | 2.13 | 0.45 | `+0.77` | 5 (`0.0063`) |
| `XXX_B1g_3Dbest` `(0.75,0.45,0.85)` | 3.97 | 4.67 (`<1e-4`) | 6.61 (`<1e-4`) | 7.95 | 6.79 | 4.29 | 0.28 | `+0.85` | 5 (`0.0063`) |
| `DIFF_VVH_0228` (diffuse) | **0.50** | **0.59** (`0.903`) | **1.12** (`0.171`) | **1.12** | **0.88** | **1.33** | 1.57 | `-0.28` | 8 (`0.460`) |
| `DIFF_VHH_3D` `(0.22,0.28,0.22)` | **0.58** | **0.69** (`0.821`) | **1.05** (`0.224`) | **1.07** | **1.04** | **1.15** | 1.38 | `+0.28` | 10 (`0.430`) |

*Takeaway from Sec. 6.3:* Relative to a smooth quadratic-in-$T^2$ polynomial, the digitized Landaeta residuals are nearly ideal white noise ($DW = 2.02$, $\rho_1 = -0.06$, `10/20` runs, $\chi^2/N = 0.39$, $\chi^2_{\rm corr}/N = 0.84$). By contrast, specular `VHH`'s residuals are systematically structured — 10 consecutive positive residuals across $T/T_c \in [0.08, 0.37]$ followed by 4 consecutive negative residuals at $[0.40, 0.50]$ ($DW = 0.62$, $\rho_1 = +0.66$, 5 runs, exact Wald–Wolfowitz one-sided $p = 0.0063$), indicating genuine curvature mismatch rather than experimental drift. When the $5\%$ $\lambda_0$ uncertainty is treated properly as a common correlated scale error ($\Sigma_{ij} = 0.005^2\delta_{ij} + (0.05\,y_i)(0.05\,y_j)$, or exact scale profiling), this shape mismatch cannot be absorbed into independent high-$T$ error bars and `VHH` drops from `3/1000` to `0/1000` ($\chi^2_{\rm corr}/N \ge 2.24$; `2.32` at `(0.26, 0.40, 0.20)` with $p_{{\rm c},17} = 1.5\times 10^{-4}$; still `2.07` even when jointly profiling both a common $5\%$ scale factor and a bounded zero-$T$ offset $|\delta_0| \le 0.004$), just as it drops to `0/1000` for $\chi^2/N \le 1.2$ or $\chi^2/(N-3) \le 1.5$ ($p_{17} = 0.044$). Moreover, this floor is **not** a grid-discretization or `[0.15, 0.40]^3` box-edge artifact: solving $\Delta_\gamma$ continuously along the upper specific-heat boundary ($D_{\rm SH} = 0.234\text{ meV}$) across $\Delta_\alpha \in [0.18, 0.30]\text{ meV}$ and extending $\Delta_\beta$ up to $0.85\text{ meV}$ (`vhh_continuous_sh_boundary` in `followup_results.json`) still places the global minimum inside $[0.15, 0.40]^3$ at `(0.24, 0.40, 0.213)` meV with $\chi^2/N = 1.351$ (`1.350` at `GL_8x8`), $\chi^2/17 = 1.590$ (`1.589`), and $\chi^2_{\rm corr}/N = 2.232$ (`2.231`; minimum correlated `2.208` at `(0.26, 0.35, 0.216)` meV), because raising $\Delta_\beta > 0.40\text{ meV}$ forces $\Delta_\gamma$ down to keep $D_{\rm SH} \le 0.234\text{ meV}$, amplifying $\gamma$'s horizontal-node excess. Conversely, placing AR(1) correlation ($\rho = 0.3\text{–}0.5$) directly on the diagonal $\sigma_i$ without correlating the scale term lowers the penalty on correlated runs (`VHH` gives $\chi^2_{\rm AR0.5}/N = 1.06$, `22–27/1000`), confirming that borderline verdicts (`VHH`, `XVX`, and `VVX` at $\le 0.40\text{ meV}$) are sensitive to both the cut and the error covariance. By contrast, under specular BC the core compatible set (`VVH`, `HVH`, and `VVX` at $\Delta_\gamma \in [0.45, 0.75]\text{ meV}$) and the excluded set (`HVV`, `VHV`, `HHV`, and all-sheet `XXX`) are invariant across all cuts and covariance models tested; likewise under diffuse BC, `VVH` (`333/1000`), `HVH` (`275/1000`), `VHH` (`136/1000`), `HVV` (`25/1000`), `VVX` (`252/1400`), `XVV` (`221/1400`), `XVX` (`181/1960`), and `VXV` (`109/1400`) all survive $\chi^2_{\rm corr}/N \le 1.5$, while `HHV` (`0/1000`, $\chi^2_{\rm corr}/N \ge 3.37$) and `XXX` (`0/2744`, $\ge 3.88$) still fail.

Summary plots are in [summary_mixed_nodes.png](summary_mixed_nodes.png).

---

## 7. Weakest Steps, Scope Limits, and Open Questions

1. **Surface boundary condition uncertainty (most important physical caveat):** Landaeta et al. note a $\sim 100\text{ nm}$ amorphous surface layer on their FIB-milled sphere. Because specular vs diffuse scattering shifts the nonlocal response by a factor of $\sim 1.6\text{–}2.0$, determining the true specularity parameter $p\in[0,1]$ is essential to separate `V_Roising` (works only if $p\approx 1$) from the broader set of band-selective and partial-sheet crossing topologies that fit under diffuse scattering ($p\approx 0$).
2. **Clean-limit, symmetry, statistical-cut, and single-particle assumptions:** Band-selective `VVH`, `HVH`, and `VHH` are phenomenological multi-component node topologies rather than a single $D_{4h}$/$I4/mmm$ irreducible representation ($\cos 2\theta$ is $\sigma_h$-even while $\sin(k_z/2)$ is $\sigma_h$-odd). By contrast, single-irrep even-parity $B_{1g}$ crossing on $\gamma$ (`VVX`: $\cos 2\theta$ on $\alpha,\beta$, $\cos 2\theta \cos k_z$ on $\gamma$) resolves the single-irrep objection, though its optimal fit requires a large $\gamma$-sheet gap amplitude ($\Delta_\gamma \approx 0.40\text{–}0.75\text{ meV}$, peaking at `0.70 meV` vs STM's $\sim 0.175\text{–}0.20\text{ meV}$), while `VHH` requires a $\sim 2:1$ hierarchy $\Delta_\beta / \Delta_\gamma$. We omit impurity scattering ($\Gamma \to 0$; Landaeta estimate $T^*_{\rm imp}\le 0.05\,T_c$), strong-coupling/anisotropic $\Delta(T)$ deviations from the BCS $\tanh$ form, orbital/inter-orbital pairing matrix elements beyond effective band gaps $\Delta_b(\mathbf{k})$ (Suh et al. 2020; Csire et al. 2026), and Fermi-liquid backflow ($F_1^s$ / Landau-parameter renormalization explaining $\lambda_{0,\rm bare}=94.4$ vs $134\text{ nm}$). Also, the digitized experimental data lack published per-point error bars, so $\sigma_i = \sqrt{0.005^2 + (0.05\,y_i)^2}$ is inferred empirically from scatter and $\pm 5\%$ $\lambda_0$ uncertainty treated independently from point to point; as shown in Sec. 6.3, borderline specular verdicts — especially `VHH` (3/1000 points, best $\chi^2/N = 1.40$, dropping to 0/1000 for $\chi^2/N \le 1.2$, $\chi^2/(N-3) \le 1.5$, or correlated $5\%$ scale errors where $\chi^2_{\rm corr}/N \ge 2.24$) and `XVX` (0/1960 under correlated scale errors) — depend on this cut and error-independence assumption, and the normalization-independent shape ratio $R_{0.1/0.4}$ still carries a large error bar ($\pm 0.436$) because of scatter at $T/T_c \le 0.08$.
3. **What remains open:** (i) Direct measurement of the surface specularity parameter $p$ on high-purity crystals (and comparison of FIB sphere vs as-grown/cleaved surfaces); (ii) higher-precision $\Delta\lambda(T)/\lambda_0$ at $0.02\text{–}0.15\,T_c$ (error $<0.001$) to cleanly separate `VVH` ($R_{0.1/0.4}=1.01\text{–}1.17$), single-$B_{1g}$ `VVX` ($1.06\text{–}1.27$), `HVH` ($1.22$), `VHH` ($1.46$), pure `V` ($0.92\text{–}1.03$), and pure `H` ($1.43\text{–}1.76$); (iii) microscopic multi-orbital inter-orbital $E_g$ calculations (including both intra- and inter-band anomalous Green's functions in the current vertex, beyond the band-projected effective-gap approximation) and joint fitting against directional Andreev reflection (arXiv:2604.06706), thermal conductivity, and specific heat under uniaxial strain.

---

## 8. Reproducibility

All code and small data files live in this directory:
- `extract_data.py` $\to$ `data_extracted.json` (53 KB; pre-extracted from arXiv:2312.05129 & 2404.19365 PDFs)
- `nonlocal_sro.py`: core 3D TB model, graded GL FS quadrature, exact $\tilde{K}_0$, Matsubara $\tilde{K}_T$, specular/diffuse BC, gap library (including exact even-parity $B_{1g}$ `b1g_times_coskz` and `VxH_cos`)
- `run_benchmarks.py`: reproduces Landaeta Fig. 4(b), Røising Fig. 4(c), local/KL/KS limits
- `run_convergence.py` $\to$ `convergence_data.json` (includes `VVX` convergence)
- `run_mixed_nodes.py` $\to$ `mixed_nodes_results.json` (84-model catalog, 1D/2D maps, full 6-partition specular & diffuse 3D scans, single-$B_{1g}$ crossing 3D scans, and cut/DOF/correlated-error sensitivity tables)
- `run_followup.py` $\to$ `followup_results.json` (follow-up checks, `GL_8x8` headline verification with correlated-error, exact $p$-value, joint scale+offset, & residual diagnostics, empirical data whiteness check, direct-vs-grid `GL_8x8` checks, and continuous upper-SH-boundary `VHH` scan)
- `make_figures.py` $\to$ `summary_mixed_nodes.png`
- `README.md`: revised summary aligned with `solution.md` and `result.json`

Reproduction command (1 CPU core, `<350 MB` RAM, total runtime `~40 min`):
```bash
bash reproduce_all.sh
```
