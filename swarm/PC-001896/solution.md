# Beyond-Migdal Vertex Corrections to Plasmon-Mediated Pairing in the 3D Doped-Semiconductor / Uniform Electron Gas Model

**Problem:** PC-001896 (*Ab initio Eliashberg theory beyond Migdal's theorem for electronic-boson-mediated pairing*)
**Verdict:** `partial` — Settles the leading (second-order Luttinger–Ward) non-local vertex corrections, pairing-kernel mechanism, $T_c$ impact, and validity range for **plasmon-mediated $s$-wave pairing** in the 3D isotropic parabolic-band doped-semiconductor / uniform electron gas (UEG) model across $r_s^* \in [0.03, 6.0]$ ($\hbar\omega_p/E_F \in [0.163, 2.304]$) and decoupled $\omega_0/E_F \in [0.1, 5.0]$. Cooperative exciton–phonon pairing and spin-/orbital-fluctuation Eliashberg kernels remain open (listed in `still_open`).

---

## 1. Model, Units, and Luttinger–Ward Formulation

We consider a 3D isotropic parabolic-band doped semiconductor (single valley $g_v = 1$, spin degeneracy $g_s = 2$) with effective mass $m^*$ and background high-frequency dielectric constant $\epsilon_\infty$, mapped exactly onto the 3D uniform electron gas (UEG) via the effective Wigner–Seitz radius $r_s^* = r_s (m^*/m_e)/\epsilon_\infty$. Working in dimensionless Fermi units ($k_F = 1$, $E_F = \hbar^2 k_F^2/(2m^*) = 1$, $\hbar = k_B = 1 \implies m^* = 1/2$, $v_F = 2$, per-spin DOS $N_0 = m^* k_F/(2\pi^2) = 1/(4\pi^2)$, total density $n = 1/(3\pi^2)$):

$$\xi_k = k^2 - \mu(T), \qquad v(q) = \frac{8\pi\alpha r_s^*}{q^2}, \qquad \alpha = \left(\frac{4}{9\pi}\right)^{1/3} \approx 0.52106176,$$
$$\frac{q_{\mathrm{TF}}^2}{k_F^2} = \frac{4\alpha r_s^*}{\pi}, \qquad \frac{\hbar\omega_p}{E_F} = 4\sqrt{\frac{\alpha r_s^*}{3\pi}} \approx 0.940533\,\sqrt{r_s^*}.$$

Note the exact identity $\omega_p^2/q_{\mathrm{TF}}^2 = 4/3 = v_F^2/3$. The bare chemical potential $\mu(T)$ is solved numerically to conserve $n = 1/(3\pi^2)$ at each $T$.

### 1.1 Dynamically Screened Interaction Models
All interactions $W(q, i\nu)$ are spin-independent and even in bosonic Matsubara frequency $\nu$:

1. **`rpa` (exact 3D $T=0$ Lindhard RPA):**
   $$W_{\mathrm{RPA}}(q, i\nu) = \frac{v(q)}{1 + (q_{\mathrm{TF}}^2/q^2)\,\tilde{\chi}_0(q, i\nu)},$$
   $$\tilde{\chi}_0(q, i\nu) = \frac{1}{2} + \frac{1 - x^2 + u^2}{8x}\ln\frac{(x+1)^2 + u^2}{(x-1)^2 + u^2} - \frac{u}{2}\left[\arctan\frac{1+x}{u} + \arctan\frac{1-x}{u}\right],$$
   with $x = q/2$, $u = |\nu|/(2q)$.
2. **`spp_scan` (decoupled plasmon-pole model with fixed static Thomas–Fermi limit):**
   $$W_{\mathrm{SPP}}(q, i\nu; r_s^*, \eta) = v(q)\left[1 - \frac{\omega_0^2}{\nu^2 + \omega_0^2(1 + q^2/q_{\mathrm{TF}}^2)}\right], \qquad \eta \equiv \frac{\omega_0}{E_F}, \quad c_4 = 0,$$
   which fixes $W(q, 0) = v(q) q^2/(q^2 + q_{\mathrm{TF}}^2)$ and $W(q, \infty) = v(q)$ while varying $\omega_0/E_F \in [0.1, 5.0]$ independently of $r_s^*$.
3. **`rpa_ko` (charge local-field comparison, Hubbard–Sham $G_+(q) = \frac{1}{2} q^2/(q^2 + 1 + q_{\mathrm{TF}}^2/2)$, $G_-=0$):**
   $$W_{\mathrm{KO,c}}(q, i\nu) = v(q)\left[1 - \frac{(1-G_+)^2 X}{1 + (1-G_+) X}\right], \qquad X = (q_{\mathrm{TF}}^2/q^2)\tilde{\chi}_0(q, i\nu).$$
4. **`rpa_ph` (phonon + plasmon composite):** $W_{\mathrm{RPA}}(q, i\nu) - (\lambda_{\mathrm{ph}}/N_0)\,\eta^2/(\nu^2 + \eta^2)$.
5. **`holstein` (attractive local phonon benchmark):** $-(\lambda_{\mathrm{ph}}/N_0)\,\eta^2/(\nu^2 + \eta^2)$.
6. **`static` (static Thomas–Fermi control):** $W_{\mathrm{RPA}}(q, 0)$.

### 1.2 Second-Order Conserving Expansion from $\Phi^{(2)}[\hat{G}]$ at Fixed $W$
In the Nambu–Gor'kov basis $\hat{G}(k) = \begin{pmatrix} G(k) & F(k) \\ F^*(k) & -G(-k) \end{pmatrix}$ with bare interaction vertices $\tau_3$, the one-loop reference self-energy is $\hat{\Sigma}^{(1)}(k) = -T\sum_{k'} W(k-k')\,\tau_3 \hat{G}(k')\tau_3$, giving normal component $\Sigma^{(1)}(k) = -T\sum_{k'} W(k-k')G(k')$ and anomalous component $\Delta^{(1)}(k) = +T\sum_{k'} W(k-k')F(k') = -T\sum_{k'} W(k-k')|G(k')|^2\Delta(k')$. We test both:
- **`g0` ($G_0W$):** bare $G_0(k, i\omega_n) = (i\omega_n - \xi_k)^{-1}$ ($\Sigma^{(1)} = 0$);
- **`gw0` ($G_0W_0$):** exact Hedin 1D normal-state self-energy $\Sigma^{(1)}(k, i\omega_n) = \Sigma_x(k) + \Sigma_{\mathrm{dyn}}^{(1)}(k, i\omega_n) - \delta\mu^{(1)}$, with $\delta\mu^{(1)} = \operatorname{Re}\Sigma^{(1)}(k_F, i\omega_0)$ pinning $k_F = 1$.

The unique skeleton second-order beyond-Migdal functional at fixed $W$ (no double counting of the RPA bubble already inside $W_{\mathrm{RPA}}$) yields:
$$\hat{\Sigma}^{(2)}(k_1) = +T^2\sum_{k_2, k_4} W(k_1-k_4)W(k_1-k_2)\,\tau_3\hat{G}(k_2)\tau_3\hat{G}(k_2+k_4-k_1)\tau_3\hat{G}(k_4)\tau_3.$$
Expanding the $(1,1)$ and linearized $(1,2)$ components gives three distinct diagrams:
1. **Two 3-point triangle vertices** ($\Lambda^{(1)}_{\mathrm{top}} + \Lambda^{(1)}_{\mathrm{bot}}$, equal by inversion and $(k, \omega_n)\leftrightarrow(k', \omega_{n'})$ symmetry):
   $$\Lambda^{(1)}(\mathbf{k},\omega_n;\mathbf{k}',\omega_{n'}) = -T\sum_p W(\mathbf{k}-\mathbf{p}, \omega_n-\omega_m)\,G(p,\omega_m)\,G(\mathbf{p}+\mathbf{k}'-\mathbf{k}, \omega_m+\omega_{n'}-\omega_n),$$
   $$\delta V_{\mathrm{tri}}(\mathbf{k},\omega_n;\mathbf{k}',\omega_{n'}) = 2\,W(\mathbf{k}-\mathbf{k}', \omega_n-\omega_{n'})\,\Lambda^{(1)}(\mathbf{k},\omega_n;\mathbf{k}',\omega_{n'}).$$
2. **4-point crossed box vertex:**
   $$\delta V_{\mathrm{cr}}(\mathbf{k},\omega_n;\mathbf{k}',\omega_{n'}) = -T\sum_p W(\mathbf{k}-\mathbf{p},\omega_n-\omega_m)\,W(\mathbf{p}-\mathbf{k}',\omega_m-\omega_{n'})\,G(p,\omega_m)\,G(\mathbf{p}-\mathbf{k}-\mathbf{k}',\omega_m-\omega_n-\omega_{n'}).$$
3. **2nd-order crossed normal-state self-energy** (pinned via $\Sigma^{(2)}_{\mathrm{ren}} = \Sigma^{(2)} - \operatorname{Re}\Sigma^{(2)}(k_F, i\omega_0)$):
   $$\Sigma^{(2)}(k, i\omega_n) = -T\sum_{k'} W(\mathbf{k}-\mathbf{k}', \omega_n-\omega_m)\,G(k',\omega_m)\,\Lambda^{(1)}(\mathbf{k},\omega_n;\mathbf{k}',\omega_m).$$

In the perturbative eigenvalue decomposition (generalizing the local-interaction formalism of in 't Veld et al., arXiv:2612.13500 to non-local 3D $W(\mathbf{q}, i\nu)$):
$$\delta\lambda_{\mathrm{tri}} = -F_0^\top \delta\bar{V}_{\mathrm{tri},\ell} F_0, \quad \delta\lambda_{\mathrm{cr}} = -F_0^\top \delta\bar{V}_{\mathrm{cr},\ell} F_0, \quad \delta\lambda_{\Sigma^{(2)}} = \lambda_0 \sum_{k,n} \phi_0^2\,2\operatorname{Re}[G_{\mathrm{ref}}\Sigma^{(2)}_{\mathrm{ren}}],$$
where $F_0 = \sqrt{w_k w_\omega}\,|G_{\mathrm{ref}}|\,\phi_0$ with normalized 1-loop eigenvector $\|\phi_0\|_2 = 1$, and $R_V \equiv |\delta\lambda_{\mathrm{tri}} + \delta\lambda_{\mathrm{cr}} + \delta\lambda_{\Sigma^{(2)}}|/\lambda_0$. We also solve the **full non-perturbative** symmetrized gap equation with $\bar{V}^{(1)} + \delta\bar{V}_{\mathrm{tri}} + \delta\bar{V}_{\mathrm{cr}}$ and $G_{\mathrm{VC}} = (G_{\mathrm{ref}}^{-1} - \Sigma^{(2)}_{\mathrm{ren}})^{-1}$, obtaining $\lambda_{\mathrm{VC}}^{\mathrm{full}}$ and eigenvector overlap $|\langle\phi_0|\phi_{\mathrm{VC}}\rangle|$.

Inside the 2nd-order loops for `gw0`, we use bare $G_0$ (`use_g0_in_vertex = 1`, standard perturbative expansion at fixed $W$); checking dressed $G_{\mathrm{ref}}(k_F)$ in the loops is noted in `weakest_step`.

### 1.3 Analytic Reductions and Exact Sign Checks (`verify_signs_and_limits.py`)
1. **3D $S^2$ 2-propagator integral in $\Lambda^{(1)}$:** Shifting $\mathbf{l} = \mathbf{k} - \mathbf{p}$, $I_\Omega = \int_{S^2} d\Omega_{\mathbf{l}} / [(z_1 - l^2 + 2\mathbf{k}\cdot\mathbf{l})(z_2 - l^2 + 2\mathbf{k}'\cdot\mathbf{l})]$ with $z_1 = i\omega_m + \mu - k^2$, $z_2 = i(\omega_m + \nu) + \mu - k'^2$ is evaluated in closed form via Feynman parameterization plus the exact Sokhotski–Plemelj residue $+4\pi^2/\sqrt{-R}$ ($\operatorname{Re}\sqrt{-R}\ge 0$) when $\operatorname{Im} z_1 \cdot \operatorname{Im} z_2 < 0$ and $|C(x_0)| < D(x_0)$. Verified vs adaptive `scipy.integrate.quad` to max relative error `3.98e-15`.
2. **Azimuthal integral in $\delta V_{\mathrm{cr}}$:** Aligning $\mathbf{p}$ along $\hat{z}$, $\int_0^{2\pi} \frac{d\phi}{2\pi} (A + B\cos\phi)^{-1} = s^{-1}$ with $s^2 = A^2 - B^2$ and $|A+s| \ge |A-s|$. Verified to `1.19e-16`.
3. **Static Hubbard-$U$ cancellation & 2nd-order sign check:** At constant $W = U > 0$, $\Lambda^{(1)} = +U\chi_0(k'-k) > 0$, $\delta V_{\mathrm{cr}} = +U^2\chi_0(k+k') > 0$, and the RPA bubble ($-2 U^2\chi_0$) cancels the two triangles ($+2 U^2\chi_0$) identically; the Hubbard-atom self-energy $\Sigma^{(2)} = (+2-1)U^2 T\chi_0 G = U^2/(4i\omega_n)$ matches exact diagonalization (`2.03e-4` finite-cutoff error).
4. **Finite-$T$ Ward identity:** $\Lambda^{(1)}(k_F,\omega_0; k_F,\omega_0; c=1) = -\partial\Sigma^{(1)}(k_F,\omega_0)/\partial(i\omega)|_{\mathrm{fixed}\,W}$ holds in every production RPA run to **`ward_rel = 4.4e-18`–`4.2e-16`** (and `1.6e-6` for Holstein using finite difference $\delta\omega = 10^{-4}$).
5. **Shifted internal frequency grid:** Resolves *both* $\omega_m = 0$ and $\omega_m = -\nu$ (in $\Lambda^{(1)}$) or $\omega_m = \omega_n + \omega_{n'}$ (in $\delta V_{\mathrm{cr}}$) with exact Matsubara spacing around both poles and geometric Gauss–Legendre panels elsewhere.
6. **Hedin (1965) $G_0W_0$ benchmark ($T=0.01\,E_F$):** $Z(k_F, i\omega_0) = 1.1629, 1.3091, 1.4444, 1.5715, 1.6920, 1.8070$ for $r_s^* = 1..6$, i.e. $Z_{\mathrm{qp}} = 1/Z = 0.860, 0.764, 0.692, 0.636, 0.591, 0.553$ (matching classic Hedin values within ~1–2%).

---

## 2. Main Results

![Summary of 3D RPA plasmon vertex corrections, Migdal breakdown, and retardation collapse](fig_plasmon_vc.png)

### 2.1 3D RPA Density Sweep ($T = 0.01\,E_F$, $s$-wave $\ell=0$, $G_0W$ and $G_0W_0$)

| Model/Ref | $r_s^*$ | $\hbar\omega_p/E_F$ | $Z(k_F)$ | $\lambda_0^{\mathrm{fine}}$ | $\lambda_0$ | $\delta\lambda_{\mathrm{tri}}$ | $\delta\lambda_{\mathrm{cr}}$ | $\delta\lambda_{\Sigma^{(2)}}$ | $\lambda_{\mathrm{VC}}^{\mathrm{full}}$ | $\Delta\lambda/\lambda_0$ | $R_V$ | $R_V/(\omega_p/E_F)$ | Overlap | `ward_rel` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `rpa g0` | 0.03 | 0.163 | 1.000 | 0.00175 | 0.00162 | $-0.00014$ | $-0.00003$ | $0.00000$ | 0.00143 | $-11.7\%$ | 0.104 | 0.638 | 0.997 | `2.03e-16` |
| `rpa g0` | 0.10 | 0.297 | 1.000 | 0.00954 | 0.00878 | $-0.00139$ | $-0.00043$ | $0.00000$ | 0.00709 | $-19.2\%$ | 0.208 | 0.699 | 0.994 | `4.24e-16` |
| `rpa g0` | 0.25 | 0.470 | 1.000 | 0.03061 | 0.02812 | $-0.00743$ | $-0.00296$ | $+0.00003$ | 0.01917 | $-31.8\%$ | 0.369 | 0.784 | 0.979 | `2.68e-16` |
| `rpa g0`† | 0.50 | 0.665 | 1.000 | 0.07068 | 0.06959 | $-0.02653$ | $-0.01532$ | $+0.00015$ | 0.03754 | $-46.1\%$ | 0.599 | 0.901 | 0.938 | `3.16e-16` |
| `rpa g0`† | 1.00 | 0.941 | 1.000 | 0.15873 | 0.15583 | $-0.07718$ | $-0.05414$ | $+0.00036$ | 0.06875 | $-55.9\%$ | 0.840 | 0.894 | 0.865 | `5.06e-17` |
| `rpa g0`† | 2.00 | 1.330 | 1.000 | 0.34837 | 0.34011 | $-0.20450$ | $-0.18207$ | $-0.00213$ | 0.12662 | $-62.8\%$ | 1.143 | 0.859 | 0.787 | `1.90e-17` |
| `rpa g0` | 4.00 | 1.881 | 1.000 | 0.74677 | 0.67258 | $-0.45021$ | $-0.47721$ | $-0.02823$ | 0.24733 | $-63.2\%$ | 1.421 | 0.755 | 0.795 | `1.42e-16` |
| `rpa g0` | 6.00 | 2.304 | 1.000 | 1.15127 | 1.03086 | $-0.70993$ | $-0.95021$ | $-0.11597$ | 0.36911 | $-64.2\%$ | 1.723 | 0.748 | 0.768 | `2.16e-16` |
| `rpa gw0` | 2.00 | 1.330 | 1.309 | 0.25435 | 0.23111 | $-0.13467$ | $-0.10009$ | $+0.00013$ | 0.09140 | $-60.5\%$ | 1.015 | 0.763 | 0.817 | `1.27e-16` |
| `rpa gw0` | 4.00 | 1.881 | 1.571 | 0.44117 | 0.39909 | $-0.26363$ | $-0.25584$ | $-0.00519$ | 0.14527 | $-63.6\%$ | 1.315 | 0.699 | 0.746 | `1.42e-16` |
| `rpa_ko g0` | 2.00 | 1.330 | 1.000 | 0.29697 | 0.27031 | $-0.23879$ | $-0.15334$ | $+0.00496$ | 0.10250 | $-62.1\%$ | 1.432 | 1.077 | 0.283 | `2.08e-16` |

(†: finer grid `nk=15, nw=12, nc=5, nl=30, np=15, nm=108`; remaining rows: `nk=12, nw=12, nc=4, nl=20, np=12, nm=44`. Static Thomas–Fermi control at $r_s^*=2.0$ gives $\lambda_0 = 0.00000$.)

**Key findings:**
1. **Constructive suppression by both vertex diagrams (opposite to phonons):** Unlike attractive phonons where $\delta V_{\mathrm{tri}}$ and $\delta V_{\mathrm{cr}}$ partially cancel (cf. in 't Veld et al., arXiv:2612.13500), for the repulsive dynamically screened plasmon *both* $\delta\lambda_{\mathrm{tri}} < 0$ and $\delta\lambda_{\mathrm{cr}} < 0$ suppress $s$-wave pairing at every $r_s^*$ tested. Their ratio $|\delta\lambda_{\mathrm{cr}}/\delta\lambda_{\mathrm{tri}}|$ grows monotonically from $0.21$ ($r_s^*=0.03$) to $0.89$ ($r_s^*=2.0$) to $1.34$ ($r_s^*=6.0$), where the crossed box overtakes the triangle vertex.
2. **Physical mechanism — collapse of the Anderson–Morel retardation ratio:** Directly inspecting the frequency-resolved $s$-wave kernel at $k = k' = k_F$, $\omega_{n'} = \omega_0$:
   - At $r_s^* = 2.0$ (`rpa2_test_vc.dat`): at $\omega_0 = 0.031\,E_F$, $V_1 = +10.06$, $V_{\mathrm{tri}} = +9.94$ (+99%), $V_{\mathrm{cr}} = +8.69$ (+86%), raising low-frequency repulsion from $10.06$ to **$28.69$ (2.85×)**; at $\omega_n = 27.3\,E_F$, $V_1 = +51.05$, $V_{\mathrm{tri}} = -3.25$ (−6.4%), $V_{\mathrm{cr}} = -0.22$ (−0.4%). Thus $V(\infty)/V(\omega_0)$ collapses from **$5.07 \to 1.66$**.
   - At $r_s^* = 6.0$ (`rpa6_vc.dat`): at $\omega_0 = 0.031\,E_F$, $V_1 = +15.95$, $V_{\mathrm{tri}} = +31.73$ (+199%), $V_{\mathrm{cr}} = +38.92$ (+244%), raising low-frequency repulsion to **$86.60$ (5.43×)**; at $\omega_n = 27.3\,E_F$, $V_{\mathrm{tot}} = 129.42$ vs $V_1 = 154.18$. Thus $V(\infty)/V(\omega_0)$ collapses from **$9.67 \to 1.49$**.
3. **Subdominance of $\Sigma^{(2)}$:** For $r_s^* \le 2$, $|\delta\lambda_{\Sigma^{(2)}}/\lambda_0| \le 0.6\%$ ($Z_2(k_F) \in [-0.002, +0.038]$), rising modestly to $-4.2\%$ at $r_s^*=4$ and $-11.2\%$ at $r_s^*=6$ (`G0W`; $-1.3\%$ in `GW0` at $r_s^*=4$).
4. **Consistency with $G_0W_0$ normal-state dressing and KO local-field factors:** Including $G_0W_0$ normal-state $\Sigma^{(1)}$ reduces $\lambda_0$ by $32\%$ ($r_s^*=2$) and $41\%$ ($r_s^*=4$); pairing vertex corrections then suppress $\lambda$ by *another* $60.5\%$ ($r_s^*=2$, net $-73.1\%$ vs `G0W`: $0.340 \to 0.0914$) and $63.6\%$ ($r_s^*=4$, net $-78.4\%$: $0.673 \to 0.145$). Charge local-field screening `rpa_ko` reduces $\lambda_0$ by only $20.5\%$ at $r_s^*=2$, leaving another $62.1\%$ suppression from the pairing vertices (note `overlap = 0.283`, indicating eigenvector rotation at $r_s^*=2$ in `rpa_ko`).
5. **High-density scaling and range of validity:** For $r_s^* \le 2$, $R_V \approx (0.64\text{--}0.90)\,\hbar\omega_p/E_F \propto \sqrt{r_s^*}$. Perturbative first-order vertex control ($R_V \ll 1$) requires $r_s^* \ll 0.2$ ($\omega_p/E_F \ll 0.4$); by $r_s^* \approx 1.5$ ($\omega_p/E_F \approx 1.15$), $R_V$ crosses $1.0$, and for $r_s^* \ge 2$ the second-order expansion is formally uncontrolled ($R_V = 1.14\text{--}1.72$; non-perturbative $\lambda_{\mathrm{VC}}$ remains positive only because the kernel stays repulsive at low $\omega$ rather than overshooting negatively).

### 2.2 Impact on $T_c$ (Representative $r_s^* = 6.0$, $G_0W$)
- **1-loop Migdal–Eliashberg:** Fine-grid $T$-scan gives $\lambda_0(T/E_F) = 1.3728\,(0.002), 1.2541\,(0.005), 1.1513\,(0.010), 1.0849\,(0.015), 1.0347\,(0.020), 0.9591\,(0.030)$, yielding **$T_c^{\mathrm{ME}}/E_F \approx 0.0241$** (e.g., $\sim 280\text{ K}$ for $E_F = 1\text{ eV}$ — reproducing the unphysically large plasmonic $T_c$ noted in Das Sarma et al., arXiv:2511.00625). On the VC grid (`nk=12`), $\lambda_0 = 1.0309\,(0.010), 0.9827\,(0.020) \implies T_c^{\mathrm{ME,12}}/E_F \approx 0.0156$.
- **Vertex-corrected:** $\lambda_{\mathrm{VC}}^{\mathrm{full}} = 0.3691\,(0.010), 0.3487\,(0.020)$ ($R_V = 1.72\text{--}1.73$). Log-$T$ extrapolation ($d\lambda_{\mathrm{VC}}/d\ln(1/T) = 0.02950$) yields $T_c^{\mathrm{VC}}/E_F \sim 5 \times 10^{-12}$ — a formal suppression by **~9–10 orders of magnitude** (quoted strictly as an order-of-magnitude extrapolation since $R_V = 1.72 > 1$ and $T = 0.01, 0.02\,E_F$ are far above $T_c^{\mathrm{VC}}$).

### 2.3 Decoupling $\omega_0/E_F$ from $r_s^*$ (`spp_scan` at fixed $r_s^*=1.0$, $T=0.01\,E_F$) vs Holstein Benchmark

| Model | $\omega_B/E_F$ | $\lambda_0$ | $\delta\lambda_{\mathrm{tri}}$ | $\delta\lambda_{\mathrm{cr}}$ | $\delta\lambda_{\Sigma^{(2)}}$ | $\lambda_{\mathrm{VC}}^{\mathrm{full}}$ | $R_V$ | Overlap |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `holstein` ($\lambda_{\mathrm{ph}}=0.5, T=0.02$) | 0.05 | 0.58557 | $+0.00343$ | $+0.01895$ | $-0.01074$ | 0.59701 | **0.020** | 1.000 |
| `holstein` ($\lambda_{\mathrm{ph}}=0.5, T=0.02$) | 0.20 | 1.04307 | $+0.04984$ | $+0.03699$ | $-0.03834$ | 1.09087 | **0.047** | 0.999 |
| `holstein` ($\lambda_{\mathrm{ph}}=0.5, T=0.02$) | 0.50 | 1.47107 | $+0.16419$ | $+0.08972$ | $-0.11177$ | 1.60742 | **0.097** | 0.998 |
| `holstein` ($\lambda_{\mathrm{ph}}=0.5, T=0.02$) | 1.00 | 1.79649 | $+0.34295$ | $+0.17386$ | $-0.21046$ | 2.07792 | **0.171** | 0.997 |
| `spp_scan` ($r_s^*=1.0, c_4=0$) | 0.10 | 0.24811 | $-0.05492$ | $-0.03991$ | $-0.01247$ | 0.19912 | **0.432** | 0.929 |
| `spp_scan` ($r_s^*=1.0, c_4=0$) | 0.30 | 0.22861 | $-0.07417$ | $-0.04944$ | $-0.00433$ | 0.14905 | **0.560** | 0.942 |
| `spp_scan` ($r_s^*=1.0, c_4=0$) | 1.00 | 0.14516 | $-0.06508$ | $-0.03883$ | $+0.00042$ | 0.07044 | **0.713** | 0.925 |
| `spp_scan` ($r_s^*=1.0, c_4=0$) | 5.00 | 0.04449 | $-0.02612$ | $-0.01436$ | $+0.00026$ | 0.03555 | **0.904** | **0.007** |

**Crucial distinction from Migdal's phonon theorem:** For Holstein phonons ($W(\infty)=0$), $R_V \to 0$ cleanly as $\omega_0/E_F \to 0$ ($0.020$ at $\eta = 0.05$; note the `holstein` $\eta = 0.05, n_p = 20$ benchmark under-resolves the $G^2$ double pole at $p = 1$, giving `ward_lhs = -0.04070` vs exact `-0.00538`, with `n_p = 60` giving `-0.00541` — this does not affect any RPA/plasmon row, which use exact analytic `I_Omega_exact` with `ward_rel = 4.4e-18..4.2e-16`). By contrast, for dynamically screened Coulomb/plasmon pairing at *fixed* $r_s^* = 1.0$, **even at $\omega_0/E_F = 0.10$, $R_V = 0.432$** (and $\lambda_{\mathrm{VC}}$ drops $-19.7\%$), because the unscreened high-frequency Coulomb tail $W(\infty) = v(q) \sim r_s^*$ persists at $\omega \gg \omega_0$ and drives large vertex loops! And in the antiadiabatic regime ($\omega_0/E_F = 5.0$), $R_V$ grows to **$0.904$** and the leading eigenvector switches (`overlap = 0.007`), demonstrating that naive antiadiabatic neglect of vertex corrections fails for this single-valley repulsive 3D SPP model at $r_s^*=1.0$ (in contrast to Takada 1992's specific dilute multivalley regime).

### 2.4 Representative Material Context (`rpa_ph`, Al-like, and Higher Angular Channels)
- **Al-like phonon + plasmon (`rpa_ph`, $r_s^* = 2.0$, $\lambda_{\mathrm{ph}} = 0.5$, $\omega_{\mathrm{ph}}/E_F = 0.1$, $T = 0.02\,E_F$):** $\lambda_0 = 0.72501$ (`fine: 0.71937`), $\delta\lambda_{\mathrm{tri}} = +0.25316$ (opposite sign: attractive $W_{\mathrm{ph}}$ dressed by repulsive $\Lambda^{(1)}_{\mathrm{pl}} > 0$!), $\delta\lambda_{\mathrm{cr}} = -0.15607$, $\delta\lambda_{\Sigma^{(2)}} = -0.24813$ ($Z_2 = +0.483$), yielding net $\delta\lambda_{\mathrm{tot}} = -0.15104$ ($R_V = 0.208$) and non-perturbative $\lambda_{\mathrm{VC}}^{\mathrm{full}} = 0.67786$ (**only $-6.5\%$**; `overlap = 0.952`). Thus plasmon-dressed vertex corrections are far smaller in a phonon-dominated metal than in a pure plasmon superconductor ($-62.8\%$).
- **Doped-semiconductor parameter mapping:** Typical carrier densities in doped $\mathrm{Bi_2Se_3}$ ($E_F \sim 0.3\text{ eV}$, $\epsilon_\infty \sim 20\text{--}30$, $m^* \sim 0.15\,m_e$) correspond to $r_s^* \sim 0.05\text{--}0.15$ (perturbative, $R_V \sim 0.13\text{--}0.25$), simple metals like Al correspond to $r_s^* \approx 2.07$ ($R_V \approx 1.15$ pure-plasmon, $R_V \approx 0.21$ phonon-dominated), and strongly correlated / moderately doped oxides (e.g. $n$-$\mathrm{SrTiO_3}$ effective electronic $r_s^*$ neglecting lattice screening, or low-$n$ parabolic bands with $\omega_p/E_F \sim 1\text{--}2$) sit in $r_s^* \sim 2\text{--}6$ ($R_V = 1.14\text{--}1.72$, outside first-order control).
- **Higher angular channels (1-loop `rpa g0`, $r_s^*=2.0, T=0.01$):** $\ell=0$: $0.3401$, $\ell=1$ ($p$-wave): $0.3014$ (`fine: 0.3336`), $\ell=2$ ($d$-wave): $0.2554$ (`fine: 0.2832`). Vertex corrections for $\ell \ge 1$ remain open (`still_open`).

---

## 3. Convergence Table (`rpa g0`, $r_s^* = 1.0$, $T = 0.01\,E_F$)

| Level | `nk` | `nw` | `w_max` | `nc` | `nl` | `np` | `nm` | $\lambda_0$ | $\delta\lambda_{\mathrm{tri}}$ | $\delta\lambda_{\mathrm{cr}}$ | $\delta\lambda_{\Sigma^{(2)}}$ | $\lambda_{\mathrm{VC}}^{\mathrm{full}}$ | $R_V$ | `ward_rel` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Relied-on (fast) | 12 | 12 | 30 | 4 | 20 | 12 | 44 | 0.14497 | $-0.07051$ | $-0.04221$ | $+0.00048$ | **0.06815** | 0.774 | `1.14e-17` |
| Finer `nl, nm` | 12 | 12 | 30 | 4 | 25 | 12 | 76 | 0.14497 | $-0.07067$ | $-0.04263$ | $+0.00049$ | **0.06815** | 0.778 | `1.86e-16` |
| Finer `nw, w_max` | 12 | 15 | 60 | 4 | 20 | 12 | 56 | 0.14619 | $-0.07027$ | $-0.04289$ | $-0.00001$ | **0.06967** | 0.774 | `3.05e-17` |
| **Finer beyond** | 15 | 12 | 30 | 5 | 30 | 15 | 108 | 0.15583 | $-0.07718$ | $-0.05414$ | $+0.00036$ | **0.06875** | 0.840 | `5.06e-17` |

- $\lambda_{\mathrm{VC}}^{\mathrm{full}}$ is converged to **`0.000%`** in `nl, nm`, **`+2.2%`** in `nw, w_max` ($30 \to 60$), and **`+0.88%`** in `nk, nc, np, nl, nm` (`0.06815 -> 0.06875`).
- **Honest discretization residual:** `nk=12 -> 15` (`k_compact=1 -> 0`) increases $\lambda_0$ by $+7.5\%$ (closer to `lam0_fine = 0.15873`, which uses 54 $k$-points and 36 $\omega$-points; at $r_s^*=4, 6$ the `nk=12` gap vs `lam0_fine` is $9.9\text{--}10.5\%$) and raises $|\delta\lambda_{\mathrm{cr}}/\lambda_0|$ from $0.291 \to 0.347$ ($+19\%$, `R_V: 0.774 -> 0.840`). All qualitative conclusions (both diagrams negative, $R_V \approx 0.64\text{--}0.90\,\omega_p/E_F$, 46–64% suppression of $\lambda$, $T_c$ collapse) are unchanged across all 4 grids.

---

## 4. Honest Limitations and What Remains Open

1. **Second-order truncation only ($R_V \gtrsim 1$ for $r_s^* \gtrsim 1.5$):** Third- and higher-order diagrams (including vertex corrections inside the polarization bubble $\Pi$ beyond static $G_+$) are $O(1)$ at $r_s^* \ge 2$; the $T_c^{\mathrm{VC}}$ value at $r_s^*=6$ is an order-of-magnitude extrapolation from $T = 0.01, 0.02\,E_F$.
2. **Vertex loop propagator choice:** For `gw0`, bare $G_0$ is used inside $\Lambda^{(1)}$ and $\delta V_{\mathrm{cr}}$ (`use_g0_in_vertex = 1`), matching standard fixed-$W$ perturbative expansion.
3. **Channels not yet treated (`still_open`):** Cooperative exciton–phonon Eliashberg kernels, spin- and orbital-fluctuation Eliashberg kernels, non-parabolic/multiband ab initio Bloch wavefunctions and DFPT+A Wannier matrix elements, and vertex corrections to $\ell \ge 1$ ($p$-, $d$-wave) plasmon pairing.

---

## 5. Reproduction Command

```bash
cd submission/PC-001896
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 verify_signs_and_limits.py
g++ -O3 -std=c++17 -Wall -Wextra plasmon_vc_v3.cpp -o plasmon_vc_v3
bash run_suite.sh    # ~13.5 min on 1 CPU core -> suite_results.dat, rpa6_vc.dat
python3 make_plots.py
```

(The three † rows at `nk=15, nc=5, nl=30, np=15, nm=108` and four `holstein` rows are included in `all_results.dat` and reproduced with `plasmon_vc_v3 --k_compact 0 --n_kseg 3 --n_c 5 --n_lseg 5 --n_pseg 3 --n_m 4 --m_grow 2.8 --n_m0 4 --wm_max 60`, ~5 min each; `rpa2_test_vc.dat` is dumped with `--dump rpa2_test`.)
