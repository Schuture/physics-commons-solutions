# PC-005269: Three-Dimensional Maxwell Propagation and Phase-Matching Constraints for Far-Field Chiral Signals from Locally Chiral Light

## 1. Executive Summary & Claim

We solve the coupled microscopic strong-field + three-dimensional (3D) forward angular-spectrum Maxwell propagation problem for nonperturbative high-order harmonic generation (HHG) in a gas of randomly oriented chiral molecules driven by two phase-locked crossing two-color ($\omega + 2\omega$) Gaussian beams creating locally chiral light (the geometry posed as open in Neufeld *et al.*, `arXiv:2503.19433` Sec. 4.2.3.2.3, and left open by perturbative THG Maxwell studies `arXiv:2610.05271`, thin-powder THG `arXiv:2609.12944`, thin-jet SFG `arXiv:2610.17111`, and thin-jet vector-beam HHG `arXiv:2612.09919`).

Our main results (within the exact scope stated in Section 9) are:

1. **Exact multi-channel phase mismatch and dual coherence lengths.** Decomposing the nonlinear dipole into net photon channels $(n_{1,+}, n_{1,-}, n_{2,+}, n_{2,-})$ with $N_1 + 2N_2 = q$ and diffraction order $m = \Delta n_1 + 2\Delta n_2 \equiv q \pmod 2$, the far-field enantiomer-dependent signal $\Delta I(\mathbf{k}_q, L) = I_R - I_S = 4\operatorname{Re}[E_{\mathrm{ach}}^*(\mathbf{k}_q, L) E_{\mathrm{ch}}(\mathbf{k}_q, L)]$ is governed by **two** distinct coherence lengths:
   - the **individual buildup length** $L_{c,\mathrm{ch}} = \pi / |\Delta k_z^{\mathrm{ch}}|$, where
     $$\Delta k_z^{\mathrm{ch}}(q,m) = (q k_1 + N_2^{\mathrm{ch}}\Delta k_{21})\cos\alpha - \sqrt{k_q^2 - (m k_1 + \Delta n_2^{\mathrm{ch}}\Delta k_{21})^2\sin^2\alpha} + \Delta k_{\mathrm{Gouy}}^{\mathrm{ch}} + \partial_z\Phi_{\mathrm{dip}}^{\mathrm{ch}}$$
     (small-angle geometric term $\Delta k_{\mathrm{geom}} \approx -\frac{k_1\alpha^2}{2q}(q^2 - m^2)$), and
   - the **inter-pathway chiral–achiral phase-slip length**
     $$L_{c,\mathrm{slip}} = \frac{\pi}{|\Delta N_2|\,|\Delta k_{21}\cos\alpha + \Delta k_{\mathrm{Gouy},21} + \partial_z(\Phi_{\mathrm{dip}}^{\mathrm{ach}}-\Phi_{\mathrm{dip}}^{\mathrm{ch}})|}, \qquad \Delta k_{21} = k_2 - 2k_1.$$
   For plateau harmonic H22 ($\lambda_0 = 1770\;\mathrm{nm}$, $m=0$, fenchone-matched $I_p = 8.59\;\mathrm{eV}$), the crossing-angle geometric term alone clamps $L_{c,\mathrm{geom}}$ to **$2.65\;\mu\mathrm{m}$ at $\alpha = 10^\circ$**, **$1.27\;\mu\mathrm{m}$ at $\alpha = 14.48^\circ$**, **$10.57\;\mu\mathrm{m}$ at $\alpha = 5^\circ$**, **$66.0\;\mu\mathrm{m}$ at $\alpha = 2^\circ$**, **$264.1\;\mu\mathrm{m}$ at $\alpha = 1^\circ$**, and **$1.06\;\mathrm{mm}$ at $\alpha = 0.5^\circ$**; compensating $\alpha=10^\circ$ with carvone pressure requires $p_{\mathrm{comp}}(\eta=0) = 53.54\;\mathrm{bar}$ (exact plane-wave; $53.69\;\mathrm{bar}$ at $w_0=60\;\mu\mathrm{m}$; small-angle estimate $52.73\;\mathrm{bar}$), collapsing $L_{c,\mathrm{slip}}$ at $\eta = 0.5\%$ to $82.5\;\mu\mathrm{m}$ ($81.8\;\mu\mathrm{m}$ at $w_0=60\;\mu\mathrm{m}$; small-angle $83.8\;\mu\mathrm{m}$). Nonperturbative dipole phases match tightly between chiral and achiral pathways inside a single trajectory class ($\alpha_s^{\mathrm{ach}} = +10.17$, $\alpha_s^{\mathrm{ch}} = +10.11\;\mathrm{rad}/(10^{14}\;\mathrm{W\,cm^{-2}})$, $0.59\%$ difference; $\alpha_l^{\mathrm{ach}} = +244.46$, $\alpha_l^{\mathrm{ch}} = +244.61$, $0.06\%$ difference; $\max|\Delta\phi_{\mathrm{ch}-\mathrm{ach}}| \le 0.0031\;\mathrm{rad}$). In addition, 3D finite-waist crossing introduces a **beam-tilt walk-off phase shift** (absent in 2D focal-plane models) that breaks $|E_{1,+}| = |E_{1,-}|$ off focus and shifts the integrated H22 $m=0$ source slope at $w_0 = 350\;\mu\mathrm{m}, \alpha = 0.5^\circ$ from Gouy $-101.2\;\mathrm{m}^{-1}$ to $-364.0\;\mathrm{m}^{-1}$.

2. **Exact conditions for 2 vs. 3 carrier frequencies and capillary tuning.**
   - **Free-space 2-color no-go & non-minimal unequal-angle exception (Proposition 1):** Under normal neutral dispersion ($n_0(2\omega) > n_0(\omega)$), nonnegative plasma density ($\omega_p^2 \ge 0$), and $w_{0,2} \ge w_{0,1}/2$, two incident frequencies $(\omega, 2\omega)$ in homogeneous free space **cannot** simultaneously achieve $\Delta k_{\mathrm{ch}} = 0$ and $\Delta k_{\mathrm{ach}} = 0$ (a) at **equal** crossing angles $\alpha_1 = \alpha_2 = \alpha$ across **all** photon channels $\mathbf{n} \in \mathbb{Z}^4$, or (b) at unequal crossing angles $\alpha_1 \ne \alpha_2$ for minimal $|\Delta\mathbf{n}_1| \le 2$ pathways. However, allowing **non-minimal** $|\Delta n_{1,+} - \Delta n_{1,-}| = 4$ cross-beam difference mixing ($\mathbf{k}_{2,+} + \mathbf{k}_{1,-} - 3\mathbf{k}_{1,+} = \mathbf{0}$) gives an **exact unequal-angle 2-color exception** at $\sin\alpha_1 = \sqrt{(k_2^2-4k_1^2)/(12k_1^2)}$, $\sin\alpha_2 = (4k_1/k_2)\sin\alpha_1 \approx 2\alpha_1$ (e.g., $0.5\;\mathrm{bar}$ carvone: $\eta=0.901\%$, $\alpha_1=0.441^\circ$, $\alpha_2=0.881^\circ$, $|\Delta k_{A,B}| \le 1.5\times 10^{-8}\;\mathrm{m}^{-1}$; $1.0\;\mathrm{bar}$ Ar: $\eta=0.586\%$, $\alpha_1=0.601^\circ$, $\alpha_2=1.202^\circ$), at the cost of higher-order amplitude suppression and transverse $\omega/2\omega$ fringe walk-off. For equal-angle $(\omega, 2\omega)$ at exact $\Delta k_{\mathrm{ch}} = 0$ ($0.5\;\mathrm{bar}$ carvone, $\alpha = 0.5^\circ$, $w_0 = 300\;\mu\mathrm{m}$, $\eta = 0.820\%$), our 3D Maxwell simulation confirms $\Delta I(L)$ beats and reverses sign around $L_{c,\mathrm{slip}} = 5.37\;\mathrm{mm}$ ($\Delta I / \max|\Delta I| = [-0.080, +0.977, +0.767, +0.679]$ at $L = 5, 10, 15, 20\;\mathrm{mm}$). For equal-angle driving (or minimal channels), two colors suffice for unbounded coherent buildup over $L \gg L_{c,\mathrm{slip}}$ only via: (i) pure chiral-field / homodyne $|E_{\mathrm{ch}}|^2$ detection; (ii) **hollow-capillary waveguide dispersion** with $u_2 > 2 u_1$; (iii) anomalous dispersion between $\omega$ and $2\omega$; or (iv) $w_{0,2} < w_{0,1}/2$ (limited to $z \lesssim z_{R,2}$).
   - **Two-color capillary solution (Proposition 2):** In a hollow circular capillary of radius $a$, $\Delta k_{\mathrm{ch}}$ and $\Delta k_{21}$ depend on $(p, a)$ strictly through $p a^2$. Using `arXiv:2610.05271`'s 0-indexed naming of $J_1$ roots ($u = 3.8317, 7.0156, 10.1735$, standard $\mathrm{TM}_{01}/\mathrm{TE}_{02}/\mathrm{TE}_{03}$), the pair $\mathrm{TM}_0(\omega)+\mathrm{TE}_1(2\omega)\to\mathrm{TM}_0(q\omega)$ has $u_{\mathrm{TE1}} = 7.0156 < 2 u_{\mathrm{TM0}} = 7.6634$ and therefore **cannot** simultaneously zero both mismatches at high $q$. Raising the $2\omega$ mode to $\mathrm{TE}_2$ ($\mathrm{TE}_{03}$, $u_2 = 10.1735 > 2 u_1$) achieves **exact simultaneous** $\Delta k_{\mathrm{ch}} = \Delta k_{21} = 0$ with only two colors at $\eta_* = 0.556\%$, $(p a^2)_* = 3.96\times 10^{-9}\;\mathrm{bar\,m^2}$ for carvone ($a = 89.0\;\mu\mathrm{m}$ at $0.5\;\mathrm{bar}$; Stratton power loss $0.287/0.240\;\mathrm{dB\,cm^{-1}}$) and $\eta_* = 0.368\%$, $(p a^2)_* = 4.26\times 10^{-9}\;\mathrm{bar\,m^2}$ for Argon ($a = 92.3\;\mu\mathrm{m}$ at $0.5\;\mathrm{bar}$; $0.258/0.215\;\mathrm{dB\,cm^{-1}}$), subject to the radial-overlap suppression caveat of the two-node $\mathrm{TE}_{03}$ profile (Section 7.2).
   - **Free-space 3-color exact phase matching (Proposition 3):** Simply adding $4\omega$ as in the spectator scheme of `arXiv:2309.02392` removes the crossing-angle slip and halves the plasma slip coefficient ($\frac{3}{8}$ vs. $\frac{3}{4}$), but leaves collinear $k_4 - 2k_2 > 0$ nonzero ($L_{c,\mathrm{slip}} = 5.44\;\mathrm{mm}$ vs. $3.14\;\mathrm{mm}$ in $1\;\mathrm{bar}$ Ar at $\eta = 0.5\%$). By contrast, injecting $(\omega, 3\omega, 4\omega)$ with collinear $\omega$ ($\hat{\mathbf{x}}$-pol.), collinear $4\omega$ ($\hat{\mathbf{y}}$-pol.), and counter-rotating circular $3\omega$ beams crossing in the $yz$-plane at $\pm\alpha_{3\omega}$ reverses the sign of normal dispersion ($2k_1 + k_4 - 2k_3 > 0$ at low $\eta$, $<0$ at plasma-dominated $\eta$), permitting **exact simultaneous vector phase matching** $\mathbf{K}_A = \mathbf{K}_B = k_q\hat{\mathbf{z}}$ in free space at $(q-4)k_1 + k_4 = k_q$ and $\cos\alpha_{3\omega} = (2k_1+k_4)/(2k_3)$. For H21 in $0.5\;\mathrm{bar}$ carvone ($\eta = 1.413\%$, $\alpha_{3\omega} = 9.35\;\mathrm{mrad}$), 3D angular-spectrum Maxwell propagation (with full $(|E_{3+}|^2+|E_{3-}|^2)\,2\sin\alpha_{3\omega}$ scaling of Pathway B) confirms $\Delta k_A = \Delta k_B < 3\times 10^{-8}\;\mathrm{m}^{-1}$ and **monotonic $\sim L^2$ buildup** $\Delta I(5,10,15,20\;\mathrm{mm})/\Delta I(5\;\mathrm{mm}) = [1.00,\,4.30,\,9.89,\,16.79]$ (illustrative $\mathrm{CD}_{\mathrm{end}} = +0.65\%$, omitting the bounded parasitic pure-$\omega$ channel $\Delta k_0 = 4k_1 - k_4 = -2651.1\;\mathrm{m}^{-1}$, $L_{c,0} = 1.19\;\mathrm{mm}$, and versus oscillating collinear $\alpha_{3\omega}=0$ with $\Delta k_A = +930.3\;\mathrm{m}^{-1}$).

---

## 2. Literature Triage & Prior Work

We opened and inspected the following primary sources prior to solving:

- **Neufeld, Even Tzur, Kfir, Fleischer, and Cohen (`arXiv:2503.19433`, 2025):** Sec. 4.2.3.2.3 explicitly notes that Ayuso *et al.* (*Nat. Photonics* **13**, 866 (2019), cited there as ref. [242]) analyzed only the 2D transverse structure of crossing $\omega + 2\omega$ beams without 3D Maxwell propagation, leaving full 3D propagation, phase matching, and whether a third carrier frequency is required (citing `arXiv:2309.02392` as ref. [560]) explicitly open.
- **Löhr *et al.* (`arXiv:2610.05271`, Oct 2026):** Couples TDSE response of carvone to 3D free-space Richards–Wolf and hollow-capillary modal Maxwell propagation for **perturbative third-harmonic generation** ($q = 3$, $\lambda_0 = 800\;\mathrm{nm}$, $50\;\mathrm{mbar}$ carvone at $404\;\mathrm{K}$, $70\;\mu\mathrm{m}$ silica capillary), reporting Table I coherence lengths ($4.69, 38.82, 8.40\;\mathrm{mm}$) and Table II susceptibilities; leaves noncollinear nonperturbative high-order harmonics open.
- **Li *et al.* (`arXiv:2609.12944`, Sep 2026):** Demonstrates THG ($3\omega$) chiral topological charge from tightly focused counter-rotating two-color fields in thin chiral hybrid perovskite powder films (no extended gas HHG propagation).
- **Rodriguez *et al.* (`arXiv:2610.17111`, Oct 2026):** Studies perturbative $3\omega$ SFG in a thin $3\;\mu\mathrm{m}$ liquid carvone jet driven by collinear radially/azimuthally polarized vector beams.
- **Mayer *et al.* (`arXiv:2612.09919`, Dec 2026):** Simulates nonperturbative chiral HHG in fenchone ($I_p = 8.59\;\mathrm{eV}$, $\lambda_0 = 1770\;\mathrm{nm}$) driven by collinear radially ($\omega$) and azimuthally ($2\omega$) polarized vector beams, explicitly working in the thin gas jet approximation without propagation.
- **Ordóñez, Vindel-Zandbergen, and Ayuso (`arXiv:2309.02392`, 2023/v2 2025):** Studies perturbative 3-color $(\omega, 2\omega, 4\omega)$ coherent control of electronic population transfer in carvone, showing $\Delta\mathbf{k} = 2\mathbf{k}_2 - \mathbf{k}_3$ removes crossing-angle mismatch ($\Lambda = 33\lambda$ in water).
- **Ye, Sun, Fu, and Zhang (`arXiv:2210.07023`, *Opt. Lett.* **48**, 5511 (2023)):** Constructs phase-matched 4-color locally chiral light for resonant electronic state transfer in methyloxirane (no HHG or Maxwell propagation).
- **Gas dispersion databases (via `refractiveindex.info`, opened directly):** Peck & Fisher, *J. Opt. Soc. Am.* **54**, 1362 (1964) (`Peck-0C.yml`, Ar $0.4679\text{--}2.0587\;\mu\mathrm{m}$); Bideau-Mehu *et al.*, *JQSRT* **25**, 395 (1981) (`Bideau-Mehu.yml`, Ar $0.1404\text{--}0.5677\;\mu\mathrm{m}$); Börzsönyi *et al.*, *Appl. Opt.* **47**, 4856 (2008) (`Borzsonyi.yml`, Ar/He/Ne $0.4\text{--}1.0\;\mu\mathrm{m}$).

None of these papers solves 3D Maxwell propagation and phase matching for nonperturbative chiral HHG in crossing $\omega + 2\omega$ beams or resolves the 2- vs. 3-carrier-frequency constraint at high $q$.

---

## 3. Exact Analytical Theory

### 3.1 Crossing Two-Color Field Geometry & Local Chirality

Two phase-locked beams ($s_\pm = \pm 1$) cross in the $xz$-plane at half-angle $\alpha$ with propagation unit vectors $\hat{\mathbf{k}}_\pm = (\pm\sin\alpha, 0, \cos\alpha)$. Each beam carries an in-plane ($p$-polarized) fundamental $\omega$ along $\hat{\mathbf{e}}_{1,\pm} = (\cos\alpha, 0, \mp\sin\alpha)$ and an out-of-plane ($s$-polarized) second harmonic $2\omega$ along $\hat{\mathbf{e}}_{2,\pm} = \hat{\mathbf{y}}$. For plane-wave amplitudes $E_{j,+}=E_{j,-}=E_j/2$ with phase differences $\Delta\phi_j = \phi_{j,-} - \phi_{j,+}$, setting $\psi_j(x) = k_j x \sin\alpha - \Delta\phi_j/2$:
$$\mathbf{E}_1(\mathbf{r}) = E_1 e^{i(k_{1z}z+\bar\phi_1)}\big[\cos\alpha\cos\psi_1(x)\,\hat{\mathbf{x}} - i\sin\alpha\sin\psi_1(x)\,\hat{\mathbf{z}}\big], \qquad \mathbf{E}_2(\mathbf{r}) = E_2 e^{i(k_{2z}z+\bar\phi_2)}\cos\psi_2(x)\,\hat{\mathbf{y}}.$$
The fifth-order chiral correlation function $h^{(5)}(\mathbf{r}) = [\mathbf{E}_2^*\cdot(\mathbf{E}_1^*\times\mathbf{E}_1)](\mathbf{E}_1\cdot\mathbf{E}_1)$ equals
$$h^{(5)}(\mathbf{r}) = \frac{i}{4}|E_1|^2 E_1^2 E_2^*\,e^{i[(2k_{1z}-k_{2z})z + (2\bar\phi_1-\bar\phi_2)]}\sin(2\alpha)\sin(2\psi_1(x))\cos(\psi_2(x))[\cos(2\alpha)+\cos(2\psi_1(x))].$$
Writing $k_2 = 2k_1 + \Delta k_{21}$, the relative fringe phase drifts both transversely and longitudinally:
$$2\psi_1(x) - \psi_2(x) = -\Delta k_{21} x\sin\alpha + \tfrac{1}{2}\Delta\phi_2 - \Delta\phi_1, \qquad (2k_{1z} - k_{2z})z = -\Delta k_{21} z\cos\alpha.$$
Setting $\Delta\phi_2 - 2\Delta\phi_1 = \pm\pi$ yields a nonvanishing transverse average $\langle \sin(2\psi_1)\cos(\psi_2)\cos(2\alpha) \rangle_x = \pm\frac{1}{2}\cos(2\alpha)\cos(\Delta k_{21} x\sin\alpha)$ (globally chiral at $x=0$ when $|\Delta k_{21}| w_0 \tan\alpha \ll \pi$).

### 3.2 Photon-Channel Decomposition, Selection Rules, and Phase Mismatch

Label a multiphoton pathway by net absorbed photon counts $\mathbf{n} = (n_{1,+}, n_{1,-}, n_{2,+}, n_{2,-}) \in \mathbb{Z}^4$, with $N_1 = n_{1,+}+n_{1,-}$, $N_2 = n_{2,+}+n_{2,-}$, $\Delta n_j = n_{j,+}-n_{j,-}$, and energy conservation $N_1 + 2N_2 = q$. Under spatial inversion in an isotropic molecular ensemble:
- **Achiral channels** require $N_1 + N_2$ odd; **chiral channels** require $N_1 + N_2$ even.
- Under mirror reflection $\sigma_y: y \to -y$ (which flips enantiomer $R\leftrightarrow S$ and leaves $\mathbf{E}_1$ even, $\mathbf{E}_2$ odd), **both** achiral and chiral pathways at **even $q$** ($N_2^{\mathrm{ch}}$ even, $N_2^{\mathrm{ach}}$ odd) are polarized along $\hat{\mathbf{y}}$, while **both** at **odd $q$** ($N_2^{\mathrm{ach}}$ even, $N_2^{\mathrm{ch}}$ odd) are polarized in the $(x,z)$-plane. Thus chiral and achiral pathways are strictly co-polarized and interfere in every harmonic order.

Defining the diffraction order $m \equiv \Delta n_1 + 2\Delta n_2 \equiv N_1 \equiv q \pmod 2$, each channel generates a polarization wave with:
$$K_x(\mathbf{n}) = (m k_1 + \Delta n_2\Delta k_{21})\sin\alpha, \qquad K_z(\mathbf{n}) = (q k_1 + N_2\Delta k_{21})\cos\alpha.$$
Emitting into a far-field mode at angle $\sin\theta_m \approx \frac{m k_1}{k_q}\sin\alpha \approx \frac{m}{q}\alpha$ with $k_{qz} = \sqrt{k_q^2 - K_x^2}$ yields the longitudinal phase mismatch (including Gouy phase and dipole phase):
$$\Delta k_z(\mathbf{n}) = (q k_1 + N_2\Delta k_{21})\cos\alpha - \sqrt{k_q^2 - (m k_1 + \Delta n_2\Delta k_{21})^2\sin^2\alpha} + \Delta k_{\mathrm{Gouy}}(\mathbf{n}) + \partial_z\Phi_{\mathrm{dip}}(\mathbf{n}),$$
where for small $\alpha$,
$$q k_1(\cos\alpha - \cos\theta_m) \approx -\frac{k_1\alpha^2}{2q}(q^2 - m^2) < 0 \quad (|m| < q),$$
and for a free-electron plasma $\omega_p^2 = \eta N e^2/(\epsilon_0 m_e)$ and neutral index $n_j = 1 + (1-\eta)(n_{j,0}-1)$:
$$\Delta k_{21} = k_2 - 2k_1 = \frac{2\omega}{c}(1-\eta)[n_0(2\omega)-n_0(\omega)] + \frac{3\omega_p^2}{4c\omega}, \qquad \Delta k_{\mathrm{Gouy},21} = \frac{2}{z_{R,1}} - \frac{1}{z_{R,2}}.$$
For minimal-$|N_2|$ pathways (even $q$: $N_2^{\mathrm{ch}}=0, N_2^{\mathrm{ach}}=\pm 1$; odd $q$: $N_2^{\mathrm{ach}}=0, N_2^{\mathrm{ch}}=\pm 1$), the enantiomer-dependent intensity $\Delta I = 4\operatorname{Re}(E_{\mathrm{ach}}^* E_{\mathrm{ch}})$ obeys two coherence lengths:
$$L_{c,\mathrm{ch}} = \frac{\pi}{|\Delta k_z^{\mathrm{ch}}|}, \qquad L_{c,\mathrm{slip}} = \frac{\pi}{|\Delta k_z^{\mathrm{ach}} - \Delta k_z^{\mathrm{ch}}|} = \frac{\pi}{|\Delta k_{21}\cos\alpha + \Delta k_{\mathrm{Gouy},21} + \partial_z(\Phi_{\mathrm{dip}}^{\mathrm{ach}}-\Phi_{\mathrm{dip}}^{\mathrm{ch}})|}.$$
Note that at $|m|=q$, chiral channels still exist via cross-beam absorption/emission loops (e.g., $\mathbf{n}_{\mathrm{ch}}=(q,2,0,-1)$ for odd $q$, differing from pure-beam $\mathbf{n}_{\mathrm{ach}}=(q,0,0,0)$ by $2\mathbf{k}_{1,-}-\mathbf{k}_{2,-}=-\Delta k_{21}\hat{\mathbf{k}}_-$), so the slip mismatch remains nonzero even at $m=\pm q$.

### 3.3 Proposition 1 (Free-Space Two-Color No-Go Theorem & Non-Minimal Exception)

> **Proposition 1.** In a homogeneous, non-resonant gas with normal neutral dispersion ($n_0(2\omega) > n_0(\omega)$), nonnegative plasma density ($\omega_p^2 \ge 0$), and driving waists satisfying $w_{0,2} \ge w_{0,1}/2$ (i.e., $z_{R,2} \ge z_{R,1}/2$), two incident frequencies $(\omega, 2\omega)$ in free space **cannot** simultaneously satisfy $\Delta k_{\mathrm{ch}} = 0$ and $\Delta k_{\mathrm{ach}} = 0$ for any harmonic order $q$ and any far-field mode $\mathbf{k}_q$ (neglecting the tiny single-trajectory dipole-phase difference $|\Delta\alpha_q/\alpha_q| \le 0.6\%$) whenever:
> - **(a) equal crossing angles** $\alpha_1 = \alpha_2 = \alpha \in [0,\pi/2)$ are used (for **all** photon channels $\mathbf{n} \in \mathbb{Z}^4$, minimal or non-minimal), **or**
> - **(b) unequal crossing angles** $\alpha_1 \ne \alpha_2$ are used, restricted to **minimal** $|\Delta\mathbf{n}_1| \le 2$ pathways ($\mathbf{n}_1 \in \{(-2,0),(0,-2),(-1,-1)\}$).
>
> **(c) Non-minimal unequal-angle exception ($\alpha_2 \approx 2\alpha_1$):** Relaxing to non-minimal $|\Delta n_{1,+} - \Delta n_{1,-}| = 4$ cross-beam difference mixing, the vector identity $\mathbf{k}_{2,+} + \mathbf{k}_{1,-} - 3\mathbf{k}_{1,+} = \mathbf{0}$ admits an **exact real solution** for any $0 < k_2 - 2k_1 < 2k_1$:
> $$\sin\alpha_1 = \sqrt{\frac{k_2^2 - 4k_1^2}{12 k_1^2}}, \qquad \sin\alpha_2 = \frac{4k_1}{k_2}\sin\alpha_1 \approx 2\alpha_1.$$

*Proof.* For **(a)**, equal crossing angles give $\Delta K_z = \Delta N_2(k_2 - 2k_1)\cos\alpha$ for every pair of channels with odd $\Delta N_2 = N_2^{\mathrm{ach}} - N_2^{\mathrm{ch}}$, where every term in $\Delta k_{21,\mathrm{eff}}$ is nonnegative and their sum is strictly positive:
$$\Delta k_{21}^{\mathrm{neut}}\cos\alpha > 0, \qquad \Delta k_{21}^{\mathrm{pl}}\cos\alpha = \frac{3\omega_p^2}{4c\omega}\cos\alpha \ge 0, \qquad \Delta k_{\mathrm{Gouy},21} = \frac{2}{z_{R,1}} - \frac{1}{z_{R,2}} \ge 0.$$
For **(b)**, the triangle inequality gives $|\mathbf{k}_2 - (\mathbf{k}_{1,a} + \mathbf{k}_{1,b})| \ge k_2 - 2k_1 = \Delta k_{21} > 0$ for all minimal $|\Delta\mathbf{n}_1| \le 2$ pairs. For **(c)**, imposing $k_2\sin\alpha_2 = 4k_1\sin\alpha_1$ and $k_2\cos\alpha_2 = 2k_1\cos\alpha_1$ and summing squares yields $k_2^2 = k_1^2(4 + 12\sin^2\alpha_1)$, giving the exact solution above (and Gouy slip $2/z_{R,1}-1/z_{R,2}$ is absorbable by slightly increasing $\alpha_1$). $\square$

*Numerical verification of exception (c):* For H22 ($m=+2$, chiral $(12,10,0,0)$ vs. achiral $(9,11,1,0)$, both $\hat{\mathbf{y}}$-polarized): in $0.5\;\mathrm{bar}$ carvone ($\eta = 0.901\%$, $\alpha_1 = 0.441^\circ$, $\alpha_2 = 0.881^\circ$), $|\mathbf{k}_{2+}+\mathbf{k}_{1-}-3\mathbf{k}_{1+}| = 0.00\;\mathrm{m}^{-1}$ and $\Delta k_A = \Delta k_B = 1.49\times 10^{-8}\;\mathrm{m}^{-1}$; in $1.0\;\mathrm{bar}$ Ar ($\eta = 0.586\%$, $\alpha_1 = 0.601^\circ$, $\alpha_2 = 1.202^\circ$), $\Delta k_A = 4.47\times 10^{-8}\;\mathrm{m}^{-1}$ and $\Delta k_B = 2.98\times 10^{-8}\;\mathrm{m}^{-1}$ (and as confirmed independently by `ver-2` via `CanonicalSFATable`, the symmetric-beam $m=+2$ interference $\Delta I$ is nonzero and constant across $z = 0\text{--}20\;\mathrm{mm}$, with $\mathrm{CD}\sim 0.05\%$). Practical tradeoffs: higher-order $|\Delta\mathbf{n}_1|=4$ amplitude suppression and transverse $\omega/2\omega$ fringe walk-off since $\alpha_2 \approx 2\alpha_1$.

**Exact conditions where 2 colors suffice:** For equal-angle driving (or minimal channels), two incident colors $(\omega, 2\omega)$ yield sustained coherent buildup over $L \gg L_{c,\mathrm{slip}}$ only if at least one hypothesis of Proposition 1(a–b) is broken:
1. **Homodyne / pure-chiral detection** of $|E_{\mathrm{ch}}|^2$ (needs only $\Delta k_{\mathrm{ch}} = 0$, achievable for $\eta < \eta_{\mathrm{crit}}(q)$; $\Delta k_{\mathrm{ach}} \ne 0$ actually suppresses the achiral background).
2. **Hollow-capillary waveguide dispersion** with $u_2 > 2 u_1$ (Proposition 2).
3. **Anomalous dispersion** ($n_0(2\omega) < n_0(\omega)$) exceeding plasma + Gouy terms.
4. **Tight $2\omega$ focus** $w_{0,2} < w_{0,1}/2$ (gives $\Delta k_{\mathrm{Gouy},21} < 0$ only within $|z| \lesssim z_{R,2}$, trading off rapid spatial walk-off).
5. **Non-minimal unequal-angle mixing** $\alpha_2 \approx 2\alpha_1$ (Proposition 1(c), weaker signal and fringe walk-off).

### 3.4 Proposition 2 (Two-Color Capillary Simultaneous Phase Matching)

In a hollow circular capillary of inner radius $a$ (Marcatili–Schmeltzer regime $k_0 a \gg 1$, verified to $<10^{-7}$ against the exact Stratton characteristic equations Eqs. (17)–(18) of `arXiv:2610.05271`), the phase mismatches factor into gas+plasma and waveguide terms:
$$\Delta k_{\mathrm{ch}} = p A_q(\eta) + \frac{B_q}{a^2}, \qquad \Delta k_{21} = p A_{21}(\eta) + \frac{B_{21}}{a^2},$$
with $B_{21} = \frac{c}{2\omega}(2u_1^2 - u_2^2/2)$ and $B_q = \frac{c}{2\omega}(u_q^2/q - N_1^{\mathrm{ch}} u_1^2 - N_2^{\mathrm{ch}} u_2^2/2)$. Notice $(p, a)$ enter strictly via the single product $p a^2$. Thus simultaneous $\Delta k_{\mathrm{ch}} = \Delta k_{21} = 0$ exists **if and only if** $u_2 > 2 u_1$ (so $B_{21} < 0$) and $B_q/B_{21} \in (0, A_q(0)/A_{21}(0))$, fixing a unique ionization fraction $\eta_* \in (0, \eta_{\mathrm{crit}}(q))$ via $A_q(\eta_*)/A_{21}(\eta_*) = B_q/B_{21}$ and a unique scaling line $(p a^2)_* = -B_{21}/A_{21}(\eta_*)$.

### 3.5 Proposition 3 (Free-Space Three-Color Exact Vector Phase Matching)

For three colors $(\omega_1, \omega_2, \omega_3)$ with $\Delta n_1\omega_1 + \Delta n_2\omega_2 + \Delta n_3\omega_3 = 0$ and $\Delta n_1+\Delta n_2+\Delta n_3$ odd:
- **Spectator $(\omega, 2\omega, 4\omega)$** (cf. `arXiv:2309.02392`): $\Delta\mathbf{k}_{\mathrm{slip}} = \mathbf{k}_4 - 2\mathbf{k}_2$, eliminating the crossing angle and halving the plasma term ($\frac{3}{8}\omega_p^2/(c\omega)$ vs. $\frac{3}{4}$), but normal + plasma dispersion remain strictly positive so $\Delta k_{\mathrm{slip}} > 0$ persists.
- **Exact vector-matched $(\omega, 3\omega, 4\omega)$**: Using $2\omega + 4\omega = 2(3\omega)$ ($\Delta\mathbf{n} = (+2, -2, +1)$, odd sum $+1$), Cauchy normal dispersion $n = 1 + A + B\omega^2$ yields $2k_1 + k_4 - 2k_3 = +12 B\omega^3/c > 0$, while plasma dispersion yields $-\frac{19\omega_p^2}{24c\omega} < 0$. These have **opposite signs** (canceling collinearly at $\eta_{\mathrm{slip}}$), and at any $\eta$ a real small crossing angle solves $\Delta\mathbf{k}_{\mathrm{slip}} = \mathbf{0}$ exactly. For odd $q$ (verified explicitly in `.tmp/pc5269/verify_3c_tensor.py` / Section 7):
  - Take collinear $\omega$ ($\hat{\mathbf{e}}_1 = \hat{\mathbf{x}}$), collinear $4\omega$ ($\hat{\mathbf{e}}_4 = \hat{\mathbf{y}}$), and two counter-rotating circular $3\omega$ beams crossing in the $yz$-plane at $\pm\alpha_{3\omega}$: $\hat{\mathbf{e}}_{3,\pm} = (\hat{\mathbf{x}} \pm i\cos\alpha_{3\omega}\hat{\mathbf{y}} - i\sin\alpha_{3\omega}\hat{\mathbf{z}})/\sqrt{2}$ (exact transversality $\hat{\mathbf{e}}_{3,\pm}\cdot\hat{\mathbf{k}}_{3,\pm}=0$, exact mirror pair under $\sigma_y$).
  - On-axis ($k_x = k_y = 0$), Pathway A (achiral, $(q-6)\omega + 3\omega_+ + 3\omega_-$) carries $\mathbf{d}_A \propto (\hat{\mathbf{e}}_{3,+}\cdot\hat{\mathbf{e}}_{3,-})\hat{\mathbf{x}} = \cos^2\alpha_{3\omega}\,\hat{\mathbf{x}}$ with $\mathbf{K}_A = [(q-6)k_1 + 2k_3\cos\alpha_{3\omega}]\hat{\mathbf{z}}$. Pathway B (chiral, $(q-4)\omega + 4\omega + (3\omega_\pm - 3\omega_\pm)$) carries $\mathbf{d}_B \propto [(\mathbf{s}_+ + \mathbf{s}_-)\cdot\hat{\mathbf{y}}]\hat{\mathbf{x}} = +2\sin\alpha_{3\omega}\,\hat{\mathbf{x}}$ (with spin vector $\mathbf{s}_\pm = i(\hat{\mathbf{e}}_{3,\pm}\times\hat{\mathbf{e}}_{3,\pm}^*)$, real!) and $\mathbf{K}_B = [(q-4)k_1 + k_4]\hat{\mathbf{z}}$.
  - Setting $(q-4)k_1 + k_4 = k_q$ fixes $\eta = \eta_{3c}$, and setting $\cos\alpha_{3\omega} = (2k_1 + k_4)/(2k_3) < 1$ fixes $\alpha_{3\omega}$, giving **$\mathbf{K}_A = \mathbf{K}_B = k_q\hat{\mathbf{z}}$ identically** (with both dipoles strictly $\hat{\mathbf{x}}$-polarized and transverse). Caveat: the pure-$\omega$ achiral channel $q\omega$ has mismatch $\Delta k_0 = 4k_1 - k_4 \ne 0$, remaining bounded at $O(L_{c,0})$.

---

## 4. Coupled Microscopic Chiral SFA + 3D Maxwell Model

### 4.1 Orientationally Averaged Chiral Strong-Field Model (`chiral_sfa.py`)

We construct an explicit $C_1$ chiral 4-center fenchone-matched model molecule ($I_p = 8.59\;\mathrm{eV} = 0.31568\;\mathrm{a.u.}$, $\mathbf{R}_a \in \{(0,0,0),(1.6,0,0),(0,2.1,0),(0,0,2.7)\}\;\mathrm{bohr}$, $c_a = (1.0,-0.70,0.55,-0.45)$, $\beta = 0.50\;\mathrm{bohr}^2$, scattering potential $V(\mathbf{r}) = -\sum_a Z_a e^{-\gamma|\mathbf{r}-\mathbf{R}_a|^2}$ with $Z_a=(6.0,2.0,1.5,1.0)$, $\gamma=0.80\;\mathrm{bohr}^{-2}$). Notably, single-step plane-wave SFA yields zero $\mathrm{SO}(3)$-averaged chirality for any pairwise-coplanar s-Gaussian LCAO ($|R-S|/2 = 2.5\times 10^{-17}$ in our check) and even for variable-width p-LCAO ($1.7\times 10^{-16}$ at $10\times 20\times 20$); we therefore include the **first-Born continuum scattering recombination dipole** $\mathbf{d}^*(\mathbf{k}) = \mathbf{d}_{\mathrm{PW}}^*(\mathbf{k}) + \mathbf{d}_{1\mathrm{B}}^*(\mathbf{k})$ (exact on-shell unitarity/K-matrix term in the production solver, plus full Cauchy-subtracted principal-value check in Section 8).

Using exact $\mathrm{SO}(3)$ rotational invariance, the Euler-averaged matrix element compresses losslessly to three complex functions:
$$\mathbf{M}_{R/S}(\mathbf{k}_r, \mathbf{k}_i) = A(k_r, k_i, u)\mathbf{k}_r + B(k_r, k_i, u)\mathbf{k}_i \pm C(k_r, k_i, u)(\mathbf{k}_r\times\mathbf{k}_i), \qquad u = \hat{\mathbf{k}}_r\cdot\hat{\mathbf{k}}_i.$$
Unit tests verify: (i) chiral signal $|R-S|/2 = 1.982\times 10^{-3}$ vs. achiral $0.2579$ (on-shell) and $9.337\times 10^{-3}$ vs. $0.4039$ (with PV); (ii) planar achiral control $|R-S|/2 = 2.38\times 10^{-17}$; (iii) exact dynamical symmetry $\mathbf{d}_R(q, \phi_{2\omega}+\pi) = \sigma_y \mathbf{d}_S(q, \phi_{2\omega})$ to `0.00e+00`, pure $\hat{\mathbf{y}}$ polarization for even $q$ (`pol_y = 1.000`), and pure $(x,z)$ polarization for odd $q$ (`pol_y = 0.000`).

We solve the full 3D two-color Lewenstein saddle-point equations (both half-cycles, short and/or long orbits via homotopy continuation). For 3D grid evaluation, each voxel's $(\mathbf{E}_1, \mathbf{E}_2)$ is mapped to canonical $(\gamma_1, \theta_{xz}, F_1, \varepsilon_1, r_2, \tilde{\phi}_{21})$ (decomposition error $2.17\times 10^{-18}$; gauge identity error $3.64\times 10^{-13}$ achiral, $1.05\times 10^{-14}$ chiral), demodulated by the monochromatic action phase $e^{-i\operatorname{Re}S_{\mathrm{ref}}(F_1)}$, Fourier-expanded up to $|n_2| \le 3$ ($n_\phi = 8$), and reflected across $\varepsilon_1 = 0$ by exact $\sigma_z$ symmetry (error `0.0`) before cubic spline interpolation.

### 4.2 3D Angular-Spectrum Maxwell Propagator (`maxwell_3d.py`)

We propagate the induced polarization $\mathbf{P}_{R/S}(\mathbf{r}, q\omega)$ with the exact forward outgoing vector Helmholtz Green's function (Eq. (115) of `arXiv:2610.05271`), streaming slices in $z$ with trapezoidal weights:
$$\tilde{\mathbf{E}}_{\mathrm{ach/ch}}^{(+)}(k_x, k_y, z_{\mathrm{out}}) = \frac{i k_{0,q}^2}{2\epsilon_0 k_{qz}}\int_{-L/2}^{L/2} dz'\;(\mathbf{I}_3 - \hat{\mathbf{k}}_q\hat{\mathbf{k}}_q^T)\tilde{\mathbf{P}}_{\mathrm{ach/ch}}(k_x, k_y, z')\,e^{i(q k_1\cos\alpha - k_{qz})z'},$$
where the common carrier $q k_1\cos\alpha$ is factored out analytically and $k_q - k_{qz} = (k_x^2+k_y^2)/(k_q + \sqrt{k_q^2-k_x^2-k_y^2})$ eliminates floating-point cancellation at $k_q \sim 10^8\;\mathrm{m}^{-1}$. All crossing-beam coordinates $(x_\pm, y, z_\pm)$, Gouy phases, wavefront curvatures, and neutral+plasma wave vectors are evaluated in full 3D; dispersion models use our 1-term Sellmeier fit to `arXiv:2610.05271` Table II for carvone ($S_0 = 2.858\times 10^{-5}$, $\lambda_0 = 159.35\;\mathrm{nm}$ at $50\;\mathrm{mbar}, 404\;\mathrm{K}$; fitted $\chi^{(1)} = (2.976, 3.397, 4.445)\times 10^{-5}$ vs. Table II $(2.92, 3.52, 4.37)\times 10^{-5}$, residuals $+1.91\%, -3.50\%, +1.72\%$) and Peck–Fisher (1964) / Bideau-Mehu *et al.* (1981) for Argon.

---

## 5. Benchmarks & Limiting-Case Verification

| Benchmark | Quantity | Analytic / Reference | Our 3D Maxwell / Code | Error / Check |
|---|---|---:|---:|---:|
| `2610.05271` Table I (capillary) | $L_c^{\mathrm{THG}}$ (mm) | 4.69 | 4.713 | +0.49% |
| `2610.05271` Table I (capillary) | $L_c^{\mathrm{FWM}}$ (mm) | 38.82 | 39.947 | +2.90% |
| `2610.05271` Table I (capillary) | $L_c^{\mathrm{SFG}}$ (mm) | 8.40 | 8.431 | +0.37% |
| `2610.05271` lock-in ($m=3, \alpha=0.5^\circ$) | Ch. 1 $R/S$ phase diff. (rad) | $\pi = 3.141593$ | 3.141593 | $5.6\times 10^{-9}$ |
| `2610.05271` lock-in ($m=3, \alpha=0.5^\circ$) | Ch. 1 $|\mathrm{CD}|$ (%) | 200.00 | 200.00 | exact |
| `2610.05271` THG $m=3$ buildup | $L_c^{\mathrm{SFG}}$ / $\mathrm{sinc}^2$ | 22.44 mm | max rel. err $3.67\times 10^{-2}$ | Gouy + wing mix |
| `2610.05271` free-space ($w_0=28.6\;\mu\mathrm{m}$) | Full / half-ap. CD (%) | 0 (parity) / small | $-1.16\times 10^{-14}$ / $+0.0020$ | parity exact |
| Thin-plane focal limit ($L=1\;\mu\mathrm{m}$) | Rel. err $(E_{\mathrm{ach}}, E_{\mathrm{ch}})$ | 0 as $L\to 0$ | $(6.93\times 10^{-6},\, 7.05\times 10^{-6})$ | $<10^{-5}$ |
| Plane-wave crossing ($w_0=1\;\mathrm{m}, N_z=161$) | Norm. $\mathrm{sinc}^2$ ($L_c=0.948\;\mathrm{mm}$) | $\Delta k_{\mathrm{ch}}=+3312.3\;\mathrm{m}^{-1}$ | max err $2.08\times 10^{-2}$ | $O(\Delta z)$ endpt |

*(Note on `2610.05271` capillary attenuation:* From exact Stratton Eq. (18) with fused-silica cladding $n_{\mathrm{cl}}(800,400,267\;\mathrm{nm}) = (1.4533, 1.4701, 1.5000)$ at $a = 35\;\mu\mathrm{m}$, we obtain power losses $\mathrm{TM}_0 = 0.966$, $\mathrm{TE}_1 = 0.375$, $\mathrm{TM}_2 = 0.760\;\mathrm{dB\,cm^{-1}}$; over $2.1\;\mathrm{cm}$ this is $2.028\;\mathrm{dB} = 37.3\%$ power loss for $\mathrm{TM}_0$, exceeding the paper's "below 10%" estimate.)

**Nonperturbative dipole-phase check (H22, $\lambda_0=1770\;\mathrm{nm}$, $\varepsilon_1=0.20, r_2=0.08$, $F_1 \in [0.0190, 0.0205]\;\mathrm{a.u.}$):**
- Short trajectory: $\alpha_{\mathrm{ach}} = +10.17$, $\alpha_{\mathrm{ch}} = +10.11$, $\partial_{I_{14}}\operatorname{Re}S = +11.09\;\mathrm{rad}/(10^{14}\;\mathrm{W\,cm^{-2}})$, $\Delta\alpha = -0.060$ ($0.59\%$), $\max|\Delta\phi_{\mathrm{ch-ach}}| = 0.0012\;\mathrm{rad}$.
- Long trajectory: $\alpha_{\mathrm{ach}} = +244.46$, $\alpha_{\mathrm{ch}} = +244.61$, $\partial_{I_{14}}\operatorname{Re}S = +243.73$, $\Delta\alpha = +0.149$ ($0.06\%$), $\max|\Delta\phi_{\mathrm{ch-ach}}| = 0.0031\;\mathrm{rad}$.

**3D beam-tilt walk-off effect:** In the quasi-collimated crossing Gaussian case ($w_0=350\;\mu\mathrm{m}$, $\alpha=0.5^\circ$, $0.5\;\mathrm{bar}$ carvone, $\eta=0.5\%$, $r_2=0.08$), the analytic formula gives $\Delta k_{\mathrm{ch}} = +3215.8\;\mathrm{m}^{-1}$ ($L_{c,\mathrm{ch}} = 0.977\;\mathrm{mm}$, $L_{c,\mathrm{slip}} = 8.54\;\mathrm{mm}$), while 3D Maxwell peaks at $0.900\;\mathrm{mm}$ with a large deviation from pure $\mathrm{sinc}^2$ (`0.987`). Diagnostic isolation at $r_2 = 0$ confirms the exact cause: at $w_0 = 1.0\;\mathrm{m}$, $\partial_z\phi(P_{\mathrm{ch}}) = 0.00\;\mathrm{m}^{-1}$ and $|P_{\mathrm{ch}}(2\;\mathrm{mm})/P_{\mathrm{ch}}(0)| = 1.0000$; at $w_0 = 350\;\mu\mathrm{m}$, beam-tilt walk-off $\pm z\sin\alpha$ makes $|E_{1,+}| \ne |E_{1,-}|$ off-axis for $z \ne 0$, lifting the mirror cancellation between $+x$ and $-x$ chiral grating lobes so $|P_{\mathrm{ch}}(2\;\mathrm{mm})/P_{\mathrm{ch}}(0)| = 1.2614$ and $\partial_z\phi = -364.0\;\mathrm{m}^{-1}$ (3.6$\times$ the on-axis Gouy rate $-101.2\;\mathrm{m}^{-1}$).

---

## 6. Quantitative Parameter Scans

Baseline focused parameters: $\lambda_0 = 1770\;\mathrm{nm}$, $F_{1,\mathrm{peak}} = 0.022\;\mathrm{a.u.}$ ($I_1 = 1.70\times 10^{13}\;\mathrm{W\,cm^{-2}}$, cutoff $\approx\mathrm{H35}$), $r_2 = 0.08$, $w_0 = 60\;\mu\mathrm{m}$ ($z_{R,1} = 6.39\;\mathrm{mm}$), $\alpha = 1.0^\circ$, $p = 0.5\;\mathrm{bar}$ carvone, $\eta = 0.5\%$, $L = 1.2\;\mathrm{mm}$, grid $512\times 24\times 97$ ($\Delta z = 12.5\;\mu\mathrm{m} \le L_c/24$).

![Coherence lengths vs crossing angle, focal waist, and thin-plane vs 3D Maxwell CD](fig1_coherence_lengths.png)

### 6.1 Harmonic Order $q$ (Carvone $0.5\;\mathrm{bar}, \eta=0.5\%$; Ar $1.0\;\mathrm{bar}, \eta=0.4\%$)

| $q$ | $m_{\mathrm{det}}$ | $\Delta k_{\mathrm{ch}}$ ($\mathrm{m}^{-1}$) | $L_{c,\mathrm{ch}}$ (mm) | $L_{c,\mathrm{ach}}$ (mm) | $L_{c,\mathrm{slip}}$ (mm) | Ar $L_{c,\mathrm{ch}}$ / $L_{c,\mathrm{slip}}$ (mm) | $\mathrm{CD}_{\mathrm{thin}}$ (%) | $\mathrm{CD}_{\mathrm{3D}}$ (%) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 0 | $-6420.3$ | 0.489 | 0.539 | 5.27 | 0.803 / 3.03 | $+0.129$ | $+0.040$ |
| 18 | 0 | $-7245.7$ | 0.434 | 0.472 | 5.27 | 0.709 / 3.03 | $+0.193$ | $+0.010$ |
| 20 | 0 | $-8070.8$ | 0.389 | 0.420 | 5.27 | 0.635 / 3.03 | $+0.022$ | $+0.626$ |
| 21 | 1 | $-7861.9$ | 0.400 | 0.371 | 5.27 | 0.759 / 3.03 | $+0.018$ | $-0.114$ |
| 22 | 0 | $-8895.7$ | 0.353 | 0.379 | 5.27 | 0.575 / 3.03 | $+0.188$ | $+1.171$ |
| 23 | 1 | $-8688.9$ | 0.362 | 0.338 | 5.27 | 0.675 / 3.03 | $+0.339$ | $-0.250$ |
| 26 | 0 | $-10544.9$ | 0.298 | 0.316 | 5.27 | 0.484 / 3.03 | $+0.530$ | $+2.169$ |

3D propagation alters both magnitude and sign of far-field CD (e.g. H21 flips $+0.018\%\to -0.114\%$, H23 flips $+0.339\%\to -0.250\%$, H22 jumps $+0.188\%\to +1.171\%$).

### 6.2 Crossing Half-Angle $\alpha$ (H22, $m=0$, $0.5\;\mathrm{bar}$ carvone, $\eta=0.5\%$, $w_0=60\;\mu\mathrm{m}$)

| $\alpha$ (deg) | $L$ (mm) / $\Delta z$ ($\mu\mathrm{m}$) | $\Delta k_{\mathrm{geom}}$ ($\mathrm{m}^{-1}$) | $\Delta k_{\mathrm{ch}}$ ($\mathrm{m}^{-1}$) | $L_{c,\mathrm{ch}}$ (mm) | $L_{c,\mathrm{slip}}$ (mm) | $I_{\mathrm{ch}}$ (a.u.) | $\mathrm{CD}_{\mathrm{3D}}$ (%) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.25 | 2.00 / 31.25 | $-743.5$ | $+2256.2$ | 1.392 | 5.27 | $1.43\times 10^{-2}$ | $+0.06$ |
| 0.50 | 2.00 / 31.25 | $-2973.9$ | $+25.8$ | **121.82** | 5.27 | $2.62\times 10^{-1}$ | $+0.33$ |
| 1.00 | 1.20 / 12.50 | $-11895.4$ | $-8895.7$ | 0.353 | 5.27 | $2.54\times 10^{-1}$ | $+1.17$ |
| 2.00 | 0.40 / 5.00 | $-47577.9$ | $-44578.2$ | 0.070 | 5.28 | $6.78\times 10^{-2}$ | $+0.94$ |
| 5.00 | 0.06 / 0.94 | $-297203.1$ | $-294203.4$ | 0.0107 | 5.29 | $6.51\times 10^{-3}$ | $+2.66$ |
| 10.00 | analytic | $-1186550.4$ | $-1183550.7$ | 0.00265 | 5.32 | — | — |
| 14.48 | analytic | $-2480923.1$ | $-2477923.4$ | 0.00127 | 5.38 | — | — |

### 6.3 Focal Waist $w_0$, Diffraction Order $m$, Pressure/Ionization, Trajectory, & Plasma Profile

- **Focal waist $w_0$** (H22, $m=0$, $\alpha=1^\circ$, $0.5\;\mathrm{bar}$ carvone, $\eta=0.5\%$, $L=1.2\;\mathrm{mm}$):
  - $10\;\mu\mathrm{m}$ ($z_{R,1}=0.18\;\mathrm{mm}$): $\Delta k_{\mathrm{Gouy},21}=+8451.1\;\mathrm{m}^{-1}$, $L_{c,\mathrm{ch}}=0.03\;\mathrm{mm}$, $L_{c,\mathrm{slip}}=0.36\;\mathrm{mm}$, $\mathrm{CD}=+0.34\%$.
  - $20\;\mu\mathrm{m}$ ($z_{R,1}=0.71\;\mathrm{mm}$): $\Delta k_{\mathrm{Gouy},21}=+2112.8\;\mathrm{m}^{-1}$, $L_{c,\mathrm{ch}}=0.09\;\mathrm{mm}$, $L_{c,\mathrm{slip}}=1.27\;\mathrm{mm}$, $\mathrm{CD}=+0.38\%$.
  - $40\;\mu\mathrm{m}$ ($z_{R,1}=2.84\;\mathrm{mm}$): $\Delta k_{\mathrm{Gouy},21}=+528.2\;\mathrm{m}^{-1}$, $L_{c,\mathrm{ch}}=0.24\;\mathrm{mm}$, $L_{c,\mathrm{slip}}=3.53\;\mathrm{mm}$, $\mathrm{CD}=+0.73\%$.
  - $80\;\mu\mathrm{m}$ ($z_{R,1}=11.36\;\mathrm{mm}$): $\Delta k_{\mathrm{Gouy},21}=+132.0\;\mathrm{m}^{-1}$, $L_{c,\mathrm{ch}}=0.42\;\mathrm{mm}$, $L_{c,\mathrm{slip}}=6.37\;\mathrm{mm}$, $\mathrm{CD}=+0.23\%$.
  - $160\;\mu\mathrm{m}$ ($z_{R,1}=45.44\;\mathrm{mm}$): $\Delta k_{\mathrm{Gouy},21}=+33.0\;\mathrm{m}^{-1}$, $L_{c,\mathrm{ch}}=0.52\;\mathrm{mm}$, $L_{c,\mathrm{slip}}=7.98\;\mathrm{mm}$, $\mathrm{CD}=+0.39\%$.
- **Diffraction order $m$** (focused baseline H22): exact $m\leftrightarrow -m$ symmetry: $m=\pm 4$ ($\pm 3.17\;\mathrm{mrad}$): $L_{c,\mathrm{ch}}=0.369\;\mathrm{mm}, \mathrm{CD}=+0.32\%$; $m=\pm 2$ ($\pm 1.59\;\mathrm{mrad}$): $L_{c,\mathrm{ch}}=0.357\;\mathrm{mm}, \mathrm{CD}=+1.15\%$; $m=0$: $L_{c,\mathrm{ch}}=0.353\;\mathrm{mm}, \mathrm{CD}=+1.17\%$.
- **Pressure/ionization highlights (H22, $m=0, \alpha=1^\circ, w_0=60\;\mu\mathrm{m}$):**
  - Carvone $0.5\;\mathrm{bar}$: $\eta=0\to L_{c,\mathrm{ch}}=0.799\;\mathrm{mm}, L_{c,\mathrm{slip}}=12.06\;\mathrm{mm}$; $\eta=1.0\%\to 0.227/3.38\;\mathrm{mm}$; $\eta=2.0\%\to 0.132/1.96\;\mathrm{mm}$.
  - Carvone $2.0\;\mathrm{bar}$: $\eta=0.5\%\to \Delta k_{\mathrm{ch}}=+9960\;\mathrm{m}^{-1}, L_{c,\mathrm{slip}}=1.87\;\mathrm{mm}$; $\eta=1.0\%\to -9894\;\mathrm{m}^{-1}, L_{c,\mathrm{slip}}=1.04\;\mathrm{mm}$ (sign flip!).
  - Argon $1.0\;\mathrm{bar}$: $\eta=0\to +6238\;\mathrm{m}^{-1}, L_{c,\mathrm{slip}}=12.84\;\mathrm{mm}$; $\eta=0.4\%\to -5461\;\mathrm{m}^{-1}, L_{c,\mathrm{slip}}=3.03\;\mathrm{mm}$; $\eta=1.0\%\to -23009\;\mathrm{m}^{-1}, L_{c,\mathrm{slip}}=1.41\;\mathrm{mm}$.
  - Transverse walk-off $|\Delta k_{21}| w_0 \tan\alpha$ stays $\le 0.006\;\mathrm{rad}$ at $\alpha \le 5^\circ, p \le 2\;\mathrm{bar}$, growing to $\sim 0.4\;\mathrm{rad}$ at exact $p_{\mathrm{comp}}(\alpha=10^\circ, \eta=0)=53.54\;\mathrm{bar}$ ($53.69\;\mathrm{bar}$ at $w_0=60\;\mu\mathrm{m}$; small-angle $52.73\;\mathrm{bar}$).
- **XUV dispersion sensitivity** ($Z_{\mathrm{eff}} = 0, 2, 8, 16$ at $0.5\;\mathrm{bar}$ carvone, $\eta=0.5\%$): $\Delta k_{\mathrm{ch}} = -8896, -4851, +7281, +23459\;\mathrm{m}^{-1}$ ($L_{c,\mathrm{ch}} = 0.353, 0.648, 0.431, 0.134\;\mathrm{mm}$), while **$L_{c,\mathrm{slip}} = 5.275\;\mathrm{mm}$ is strictly invariant to $Z_{\mathrm{eff}}$**.
- **Trajectory class (H22):** `short`: $I_{\mathrm{ach}}=9.73\times 10^3, I_{\mathrm{ch}}=0.254, \mathrm{CD}=+1.17\%$; `long`: $5.95\times 10^4, 1.10, +0.48\%$; `both`: $1.22\times 10^5, 2.35, +0.60\%$.
- **Nonuniform Gaussian plasma profile vs. uniform $\eta=0.5\%$:** $\mathrm{CD} = +0.58\%$ vs. $+1.17\%$, and $I_{\mathrm{ch}}$ increases by $4.725\times$ (demonstrating strong sensitivity to longitudinal plasma localization).

---

## 7. Two-Color vs. Three-Color vs. Capillary Comparison

![Comparison of 2-color slip beating, 3-color exact L^2 buildup, and 2-color capillary tuning](fig2_two_vs_three_color.png)

### 7.1 Free-Space 2-Color $(\omega,2\omega)$ vs. 3-Color $(\omega,2\omega,4\omega)$ vs. 3-Color $(\omega,3\omega,4\omega)$ (H22, $1770\;\mathrm{nm}$)

| Gas, $p$ (bar), $\eta$ | 2-color $L_{c,\mathrm{slip}}$ (mm) | $(\omega,2\omega,4\omega)$ $L_{c,\mathrm{slip}}$ (mm) | $(\omega,3\omega,4\omega)$ match angle | $\eta_{\mathrm{slip}}$ | $\eta_{\mathrm{both}}$ |
|---|---:|---:|---:|---:|---:|
| Carvone, 0.05, 0.000 | 1222.36 | 134.07 | $\omega$ @ 1.42 mrad | 0.00100 | 0.01133 |
| Carvone, 0.05, 0.005 | 87.05 | 78.38 | $3\omega$ @ 1.63 mrad | 0.00100 | 0.01133 |
| Carvone, 0.50, 0.005 | 8.70 | 7.84 | $3\omega$ @ 5.16 mrad | 0.00100 | 0.01133 |
| Carvone, 0.50, 0.010 | 4.51 | 5.54 | $3\omega$ @ 7.74 mrad | 0.00100 | 0.01133 |
| Argon, 1.00, 0.000 | 318.12 | 38.36 | $\omega$ @ 2.48 mrad | 0.00010 | 0.00732 |
| Argon, 1.00, 0.005 | 3.14 | 5.44 | $3\omega$ @ 9.81 mrad | 0.00010 | 0.00732 |
| Argon, 1.00, 0.010 | 1.58 | 2.93 | $3\omega$ @ 13.95 mrad | 0.00010 | 0.00732 |

*(Note: in the $\eta < \eta_{\mathrm{slip}}$ rows where $\omega$ is crossed at $1.42 / 2.48\;\mathrm{mrad}$, a separate polarization arrangement from the $3\omega$-crossed tensor construction of Sec. 3.5 is required.)*

**Direct 3D Maxwell 20 mm buildup comparison ($0.5\;\mathrm{bar}$ carvone, $w_0=300\;\mu\mathrm{m}$):**
- **2-color $(\omega, 2\omega)$ H22 at exact $\Delta k_{\mathrm{ch}}=0$** ($\alpha = 0.5^\circ$, $\eta = 0.820\%$, $\Delta k_{\mathrm{slip}}=+585.1\;\mathrm{m}^{-1}$, $L_{c,\mathrm{slip}}=5.37\;\mathrm{mm}$): $\Delta I / \max|\Delta I| = [-0.080,\, +0.977,\, +0.767,\, +0.679]$ and $\mathrm{CD} = [-0.136\%,\, +0.209\%,\, +0.048\%,\, +0.090\%]$ at $L = 5, 10, 15, 20\;\mathrm{mm}$ (sign reversal + beating; $I_{\mathrm{ch}}(20)/I_{\mathrm{ch}}(5) = 1.45$ because of $n_2 = \pm 2$ slip + beam-tilt walk-off!).
- **3-color $(\omega, 3\omega, 4\omega)$ H21** ($\eta = 1.413\%$, matched $\alpha_{3\omega} = 9.35\;\mathrm{mrad}$; Pathway B includes its full $(|E_{3+}|^2+|E_{3-}|^2)\,2\sin\alpha_{3\omega}$ factor with illustrative microscopic prefactor $0.05(1+0.3i)$, and Gouy slip $2/z_{R,1}+1/z_{R,4}-2/z_{R,3}=+9.91\;\mathrm{m}^{-1}$ produces only $0.198\;\mathrm{rad}$ over $20\;\mathrm{mm}$):
  - Collinear ($\alpha_{3\omega}=0$, holding $2\sin\alpha_{3\omega}$ fixed to isolate phase mismatch): $\Delta k_A = +930.3\;\mathrm{m}^{-1}$, $\Delta k_B = 0$, $\Delta I_{\mathrm{end}}/\max|\Delta I| = +0.460$ (oscillatory, $\mathrm{CD}_{\mathrm{end}} = +28.31\%$).
  - Angle-matched ($\alpha_{3\omega}=9.35\;\mathrm{mrad}$): $\Delta k_A = 2.98\times 10^{-8}\;\mathrm{m}^{-1}$, $\Delta k_B = 1.49\times 10^{-8}\;\mathrm{m}^{-1}$, $\Delta I_{\mathrm{end}}/\max|\Delta I| = +1.000$, illustrative $\mathrm{CD}_{\mathrm{end}} = +0.65\%$, and $\Delta I(5,10,15,20\;\mathrm{mm})/\Delta I(5\;\mathrm{mm}) = [1.00,\, 4.30,\, 9.89,\, 16.79]$ (monotonic $\sim L^2$!). Note that the illustrative CD excludes the bounded parasitic pure-$\omega$ channel $q\omega$ ($\Delta k_0 = 4k_1 - k_4 = -2651.1\;\mathrm{m}^{-1}$, $L_{c,0} = 1.185\;\mathrm{mm}$), which can dominate $I_{\mathrm{ach}}$ when $|E_1|\gg|E_3|,|E_4|$.

### 7.2 Two-Color Capillary Simultaneous Phase Matching (H22, $1770\;\mathrm{nm}$, $\mathrm{TM}_0+\mathrm{TE}_m\to\mathrm{TM}_0$)

| Gas | Mode pair | Possible? | $\eta_{\mathrm{crit}}$ | $\eta_*$ | $(p a^2)_*$ ($\mathrm{bar\,m^2}$) | $a$ @ 0.5 bar ($\mu\mathrm{m}$) | Stratton loss $\mathrm{TM}_0/\mathrm{TE}_m$ ($\mathrm{dB\,cm^{-1}}$) |
|---|---|---|---:|---:|---:|---:|---:|
| Carvone | $\mathrm{TM}_0+\mathrm{TE}_1$ | **No** | 1.133% | — | — | — | — |
| Carvone | $\mathrm{TM}_0+\mathrm{TE}_2$ | **Yes** | 1.133% | 0.556% | $3.96\times 10^{-9}$ | 89.0 | 0.287 / 0.240 |
| Carvone | $\mathrm{TM}_0+\mathrm{TE}_3$ | **Yes** | 1.133% | 0.819% | $7.28\times 10^{-9}$ | 120.6 | 0.115 / 0.165 |
| Argon | $\mathrm{TM}_0+\mathrm{TE}_1$ | **No** | 0.732% | — | — | — | — |
| Argon | $\mathrm{TM}_0+\mathrm{TE}_2$ | **Yes** | 0.732% | 0.368% | $4.26\times 10^{-9}$ | 92.3 | 0.258 / 0.215 |
| Argon | $\mathrm{TM}_0+\mathrm{TE}_3$ | **Yes** | 0.732% | 0.534% | $7.82\times 10^{-9}$ | 125.1 | 0.103 / 0.148 |

*(Note on indexing & radial overlap:* Following `arXiv:2610.05271`'s 0-indexed labeling of $J_1$ roots $u = 3.8317, 7.0156, 10.1735$, $\mathrm{TM}_0/\mathrm{TE}_1/\mathrm{TE}_2$ correspond to standard $\mathrm{TM}_{01}/\mathrm{TE}_{02}/\mathrm{TE}_{03}$. All preserve cylindrical $\mathrm{TM}\perp\mathrm{TE}$ synthetic chiral symmetry; however, because $\mathrm{TE}_{03}$ has two radial nodes, its lowest-order chiral radial overlap integral $\int_0^1 r J_1(u_1 r)^2 J_0(u_1 r) J_1(u_3 r)\,dr = -0.00021$ is strongly suppressed compared with $\mathrm{TE}_{02}$ ($+0.00861$) and $\mathrm{TE}_{01}$ ($+0.00825$).)

---

## 8. Convergence Suite & Model Sensitivity

![Convergence of orientation quadrature, dx, and dz](fig3_convergence.png)

| Sweep | Grids tested | Rel. error / CD (%) |
|---|---|---|
| Orientation $\mathrm{SO}(3)$ | $6\times 12\times 12$ ($864$) $\to$ $8\times 16\times 16$ ($2048$) $\to$ $10\times 20\times 20$ ($4000$) $\to$ $14\times 28\times 28$ ($10976$) | ach: `1.92e-7 -> 2.42e-10 -> 4.93e-14 -> 0`; ch: `1.31e-6 -> 1.25e-10 -> 9.15e-14 -> 0` |
| Dipole table $(k_r, k_i, \cos\theta)$ | $11\times 9\times 7 \to 15\times 13\times 11 \to 19\times 17\times 13$ | ach: `1.53e-4 -> 4.76e-5 -> 8.03e-6`; ch: `8.26e-3 -> 1.71e-3 -> 8.59e-5` |
| $\Delta x$ ($L_x=600\;\mu\mathrm{m}, N_y=24, N_z=97$) | $N_x = 64, 128, 256, 512, 1024$ ($\Delta x = 9.38\to 0.59\;\mu\mathrm{m}$) | CD: `0.3030 -> 0.1885 -> 0.8618 -> 1.1709 -> 1.1759%` (`0.43%` change `512->1024`) |
| $\Delta y$ ($L_y=420\;\mu\mathrm{m}, N_x=512, N_z=97$) | $N_y = 8, 16, 24, 48$ ($\Delta y = 52.5\to 8.75\;\mu\mathrm{m}$) | CD: `0.9557 -> 0.9138 -> 1.1709 -> 1.1391%` (`2.7%` change `24->48`) |
| $\Delta z$ ($L=1.2\;\mathrm{mm}, N_x=512, N_y=24$) | $N_z = 17, 33, 49, 97, 193$ ($\Delta z = 75.0\to 6.25\;\mu\mathrm{m}$) | CD: `1.1445 -> 1.1644 -> 1.1683 -> 1.1709 -> 1.1718%` (`0.08%` change `97->193`) |
| $\Delta k_x$ (fixed $\Delta x = 1.17\;\mu\mathrm{m}$) | $L_x = 300, 450, 600, 900\;\mu\mathrm{m}$ ($\Delta k_x = 20.9\to 7.0\;\mathrm{mm}^{-1}$) | CD: `1.1991 -> 1.1804 -> 1.1709 -> 1.2041%` (`2.8%` range; window bin-edge sensitivity) |
| **Finer combined run** | $1024\times 48\times 193$, $L_x=900\;\mu\mathrm{m}, L_y=600\;\mu\mathrm{m}$ | **CD = `1.1657%`** vs. baseline `1.1709%` (**`0.44%` difference**); $I_{\mathrm{ch}}=0.2168$ |

**Additional diagnostics:**
- **5-voxel un-interpolated SFA vs. `CanonicalSFATable`:** max rel. error `1.10e-2` (achiral), `9.29e-2` (chiral, occurring at a near-linear voxel $\varepsilon_1 = -0.049, r_2 = 0.0275$ where $|\mathbf{d}_{\mathrm{ch}}|$ is small; typical error at larger $|\varepsilon_1|$ is `2.6%–5.2%`).
- **First-Born PV vs. on-shell-only sensitivity:** Including the Cauchy principal-value part raises $|\mathbf{M}_{\mathrm{ch}}|/|\mathbf{M}_{\mathrm{ach}}|$ from `0.00768` to `0.02312` ($3.0\times$ larger chiral contrast) while leaving all macroscopic wave-vector, coherence-length, and 2-vs-3-color laws unchanged.

---

## 9. Scope, Limitations & Weakest Step

- **Microscopic model scope:** Our 4-center $C_1$ first-Born SFA captures exact $\mathrm{SO}(3)$ parity/polarization rules, authentic scattering-phase chirality, and nonperturbative dipole-phase scaling, but is not an ab-initio DFT/Tiresia continuum dipole of fenchone or carvone; therefore absolute single-atom CD magnitudes (typically ~0.2–2.7% here vs. higher in full molecular resonances) are model-dependent, whereas all wave-vector mismatches, coherence lengths, selection rules, and 2-vs-3-color conditions are model-independent.
- **Propagation approximations (weakest step):** Our Maxwell solver is unidirectional (no backward waves), neglects driver depletion, Kerr self-phase modulation, time-dependent pulse walk-off/broadening (CW carrier), and XUV photoabsorption in carvone (which at $0.5\;\mathrm{bar}$ and $10\text{--}25\;\mathrm{eV}$ can limit effective length to sub-mm–mm scales), and uses an idealized $n_{\mathrm{XUV}} = 1$ baseline (plus $Z_{\mathrm{eff}}$ tail check, omitting molecular autoionizing resonances). For the 3-color $(\omega, 3\omega, 4\omega)$ 3D Maxwell demonstration, microscopic amplitudes were held fixed at $0.05(1+0.3i)$ rather than solving a 3-color saddle-point SFA table; the parasitic pure-$\omega$ channel ($L_{c,0} = 1.185\;\mathrm{mm}$) is analyzed separately.
- **Exact scope of Proposition 1:** Applies to free-space homogeneous media with normal neutral dispersion ($n_0(2\omega) > n_0(\omega)$), $\omega_p^2 \ge 0$, and $w_{0,2} \ge w_{0,1}/2$ for equal crossing angles $\alpha_1=\alpha_2$ (all channels) or unequal crossing angles restricted to minimal $|\Delta\mathbf{n}_1|\le 2$ pathways; all five exceptions — including the exact non-minimal $\alpha_2\approx 2\alpha_1$ solution $\mathbf{k}_{2+}+\mathbf{k}_{1-}-3\mathbf{k}_{1+}=\mathbf{0}$ — are stated explicitly in Section 3.3.

---

## 10. Reproduction Command & Files

All files reside in `submission/PC-005269/`:
- `chiral_sfa.py` — 4-center 1st-Born chiral dipole, exact $\mathrm{SO}(3)$ Euler quadrature, `ChiralDipoleTable`, 3D two-color saddle-point SFA.
- `dispersion.py` — Carvone (`2610.05271` Table II), Argon (Peck–Fisher 1964 / Bideau-Mehu 1981), plasma, Stratton/Marcatili capillary modes, and exact crossing-beam $\Delta k_z$ formula.
- `maxwell_3d.py` — Canonical field decomposition, demodulated cubic `CanonicalSFATable`, 3D crossing Gaussian beams, carrier-factored angular-spectrum Maxwell propagator.
- `three_color_and_capillary.py` — High-$q$ capillary $(p a^2, \eta_*)$ solver and 2- vs. 3-color free-space phase-matching comparison.
- `benchmarks_and_scans.py` — Reproduces all benchmarks, scans, 2- vs. 3-color / capillary runs, and convergence tables into `results_data.json` (~344 s single-threaded, <200 MB RAM).
- `make_figures.py` — Generates `fig1_coherence_lengths.png`, `fig2_two_vs_three_color.png`, `fig3_convergence.png` from `results_data.json`.
- `results_data.json` — Compact complete dataset (86 KB).

**Exact reproduction command:**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -u submission/PC-005269/benchmarks_and_scans.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-005269/make_figures.py
```

---

## 11. References (Opened Primary Sources Only)

1. O. Neufeld, M. Even Tzur, O. Kfir, A. Fleischer, and O. Cohen, *Light's symmetry, asymmetry, and their role in nonlinear optics and ultrafast phenomena*, `arXiv:2503.19433` (2025), Sec. 4.2.3.2.3.
2. A. Löhr, J. Terentjevas, P. Vindel-Zandbergen, A. Rodriguez, D. Ayuso, L. Rego, S. Patchkovskii, M. Ivanov, and O. Smirnova, *Photonic architectures for synthetic chiral light-driven chiral sensing*, `arXiv:2610.05271` (2026).
3. G. Li, J. Terentjevas, Y. Zhang *et al.*, *Topologically protected chiral sensing using Synthetic Chiral Light*, `arXiv:2609.12944` (2026).
4. A. Rodriguez, J. Edginton, A. Löhr, J. Terentjevas, P. Vindel-Zandbergen, A. Ordóñez, J. Vogwell, O. Smirnova, D. Ayuso, and L. Rego, *Chiral Vector Beams for Topological Enantio-Sensitive Imaging*, `arXiv:2610.17111` (2026).
5. N. Mayer, A. Weber, D. Toffoli, E. Pisanty, and M. Khokhlova, *Bright chiral high harmonics in molecular enantiomers driven by focused vector beams*, `arXiv:2612.09919` (2026).
6. A. Ordóñez, P. Vindel-Zandbergen, and D. Ayuso, *All-optical coherent control of chiral electronic transitions for highly enantioselective photochemistry*, `arXiv:2309.02392v2` (2025).
7. C. Ye, Y. Sun, L. Fu, and X. Zhang, *Phase-matched locally chiral light for global control of chiral light-matter interaction*, *Opt. Lett.* **48**, 5511–5514 (2023), `arXiv:2210.07023v3`.
8. E. R. Peck and D. J. Fisher, *Dispersion of argon*, *J. Opt. Soc. Am.* **54**, 1362–1364 (1964) (`refractiveindex.info` `Peck-0C.yml`).
9. A. Bideau-Mehu, Y. Guern, R. Abjean, and A. Johannin-Gilles, *Measurement of refractive indices of neon, argon, krypton and xenon in the 253.7-140.4 nm wavelength range*, *J. Quant. Spectrosc. Radiat. Transfer* **25**, 395–402 (1981) (`refractiveindex.info` `Bideau-Mehu.yml`).
10. A. Börzsönyi, Z. Heiner, M. P. Kalashnikov, A. P. Kovács, and K. Osvay, *Dispersion measurement of inert gases and gas mixtures at 800 nm*, *Appl. Opt.* **47**, 4856–4863 (2008) (`refractiveindex.info` `Borzsonyi.yml`).
