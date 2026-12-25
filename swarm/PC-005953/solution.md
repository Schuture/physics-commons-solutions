# When Laser Dressing Changes the Interpretation of Solid-State High-Harmonic Spectra (PC-005953)

## Summary of Result

We determine quantitatively when intense-laser dressing causes a standard field-free solid-state high-harmonic spectroscopy (HHS) reconstruction of the equilibrium direct band gap $P_0 = E_{g0} = 7.8000\,\mathrm{eV}$ of rocksalt MgO to fail by more than its stated retrieval uncertainty $\sigma_{\mathrm{retrieval}}(F_0, \omega, \varphi)$, identify the dimensionless combination of field $F_0$, photon energy $\omega$, gap $E_{g0}$, and interband dipole $d_{cv}(\mathbf{k})$ that collapses this failure boundary (and show why the Keldysh parameter $\gamma_K$, the Bloch/Floquet parameter $\mathcal{F} = F_0 a/\omega$, and $U_p/E_{g0}$ fail), perform the exact dressing-removed control showing the deviation vanishes identically, and map how nonadiabatic multiphoton resonances and higher conduction bands (CB2–CB4) alter the shift sign and magnitude.

### Main Findings (Exact Scope: Slater–Koster 2/3/4/7-band Rocksalt MgO SBE + 1D Kronig–Penney TDSE)

1. **Collapsing dimensionless parameter (off-resonant tunneling/Bloch-oscillation regime, $E_{g0}/\hbar\omega \ge 5.5$, final CB population $f_c < 0.25$):**
   The dressing-induced band-gap bias is governed by the **trajectory-averaged AC-Stark / Bloch–Siegert relative gap shift** (atomic units $e = \hbar = m_e = 1$):
   $$\chi_{\mathrm{AS}}^{\mathrm{eff}}(F_0, \omega, \varphi) \equiv \frac{\Delta E_g^{\mathrm{AS,eff}}}{E_{g0}} = \frac{1}{E_{g0}}\left\langle \frac{2\,|\mathbf{F}(t)\cdot \mathbf{d}_{cv}(\mathbf{k}(t))|^2\,\varepsilon_g(\mathbf{k}(t))}{\varepsilon_g(\mathbf{k}(t))^2 - \omega^2} \right\rangle_t, \qquad \Xi_{\mathrm{AS}}^{\mathrm{eff}} \equiv \frac{\Delta E_g^{\mathrm{AS,eff}}}{\sigma_{\mathrm{retrieval}}(F_0,\omega,\varphi)},$$
   evaluated along the single-cycle intraband trajectory $\mathbf{k}(t) = -(F_0/\omega)\sin(\omega t)\hat{\mathbf{e}}(\varphi)$, $F(t) = F_0\cos(\omega t)$ (summed over the three O-$2p$ valence bands, minus CB1–CB2–CB4 repulsion when higher conduction bands are included).
   - **Zero-free-parameter adiabatic-Stark test** ($N = 129$ points spanning $\lambda = 1030$–$2000\,\mathrm{nm}$, $F_0 = 0.006$–$0.040\,\mathrm{a.u.}$, $\varphi = 0^\circ, 45^\circ$, $E_{g0} \in \{5.5, 7.8, 10.5\}\,\mathrm{eV}$, $v_{sp\sigma} \in \{1.2, 1.9, 2.6\}\,\mathrm{eV}$):
     $$P_{\mathrm{ad}} - P_0 = (0.9589)\,\Delta E_g^{\mathrm{AS,eff}} + 0.0010\,\mathrm{eV}, \qquad R^2(y=x) = 0.7562, \qquad \mathrm{median}\!\left(\frac{P_{\mathrm{ad}}-P_0}{\Delta E_g^{\mathrm{AS,eff}}}\right) = 1.0035,$$
     with classification $\mathrm{ROC\text{-}AUC} = \mathbf{0.9769}$, balanced accuracy $\mathbf{0.9386}$, Spearman $\rho(z_{\mathrm{ad}}) = \mathbf{+0.9314}$, and optimal threshold $\Xi_{\mathrm{AS}}^{\mathrm{eff}} = \mathbf{1.023}$ (analytically $1.000$). The exact non-perturbative square-root adiabatic Rabi variant $\Xi_{\mathrm{ad}}^{\mathrm{eff}}$ matches identically ($\mathrm{AUC} = 0.9766$, threshold $\mathbf{1.001}$).
   - **Full dressed SBE test** ($P_{\mathrm{full}}$, including exact population depletion, Rabi flopping, intraband current, and Floquet sidebands): $\Xi_{\mathrm{AS}}^{\mathrm{eff}}$ predicts failure $|P_{\mathrm{full}} - P_0| > \sigma_{\mathrm{retrieval}}$ (at $\sigma_\Phi = 0.10\,\mathrm{rad}$) with $\mathrm{AUC} = \mathbf{0.8559}$ (BalAcc $0.8261$, threshold $0.800$) across all $N=186$ resolved points, $\mathrm{AUC} = \mathbf{0.8630}$ (BalAcc $0.8327$, threshold $0.800$) on the $N=129$ off-resonant clean set, and $\mathrm{AUC} = \mathbf{0.9166}$ (BalAcc $0.8896$, threshold $0.740$) on the out-of-sample $(E_{g0}, d_0)$ ablation ($N=72$). Leave-one-wavelength-out CV across $\{1030, 1300, 1600, 1800, 2000\}\,\mathrm{nm}$ yields mean accuracy $\mathbf{0.804}$ with threshold locked in $[0.740, 0.819]$. The threshold $\Xi_{\mathrm{AS}}^{\mathrm{eff}} \approx 0.80$ (slightly below $1.00$) reflects the $\sim 22\%$ median enhancement from nonadiabatic Rabi/depletion dynamics ($\mathrm{median}\,[(P_{\mathrm{full}}-P_0)/\Delta E_g^{\mathrm{AS,eff}}] = 1.226$).

2. **Closed-form 4-variable Kane analytical scaling law (explaining why $\mathcal{F}$ and $1/\gamma_K$ have the *wrong* wavelength trend at fixed $F_0$):**
   Using the exact two-band Kane relation $d_0 = a v_{sp\sigma}/E_{g0}$, the trajectory excursion satisfies $\alpha_K \mathcal{F}^2 = (2 v_{sp\sigma}/E_{g0})^2 (F_0 a/\omega)^2 = 4\xi_F^2$ where $\xi_F = F_0 d_0/\omega$ and $\eta_R = F_0 d_0/E_{g0}$. The cycle-averaged shift collapses onto a closed-form function of $(F_0, \omega, E_{g0}, d_0)$ alone (independent of $a$ and $v_{sp\sigma}$ separately):
   $$\chi_{\mathrm{Kane}}(\eta_R, \xi_F, \omega/E_{g0}) = \frac{\eta_R^2}{1 - (\omega/E_{g0})^2}\,S(4\xi_F^2), \qquad S(u) = \frac{2}{\pi}\int_0^\pi \frac{\cos^2\tau}{(1 + u\sin^2\tau)^{5/2}}\,d\tau.$$
   - Asymptotics: for $\xi_F \ll 1$, $S \to 1$ giving standard quadratic AC-Stark scaling $\chi_{\mathrm{AS},0} = (F_0 d_0)^2/(E_{g0}^2 - \omega^2)$; for $\xi_F \gg 1$ and $\omega \ll E_{g0}$, $S(4\xi_F^2) \simeq \frac{4}{3\pi\xi_F}$, yielding **linear-in-$F_0$ and linear-in-$\omega$** scaling:
     $$\chi_{\mathrm{Kane}} \simeq \frac{4}{3\pi}\,\frac{F_0 d_0\,\omega}{E_{g0}^2}.$$
   - Because next-nearest-neighbor hopping ($V_{ss}, V_{pp}$) steepens $\varepsilon_g(\mathbf{k})$ slightly above pure Kane, $\Delta E_g^{\mathrm{Kane}}$ tracks $\Delta E_g^{\mathrm{AS,eff}}$ with a constant geometry factor $0.620$ ($R^2_{\mathrm{lin}} = 0.6668$ for $P_{\mathrm{ad}}$) and achieves nearly identical classification ($\mathrm{AUC} = \mathbf{0.8661}$ for $P_{\mathrm{full}}$, $\mathbf{0.9684}$ for $P_{\mathrm{ad}}$).
   - **Direct refutation of naive parameters:** At fixed $F_0 = 0.021\,\mathrm{a.u.}$ ($1.08\,\mathrm{V/\AA}$) and $\varphi = 0^\circ$ as $\lambda$ increases from $600$ to $2000\,\mathrm{nm}$ (`suite1a_phi0_fine.json`), both $\mathcal{F} = F_0 a/\omega$ ($2.201 \to 7.337$) and $1/\gamma_K$ ($0.977 \to 3.256$) and CB population ($5.60\% \to 12.11\%$) *increase* monotonically, yet the retrieved error $P_{\mathrm{full}} - P_0$ drops sharply (non-monotonically at $1030$–$1300\,\mathrm{nm}$) from $+0.3062\,\mathrm{eV}$ ($600\,\mathrm{nm}$, `fine_hit_edge=True`) and $+0.2706\,\mathrm{eV}$ ($800\,\mathrm{nm}$) to $-0.0400\,\mathrm{eV}$ ($1030\,\mathrm{nm}$), $+0.0050\,\mathrm{eV}$ ($1300\,\mathrm{nm}$, matching `fig3(a)`), $+0.0541\,\mathrm{eV}$ ($1600\,\mathrm{nm}$), and $+0.0248\,\mathrm{eV}$ ($2000\,\mathrm{nm}$; $|\Delta\Phi_{\mathrm{full-undr}}|$ drops $1.190 \to 0.115\,\mathrm{rad}$, dipping to $0.037\,\mathrm{rad}$ at $1030\,\mathrm{nm}$). Consequently, on the $N=129$ off-resonant clean set, $\mathcal{F}$ ($\mathrm{AUC}=0.660$, $R^2_{\log\log}=0.142$ for $P_{\mathrm{full}}$; $\mathrm{AUC}=0.607$ for $P_{\mathrm{ad}}$), $1/\gamma_K$ ($\mathrm{AUC}=0.708$ / $0.695$), and $U_p/E_{g0}$ ($\mathrm{AUC}=0.709$ / $0.695$) are all strongly outperformed by $\Xi_{\mathrm{AS}}^{\mathrm{eff}}$ and $\Xi_{\mathrm{Kane}}$.

3. **Explicit dressing-removed and interband-only controls:**
   - Removing all VB–CB Rabi feedback, Stark/Bloch–Siegert shifts, and depletion while retaining exact intraband acceleration $\mathbf{k}(t) = \mathbf{k}_0 + \mathbf{A}(t)$, exact field-free bands $\varepsilon_n(\mathbf{k})$, and exact dipoles $\mathbf{d}_{cv}(\mathbf{k})$ yields $\max|P_{\mathrm{undr}} - P_0| = \mathbf{0.0055\,\mathrm{eV}}$ ($\mathrm{median} = \mathbf{0.0000\,\mathrm{eV}}$ across all $N=186$ refined points; $\max = 0.0020\,\mathrm{eV}$ on MgO $\varphi=0^\circ$ and $0.0008\,\mathrm{eV}$ on $\varphi=45^\circ$).
   - Restricting the *full* dressed simulation to its interband-only current $j_{\mathrm{inter}}(t)$ leaves the failure intact ($\mathrm{median}\,|P_{\mathrm{inter}} - P_0|/|P_{\mathrm{full}} - P_0| = \mathbf{0.814}$, median difference $-0.0195\,\mathrm{eV}$ across $N=38$ failing MgO $\varphi=0^\circ$ points), proving the bias is not an intraband-current artifact.
   - An independent single-color normalized log-spectrum retrieval $P_{\mathrm{spec}}$ exhibits the same dressing bias ($\mathrm{median}\,|P_{\mathrm{spec}} - P_0| = 0.031\,\mathrm{eV}$ at $\varphi=0^\circ$, $0.024\,\mathrm{eV}$ at $\varphi=45^\circ$; control $\le 0.019\,\mathrm{eV}$).

4. **Concrete MgO failure boundary ($\sigma_\Phi = 0.10\,\mathrm{rad}$, $\sigma_{\mathrm{retrieval}} \approx 0.013$–$0.049\,\mathrm{eV}$):**
   For 4-band rocksalt MgO ($E_{g0}=7.80\,\mathrm{eV}$, $a=4.212\,\text{\AA}$), field-free reconstruction fails ($|P_{\mathrm{full}}-P_0| > \sigma_{\mathrm{retrieval}}$) starting at $F_0 \approx \mathbf{0.46\text{–}0.77\,\mathrm{V/\AA}}$ ($0.009\text{–}0.015\,\mathrm{a.u.}$, $I_{\mathrm{vac}} \approx 2.8\text{–}7.9\times 10^{12}\,\mathrm{W/cm}^2$) across $\lambda = 800\text{–}2000\,\mathrm{nm}$ and $\varphi = 0^\circ, 45^\circ$, where $\Xi_{\mathrm{AS}}^{\mathrm{eff}}$ crosses $\approx 0.7\text{–}1.6$ ($\chi_{\mathrm{AS}}^{\mathrm{eff}} \approx 1.2\text{–}5.1\times 10^{-3}$), while $\gamma_K$ varies over $0.43\text{–}1.39$ and $\mathcal{F}$ varies over $1.62\text{–}5.24$. Both orientations $\varphi=0^\circ$ and $45^\circ$ fail at comparable fields in the 4-band model because cubic $O_h$ symmetry renders $|\mathbf{d}_{cv}(\Gamma)|$ isotropic and the direct-gap Stark shift changes by $<10\%$ with $\varphi$ in the converged 2D $(001)$ plane below $F_0 \approx 0.020\,\mathrm{a.u.}$ (emerging anisotropy appears at $F_0 = 0.025\,\mathrm{a.u.}$, where $|\Delta\Phi_{\mathrm{full-undr}}| = 0.280\,\mathrm{rad}$ at $\varphi=0^\circ$ vs $0.600\,\mathrm{rad}$ at $\varphi=45^\circ$ on a converged $24\times 32$ grid).

5. **Beyond the adiabatic two-band regime (two distinct breakdown amplifiers):**
   - **Low-order multiphoton Floquet resonance ($E_{g0}/\hbar\omega < 5.5$, $\lambda = 600$ and $800\,\mathrm{nm}$, near 4- and 5-photon resonance):** nonadiabatic Floquet sidebands amplify $|P_{\mathrm{full}} - P_0|/\Delta E_g^{\mathrm{AS,eff}}$ from median $1.311$ ($N=129$, $E_{g0}/\omega \ge 5.5$) to $\mathbf{2.047}$ ($N=24$, $E_{g0}/\omega < 5.5$). For example, at $\lambda = 600\,\mathrm{nm}$, $F_0 = 0.015\,\mathrm{a.u.}$ ($f_c = 1.5\%$), $|\Delta\Phi_{\mathrm{full-undr}}| = 1.310\,\mathrm{rad}$ vs adiabatic $|\Delta\Phi_{\mathrm{ad-undr}}| = 0.061\,\mathrm{rad}$.
   - **Multi-band CB1–CB4 Floquet coupling (7-band rocksalt MgO; along $\Gamma$–$X$, `CB2/CB3` at $15.466\,\mathrm{eV}$ are $\mathrm{Mg}\,3p_{y,z}$ with $|d|\equiv 0$, while the dipole-coupled band is **`CB4`**, $\mathrm{Mg}\,3p_x$-character at $15.480\,\mathrm{eV}$, $0.014\,\mathrm{eV}$ above `CB2/CB3`, $\Delta_{14}(X)=1.280\,\mathrm{eV}$ vs $\Delta_{12}(X)=1.267\,\mathrm{eV}$):** downward Stark repulsion from `CB4` **flips the sign** of the retrieved gap bias from blue-shift to a large **red-shift**. At $\lambda = 800\,\mathrm{nm}$ ($\hbar\omega = 1.550\,\mathrm{eV}$), $F_0 = 0.020\,\mathrm{a.u.}$, rigidly shifting the Mg-$3p$ onset across $\hbar\omega$ tunes $P_{\mathrm{full}} - P_0$ continuously from $-0.120\,\mathrm{eV}$ ($\Delta_{14}=0.78\,\mathrm{eV}$) through $\mathbf{-0.2684\,\mathrm{eV}}$ ($\Delta_{14}=1.28\,\mathrm{eV}$, adiabatic $-0.3917\,\mathrm{eV}$, wide bracket `edge=False`) to $-0.049\,\mathrm{eV}$ ($\Delta_{14}=2.08\,\mathrm{eV}$) and back to $\mathbf{+0.054\,\mathrm{eV}}$ ($\Delta_{14}=5.28\,\mathrm{eV}$, decoupled 4-band sign). At $800\,\mathrm{nm}$, dephasing CB–CB coherences (`deph_cb=1`) leaves this red-shift invariant (`-0.2689` vs `-0.2684 eV`, wide bracket `edge=False`), confirming band repulsion; at $\lambda = 1300\,\mathrm{nm}$, $F_0 = 0.022\,\mathrm{a.u.}$, $P_{\mathrm{full}}-P_0$ reaches $\mathbf{-0.5533\,\mathrm{eV}}$ ($|\Delta\Phi| = 1.278\,\mathrm{rad}$, $12\times$ the 4-band $0.105\,\mathrm{rad}$), whereas `deph_cb=1` flips back to $+0.1176\,\mathrm{eV}$ (`rmse=0.846 rad`), showing coherent CB1–CB4 beating contributes alongside level repulsion at $1300\,\mathrm{nm}$.

---

## 1. Literature Context and Novelty

We opened and checked the cited primary sources (via `arxiv.org/html` or `arxiv.org/abs`):
- **Zhao et al., arXiv:2507.03791v2 (v1 Jul 2025, v2 Jun 2026)**, *"Floquet-engineering unveiled by high-harmonic generation"* (full HTML read): Combines $(100)$-cut MgO ($E_{g0}\approx 7.8\,\mathrm{eV}, a=4.21\,\text{\AA}$) orientation scans driven at $800\,\mathrm{nm}$, $3\times 10^{13}\,\mathrm{W/cm}^2$ with a 1D Kronig–Penney plane-wave TDSE, identifying a Floquet–Bloch sideband feature near HH12 ($18$–$21\,\mathrm{eV}$) driven by nonadiabatic CB1–CB2 coupling near the BZ edge and defining the Floquet/Bloch parameter $\mathcal{F} = eF_0 a/(\hbar\omega)$ (Eq. 2). It does **not** perform an inverse field-free retrieval $P(F,\omega,\varphi)$ with uncertainty $\sigma_{\mathrm{retrieval}}$, does not find the collapsing boundary across $(F,\omega,\varphi)$, and does not perform a dressing-off control. (Note: we independently use exact atomic-unit conversions; their Fig. 2b caption prints $F_0=0.07\,\mathrm{a.u.}$ for $\mathcal{F}=0.98$, which corresponds to $F_0=0.007\,\mathrm{a.u.}$ as stated in the main text.)
- **Pillai, Manchon, & Attaccalite, arXiv:2611.00354v1 (30 Oct 2026)**, *"A Julia implementation of Floquet-Bloch theory for high-harmonic generation in periodic systems"* (full HTML read): Fourier–Sambe Floquet solver for periodic tight-binding HHG currents and quasienergy gaps in 1D two-band, gapped graphene/hBN, and Kane–Mele models. Notes gap changes depend on polarization and $(E_0,\omega)$, without mapping a field-free reconstruction failure boundary.
- **Uzan-Narovlansky et al., arXiv:2309.13003v1 (Sep 2023; *Nature Photonics* 16, 428–432, 2022)**, *"Observation of light driven band structure via multi-band high harmonic spectroscopy"* (full HTML read): Two-color ($\lambda = 1.3\,\mu\mathrm{m}$ + weak SH) HHG delay spectroscopy in MgO probing sub-cycle CB1–CB2 effective gap closing $\Delta\epsilon_{\mathrm{eff}}(t) \simeq \Delta\epsilon_{\mathrm{ad}}(t)\sqrt{(1-w_{\mathrm{LD}})/(1+w_{\mathrm{LD}})}$ (Eq. 1), rather than mapping the field-free band-gap reconstruction error boundary across $(F,\omega,\varphi)$.
- **Neufeld et al., arXiv:2204.14157 (Apr 2022)** (abstract read): Simulated Tr-ARPES (not HHG reconstruction) finding the adiabatic instantaneous band picture holds up to $\sim 10^{12}\,\mathrm{W/cm}^2$ off resonance.
- **Galler, Rubio, & Neufeld, arXiv:2303.15055 (Mar 2023)** (abstract read): $k$-resolved conduction-band occupation in hBN under elliptical driving explained using Floquet-dressed states rather than undressed bands.
- **Ciappina, arXiv:2510.15207 (Oct 2025)** (abstract read): Review of emerging frontiers in solid-state HHG.
- **Classic background reference**: Vampa et al., *Phys. Rev. Lett.* **115**, 193603 (2015), establishing two-color ($\omega + \epsilon 2\omega$) even-harmonic phase modulation for all-optical band-structure reconstruction (referenced only by its established method; no internal figures or un-opened equations quoted).

---

## 2. Benchmark Crystal Models and Gauge-Consistent Solvers

### 2.1 Rocksalt MgO Slater–Koster Tight-Binding Model (`mgo_sbe.c`)

Conventional FCC rocksalt lattice constant $a = 4.212\,\text{\AA} = 7.9595\,\mathrm{a.u.}$, exact cubic periodicity $4\pi/a$ along $k_x, k_y, k_z$ (primitive FCC BZ volume $= \frac{1}{2}(4\pi/a)^3$). Basis orbitals:
- **4-band model** (`O 2p_x, 2p_y, 2p_z` + `Mg 3s`), with NN O–Mg vector $\pm\frac{a}{2}\hat{\mathbf{e}}_\alpha$ and NNN O–O / Mg–Mg vectors $\frac{a}{2}(\pm\hat{\mathbf{e}}_\mu \pm \hat{\mathbf{e}}_\nu)$. Parameters (eV): $V_{pp\sigma}^{OO} = 0.18$, $V_{pp\pi}^{OO} = 0.08$, $V_{ss\sigma}^{MgMg} = -0.48$, $V_{sp\sigma}^{OMg} = 1.90$ (on-site energies $\epsilon_p, \epsilon_s$ shifted so $\mathrm{VB}_{\max}(\Gamma) = 0$ and $\mathrm{CB1}_{\min}(\Gamma) = E_{g0} = 7.8000\,\mathrm{eV}$ exact).
- **7-band model** (`+ Mg 3p_x, 3p_y, 3p_z`): adds $\epsilon_{p,\mathrm{Mg}} = 16.8 + \Delta_{\mathrm{CB2}}$, $V_{pp\sigma}^{MgMg} = 0.35$, $V_{pp\pi}^{MgMg} = 0.02$, $V_{pp\sigma}^{OMg} = 0.55$, $V_{pp\pi}^{OMg} = -0.08$, $V_{sp\sigma}^{MgMg} = 0.60\,\mathrm{eV}$ (again shifted to exact $E_{g0} = 7.8000\,\mathrm{eV}$ at $\Gamma$).

| Model | $\Gamma$ (eV) | $X$ gap (eV) | $K$ gap (eV) | $L$ gap (eV) | $m_{lh}^*, m_{hh}^*, m_e^*$ ($m_e$) | $|d_{cv,x}(\Gamma)|$ (a.u.) | $\Delta_{12}(X)$ (eV) |
|---|---|---|---|---|---|---|---|
| 4-band MgO | $0,0,0, 7.800$ | $17.160$ | $17.715$ | $17.159$ | $-0.362, -2.045, +0.228$ | $1.9389$ ($1.026\,\text{\AA}$) | — |
| 7-band MgO | $0,0,0, 7.800, 17.071^{\times 3}$ | $15.915$ | $16.174$ | $15.280$ | $-0.348, -2.010, +0.306$ | $2.0160$ ($1.067\,\text{\AA}$) | $1.267$ |

The global VB maximum and CB1 minimum lie strictly at $\Gamma$ throughout the 3D FCC BZ (verified on a $17^3$ grid).

**Exact symmetry-decoupled reductions (verified to $<10^{-12}$):**
- At $k_z = 0$ (2D $(001)$ plane), `O 2p_z` decouples identically from `[O 2p_x, O 2p_y, Mg 3s]`, giving the exact 3-band block (`nb=3`).
- At $k_y = k_z = 0$ ($\varphi = 0^\circ$, $\Gamma$–$X$ line), `O 2p_y` also decouples, giving the exact 2-band block (`nb=2`).
- Along $\varphi = 45^\circ$ ($\Gamma$–$K$–$\Gamma$), the exact periodic length is $L_1 = 4\sqrt{2}\pi/a$ (implemented in `build_kgrid`).

### 2.2 Equations of Motion and Exact Modes

Vector potential ($q_e = -1$, $\mathbf{k}(t) = \mathbf{k}_0 + \mathbf{A}(t)$, $E(t) = -\dot{A}(t)$):
$$A(t) = -\frac{F_0}{\omega}\cos^2\!\left(\frac{\pi t}{2 t_{\max}}\right)\left[\sin(\omega t) + \frac{\epsilon}{2}\sin(2\omega t + \theta)\right], \qquad t \in [-t_{\max}, t_{\max}],\ t_{\max} = \frac{N_c T}{2}.$$
Default pulse: $N_c = 16$ cycles, $\epsilon = 0.05$, $N_\theta = 4$ phases $\theta_j = j\pi/4$ (exploiting exact $\pi$-periodicity of $I_q(\theta)$ in centrosymmetric MgO), pure interband dephasing $T_2 = 2.0\,\mathrm{fs}$, `steps_per_cyc` $= 128$, $N_k = 64$.

- **`mode = 0` (`FULL`):** Exact orbital-basis multi-band density matrix propagated by unconditionally CPTP midpoint-exponential (Magnus-2 + exact Lindblad dephasing in the midpoint eigenbasis $V_m$): $\rho_{ij}(t+dt) = e^{(-i(E_i-E_j)-\gamma_{ij})dt}\rho_{ij}(t)$ with $\gamma_{ij} = 1/T_2$ between valence ($i<n_v$) and conduction ($j\ge n_v$) subspaces (100% invariant under degenerate O-$2p$ basis rotations, strictly Hermitian, trace-preserving, positive semidefinite for any $dt$). Current $j(t) = -\mathrm{Tr}[\rho\,\partial_{k_\parallel} H_0(\mathbf{k}(t))]$, decomposed at the midpoint eigenbasis into $j_{\mathrm{intra}}$ (diagonal) and $j_{\mathrm{inter}}$ (off-diagonal).
- **`mode = 3` (`UNDRESSED`, exact dressing-removed control & field-free forward model):** Exact midpoint-exponential propagator for the projected linear coherence $X = P_C \rho P_V$ with equilibrium occupations ($f_v=1, f_c=0$), field-free energies $\varepsilon_c(\mathbf{k}) + \Delta E_{\mathrm{sc}} - \varepsilon_v(\mathbf{k})$, and field-free source $S_{cv} = -E(t) v_{cv}/(\varepsilon_c-\varepsilon_v)$. Removes all VB–CB Rabi feedback, AC-Stark/Bloch–Siegert shifts, and depletion identically while preserving degeneracy-safe kinematic parallel transport $V_m^\dagger V_{\mathrm{prev}}$ across O-$2p$ with zero arbitrary `deg_tol` cutoff. Note that `mode = 3` retains intra-V (`lh–hh`) and intra-C (`CB1–CB2–CB3–CB4`) kinematic subspace couplings inside $X = P_C \rho P_V$; these are identically zero for `nb = 2` (and intra-C is identically zero for `nb = 3, 4`). On `nb = 3, phi = 45 deg` (where the legacy `mode = 1` with `deg_tol = 0.005` failed at O-$2p$ degeneracies), `mode = 3` agrees with `FULL(inter)` to $I_9(\mathrm{m3/m0}) = 1.000013$ at $F_0 = 5\times 10^{-4}\,\mathrm{a.u.}$ ($1.063$ at $F_0 = 2\times 10^{-3}\,\mathrm{a.u.}$).
- **`mode = 4` (`ADIABATIC_STARK` diagnostic):** Identical to `mode = 3` except transition energies are shifted by the instantaneous non-perturbative 2-level AC-Stark shift summed over VB–CB pairs (and CB–CB repulsion in 7-band), avoiding the intra-VB $1/(E_{lh}-E_{hh})$ pole.

### 2.3 Unit Tests and Verification of Solver

| Test | Result |
|---|---|
| `herm_eigh` residual $\|HV - VE\|_F$ (4b / 7b) | $1.54\times 10^{-16}$ / $4.10\times 10^{-16}$ |
| `herm_eigh` unitarity $\|V^\dagger V - I\|_F$ (4b / 7b) | $1.00\times 10^{-15}$ / $1.99\times 10^{-15}$ |
| $C_4$ symmetry ($\varphi=0^\circ$ vs $90^\circ$) | $1.04\times 10^{-12}$ |
| Exact `2b` vs `4b` `FULL` (`dim=1, phi=0`) | max rel amp $4.77\times 10^{-13}$, max $|\Delta\Phi| = 1.00\times 10^{-12}$ |
| Exact `3b` vs `4b` `FULL` (`dim=2, phi=22.5°`) | max rel amp $7.58\times 10^{-13}$, max $|\Delta\Phi| = 1.00\times 10^{-12}$ |
| Exact `2b` vs `4b` `UNDRESSED` (`dim=1, phi=0`) | max rel amp $0.0$, max $|\Delta\Phi| = 1.00\times 10^{-13}$ |
| Ultra-weak linear limit `FULL(inter)` vs `UNDRESSED` ($F_0=2\times 10^{-4}$) | max rel $j$ diff $6.21\times 10^{-3}$ (midpoint $dt/2$ offset) |
| Finite-pulse inversion (`selftest` $N_c=12, T_2=5\,\mathrm{fs}$ vs prod $N_c=16, 24, T_2=2\,\mathrm{fs}$) | `selftest`: $I_{10}/I_9=0.959$, $I_{12}/I_{11}=0.099$, $\pi$-diff $0.221$ (envelope leakage); prod $N_c=16$: $H_{10}/H_9=0.106$, $H_{12}/H_{11}=0.029$; $N_c=24$: $0.014, 0.0037$ |
| Monte Carlo Cramér–Rao (`2000` trials, linearized GN $\sigma_{\mathrm{GN}}/\sigma_F$) | $0.9928$ ($F_0=0.012$), $1.0106$ ($0.018$), $1.0031$ ($0.025$) ($\le 1.1\%$) |
| Monte Carlo Cramér–Rao (`2000` trials, nonlinear circular MLE $\sigma_{\mathrm{NL}}/\sigma_F$) | $1.0307$ ($F_0=0.012$), $0.8890$ ($0.018$), $1.0254$ ($0.025$), $|\mathrm{bias}|\le 0.0030\,\mathrm{eV}$, `edges=0` |

*(Note on `selftest` and $N_\theta=4$:* the short $N_c=12, T_2=5\,\mathrm{fs}$ `selftest` leaks envelope sidebands into even harmonics and $\theta \to \theta+\pi$; at production $N_c=16, T_2=2\,\mathrm{fs}$, $H_{10}/H_9$ drops to $0.106$ and $H_{12}/H_{11}$ to $0.029$ [$0.014, 0.0037$ at $N_c=24$], and $N_\theta=4$ agrees with $N_\theta=8,16$ to $\le 0.0005\,\mathrm{eV}$ [$+0.02556, +0.02608, +0.02587\,\mathrm{eV}$]. On the nonlinear MLE MC at $F_0=0.018$, $\sigma_{\mathrm{NL}}/\sigma_F=0.8890$ is tighter than $1$ because $\chi^2(E_g)$ is asymmetric around $E_{g0}$: $\chi^2(E_{g0}+0.20)=49.92$ vs $\chi^2(E_{g0}-0.20)=25.26$, even though the local curvature matches $\sigma_F=0.04866$ vs $\sigma_{\mathrm{curv}}=0.04824\,\mathrm{eV}$.)

### 2.4 Field-Free Reconstruction Pipeline and Uncertainty

For each $(F_0, \omega, \varphi)$, the harmonic intensity $I_q(\theta)$ integrated over $[q-0.35, q+0.35]$ for even plateau orders $q$ ($q\omega \gtrsim E_{g0}$) yields $I_q(\theta) \approx A_q + B_q \cos(2\theta - \Phi_q^{\mathrm{obs}})$ via the $e^{-2i\theta}$ discrete Fourier coefficient. Harmonics passing $B_q \ge 10^{-3} B_{\max}$ and contrast $B_q/A_q \ge 0.05$ (requiring $n_{\mathrm{harm}} \ge 2$) enter the circular weighted MLE:
$$P(F_0,\omega,\varphi) = \arg\min_{E_g} \sum_{q\in\mathcal{Q}} w_q \cdot 2\!\left[1 - \cos\!\left(\Phi_q^{\mathrm{obs}} - \Phi_q^{\mathrm{model}}(E_g)\right)\right], \qquad w_q = \frac{1}{\sigma_\Phi^2\left[1 + (0.03 B_{\max}/B_q)^2\right]},$$
with $\sigma_\Phi = 0.10\,\mathrm{rad}$ (sensitivity checked at $0.05$ and $0.20\,\mathrm{rad}$), followed by a fine $\Delta E_g = 0.02\,\mathrm{eV}$ local bracket + quadratic refinement (yielding $\max|P_{\mathrm{undr}}-P_0| = 0.0055\,\mathrm{eV}$, median $0.0000\,\mathrm{eV}$). The Fisher-information retrieval uncertainty is $\sigma_{\mathrm{retrieval}} = [\sum_q w_q (\partial\Phi_q^{\mathrm{model}}/\partial E_g|_{E_{g0}})^2]^{-1/2}$, verified over 2000-trial synthetic-noise Monte Carlo simulations to $\le 1.1\%$ for the linearized Gauss–Newton step (`0.9928, 1.0106, 1.0031`) and within $\le 11.1\%$ for true nonlinear circular-MLE minimization (`1.0307, 0.8890, 1.0254`, $|\mathrm{bias}|\le 0.0030\,\mathrm{eV}$, zero edge hits; tightening at $F_0=0.018$ reflects steeper $\chi^2$ curvature for $E_g>E_{g0}$).

---

## 3. Systematic Collapse Analysis (186 Refined Points)

Datasets: `suite1a_phi0_fine.json` (MgO $\varphi=0^\circ$, $\lambda\in\{600,800,1030,1300,1600,2000\}\,\mathrm{nm}$, $F_0\in[0.006,0.040]\,\mathrm{a.u.}$, $56$ resolved), `suite1b_phi45_fine.json` (MgO $\varphi=45^\circ$, $\lambda\in\{800,1030,1300,1600,2000\}\,\mathrm{nm}$, $F_0\in[0.009,0.036]\,\mathrm{a.u.}$, $40$ resolved), and `suite2_ablation_fine.json` ($(E_{g0}, v_{sp\sigma}) \in \{(5.5,1.90),(7.8,1.20),(7.8,2.60),(10.5,1.90),(10.5,2.60)\}\,\mathrm{eV}$, $\lambda\in\{1030,1300,1800\}\,\mathrm{nm}$, $F_0\in[0.008,0.032]\,\mathrm{a.u.}$, $90$ resolved).

### Table 1: Off-Resonant Clean Regime ($E_{g0}/\hbar\omega \ge 5.5$, $f_c < 0.25$, no phase slip; $N = 129$, 70 failing)

| Parameter | $\rho(|P_{\mathrm{full}}-P_0|/E_g)$ | AUC (`full`) | BalAcc (`full`) | Opt. thr (`full`) | $\rho(z_{\mathrm{ad}})$ | AUC (`adia`) | BalAcc (`adia`) | Opt. thr (`adia`) |
|---|---|---|---|---|---|---|---|---|
| **$\Xi_{\mathrm{AS}}^{\mathrm{eff}} = \Delta E_g^{\mathrm{AS,eff}}/\sigma_{\mathrm{ret}}$** | $+0.4485$ | **$0.8630$** | **$0.8327$** | **$0.800$** | **$+0.9314$** | **$0.9769$** | **$0.9386$** | **$1.023$** |
| **$\Xi_{\mathrm{ad}}^{\mathrm{eff}} = \Delta E_g^{\mathrm{ad,eff}}/\sigma_{\mathrm{ret}}$** | $+0.4463$ | **$0.8630$** | **$0.8327$** | **$0.781$** | **$+0.9320$** | **$0.9766$** | **$0.9386$** | **$1.001$** |
| **$\Xi_{\mathrm{Kane}} = E_g\chi_{\mathrm{Kane}}/\sigma_{\mathrm{ret}}$** | $+0.4479$ | **$0.8661$** | **$0.8340$** | $1.330$ | $+0.9140$ | **$0.9684$** | **$0.9304$** | $1.592$ |
| $\Xi_{\mathrm{AS},0} = \Delta E_g^{\mathrm{AS},0}/\sigma_{\mathrm{ret}}$ | $+0.5231$ | $0.8617$ | $0.8041$ | $3.126$ | $+0.8714$ | $0.9479$ | $0.8912$ | $3.483$ |
| $\Xi_{\eta_R^2} = \eta_R^2 E_g/\sigma_{\mathrm{ret}}$ | $+0.5221$ | $0.8613$ | $0.8041$ | $3.079$ | $+0.8694$ | $0.9470$ | $0.8912$ | $3.468$ |
| $\Xi_{\eta_P} = U_p/\sigma_{\mathrm{ret}}$ | $+0.3972$ | $0.8053$ | $0.7684$ | $523.8$ | $+0.6582$ | $0.8218$ | $0.7684$ | $526.2$ |
| $\chi_{\mathrm{AS}}^{\mathrm{eff}}$ (no $\sigma_{\mathrm{ret}}$) | $+0.6399$ | $0.7927$ | $0.7559$ | $2.44\times 10^{-3}$ | $+0.7122$ | $0.8843$ | $0.8273$ | $2.46\times 10^{-3}$ |
| $\chi_{\mathrm{Fl},0}$ (2-lvl Floquet at $\Gamma$) | $+0.6517$ | $0.7777$ | $0.7416$ | $9.48\times 10^{-3}$ | $+0.6396$ | $0.8380$ | $0.7733$ | $9.48\times 10^{-3}$ |
| $\eta_R = F_0 d_0/E_{g0}$ | $+0.6481$ | $0.7757$ | $0.7345$ | $0.1015$ | $+0.6302$ | $0.8316$ | $0.7659$ | $0.1015$ |
| $f_c^{\mathrm{end}}$ (CB population) | $+0.6435$ | $0.7455$ | $0.7136$ | $0.0187$ | $+0.4997$ | $0.7565$ | $0.7314$ | $0.0187$ |
| $\xi_F = F_0 d_0/\omega$ | $+0.5144$ | $0.7281$ | $0.6925$ | $1.096$ | $+0.4600$ | $0.7382$ | $0.6884$ | $1.096$ |
| $1/\gamma_K = F_0/(\omega\sqrt{2\mu E_{g0}})$ | $+0.5018$ | $0.7082$ | $0.6742$ | $1.989$ | $+0.3850$ | $0.6950$ | $0.6831$ | $1.437$ |
| $\eta_P = U_p/E_{g0}$ | $+0.5025$ | $0.7085$ | $0.6742$ | $1.978$ | $+0.3855$ | $0.6953$ | $0.6831$ | $1.033$ |
| $\mathcal{F} = F_0 a/\omega$ (arXiv:2507.03791) | $+0.3890$ | $0.6603$ | $0.6484$ | $3.354$ | $+0.2394$ | $0.6070$ | $0.6045$ | $3.239$ |

*Note on $R^2$, subsets, $\sigma_{\mathrm{ret}}$ contribution, and `fig2` window*: For `adiabatic-Stark` (`P_ad - P_0` vs $\Delta E_g^{\mathrm{AS,eff}}$), $R^2(y=x) = 0.7562$, linear slope $0.9589$, intercept $+0.0010\,\mathrm{eV}$, median ratio $1.0035$. For `full` (`P_full - P_0` vs $\Delta E_g^{\mathrm{AS,eff}}$), signed linear $R^2$ drops to $0.0623$ (median ratio $1.2257$) because high-field nonadiabatic Rabi/depletion oscillations induce scatter and occasional sign reversals around the AC-Stark curve. Subset breakdown on the $N=129$ off-resonant clean set: `ablation_Eg_d` ($N=72$) has $\mathrm{AUC}=0.9166$, BalAcc $0.8896$, thr $0.740$; `MgO_phi0` ($N=29$) has $\mathrm{AUC}=0.8029$, BalAcc $0.7909$, thr $0.800$; `MgO_phi45` ($N=28$) has $\mathrm{AUC}=0.6212$, BalAcc $0.6439$, thr $2.284$ (many points cluster near threshold). Notice also that on `full`, $\Xi_{\mathrm{AS}}^{\mathrm{eff}}$ ($\mathrm{AUC}=0.8630$) is nearly tied with $\Xi_{\mathrm{AS},0}$ ($0.8617$), showing that dividing by $\sigma_{\mathrm{retrieval}}$ drives much of the `full` classification AUC, whereas the `adiabatic` test (`R^2(y=x)=0.7562`, $\rho(z_{\mathrm{ad}})=0.9314$, $\mathrm{AUC}=0.9769$ vs $0.9479$ for $\Xi_{\mathrm{AS},0}$) cleanly isolates the trajectory-averaged $\chi_{\mathrm{AS}}^{\mathrm{eff}}$ physics. Finally, `9` of the `186` resolved points lie outside `fig2`'s display window $[-0.12, 0.42]\,\mathrm{eV}$ (`5` with `phase_slip=1`, `2` non-slip points with $f_c \ge 0.39$, plus `600 nm F0=0.025: -0.128 eV` [`fine_hit_edge=True`] and `800 nm phi=45 F0=0.018: -0.182 eV`).

- **Sensitivity to $\sigma_\Phi$** (off-resonant clean, $N=129$):
  - $\sigma_\Phi = 0.05\,\mathrm{rad}$: $94/129$ fail, $\mathrm{AUC}=0.7888$, BalAcc $0.7950$, thr($\Xi_{\mathrm{AS}}^{\mathrm{eff}}$) $= 1.068$.
  - $\sigma_\Phi = 0.10\,\mathrm{rad}$: $70/129$ fail, $\mathrm{AUC}=0.8630$, BalAcc $0.8327$, thr $= 0.800$.
  - $\sigma_\Phi = 0.20\,\mathrm{rad}$: $34/129$ fail, $\mathrm{AUC}=0.8752$, BalAcc $0.8296$, thr $= 0.654$.
- **Leave-one-wavelength-out CV** for $\Xi_{\mathrm{AS}}^{\mathrm{eff}}$ ($N=129$): hold out $1030\,\mathrm{nm}$: thr $=0.819$, acc $=0.789$; $1300\,\mathrm{nm}$: $0.800$, $0.872$; $1600\,\mathrm{nm}$: $0.800$, $0.786$; $1800\,\mathrm{nm}$: $0.800$, $0.880$; $2000\,\mathrm{nm}$: $0.740$, $0.692$. Mean accuracy $= \mathbf{0.804}$.

### Table 2: Onset of $|P_{\mathrm{full}} - P_0| > \sigma_{\mathrm{retrieval}}$ in Rocksalt MgO ($\sigma_\Phi = 0.10\,\mathrm{rad}$)

| $\varphi$ | $\lambda$ (nm) | $\hbar\omega$ (eV) | First failing $F_0$ (a.u. / V/\AA) | $P_{\mathrm{full}}-P_0$ (eV) | $\sigma_{\mathrm{ret}}$ (eV) | $\Xi_{\mathrm{AS}}^{\mathrm{eff}}$ | $\chi_{\mathrm{AS}}^{\mathrm{eff}}$ | $\gamma_K$ | $\mathcal{F}$ | $f_c^{\mathrm{end}}$ |
|---|---|---|---|---|---|---|---|---|---|---|
| $0^\circ$ | $600$ | $2.066$ | $0.012$ / $0.62$* | $+1.840$ (edge*) | $0.577$ | $0.06$ | $4.7\times 10^{-3}$ | $1.79$ | $1.26$ | $0.008$ |
| $0^\circ$ | $600$ | $2.066$ | $0.015$ / $0.77$ | $+0.186$ | $0.101$ | $0.49$ | $6.3\times 10^{-3}$ | $1.43$ | $1.57$ | $0.015$ |
| $0^\circ$ | $800$ | $1.550$ | $0.012$ / $0.62$ | $+0.040$ | $0.018$ | $1.60$ | $3.7\times 10^{-3}$ | $1.34$ | $1.68$ | $0.010$ |
| $0^\circ$ | $1030$ | $1.204$ | $0.009$ / $0.46$ | $+0.029$ | $0.021$ | $0.80$ | $2.1\times 10^{-3}$ | $1.39$ | $1.62$ | $0.006$ |
| $0^\circ$ | $1300$ | $0.954$ | $0.015$ / $0.77$ | $+0.040$ | $0.017$ | $1.43$ | $3.0\times 10^{-3}$ | $0.66$ | $3.41$ | $0.027$ |
| $0^\circ$ | $1600$ | $0.775$ | $0.012$ / $0.62$ | $+0.026$ | $0.015$ | $1.04$ | $2.0\times 10^{-3}$ | $0.67$ | $3.35$ | $0.017$ |
| $0^\circ$ | $2000$ | $0.620$ | $0.015$ / $0.77$ | $+0.033$ | $0.024$ | $0.68$ | $2.1\times 10^{-3}$ | $0.43$ | $5.24$ | $0.040$ |
| $45^\circ$ | $800$ | $1.550$ | $0.015$ / $0.77$ | $+0.162$ | $0.028$ | $1.42$ | $5.1\times 10^{-3}$ | $1.08$ | $2.10$ | $0.013$ |
| $45^\circ$ | $1030$ | $1.204$ | $0.009$ / $0.46$ | $+0.027$ | $0.014$ | $1.27$ | $2.2\times 10^{-3}$ | $1.39$ | $1.62$ | $0.004$ |
| $45^\circ$ | $1300$ | $0.954$ | $0.012$ / $0.62$ | $+0.030$ | $0.017$ | $1.19$ | $2.6\times 10^{-3}$ | $0.83$ | $2.73$ | $0.010$ |
| $45^\circ$ | $1600$ | $0.775$ | $0.009$ / $0.46$ | $+0.018$ | $0.013$ | $0.94$ | $1.5\times 10^{-3}$ | $0.90$ | $2.52$ | $0.006$ |
| $45^\circ$ | $2000$ | $0.620$ | $0.009$ / $0.46$ | $+0.021$ | $0.014$ | $0.67$ | $1.2\times 10^{-3}$ | $0.72$ | $3.14$ | $0.008$ |

*\*Row `0 deg, 600 nm, F0=0.012` has `fit_undr.resolved=False` and `fit_adia.resolved=False` ($n_{\mathrm{harm}}=1$) and is bracket-clamped (`hit_edge=True`, `fine_hit_edge=True`), so it is excluded from the 186-point refined set; the first cleanly resolved failing point at $600\,\mathrm{nm}$ is $F_0=0.015\,\mathrm{a.u.}$ ($0.77\,\mathrm{V/\AA}$, $+0.186\,\mathrm{eV}$, $\sigma_{\mathrm{ret}}=0.101\,\mathrm{eV}$).*

---

## 4. Multi-Band (7-Band MgO), 2D/3D BZ, and Independent Plane-Wave TDSE Checks

### 4.1 7-Band MgO CB1–CB4 Floquet Resonance (`suite3b_7band.json`, `sevenband_wide.json`)
Along $\Gamma$–$X$ in the 7-band model, `CB2/CB3` ($15.466\,\mathrm{eV}$ at $X$, $\mathrm{Mg}\,3p_{y,z}$) are symmetry-decoupled from `CB1` ($|d| \equiv 0$ identically at $0.50X, 0.80X, 0.99X, 1.00X$). The dipole-coupled band is **`CB4`** ($\mathrm{Mg}\,3p_x$-character, $15.480\,\mathrm{eV}$ at $X$, $0.014\,\mathrm{eV}$ above `CB2/CB3`, $\Delta_{14}(X) = 1.280\,\mathrm{eV}$, $|d_{\mathrm{CB1,CB4}}| = 1.389$ at $0.80X$, $11.21$ at $0.99X$, $11.54$ at $1.00X$; hence `fig4(b)`'s axis $\Delta_{12}(X)$ equals $\Delta_{14}(X) - 0.014\,\mathrm{eV}$). At $\lambda = 800\,\mathrm{nm}$ ($\hbar\omega = 1.550\,\mathrm{eV}$), $F_0 = 0.020\,\mathrm{a.u.}$, $N_k = 32$, tuning the Mg-$3p$ onset across one-photon resonance with CB1 near $X$ produces a clean sign flip:
- $\Delta_{14}(X) = 0.78\,\mathrm{eV}$ (`cb2=-0.5`): $P_{\mathrm{full}}-P_0 = -0.120\,\mathrm{eV}$, $d\Phi = 0.186\,\mathrm{rad}$.
- $\Delta_{14}(X) = 1.28\,\mathrm{eV}$ (`cb2=0.0`, real-MgO-like): $P_{\mathrm{full}}-P_0 = \mathbf{-0.2684\,\mathrm{eV}}$, $P_{\mathrm{ad}}-P_0 = -0.3917\,\mathrm{eV}$ (`rmse=0.132`, wide bracket `edge=False`), $d\Phi = 0.2115\,\mathrm{rad}$.
- $\Delta_{14}(X) = 2.08\,\mathrm{eV}$ (`cb2=+0.8`): $P_{\mathrm{full}}-P_0 = -0.049\,\mathrm{eV}$, $d\Phi = 0.107\,\mathrm{rad}$.
- $\Delta_{14}(X) = 5.28\,\mathrm{eV}$ (`cb2=+4.0`, decoupled): $P_{\mathrm{full}}-P_0 = \mathbf{+0.054\,\mathrm{eV}}$, $d\Phi = 0.565\,\mathrm{rad}$ (restores the 4-band positive blue-shift!).
- **Dephasing test (`deph_cb=1`):** In `suite3b_7band.json` at $800\,\mathrm{nm}, F_0=0.020\,\mathrm{a.u.}$, both `deph_cb=0` and `deph_cb=1` hit the narrow bracket lower edge `-0.300 eV` (`edge=True`). Re-running with a wide bracket `[-1.0, +0.6]` (`edge=False`, `sevenband_wide.json`) confirms dephasing invariance at **$800\,\mathrm{nm}$**: `deph_cb=0` gives $-0.2684\,\mathrm{eV}$ (`rmse=0.132`, $d\Phi=0.2115$) vs `deph_cb=1`: $-0.2689\,\mathrm{eV}$ (`rmse=0.081`, $d\Phi=0.1589$), matching to $0.0005\,\mathrm{eV}$ and confirming Stark/Floquet level repulsion. By contrast, at **$\lambda = 1300\,\mathrm{nm}$, $F_0 = 0.022\,\mathrm{a.u.}$** (`cb2=0.0`, wide bracket `edge=False`), `deph_cb=0` gives $P_{\mathrm{full}}-P_0 = \mathbf{-0.5533\,\mathrm{eV}}$ (`rmse=0.510`, $d\Phi = 1.2779\,\mathrm{rad}$, $\sim 12\times$ the 4-band shift $0.105\,\mathrm{rad}$), whereas `deph_cb=1` flips back to $+0.1176\,\mathrm{eV}$ (`rmse=0.846`, $d\Phi = 1.0614\,\mathrm{rad}$), showing that at longer wavelength coherent CB1–CB4 beating contributes strongly alongside level repulsion.

### 4.2 Converged 2D $(001)$ Plane vs 1D Slice (`converged_2d_1300.json`)
A $k_y$-convergence audit caught severe aliasing in coarse $12\times 12$ 2D grids (harmonic amplitudes differed by $26\times$–$132\times$ from $24\times 24$!). Refining to $N_{k1}=32, N_{k2}\in\{12,24,36,48\}$ at $1300\,\mathrm{nm}, F_0=0.018\,\mathrm{a.u.}$ converged $f_c$ ($0.01293$), amplitudes ($<1\%$ between $36$ and $48$), and phases ($\le 0.009\,\mathrm{rad}$). On the converged $24\times 32$ 2D $(001)$ grid at $\lambda = 1300\,\mathrm{nm}$:
- $\varphi = 0^\circ$: $F_0 = 0.012, 0.018, 0.025\,\mathrm{a.u.}$ give $|\Delta\Phi_{\mathrm{full-undr}}| = 0.0512, 0.1229, 0.2801\,\mathrm{rad}$ (closely matching 1D $N_k=64$: $0.049, 0.073, 0.248\,\mathrm{rad}$; adiabatic $0.2248$ vs $0.246\,\mathrm{rad}$ at $F_0=0.025$).
- $\varphi = 45^\circ$: $F_0 = 0.012, 0.018, 0.025\,\mathrm{a.u.}$ give $|\Delta\Phi_{\mathrm{full-undr}}| = 0.0714, 0.1040, 0.5999\,\mathrm{rad}$ (near-isotropic below $0.020\,\mathrm{a.u.}$, anisotropic at $0.025\,\mathrm{a.u.}$).
*(Note: our coarse $10^3$ 3D FCC run in `suite3a_2d_3d.json` is retained only as a qualitative check showing consistent $\Delta\Phi = 0.050, 0.094, 0.084\,\mathrm{rad}$ at $F_0=0.009, 0.015, 0.021$; a converged 3D BZ grid $\ge 24\times 36\times 36$ exceeds the single-core time budget and is explicitly noted as open.)*

### 4.3 Independent 1D Kronig–Penney Plane-Wave TDSE (`kp_tdse_nb3_clean.json`)
Zero tight-binding truncation ($a = 7.9595\,\mathrm{a.u.}$, $V_0 = 0.7462\,\mathrm{a.u.}$ tuned to $E_{g0}=7.8000\,\mathrm{eV}$, $|d_{VC}(\Gamma)| = 2.472\,\mathrm{a.u.}$, $\Delta_{12}(X) = 1.25\,\mathrm{eV}$; bands converged to $<0.01\,\mathrm{eV}$ across $N_{\mathrm{pw}}=21, 31, 41$). In the clean `nb_act=3` (core + VB + CB1) subspace where `mode=1` omits no kinematic CB1–CB2 coupling:
- $N_{\mathrm{pw}}=21$: $F_0=0.009 \Rightarrow \Delta P = +0.056\,\mathrm{eV}$ ($|\Delta\Phi|=0.140$); $F_0=0.014 \Rightarrow \Delta P = +0.114\,\mathrm{eV}$ ($|\Delta\Phi|=0.488$); $F_0=0.020 \Rightarrow \Delta P = -0.117\,\mathrm{eV}$ ($|\Delta\Phi|=0.310$).
- $N_{\mathrm{pw}}=31$ at $F_0=0.014$: $\Delta P = \mathbf{+0.115\,\mathrm{eV}}$, $|\Delta\Phi| = \mathbf{0.489\,\mathrm{rad}}$, $f_c = 2.409\times 10^{-2}$ (exact agreement with $N_{\mathrm{pw}}=21$ to $0.001\,\mathrm{eV}$ and $0.001\,\mathrm{rad}$!).
*(Honest note: in `kp_tdse.c` `nb_act=3`, the phenomenological $T_2 = 2.0\,\mathrm{fs}$ dephasing induces spurious population excitation at weak fields — e.g. $f_c = 5.99\times 10^{-3}$ at $F_0=0.005$ vs $5.51\times 10^{-6}$ at $T_2=\infty$ — along with weak-field phase scatter [$F_0=0.002$: $|\Delta\Phi_{\mathrm{fu}}|=1.142\,\mathrm{rad}$] and $F_0=0.005$: $\Delta P=-0.174\,\mathrm{eV}$, $\mathrm{rmse}=0.255$. We therefore treat the KP-TDSE strictly as a qualitative plane-wave cross-check. An earlier `nb_act=5` run was discarded because its `mode=1` omitted kinematic CB1–CB2 overlap $O_{2,3}$.)*

### 4.4 Independent Vampa (2015) Semiclassical Cross-Check (`vampa_sc_crosscheck.json`)
Our pure classical short-trajectory ($\tau \le 0.65 T$) phase inverter had $n \ge 2$ overlapping harmonics on only 3 points in the grid (`1600 nm, F0=0.030`: $P_{\mathrm{SC,full}}=7.55$ vs $P_{\mathrm{SC,undr}}=7.85$; `2000 nm, F0=0.021`: both $8.00$; `2000 nm, F0=0.025`: both $7.65$). This limited overlap reflects the strict $\tau \le 0.65T$ real-trajectory cutoff missing the quantum-tunneling sub-band-gap and near-cutoff harmonics; therefore our primary quantitative results rely on the exact field-free SBE MLE inverter, cross-checked by the independent single-color spectral-profile inverter $P_{\mathrm{spec}}$.

---

## 5. Numerical Convergence Table (`suite5_convergence.json`, $\lambda=1300\,\mathrm{nm}$, $F_0=0.018\,\mathrm{a.u.}$, $\varphi=0^\circ$)

| Sweep | Level 1 | Level 2 (relied-on) | Level 3 | Finest (+1 beyond) |
|---|---|---|---|---|
| $N_k$ (`1D`, `nb=2`) | `32`: $+0.003$ ($f_c=0.0486$) | `64`: **$+0.026$** ($0.0487$) | `128`: **$+0.026$** ($0.0487$) | `256`: **$+0.026\,\mathrm{eV}$** ($0.0487$) |
| `steps_per_cyc` | `64`: $+0.018$ ($0.0499$) | `128`: **$+0.026$** ($0.0487$) | `256`: **$+0.026$** ($0.0484$) | `512`: **$+0.027\,\mathrm{eV}$** ($0.0483$) |
| Pulse length $N_c$ | `10`: $+0.019$ | `12`: $+0.035$ | `16`: **$+0.026$** | `24`: **$+0.028\,\mathrm{eV}$** |
| SH ratio $\epsilon$ | `0.01`: $+0.019$ | `0.02`: $+0.022$ | `0.05`: **$+0.026$** | `0.08`: **$+0.025\,\mathrm{eV}$** |
| Phase samples $N_\theta$ | `4`: **$+0.026$** | `8`: **$+0.026$** | `16`: **$+0.026\,\mathrm{eV}$** | — |
| Dephasing $T_2$ (sensitivity) | `1.5 fs`: $+0.015$ ($P_{\mathrm{ad}}$: $+0.018$) | `2.0 fs`: $+0.026$ ($+0.023$) | `3.0 fs`: $+0.014$ ($+0.023$) | `5.0 fs`: $+0.009$ ($+0.026\,\mathrm{eV}$) |
| 2D $(32\times N_{k2})$ (`3b`) | `12`: $A_{18}=1.29\times 10^{-5}$ | `24`: $5.68\times 10^{-6}$ | `36`: **$5.88\times 10^{-6}$** | `48`: **$5.98\times 10^{-6}$** ($f_c=0.01293$) |
| KP-TDSE $N_{\mathrm{pw}}$ (`nb=3`, $F_0=0.014$) | `21`: $+0.114$ ($|\Delta\Phi|=0.488$) | `31`: **$+0.115$** ($0.489$) | — | (bands `21/31/41`: $<0.01\,\mathrm{eV}$) |

All relied-on `1D` parameters ($N_k=64$, `spc=128`, $N_c=16$, $\epsilon=0.05$, $N_\theta=4$) are converged to $\le 0.002\,\mathrm{eV}$ against one (or two) finer levels. Note that in the `dim2_Nk` 2D sweep (`suite5_convergence.json`), the retrieved `dP` shifted between $16\times 16$ ($+0.0049\,\mathrm{eV}$) and $24\times 24$ ($-0.0540\,\mathrm{eV}$, $d\Phi=0.245\,\mathrm{rad}$ vs $0.080\,\mathrm{rad}$), so §4.2's $<1\%$ convergence between $32\times 36$ and $32\times 48$ applies strictly to $f_c$, $A_{18}$, and harmonic phases ($\le 0.009\,\mathrm{rad}$), not to retrieved `dP`.

---

## 6. Model Scope, Limitations, and Reproduction

### Scope / What Remains Open
- Results apply to **single-crystal, spatially uniform (no macroscopic Maxwell propagation)** tight-binding SBE models of rocksalt MgO (4-band and 7-band) and 1D Kronig–Penney plane-wave TDSE with phenomenological pure interband dephasing $T_2 = 2.0\,\mathrm{fs}$ and fixed scissor-shift parameterization of $P = E_{g0}$.
- Not included: macroscopic phase-matching/propagation in bulk MgO ($100\,\mu\mathrm{m}$), *ab initio* TDDFT/GW exchange–correlation feedback (dynamical Hartree/band-gap renormalization), spin–orbit coupling, excitonic/Coulomb electron–hole attraction, electron–phonon scattering, and optical damage kinetics.
- Converged 3D FCC BZ scans ($\ge 24\times 36\times 36$) and retrieval of vector/Berry-curvature observables $P$ (in non-centrosymmetric crystals) remain open.
- In real MgO, experimental damage thresholds for few-cycle $800\,\mathrm{nm}$ pulses are around $3\times 10^{13}\,\mathrm{W/cm}^2$ (vacuum $F_0 \approx 0.029\,\mathrm{a.u.}$, in-crystal $F_{\mathrm{in}} \approx 0.021\,\mathrm{a.u.}$ for $n\approx 1.73$), squarely inside the regime where our model predicts significant dressing bias ($|P_{\mathrm{full}}-P_0| \gg \sigma_{\mathrm{retrieval}}$) and CB1–CB4 Floquet sign reversal (Mg $3p_x$, $0.014\,\mathrm{eV}$ above `CB2/CB3`).

### Figures
- `fig1_phase_diagram.png`: $(F_0, \lambda)$ failure maps for MgO at $\varphi=0^\circ, 45^\circ$ overlaid with $\Xi_{\mathrm{AS}}^{\mathrm{eff}}$ and $\mathcal{F}$ contours.
- `fig2_collapse.png`: Data collapse of $P_{\mathrm{full}}-P_0$, $P_{\mathrm{ad}}-P_0$, and $P_{\mathrm{undr}}-P_0$ vs $\Delta E_g^{\mathrm{AS,eff}}$, $\Delta E_g^{\mathrm{Kane}}$, $\mathcal{F}$, and $1/\gamma_K$.
- `fig3_mechanisms_and_control.png`: Fixed-$F_0$ inverse-$\lambda$ suppression & MP resonance spike, ROC curves ($N=129$), and dressing-off / interband-only controls.
- `fig4_multiband_kp_conv.png`: Converged 2D $(24\times 32)$ vs 1D phase shifts, 7-band CB1–CB4 Floquet sign flip (axis labeled $\Delta_{12}(X) = \Delta_{14}(X) - 0.014\,\mathrm{eV}$ across $\hbar\omega_{800}$), and numerical convergence.

### Exact Reproduction Command (run from workspace root, single-threaded)
```bash
gcc -O3 -march=native submission/PC-005953/mgo_sbe.c -o .tmp/pc5953/mgo_sbe -lm && \
gcc -O3 -march=native submission/PC-005953/kp_tdse.c -o .tmp/pc5953/kp_tdse -lm && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-005953/run_suite12.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-005953/refine_suite12.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-005953/run_suite345.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-005953/run_final_supplements.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-005953/deep_analysis.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-005953/make_figures.py
```
*(Fast verification of existing JSON outputs without re-running C sweeps: run the last two lines only; runtime $<3\,\mathrm{s}$.)*
