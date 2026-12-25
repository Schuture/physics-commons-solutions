# Controlled Multiphoton Gates from a Terahertz Cavity Quantum Material (PC-014923)

## Executive Answer

**Yes for proof-of-principle conditional two-photon logic in one-sided reflection (and for high-fidelity gates with dynamic port coupling), and no for the two-sided transmission geometry of Talkington, Kass & Claassen (PRL 137, 196902, 2026) or for fault-tolerant passive single-cavity operation under realistic losses.**

Specifically, combining an exact analytical two-photon scattering matrix ($S_2$) with independent time-domain Kiilerich–Mølmer ODE propagation, full non-RWA dressed-operator ultrastrong-coupling (USC) scattering, the two-mode 2H-NbSe$_2$ Higgs+CDW model, thermal THz occupations, and a microscopic Ginzburg–Landau coupling estimate, we establish:

1. **Two-sided transmission no-go (deterministic/narrowband):** In the symmetric two-sided cavity geometry of Talkington, Kass & Claassen (TKC), the connected two-photon scattering amplitude is suppressed by $1/4$ relative to one-sided reflection. For lossless narrowband pulses ($\sigma \ll \kappa$), $c_{2,\mathrm{opt}}^{(T)} \ge 5/8 = 0.625$ for both the $U \to \infty$ Kerr limit and resonant Higgs coupling with $g \le \kappa/2$, and $c_{2,\mathrm{opt}}^{(T)} \ge 0.551$ for all $g$ on resonance ($\Delta_h = 0$). Across our broadband checks at $g/\kappa = 5, \Delta_h = 0$, the unconditional entanglement fidelity remains bounded by $F_{\mathrm{ent,u}} \le 0.284$ (Gaussian $\sigma=0.12\kappa$: $0.2836$; 8-mode HG BFGS: $0.2840$). Far-detuned two-photon polariton-tunneling pulses can achieve a negative $\operatorname{Re}(c_{2,\mathrm{opt}}^{(T)}/P_1) < 0$ ($\pi$-phase shift), but only in a strongly post-selected regime with $P_1 \ll 1$ and $F_{\mathrm{ent,u}} \sim 10^{-3}$. Thus a single symmetric two-sided cavity in transmission cannot implement a useful deterministic/unconditional $\pi$ conditional phase gate.
2. **One-sided reflection with matched dispersion compensation (exact lossless theorems):** Passing the $|0_L\rangle$ bypass rail through an identical empty reference cavity cancels single-photon all-pass dispersion $r_1(\omega)$ (without which an uncompensated Gaussian pulse drops to $F_{\mathrm{ent,u}} = 0.0250$ with bare bypass and no $Z$ correction, $0.3154$ with bare bypass and local $Z$ correction, or $0.0538$ with same-cavity dispersion but no $Z$ correction). In this frame:
   - **Exact $U \to \infty$ $\chi^{(3)}$ Kerr bound:** We prove $\sup_{\|f\|_2=1} \kappa \int |\alpha(t)|^4\,dt = 3/2$, uniquely attained (up to shift/phase) by $f_{\mathrm{opt}}(t) = \sqrt{3\kappa}\,e^{\kappa t/2}/(1+e^{\kappa t})^2$. This caps $c_{2,\mathrm{opt}} \ge -1/2$, dual-rail CZ entanglement fidelity $F_{\mathrm{ent,u}} \le 49/64 = 0.765625$, mode-filtered conditional fidelity $F_{\mathrm{ent,c}} \le 49/52 = 0.942308$ ($P_{\mathrm{succ}} = 13/16 = 0.8125$), and single-mode Fock nonlinear-sign (NS) fidelity $F_{\mathrm{NS,u}} \le 25/36 = 0.694444$, $F_{\mathrm{NS,c}} \le 25/27 = 0.925926$.
   - **Resonant two-photon Higgs polariton strictly beats the $U \to \infty$ Kerr limit:** On resonance ($\Delta_h = 0$), $c_{2,\mathrm{opt}}$ is governed by the exact positive kernel $W(E) = 4g^4\kappa / [(E^2 - 2g^2)^2 + \kappa^2 E^2]$, which equals $\le \kappa$ for $g \le \kappa/2$ (proving $c_{2,\mathrm{opt}} \ge -1/2$ strictly for $g \le \kappa/2$), but peaks above $\kappa$ at the polariton energies $E = \pm\sqrt{2g^2 - \kappa^2/2}$ for $g > \kappa/2$. Consequently, at $g/\kappa = 1.0$, a Gaussian pulse ($\sigma = 0.43\kappa$) achieves $c_{2,\mathrm{opt}} = -0.7160$, $F_{\mathrm{ent,u}} = 0.8631$, $F_{\mathrm{ent,c}} = 0.9828$ ($F_{\mathrm{avg,c}} = 0.9862$, $P_{\mathrm{succ}} = 0.8782$, $F_{\mathrm{NS,u}} = 0.8196$, $F_{\mathrm{NS,c}} = 0.9786$), and pulse optimization at $g/\kappa = 1.05$ reaches $c_{2,\mathrm{opt}} = -0.7974$, $F_{\mathrm{ent,u}} = 0.9013$, $F_{\mathrm{ent,c}} = 0.9915$ ($F_{\mathrm{avg,c}} = 0.9932$, $P_{\mathrm{succ}} = 0.9090$). Importantly, $F_{\mathrm{ent,c}} > 0.98$ requires temporal-mode filtering onto $f_1 \otimes f_1$; unfiltered broadband detection sees the full spectral entanglement ($F_{\mathrm{ent,broad}} = 0.863$–$0.901$).
3. **Realistic losses, materials, and thermal noise:** For 2H-NbSe$_2$ ($\hbar\omega_- = 2.398$ meV, $\gamma_- = 0.105$ meV, $\hbar\omega_{\mathrm{cav}} = 1.199$ meV, $g_h/g_c = 0.5803$), coherent Higgs–CDW interference splits $g_-$ into $-0.600\,g_h$ ($g_h g_c g_{hc} > 0$) or $-1.352\,g_h$ ($g_h g_c g_{hc} < 0$), a $5.1\times$ factor in cooperativity $C = 4g_-^2/(\kappa\gamma_-)$. At TKC's cavity ($Q_{\mathrm{ex}} = 60$, $\kappa_i = 0$) and $g_h/\omega_- = 0.05$–$0.10$, one-sided reflection achieves a $\pi$ phase gate with $F_{\mathrm{ent,u}} = 0.708$–$0.744$ and $F_{\mathrm{ent,c}} = 0.903$–$0.929$ ($P_{\mathrm{succ}} = 0.783$–$0.801$). With realistic intrinsic loss $Q_i = 1000$, $g_h/\omega_- = 0.02$ fails to reach $\pi$ ($\operatorname{Re} c_2 > 0$, $F_{\mathrm{ent,u}} = 0.399$), while $g_h/\omega_- = 0.05$–$0.10$ yields $F_{\mathrm{ent,u}} = 0.581$–$0.678$ and $F_{\mathrm{ent,c}} = 0.888$–$0.911$. Reproducing $g_h/\omega_- \sim 0.05$–$0.11$ in TKC's Ginzburg–Landau formula demands deep-subwavelength mode volumes ($V_{\mathrm{EM}} \sim 10^{-6}$–$10^{-4}\lambda^3$), creating a severe $Q$–$V_{\mathrm{EM}}$ bottleneck. Thermal photons in 2H-NbSe$_2$ (0.29 THz) give $n_{\mathrm{th}} = 0.0377$ at 4.2 K (requiring $T \le 2$ K), whereas high-frequency CDWs like 1T-TaS$_2$ (1.21 THz, $A_{1g}$) yield $n_{\mathrm{th}} = 1.0 \times 10^{-6}$ at 4.2 K and allow single-Higgs-cavity circular-polarization CZ (with cPBS routing and 2 empty reference cavities) with a $\sqrt{2}$ boost in $g$.
4. **Beyond the passive single-cavity ceiling:** Co-propagating cascades of $N=2$–$8$ identical cavities worsen $F_{\mathrm{ent,u}}$ ($\le 0.51$ detuned; $0.386$ resonant $N=2$). By contrast, a dynamically coupled cavity (Heuck–Jacobs–Englund architecture) in the optimal dispersive regime ($\Delta_h = -g\sqrt{\gamma_h/\kappa_i}$ blue-detuned, or red-detuned if accessible) achieves loss exponent $\epsilon_2 = \pi\sqrt{\kappa_i\gamma_h}/g = 2\pi/\sqrt{C_{\mathrm{int}}}$ ($C_{\mathrm{int}} = 4g^2/(\kappa_i\gamma_h)$), reaching $F_{\mathrm{ent,u}} = 0.892$–$0.944$ ($F_{\mathrm{ent,c}} \ge 0.9996$) in 2H-NbSe$_2$ ($g/\omega_- = 0.05$–$0.10, Q_i = 10^4$, $T_{\mathrm{disp}} = 249.0/124.5$ ps; caveat: crosses $2\Delta$ and CDW) and $F_{\mathrm{ent,u}} = 0.960$ ($F_{\mathrm{ent,c}} = 0.9999$) in $A_{1g}$ 1T-TaS$_2$ ($g/\omega_- = 0.10, Q_i = 10^4$, $T_{\mathrm{disp}} = 20.7$ ps; resonant Rabi $T_{\mathrm{Rabi}} = 1.0$–$12.2$ ps), conditional on fast picosecond-to-100-ps THz port switching.
5. **Ultrastrong coupling (USC) robustness:** Including counter-rotating terms and quartic stabilization $g_4(\hat{a}+\hat{a}^\dagger)^4$ ($g_4 = g^2/\omega_h$) with positive-frequency dressed bath operators $\hat{X}^-$, exact retuning of $\omega_{\mathrm{cav}}$ absorbs the $\sim -1.17 g^2/\omega_h$ polariton midpoint shift and keeps $F_{\mathrm{ent,c}}$ within $0.24\%$ of RWA up to $g/\omega_h = 0.10$ ($0.9793$ vs $0.9817$). Stimulated $1 \to 2$ emission ($IOO$) is suppressed on cavity resonance by positive-frequency energy conservation. Increasing $g_4$ to $2g^2/\omega_h$ creates a larger uncompensated nonlinear shift that lowers $F_{\mathrm{ent,c}}$ to $0.9363$ at $g/\omega_h = 0.10$.

---

## 1. Model and Notation Dictionary

We start from the effective cavity-Higgs Hamiltonian of Talkington, Kass & Claassen (PRL 137, 196902, 2026; arXiv:2604.15417), setting $\hbar = 1$ in analytical derivations:
$$\hat{H}_{\mathrm{USC}} = \omega_{\mathrm{cav}} \hat{a}^\dagger \hat{a} + \omega_h \hat{h}^\dagger \hat{h} + g(\hat{a}+\hat{a}^\dagger)^2(\hat{h}+\hat{h}^\dagger) + g_4(\hat{a}+\hat{a}^\dagger)^4, \qquad g_4 = \frac{g^2}{\omega_h},$$
and its rotating-wave approximation (RWA) near $2\omega_{\mathrm{cav}} \approx \omega_h$:
$$\hat{H}_{\mathrm{RWA}} = \omega_{\mathrm{cav}} \hat{a}^\dagger \hat{a} + \omega_h \hat{h}^\dagger \hat{h} + g(\hat{h}^\dagger \hat{a}^2 + \hat{h} \hat{a}^{\dagger 2}).$$

To align with standard waveguide-QED conventions while staying exact with TKC:

| Quantity | This work | TKC (arXiv:2604.15417) | Relation |
|---|---|---|---|
| Two-photon nonlinear coupling | $g$ | $\kappa$ | $g = \kappa_{\mathrm{TKC}}$ |
| External port energy decay rate | $\kappa_{\mathrm{ex}}$ | $2\gamma$ (2-sided) | Symmetric 2-sided: $\kappa_L = \kappa_R = \kappa_{\mathrm{ex}}/2 = \gamma$ |
| Intrinsic cavity energy loss rate | $\kappa_i$ | $0$ ($\gamma_{\mathrm{cav}}=\gamma$) | $\kappa = \kappa_{\mathrm{ex}} + \kappa_i$ |
| Higgs mode energy damping rate | $\gamma_h$ | $\gamma_h$ | Amplitude decay rate is $\gamma_h/2$ |
| Two-photon cooperativity | $C = 4g^2/(\kappa\gamma_h)$ | $\kappa_{\mathrm{TKC}}^2/[\gamma(\gamma_h/2)]$ | Exact identity |
| Cavity quality factor (2H-NbSe$_2$) | $Q_{\mathrm{ex}} = \omega_{\mathrm{cav}}/\kappa_{\mathrm{ex}}$ | Quoted $Q = 120 = \omega_{\mathrm{cav}}/\gamma$ | TKC's $\gamma=0.01$ meV gives $2\gamma=0.02$ meV, so $Q_{\mathrm{ex}}=60$ |

The two-photon detuning is $\Delta_h \equiv \omega_h - 2\omega_{\mathrm{cav}}$, and we work in the frame rotating at $\omega_{\mathrm{cav}}$ unless stated otherwise. For the two-mode 2H-NbSe$_2$ model (TKC Eq. (9) & SM Sec. IV), we include the CDW amplitudon $\hat{c}$ with $\hbar\omega_h = 2.52$ meV, $\hbar\omega_c = 4.84$ meV, $g_{hc} = 0.546$ meV, $|g_h/g_c| = 0.5803$, $\gamma_h = 0.10$ meV, and $\gamma_c = 0.20$ meV.

---

## 2. Exact Two-Photon Scattering Matrix and Integral Identity

Coupling the cavity to a 1D waveguide ($\hat{b}_\omega$, rate $\kappa_{\mathrm{ex}}$), intrinsic loss bath ($\hat{c}_\omega$, rate $\kappa_i$), and Higgs damping bath ($\hat{d}_\omega$, rate $\gamma_h$) with $\hat{H}_{\mathrm{int}} = \int \frac{d\omega}{\sqrt{2\pi}} [\sqrt{\kappa_{\mathrm{ex}}}\hat{a}^\dagger\hat{b}_\omega + \sqrt{\kappa_i}\hat{a}^\dagger\hat{c}_\omega + \sqrt{\gamma_h}\hat{h}^\dagger\hat{d}_\omega + \mathrm{h.c.}]$ gives exact excitation-number-conserving scattering equations in the RWA. Define
$$D_1(\omega) = \omega - \omega_{\mathrm{cav}} + \frac{i\kappa}{2}, \qquad D_2(E) = E - 2\omega_{\mathrm{cav}} + i\kappa, \qquad D_h(E) = E - \omega_h + \frac{i\gamma_h}{2}.$$

### Single-photon scattering
Because the Higgs mode couples only to photon pairs, the $N=1$ sector is unaffected by $g$:
$$s_1(\omega) = \begin{cases} r_1(\omega) = 1 - \dfrac{i\kappa_{\mathrm{ex}}}{D_1(\omega)} = \dfrac{\omega - \omega_{\mathrm{cav}} + i(\kappa_i - \kappa_{\mathrm{ex}})/2}{\omega - \omega_{\mathrm{cav}} + i(\kappa_i + \kappa_{\mathrm{ex}})/2} & \text{(one-sided reflection)}, \\[10pt] t_1(\omega) = -\dfrac{i\kappa_{\mathrm{ex}}/2}{D_1(\omega)} & \text{(symmetric two-sided transmission)}. \end{cases}$$

### Two-photon scattering
In the $N=2$ subspace $\{|2,0\rangle, |0,1\rangle\}$ (or $\{|2,0,0\rangle, |0,1,0\rangle, |0,0,1\rangle\}$ for 2H-NbSe$_2$), eliminating the matter mode(s) yields the exact frequency-dependent effective self-Kerr interaction
$$u(E) = \frac{2g^2}{D_h(E)} \quad \text{(1-mode)}, \qquad u_{\mathrm{NbSe_2}}(E) = 2\begin{pmatrix}g_h & g_c\end{pmatrix}\begin{pmatrix}E-\omega_h+i\gamma_h/2 & -g_{hc} \\ -g_{hc} & E-\omega_c+i\gamma_c/2\end{pmatrix}^{-1}\begin{pmatrix}g_h \\ g_c\end{pmatrix} \quad \text{(2-mode)}.$$
Solving the Lippmann–Schwinger equation for a symmetric normalized input pair $\psi_{\mathrm{in}}(k_1,k_2) = f(k_1)f(k_2)$ ($\int |f(\omega)|^2 d\omega = 1$) gives the exact elastic two-photon output wavefunction:
$$\psi_{\mathrm{out}}(p_1, p_2) = s_1(p_1)s_1(p_2)f(p_1)f(p_2) + \frac{i\kappa_{\mathrm{port}}^2}{2\pi}\,\frac{c(p_1+p_2)}{D_1(p_1)D_1(p_2)}\,I(p_1+p_2),$$
where $\kappa_{\mathrm{port}} = \kappa_{\mathrm{ex}}$ for one-sided reflection and $\kappa_{\mathrm{port}} = \kappa_{\mathrm{ex}}/2$ for symmetric two-sided transmission, and
$$c(E) = -\frac{u(E)\,D_2(E)}{D_2(E) - u(E)} = -\frac{2g^2 D_2(E)}{D_2(E)D_h(E) - 2g^2}, \qquad I(E) = \int_{-\infty}^{\infty} dk\,\frac{f(k)}{D_1(k)}\frac{f(E-k)}{D_1(E-k)}.$$
In the single-mode Kerr limit ($\Delta_h \to \infty$, $g \to \infty$ with $U = -2g^2/\Delta_h$ fixed), $c(E) \to -U D_2(E)/(D_2(E)-U)$, and for $U \to \infty$, $c(E) \to D_2(E)$.

**Consistency check with TKC Eq. (7):** In two-sided transmission ($\kappa_i = 0$, $\kappa_{\mathrm{ex}} = 2\gamma$), taking the narrowband limit $\sigma \to 0$ with $k_1 = k_2 = \omega_{\mathrm{in}}$ and using the contour integral $\int \frac{dp}{2\pi D_1(p)D_1(E-p)} = \frac{-i}{D_2(E)}$ gives
$$\frac{\psi_{\mathrm{out}}(t,t)}{\psi_{\mathrm{disc}}(t,t)} = 1 + \frac{2g^2}{D_2(2\omega_{\mathrm{in}})D_h(2\omega_{\mathrm{in}}) - 2g^2} = \frac{(\gamma + i\delta_{\mathrm{cav}})(\gamma_h/2 + i\delta_h)}{g^2 + (\gamma + i\delta_{\mathrm{cav}})(\gamma_h/2 + i\delta_h)},$$
whose modulus squared reproduces TKC Eq. (7) exactly (verified numerically with $O(\sigma^2)$ convergence in Sec. 8).

### Exact 1D overlap identity (one-sided lossless cavity)
Let $f_1(\omega) = s_1(\omega)f(\omega)$, $P_1 = \int |f_1|^2 d\omega$, and $\hat{f}_1 = f_1/\sqrt{P_1}$. For a lossless one-sided cavity ($\kappa_i = 0$, $\kappa_{\mathrm{ex}} = \kappa$), the identity $r_1^*(\omega)/D_1(\omega) = 1/D_1^*(\omega)$ reduces the two-photon overlap $c_{2,\mathrm{opt}} \equiv \langle \hat{f}_1, \hat{f}_1 | \psi_{\mathrm{out}} \rangle$ to a single 1D integral with nonnegative weight:
$$c_{2,\mathrm{opt}} = 1 + \frac{i\kappa^2}{2\pi}\int_{-\infty}^{\infty} dE\,c(E)\,|I(E)|^2.$$
By Parseval's theorem, defining the linear intracavity single-photon amplitude $\dot{\alpha} = -\frac{\kappa}{2}\alpha - i\sqrt{\kappa}f(t)$ (so $\alpha(\omega) = \sqrt{\kappa}f(\omega)/D_1(\omega)$), we have $\kappa\,I(E) = \int dt\,e^{iEt}\alpha(t)^2 = \mathcal{F}[\alpha^2](E)$. On exact resonance ($\Delta_h = 0$, $\gamma_h = 0$, rotating frame $\omega_{\mathrm{cav}} = 0$):
$$c_{2,\mathrm{opt}} = 1 - \int_{-\infty}^{\infty}\frac{dE}{2\pi}\,W(E)\,|\mathcal{F}[\alpha^2](E)|^2 + i\int_{-\infty}^{\infty}\frac{dE}{2\pi}\,W_{\mathrm{im}}(E)\,|\mathcal{F}[\alpha^2](E)|^2,$$
with strictly positive real kernel and odd imaginary kernel:
$$W(E) = \frac{4g^4\kappa}{(E^2 - 2g^2)^2 + \kappa^2 E^2} > 0, \qquad W_{\mathrm{im}}(E) = \frac{2g^2 E(E^2 - 2g^2)}{(E^2 - 2g^2)^2 + \kappa^2 E^2}.$$
Hence, for any even real spectrum $f(\omega) = f(-\omega) = f^*(\omega)$, $|\mathcal{F}[\alpha^2](E)|^2$ is even, the imaginary part vanishes identically, and $\phi_{\mathrm{nl}} = \pi$ **exactly** whenever the integral exceeds $1$. The kernel area is $\int \frac{dE}{2\pi} W(E) = g^2$, and its global maximum is
$$W_{\max}(g) = \begin{cases} \kappa, & g \le \kappa/2 \quad (\text{attained at } E = 0), \\[6pt] \dfrac{4g^4}{\kappa(2g^2 - \kappa^2/4)}, & g > \kappa/2 \quad (\text{attained at } E = \pm\sqrt{2g^2 - \kappa^2/2}). \end{cases}$$

---

## 3. Photonic Qubit Encodings and Fidelity Definitions

We analyze four explicit propagating THz encodings:

1. **Dual-rail CZ (general single-mode Higgs cavity):** Each qubit is encoded as $|0_L\rangle = |1,0\rangle$, $|1_L\rangle = |0,1\rangle$. To interfere $|1_L 1_L\rangle$ inside a single-mode cavity, pass the two $|1_L\rangle$ rails through a 50:50 beam splitter (Hong–Ou–Mandel bunching into $(|2,0\rangle - |0,2\rangle)/\sqrt{2}$), reflect each arm from an identical one-sided Higgs cavity, and recombine on a second 50:50 beam splitter. Simultaneously, route each $|0_L\rangle$ rail through an identical **empty** reference cavity (same $\omega_{\mathrm{cav}}, \kappa_{\mathrm{ex}}, \kappa_i$) to match the single-photon dispersion $r_1(\omega)$ and loss $\sqrt{P_1}$. Projecting onto the output wavepacket $\hat{f}_1$ gives the trace-decreasing Kraus operator $M = \mathrm{diag}(P_1, P_1, P_1, c_{2,\mathrm{opt}})$ against target $U = \mathrm{diag}(1, 1, 1, -1)$.
2. **Time-bin CZ:** Identical map $M$ if $|L\rangle$ of qubit 1 and $|E\rangle$ of qubit 2 arrive simultaneously at the HOM beam splitter, with an empty reference cavity in the non-interacting bins.
3. **Single-Higgs-cavity polarization CZ ($A_{1g}$ mode, e.g. 1T-TaS$_2$):** An isotropic $A_{1g}$ amplitude mode couples as $g\hat{h}^\dagger(\hat{a}_H^2 + \hat{a}_V^2) + \mathrm{h.c.} = 2g\hat{h}^\dagger \hat{a}_+ \hat{a}_- + \mathrm{h.c.}$ Sending both qubits directly into one cavity would flip both $|R_1 L_2\rangle$ and $|L_1 R_2\rangle$, yielding the non-entangling gate $\mathrm{diag}(1,-1,-1,1) = Z\otimes Z$ (concurrence $0$). Instead, encode $|0_L\rangle = |R\rangle, |1_L\rangle = |L\rangle$ and use circular polarizing beam splitters (cPBS) to route $|L_1\rangle$ and $|R_2\rangle$ into the **single** $A_{1g}$ Higgs cavity while routing $|R_1\rangle$ and $|L_2\rangle$ through matched empty reference cavities (1 Higgs + 2 empty cavities). Then $|R_1 R_2\rangle, |R_1 L_2\rangle, |L_1 L_2\rangle$ each incur at most single-photon scattering ($P_1$), while $|L_1 R_2\rangle$ couples as $2g\hat{h}^\dagger \hat{a}_+ \hat{a}_-$ instead of $\sqrt{2}g\hat{h}^\dagger \hat{a}^2/\sqrt{2}$, yielding $M = \mathrm{diag}(P_1, P_1, c_{2,\mathrm{opt}}(\sqrt{2}g), P_1)$ — concurrence $1$, locally equivalent to CZ via $X_2$, with a $\sqrt{2}$ boost in $g$ ($2\times$ in $C$).
4. **Single-mode Fock nonlinear-sign (NS) gate:** On $\{|0\rangle, |1\rangle, |2\rangle\} \to \{|0\rangle, |1\rangle, -|2\rangle\}$ (in the $\hat{f}_1$ frame for single-photon modes), $M_{\mathrm{NS}} = \mathrm{diag}(1, \sqrt{P_1}, c_{2,\mathrm{opt}})$.

For $M = \mathrm{diag}(P_1, P_1, P_1, c_{2,\mathrm{opt}})$ and target $U = \mathrm{diag}(1, 1, 1, -1)$ ($d=4$), we report:
- Unconditional entanglement fidelity: $F_{\mathrm{ent,u}} = |3P_1 - c_{2,\mathrm{opt}}|^2 / 16$.
- Mode-matched success probability: $P_{\mathrm{succ}} = (3P_1^2 + |c_{2,\mathrm{opt}}|^2) / 4$.
- Mode-filtered conditional entanglement fidelity: $F_{\mathrm{ent,c}} = F_{\mathrm{ent,u}} / P_{\mathrm{succ}}$.
- Unfiltered broadband detection fidelity (spectral entanglement penalty): $F_{\mathrm{ent,broad}} = F_{\mathrm{ent,u}} / [(3P_1^2 + P_2)/4]$.
- Exact Haar-averaged conditional gate fidelity (Pedersen–Møller–Mølmer 2007): $F_{\mathrm{avg,c}} = (\mathrm{Tr}\,M^\dagger M + |\mathrm{Tr}\,U^\dagger M|^2)/(5\,\mathrm{Tr}\,M^\dagger M)$, independently verified against 50,000 Haar-random 2-qubit states (max discrepancy $4.6 \times 10^{-4}$ for $F_{\mathrm{avg,u}}$, $2.6 \times 10^{-4}$ for $F_{\mathrm{avg,c}}$).
- NS gate metrics: $F_{\mathrm{NS,u}} = |1 + \sqrt{P_1} - c_{2,\mathrm{opt}}|^2/9$, $P_{\mathrm{NS}} = (1 + P_1 + |c_{2,\mathrm{opt}}|^2)/3$, $F_{\mathrm{NS,c}} = F_{\mathrm{NS,u}}/P_{\mathrm{NS}}$.

*(Note: A passive bypass attenuator scaling $P_1 \to t_{\mathrm{att}} P_1$ with $t_{\mathrm{att}} = |c_{2,\mathrm{opt}}|/P_1$ balances $|00\rangle,|01\rangle,|10\rangle$ against $|11\rangle$ and yields $F_{\mathrm{ent,c}} = 1.000$ whenever $\phi_{\mathrm{opt}} = \pi$, at reduced success probability $P_{\mathrm{succ}} = |c_{2,\mathrm{opt}}|^2$, while strictly lowering $F_{\mathrm{ent,u}}$.)*

---

## 4. Exact Lossless Bounds and Geometry Comparison

### Theorem 1 (Sharp $U \to \infty$ Kerr and $g \le \kappa/2$ Higgs Upper Bound)
For any normalized input pulse $\|f\|_2 = 1$ scattering off a lossless one-sided cavity in either the $U \to \infty$ Kerr limit ($W(E) = \kappa$) or on resonant Higgs coupling with $g \le \kappa/2$ ($W(E) \le \kappa$):
$$1 - \operatorname{Re} c_{2,\mathrm{opt}} \le \kappa \int_{-\infty}^{\infty} |\alpha(t)|^4\,dt \le \frac{3}{2} \implies \operatorname{Re} c_{2,\mathrm{opt}} \ge -\frac{1}{2}.$$

**Proof:** Without loss of generality take $f(t)$ real (replacing $f$ by $|f|$ cannot decrease $|\alpha(t)|$ since the causal kernel $e^{-\kappa(t-s)/2}\theta(t-s)$ is positive). From $\dot{\alpha} + \frac{\kappa}{2}\alpha = f(t)$ (setting $\kappa = 1$ and dropping the global factor $-i$), integration by parts with $\alpha(\pm\infty) = 0$ gives
$$\|f\|_2^2 = \int_{-\infty}^{\infty}\left(\dot{\alpha} + \frac{1}{2}\alpha\right)^2 dt = \int_{-\infty}^{\infty}\left(\dot{\alpha}^2 + \frac{1}{4}\alpha^2\right) dt = 1.$$
By the 1D Gagliardo–Nirenberg–Sobolev inequality (Nagy 1941; Weinstein 1983), maximizing $J[\alpha] = \int \alpha^4 dt$ subject to $\int(\dot{\alpha}^2 + \frac{1}{4}\alpha^2)dt = 1$ gives the Euler–Lagrange equation $-\ddot{\alpha} + \frac{1}{4}\alpha = \lambda\alpha^3$, whose unique (up to translation and sign) decaying positive ground-state solution is $\alpha(t) = \frac{\sqrt{3}}{2}\operatorname{sech}(t/2)$. Checking: $\int \alpha^2 dt = 3$, $\int \dot{\alpha}^2 dt = 1/4$, $\int(\dot{\alpha}^2+\frac{1}{4}\alpha^2)dt = 1$, and $J[\alpha] = \frac{9}{16}\cdot\frac{8}{3} = \frac{3}{2}$. Restoring $\kappa$ yields the unique optimal pulse
$$f_{\mathrm{opt}}(t) = \frac{\sqrt{3\kappa}\,e^{\kappa t/2}}{(1 + e^{\kappa t})^2}, \qquad \alpha_{\mathrm{opt}}(t) = -i\frac{\sqrt{3}}{2}\operatorname{sech}\!\left(\frac{\kappa t}{2}\right), \qquad \max_t |\alpha_{\mathrm{opt}}|^2 = \frac{3}{4}.$$
Direct substitution yields the exact bounds $F_{\mathrm{ent,u}} \le 49/64 = 0.765625$, $F_{\mathrm{ent,c}} \le 49/52 = 0.942308$ ($P_{\mathrm{succ}} = 13/16 = 0.8125$), $F_{\mathrm{NS,u}} \le 25/36 = 0.694444$, and $F_{\mathrm{NS,c}} \le 25/27 = 0.925926$. Numerical trapezoidal evaluation matches $J = 1.5000077$ at $\Delta t = 0.0125$ with $O(\Delta t^2)$ convergence (Sec. 8), and S-matrix evaluation gives $c_{2,\mathrm{opt}} = -0.50000000000006$ (Table 1). *(Scope note: this bound does not apply to finite-$U$ Kerr where $\operatorname{Im} c_2 \ne 0$, e.g., $U = 2\kappa$ with gradient-optimized pulse in `solve_smatrix.py` gives $c_2 = -0.5960 - 0.3758i$, $F_{\mathrm{ent,u}} = 0.8170$, $F_{\mathrm{ent,c}} = 0.9347$, $P_{\mathrm{succ}} = 0.8741$, nor to resonant Higgs with $g > \kappa/2$ where $W_{\max}(g) > \kappa$.)*

### Theorem 2 (Two-Sided Transmission Narrowband No-Go & Broadband Tunneling Regime)
In symmetric two-sided transmission ($\kappa_L = \kappa_R = \kappa/2, \kappa_i = 0$), $\kappa_{\mathrm{port}} = \kappa/2$, so for narrowband pulses ($\sigma \ll \kappa$, where $t_1(\omega) \approx -1$ and $P_1 \to 1$), the connected integral carries an exact factor $1/4$ relative to one-sided reflection:
$$c_{2,\mathrm{opt}}^{(T)} \ge 1 - \frac{3}{8} = \frac{5}{8} = 0.625 \quad (U\to\infty\text{ Kerr, or }\Delta_h=0\text{ with }g\le\kappa/2).$$
For $\Delta_h = 0$ and arbitrary $g$, using the numerical optimum $J_{\max} \approx 1.7974$ at $g/\kappa = 1.05$ gives $c_{2,\mathrm{opt}}^{(T)} \ge 1 - 1.7974/4 = 0.551$. For broadband pulses at $g/\kappa = 5, \Delta_h = 0$ (`transmission_broadband_checks` in `data_smatrix_results.json`), plain Gaussians yield $\operatorname{Re}(c_2/P_1) = +0.758, +0.268, +0.143, +0.051$ at $\sigma/\kappa = 0.12, 1.0, 2.0, 5.0$ ($P_1 = 0.950, 0.438, 0.259, 0.116$), and the maximum unconditional fidelity stays bounded by $F_{\mathrm{ent,u}} \le 0.284$ (Gaussian $\sigma=0.12\kappa$: $0.2836$; 8-mode HG BFGS: $0.2840$). Conversely, **far-detuned bimodal pulses** that straddle the two-photon polariton resonance while sitting on the cavity wings ($P_1 \ll 1$) *can* produce a negative ratio $\operatorname{Re}(c_{2,\mathrm{opt}}^{(T)}/P_1) < 0$ (a $\pi$-phase shift via polariton tunneling): our 10-mode HG BFGS check gives $\operatorname{Re}(c_2/P_1) = -0.0718$ ($P_1 = 0.0599, F_{\mathrm{ent,u}} = 0.00211, F_{\mathrm{ent,c}} = 0.7850$), and symmetric bimodal Gaussians at $\omega = \pm 3.5355\kappa, \sigma = 1.5\kappa$ give $-0.0649$ ($P_1 = 0.0664$); independent verification confirmed a detuned pulse reaching $-0.3367$ at $P_1 = 0.0434, F_{\mathrm{ent,u}} = 0.00131, F_{\mathrm{ent,c}} = 0.8940$. Thus symmetric two-sided transmission precludes a useful deterministic/unconditional $\pi$ phase gate, allowing a $\pi$ phase only under extreme post-selection ($P_1 \ll 1, F_{\mathrm{ent,u}} \sim 10^{-3}$).

### Table 1: Lossless Single-Cavity Benchmarks ($\kappa_{\mathrm{ex}} = 1, \kappa_i = \gamma_h = 0, \Delta_h = 0$ unless noted)

| Case | $P_1$ | $P_2$ | $c_{2,\mathrm{opt}}$ | $F_{\mathrm{ent,u}}$ | $F_{\mathrm{ent,c}}$ | $F_{\mathrm{avg,c}}$ | $P_{\mathrm{succ}}$ | $F_{\mathrm{NS,u}}$ | $F_{\mathrm{NS,c}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Kerr $U\to\infty$, exact $f_{\mathrm{opt}}$ | 1.0000 | 1.0000 | $-0.5000$ | 0.7656 | 0.9423 | 0.9538 | 0.8125 | 0.6944 | 0.9259 |
| Kerr $U\to\infty$, Gauss ($\sigma=0.35$) | 1.0000 | 1.0000 | $-0.4643$ | 0.7501 | 0.9331 | 0.9465 | 0.8039 | 0.6748 | 0.9137 |
| Kerr $U=2$, Gauss ($\sigma=0.40$) | 1.0000 | 1.0000 | $-0.2760 - 0.5756i$ | 0.6915 | 0.8117 | 0.8493 | 0.8519 | 0.6124 | 0.7631 |
| Higgs $g=0.5$, Gauss ($\sigma=0.25$) | 1.0000 | 0.9999 | $-0.2993$ | 0.6804 | 0.8808 | 0.9047 | 0.7724 | 0.5874 | 0.8434 |
| Higgs $g=1.0$, Gauss ($\sigma=0.43$) | 1.0000 | 0.9999 | $-0.7160$ | 0.8631 | 0.9828 | 0.9862 | 0.8782 | 0.8196 | 0.9786 |
| Higgs $g=1.05$, Kerr $f_{\mathrm{opt}}$ | 1.0000 | 0.9999 | $-0.7458$ | 0.8770 | 0.9864 | 0.9891 | 0.8891 | 0.8377 | 0.9832 |
| **Higgs $g=1.05$, optimal $f$** | **1.0000** | **1.0000** | **$-0.7974$** | **0.9013** | **0.9915** | **0.9932** | **0.9090** | **0.8695** | **0.9896** |
| Higgs $g=1.0$, Gauss, **same-cav uncomp.** (no $Z$, target $f$) | 1.0000 | 0.9999 | $c_{1r}=-0.4035$ | **0.0538** | — | — | — | — | — |
| Higgs $g=1.0$, Gauss, **bare bypass** (no $Z$ / with $Z$) | 1.0000 | 0.9999 | $c_{2r}=-0.4394$ | **0.0250 / 0.3154** | — | — | — | — | — |
| Higgs $g=1.0$, rising Lorentz. ($\sigma=0.5$) | 1.0000 | 0.9999 | $-0.3011$ | 0.6811 | 0.8815 | 0.9052 | 0.7727 | 0.5884 | 0.8443 |
| Higgs $g=2.0$, Gauss ($\sigma=0.40$) | 1.0000 | 0.9999 | $-0.5329$ | 0.7801 | 0.9502 | 0.9601 | 0.8210 | 0.7129 | 0.9363 |
| **2-sided trans.** $g=1.0$, Gauss ($\sigma=0.10$) | 0.9640 | 0.6482 | $+0.7649$ | 0.2828 | 0.3354 | 0.4683 | 0.8433 | 0.1646 | 0.1937 |
| **2-sided trans.** $g=2.0$, Gauss ($\sigma=0.10$) | 0.9640 | 0.6455 | $+0.7640$ | 0.2831 | 0.3358 | 0.4686 | 0.8430 | 0.1648 | 0.1940 |

*Note:* The optimal Higgs pulse at $g/\kappa = 1.05$ (found via exact-gradient L-BFGS-B; converged to 9 digits in Sec. 8) is a real, temporally asymmetric pulse with peak intracavity occupation $\max_t|\alpha|^2 = 0.8112$, $\kappa\int|\alpha|^2 dt = 2.7071$, and time-shift-aligned overlap $|\langle f_{\mathrm{opt}}|g_{0.43}\rangle| = 0.9832$ ($|\langle f_{\mathrm{opt}}|g_{0.43}\rangle|^2 = 0.9667$) with a plain Gaussian of $\sigma = 0.43\kappa$. Constraining $f(\omega)$ to be even real reduces the optimum from $-0.7974$ to $-0.7276$ ($F_{\mathrm{ent,u}} = 0.8685$, $F_{\mathrm{ent,c}} = 0.9842$).

### Optimal lossless pulse sweep across $g/\kappa$ ($\Delta_h = 0$)

| $g/\kappa$ | 0.25 | 0.50 | 0.75 | 0.90 | 1.00 | **1.05** | 1.10 | 1.20 | 1.50 | 2.00 | 3.00 | 5.00 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $c_{2,\mathrm{opt}}$ | $+0.399$ | $-0.323$ | $-0.690$ | $-0.774$ | $-0.795$ | **$-0.797$** | $-0.796$ | $-0.784$ | $-0.712$ | $-0.602$ | $-0.536$ | $-0.512$ |
| $F_{\mathrm{ent,u}}$ | 0.4227 | 0.6903 | 0.8509 | 0.8904 | 0.9000 | **0.9013** | 0.9006 | 0.8949 | 0.8613 | 0.8107 | 0.7816 | 0.7710 |
| $F_{\mathrm{ent,c}}$ | 0.5352 | 0.8894 | 0.9792 | 0.9894 | 0.9913 | **0.9915** | 0.9914 | 0.9903 | 0.9823 | 0.9646 | 0.9509 | 0.9453 |
| $P_{\mathrm{succ}}$ | 0.7899 | 0.7762 | 0.8689 | 0.8999 | 0.9079 | **0.9090** | 0.9084 | 0.9037 | 0.8768 | 0.8405 | 0.8219 | 0.8156 |

As $g/\kappa \to \infty$ at $\Delta_h = 0$, the two-photon polariton branches move out to $\pm\sqrt{2}g \gg \kappa$, reverting smoothly to the $U \to \infty$ Kerr blockade limit ($c_{2,\mathrm{opt}} \to -0.500$, $F_{\mathrm{ent,u}} \to 0.7656$, $F_{\mathrm{ent,c}} \to 0.9423$).

---

## 5. Effects of Higgs Damping, Cavity Loss, Cascading, and Dynamic Coupling

### Cooperativity sweep ($\kappa_{\mathrm{ex}} = 1, \kappa_i = 0, \Delta_h = 0$, Gaussian $\sigma$ optimized over $[0.15, 0.55]$)

| $\gamma_h/\kappa$ | $g/\kappa$ | $C = 4g^2/(\kappa\gamma_h)$ | $P_2$ | $c_{2,\mathrm{opt}}$ | $F_{\mathrm{ent,u}}$ | $F_{\mathrm{ent,c}}$ | $F_{\mathrm{ent,broad}}$ | $P_{\mathrm{succ}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.05 | 1.0 | 80 | 0.9458 | $-0.6904$ | 0.8512 | 0.9793 | 0.8629 | 0.8691 |
| 0.20 | 1.0 | 20 | 0.8044 | $-0.6178$ | 0.8180 | 0.9676 | 0.8601 | 0.8454 |
| 0.50 | 1.0 | 8.0 | 0.5913 | $-0.4902$ | 0.7613 | 0.9398 | 0.8480 | 0.8101 |
| 1.00 | 1.0 | 4.0 | 0.3711 | $-0.3174$ | 0.6878 | 0.8873 | 0.8162 | 0.7752 |
| 2.00 | 1.0 | 2.0 | 0.1837 | $-0.0702$ | 0.5891 | 0.7842 | 0.7402 | 0.7512 |
| 0.50 | 2.0 | 32 | 0.8874 | $-0.4862$ | 0.7596 | 0.9388 | 0.7816 | 0.8091 |
| 2.00 | 2.0 | 8.0 | 0.6301 | $-0.3705$ | 0.7100 | 0.9053 | 0.7824 | 0.7843 |
| 5.00 | 5.0 | 20 | 0.8439 | $-0.4135$ | 0.7283 | 0.9186 | 0.7578 | 0.7927 |

**Key Zeno-blockade regime:** Even when the Higgs mode is badly overdamped ($\gamma_h \gg g$), choosing $\kappa_{\mathrm{ex}} \ll 4g^2/\gamma_h$ achieves $C \gg 1$. The two-photon state $|2,0\rangle$ acquires a huge Zeno linewidth $\Gamma_2 = 4g^2/\gamma_h \gg \kappa_{\mathrm{ex}}$ and reflects off the input mirror before entering the Higgs mode ($P_2 \to 1 - O(1/C)$), recovering the $U\to\infty$ Kerr limit ($c_2 \to -0.50, F_{\mathrm{ent,u}} \to 0.766, F_{\mathrm{ent,c}} \to 0.942$) — provided intrinsic cavity loss satisfies $\kappa_i \ll \kappa_{\mathrm{ex}} \ll 4g^2/\gamma_h$.

### Intrinsic cavity loss ($\kappa_i/\kappa_{\mathrm{ex}}$ at $g/\kappa_{\mathrm{ex}} = 1.05, \sigma = 0.43\kappa, \Delta_h = 0$)

| $\gamma_h/\kappa_{\mathrm{ex}}$ | $\kappa_i/\kappa_{\mathrm{ex}}$ | $\eta_{\mathrm{esc}}$ | $P_1$ | $P_2$ | $c_{2,\mathrm{opt}}$ | $F_{\mathrm{ent,u}}$ | $F_{\mathrm{ent,c}}$ | $P_{\mathrm{succ}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.1 | 0.000 | 1.0000 | 1.0000 | 0.9049 | $-0.6646$ | 0.8393 | 0.9755 | 0.8604 |
| 0.1 | 0.010 | 0.9901 | 0.9725 | 0.8847 | $-0.6573$ | 0.7987 | 0.9772 | 0.8173 |
| 0.1 | 0.030 | 0.9709 | 0.9206 | 0.8460 | $-0.6419$ | 0.7241 | 0.9803 | 0.7387 |
| 0.1 | 0.100 | 0.9091 | 0.7680 | 0.7241 | $-0.5807$ | 0.5201 | 0.9875 | 0.5267 |
| 0.1 | 0.300 | 0.7692 | 0.5017 | 0.4692 | $-0.3730$ | 0.2205 | 0.9861 | 0.2236 |
| 0.1 | 1.000 | 0.5000 | 0.2983 | 0.1525 | $+0.1619$ | 0.0336 | 0.4581 | 0.0733 |

At critical coupling ($\kappa_i = \kappa_{\mathrm{ex}}$), single-photon reflection collapses ($r_1(\omega_{\mathrm{cav}}) = 0$) and the gate completely fails. Strong overcoupling ($\kappa_{\mathrm{ex}}/\kappa_i \ge 10$) is essential for $F_{\mathrm{ent,u}} > 0.5$. Notice that slight under-efficiency ($\kappa_i/\kappa_{\mathrm{ex}} = 0.1$) actually raises $F_{\mathrm{ent,c}}$ from $0.9755$ to $0.9875$ by naturally balancing $P_1 \approx |c_{2,\mathrm{opt}}|$ at the expense of $P_{\mathrm{succ}} = 0.527$ (the exact Pareto frontier is saved in `data_smatrix_results.json`).

### Cascaded $N$ identical one-sided cavities (lossless, co-propagating)
On resonance ($g/\kappa = 1.0, \Delta_h = 0, \sigma = 0.4\kappa$): $N=1$ gives $c_2 = -0.7078$ ($F_{\mathrm{ent,u}} = 0.8592$), $N=2$ undoes the flip to $+0.5156$ ($0.3858$), $N=3$ gives $-0.2577$ ($0.6633$), and $N=4,6,8$ decohere to $c_2 \in [0.029, 0.098]$ ($F_{\mathrm{ent,u}} \le 0.552$). In the weak detuned regime ($\sigma = 0.2\kappa$, $U = 2g^2/\Delta_h = 1/N$): $N=2$ gives $c_2 = +0.222 + 0.661i$ ($F_{\mathrm{ent,u}} = 0.510$), $N=4$ gives $+0.221 + 0.672i$ ($0.511$), and $N=8$ gives $+0.300 + 0.676i$ ($0.484$). Simply cascading co-propagating Higgs cavities does not overcome spectral entanglement.

### Dynamically coupled cavity (Heuck–Jacobs–Englund architecture)
Assuming lossless capture and release of the wavepacket with hold time $T$ inside a closed cavity ($\kappa_{\mathrm{ex}} \to 0$):
- **Resonant Rabi $\pi$-gate** ($\Delta_h = 0$): A full two-photon Rabi cycle $T_{\mathrm{Rabi}} = \pi/(\sqrt{2}g)$ maps $|2,0\rangle \to -\exp[-(\kappa_i + \gamma_h/4)T_{\mathrm{Rabi}}]|2,0\rangle$ while $|1,0\rangle \to \exp(-\kappa_i T_{\mathrm{Rabi}}/2)|1,0\rangle$ (zero spectral entanglement).
- **Optimal dispersive dynamic gate** ($\Delta_h \gg g$): Hold time $T = \pi\Delta_h/(2g^2)$ incurs two-photon amplitude decay exponent $\epsilon_2 = \pi[\kappa_i\Delta_h/(2g^2) + \gamma_h/(2\Delta_h)]$, minimized at $\Delta_h^{\mathrm{opt}} = g\sqrt{\gamma_h/\kappa_i}$ to give the fundamental internal-cooperativity scaling:
$$\epsilon_2^{\min} = \frac{\pi\sqrt{\kappa_i\gamma_h}}{g} = \frac{2\pi}{\sqrt{C_{\mathrm{int}}}}, \qquad C_{\mathrm{int}} \equiv \frac{4g^2}{\kappa_i\gamma_h}.$$
(Exact $2\times 2$ matrix exponentials including finite $\Delta_h/g$ are reported in Table 3 below.)

---

## 6. Realistic Quantum Materials: 2H-NbSe$_2$, 1T-TaS$_2$, Thermal Noise, and $Q$–$V_{\mathrm{EM}}$ Bottleneck

### Exact two-mode 2H-NbSe$_2$ Higgs+CDW results
Diagonalizing TKC's $W$ matrix yields $\hbar\omega_- = 2.3979$ meV ($95.24\%$ Higgs, $4.76\%$ CDW, $\gamma_- = 0.1048$ meV) and $\hbar\omega_+ = 4.9621$ meV, matching TKC Fig. 3(a) (2.40, 4.96 meV). Because $|-\rangle = -0.9759|h\rangle + 0.2182|c\rangle$ and $|g_c/g_h| = 1/0.5803 = 1.723$, the **coherent** coupling $g_- = g_h\langle h|-\rangle + g_c\langle c|-\rangle$ depends on the relative sign of $g_h g_c g_{hc}$ (left undetermined by TKC's incoherent THG-square fit): $g_- = -0.5999\,g_h$ ($g_h g_c g_{hc} > 0$, destructive) vs $-1.3519\,g_h$ ($g_h g_c g_{hc} < 0$, constructive — a $5.08\times$ boost in $C$).

#### Table 2: 2H-NbSe$_2$ Passive One-Sided Reflection (and TKC Two-Sided Transmission Baseline)

At TKC baseline $Q_{\mathrm{ex}} = 60$ ($\kappa_{\mathrm{ex}} = 0.02$ meV, $\kappa_i = 0$, $\sigma = 0.4\kappa_{\mathrm{ex}}$ for reflection, $0.1\kappa_{\mathrm{ex}}$ for transmission):

| $g_h/\omega_-$ | Sign($g_h g_c g_{hc}$) | $|g_-|$ (meV) | $C_{\mathrm{eff}}$ | Refl. $P_2$ | Refl. $c_{2,\mathrm{opt}}$ | Refl. $F_{\mathrm{ent,u}}$ | Refl. $F_{\mathrm{ent,c}}$ | Refl. $P_{\mathrm{succ}}$ | Trans. $c_{2,\mathrm{opt}}$ | Trans. $F_{\mathrm{ent,u}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.01 | $+1$ | 0.0144 | 0.40 | 0.359 | $+0.565+0.073i$ | 0.371 | 0.446 | 0.831 | $+0.908$ | 0.246 |
| 0.01 | $-1$ | 0.0324 | 2.01 | 0.217 | $-0.044+0.004i$ | 0.579 | 0.772 | 0.750 | $+0.832$ | 0.265 |
| 0.02 | $+1$ | 0.0288 | 1.58 | 0.189 | $+0.026+0.076i$ | 0.553 | 0.736 | 0.752 | $+0.841$ | 0.263 |
| 0.02 | $-1$ | 0.0648 | 8.03 | 0.649 | $-0.340+0.001i$ | 0.697 | 0.895 | 0.779 | $+0.787$ | 0.277 |
| 0.05 | $+1$ | 0.0719 | 9.88 | 0.717 | $-0.365+0.016i$ | 0.708 | 0.903 | 0.783 | $+0.782$ | 0.278 |
| 0.05 | $-1$ | 0.1621 | 50.2 | 0.932 | $-0.436+0.000i$ | 0.738 | 0.925 | 0.798 | $+0.768$ | 0.282 |
| 0.10 | $+1$ | 0.1439 | 39.5 | 0.919 | $-0.432+0.004i$ | 0.736 | 0.924 | 0.797 | $+0.769$ | 0.282 |
| 0.10 | $-1$ | 0.3242 | 200.6 | 0.982 | $-0.450+0.000i$ | 0.744 | 0.929 | 0.801 | $+0.765$ | 0.283 |

With realistic intrinsic cavity loss $Q_i$ (destructive sign $+1$, $Q_{\mathrm{ex}}$ and $\sigma$ optimized):

| $g_h/\omega_-$ | $Q_i$ | Opt. $Q_{\mathrm{ex}}$ | $C_{\mathrm{eff}}$ | $P_1$ | $P_2$ | $c_{2,\mathrm{opt}}$ | $F_{\mathrm{ent,u}}$ | $F_{\mathrm{ent,c}}$ | $P_{\mathrm{succ}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.02 | 120 | 10 | 0.2 | 0.822 | 0.481 | $+0.674+0.049i$ | 0.201 | 0.324 | 0.621 |
| 0.02 | 1000 | 60 | 1.5 | 0.846 | 0.162 | $+0.009+0.066i$ | 0.399 | 0.743 | 0.537 |
| 0.02 | $10^4$ | 120 | 3.1 | 0.966 | 0.372 | $-0.172+0.051i$ | 0.589 | 0.832 | 0.708 |
| 0.05 | 120 | 10 | 1.5 | 0.795 | 0.182 | $+0.029+0.082i$ | 0.347 | 0.730 | 0.475 |
| 0.05 | 1000 | 30 | 4.8 | 0.918 | 0.478 | $-0.293+0.018i$ | 0.581 | 0.888 | 0.654 |
| 0.05 | $10^4$ | 60 | 9.8 | 0.983 | 0.709 | $-0.362+0.016i$ | 0.685 | 0.905 | 0.757 |
| 0.10 | 120 | 10 | 6.1 | 0.795 | 0.470 | $-0.346-0.045i$ | 0.466 | 0.924 | 0.504 |
| 0.10 | 1000 | 10 | 6.5 | 0.972 | 0.546 | $-0.378-0.040i$ | 0.678 | 0.911 | 0.744 |
| 0.10 | $10^4$ | 30 | 19.7 | 0.991 | 0.838 | $-0.417+0.004i$ | 0.719 | 0.921 | 0.780 |

#### Table 3: Dynamic-Cavity Gate Benchmarks (Ideal Capture/Release, Exact $2\times 2$ Evolution)

| Platform ($g$ = bare single-mode, except 1T-TaS$_2$ $A_{1g}$ has $\sqrt{2}g$) | $C_{\mathrm{int}}$ | Rabi $T$ (ps) | Rabi $F_{\mathrm{ent,u}}$ | Rabi $F_{\mathrm{ent,c}}$ | Disp. $|\Delta_h|/g$ | Disp. $T$ (ps) | Disp. $F_{\mathrm{ent,u}}$ | Disp. $F_{\mathrm{ent,c}}$ | Disp. $P_{\mathrm{succ}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2H-NbSe$_2$, $g=0.02\omega_-$, $Q_i=10^3$ | 76.7 | 30.5 | 0.614 | 0.886 | 9.1 | 196.9 | 0.419 | 0.9799 | 0.427 |
| 2H-NbSe$_2$, $g=0.02\omega_-$, $Q_i=10^4$ | 767.3 | 30.5 | 0.679 | 0.886 | 28.9 | 622.6 | 0.754 | 0.9977 | 0.756 |
| 2H-NbSe$_2$, $g=0.05\omega_-$, $Q_i=10^3$ | 479.6 | 12.2 | 0.787 | 0.970 | 9.1 | 78.8 | 0.698 | 0.9949 | 0.701 |
| 2H-NbSe$_2$, $g=0.05\omega_-$, $Q_i=10^4$ | 4795.6 | 12.2 | 0.820 | 0.970 | 28.9 | 249.0 | **0.892** | **0.9996** | **0.893** |
| 2H-NbSe$_2$, $g=0.10\omega_-$, $Q_i=10^3$ | 1918.2 | 6.1 | 0.880 | 0.991 | 9.1 | 39.4 | 0.830 | 0.9977 | 0.832 |
| 2H-NbSe$_2$, $g=0.10\omega_-$, $Q_i=10^4$ | 19182.4 | 6.1 | 0.897 | 0.991 | 28.9 | 124.5 | **0.944** | **0.9999** | **0.944** |
| 1T-TaS$_2$ ($A_{1g}$ pol.), $g=0.10\omega_-$, $Q_i=10^4$ | 40000.0 | 1.0 | 0.927 | 0.996 | 28.3 | 20.7 | **0.960** | **0.9999** | **0.960** |

*(Table 3 caveats: Under $\Delta_h = \omega_h - 2\omega_{\mathrm{cav}}$, the physically accessible dispersive regime requires **blue detuning** $\Delta_h \approx -28.9g$ [so $2\omega_{\mathrm{cav}} = \omega_- + |\Delta_h| \approx 5.9$–$9.3$ meV for $g/\omega_- = 0.05$–$0.10$, $Q_i = 10^4$; red detuning $\Delta_h = +28.9g$ would give negative $2\omega_{\mathrm{cav}}$]. This pushes $2\omega_{\mathrm{cav}}$ both above the $2\Delta = 2.52$ meV pair-breaking continuum and across/above the $4.84$ meV CDW mode, breaking the single-mode model and introducing quasiparticle damping not modeled here. For 1T-TaS$_2$, $\hbar\omega_h = 10.0$ meV is taken from TKC Table I ($\hbar\omega_{\mathrm{mode}}/2 = 5.0$ meV), and $\gamma_h = 0.40$ meV is assumed using the same relative damping $\gamma_h/\omega_h = 0.04$ as 2H-NbSe$_2$.)*

### Order-of-magnitude GL coupling estimate & $Q$–$V_{\mathrm{EM}}$ bottleneck
Evaluating TKC Eq. (2) verbatim ($F = -\alpha|\Delta|^2 + \beta|\Delta|^4 + K|(i\nabla + 2eA/\hbar)\Delta|^2$, so $\Delta_0 = \sqrt{\alpha/2\beta}$, $\alpha = 2\beta\Delta_0^2$, and $\hbar\omega_h = \sqrt{2\alpha/P}$; note that the alternative textbook convention $+\frac{\beta}{2}|\Delta|^4$ with $\alpha = \beta\Delta_0^2$ shifts $g$ by $\sqrt{2}$, e.g. $0.122 \to 0.172$ meV at $10^{-4}\lambda^3$) for 2H-NbSe$_2$ ($\lambda_{\mathrm{cav}} = 1.033$ mm at $0.290$ THz, $T_c = 7.2$ K, $\Delta_0 = 1.26$ meV, $a=0.344$ nm, $c=1.255$ nm, $v_F = 1.5\times 10^5$ m/s, $N(0) = 2\,\mathrm{eV}^{-1}\mathrm{spin}^{-1}\mathrm{Nb}^{-1}$, yielding clean $\lambda_L = 110$ nm; scaled via $K \propto \lambda_L^{-2}$ to a representative $\lambda_L = 220$ nm, with $g \propto V_{\mathrm{mat}} K A_{\mathrm{zpf}}^2 \Delta_{\mathrm{zpf}} \propto \lambda_L^{-2} N(0)^{-1/2}\sqrt{\eta_{\mathrm{fill}}/V_{\mathrm{EM}}}$):
- Diffraction-limited $(\lambda/2)^3$, 100 nm flake: $g \approx 4.8\times 10^{-5}$ meV ($g/\omega_- \approx 2.0\times 10^{-5}$).
- Tamm cavity $(0.1\lambda)^3$, 100 nm flake: $g \approx 1.2\times 10^{-3}$ meV ($g/\omega_- \approx 5.0\times 10^{-4}$).
- Subwavelength SRR $10^{-4}\lambda^3$, full fill ($\eta_{\mathrm{fill}}=1$): $g \approx 0.122$ meV ($g/\omega_- \approx 0.051$).
- Nano-SRR $10^{-6}\lambda^3$, $\eta_{\mathrm{fill}}=0.05$: $g \approx 0.272$ meV ($g/\omega_- \approx 0.113$).

*(In the clean limit $\lambda_L = 110$ nm these values increase by $4\times$.)* Reaching $g/\omega_- \sim 0.05$–$0.10$ thus demands $V_{\mathrm{EM}} \sim 10^{-6}$–$10^{-4}\lambda^3$, whereas achieving $Q_i \ge 10^3$ simultaneously in a THz resonator is the central hardware obstacle (standard metallic SRRs give $Q \sim 5$–$50$).

### Thermal THz photon occupation $n_{\mathrm{th}}(T) = (e^{\hbar\omega_{\mathrm{cav}}/k_B T} - 1)^{-1}$
The 4-cavity initial thermal-vacuum survival probability is $(1 + n_{\mathrm{th}})^{-4}$ (e.g. $1 - (1+n_{\mathrm{th}})^{-4} = 13.76\%$ at 4.2 K for 2H-NbSe$_2$, vs the Poisson approximation $1 - e^{-4n_{\mathrm{th}}} = 14.00\%$). Our single-cavity thermal Lindblad master equation check in `verify_independent.py` verifies thermal-bath equilibrium ($\langle \hat{a}^\dagger\hat{a}\rangle_{\mathrm{final}} = n_{\mathrm{th}}$ to $<0.3\%$ at $n_{\mathrm{th}} \le 0.1$) rather than full two-qubit gate fidelity:

| Material (from TKC Table I) | $f_{\mathrm{cav}}$ (THz) | $T_c$ (K) | 1.0 K | 2.0 K | 4.2 K | 10 K | 77 K |
|---|---:|---:|---:|---:|---:|---:|---:|
| 2H-TaS$_2$ ($E_{2g}$, 6 GPa) | 0.15 | 6.4 | $7.5\times 10^{-4}$ | $2.8\times 10^{-2}$ | $0.220$ | $0.949$ | $10.2$ |
| o-TaS$_3$ (1D CDW, $A_1$) | 0.27 | 220 | $2.9\times 10^{-6}$ | $1.7\times 10^{-3}$ | $5.0\times 10^{-2}$ | $0.387$ | $5.55$ |
| **2H-NbSe$_2$ ($E_{2g}$)** | **0.29** | **7.2** | **$9.0\times 10^{-7}$** | **$9.5\times 10^{-4}$** | **$3.8\times 10^{-2}$** | $0.331$ | $5.04$ |
| **1T-TaS$_2$ (CDW, $A_{1g}$)** | **1.21** | **200** | $6.3\times 10^{-26}$ | $2.5\times 10^{-13}$ | **$1.0\times 10^{-6}$** | $3.0\times 10^{-3}$ | $0.889$ |
| 1T-TaS$_2$ ($A_{1g}$ upper) | 1.72 | 200 | $1.7\times 10^{-36}$ | $1.3\times 10^{-18}$ | $3.0\times 10^{-9}$ | $2.6\times 10^{-4}$ | $0.522$ |

2H-NbSe$_2$ suffers a $13.76\%$ 4-cavity thermal-vacuum error $1-(1+n_{\mathrm{th}})^{-4}$ at 4.2 K ($14.00\%$ Poisson approximation $1-e^{-4n_{\mathrm{th}}}$), requiring $T \le 2.0$ K ($<0.4\%$ error) or $T \le 1.0$ K ($<4\times 10^{-6}$). High-frequency CDWs such as 1T-TaS$_2$ avoid dilution refrigeration entirely at 4.2 K.

---

## 7. Full Ultrastrong-Coupling (USC) Verification

Using exact diagonalization of $\hat{H}_{\mathrm{USC}}$ and the Ciuti–Carusotto positive-frequency dressed jump operators $\hat{X}^- = \sum_{E_m < E_n} \langle m|(\hat{a}+\hat{a}^\dagger)|n\rangle |m\rangle\langle n|$ (so $\hat{X}^-|0_{\mathrm{USC}}\rangle = 0$ identically, forbidding unphysical ground-state radiation), we evolve 1- and 2-photon Gaussian wavepackets via the cascaded Kiilerich–Mølmer ODE ($\omega_h = 1$, $\gamma_h = \kappa_i = 0$, $\kappa_{\mathrm{ex}} = g$, $\sigma = 0.4\kappa_{\mathrm{ex}}$, $N_{\mathrm{cav}}=12, N_h=6, M_{\mathrm{sys}}=28$):

| $g/\omega_h$ | $n_0 = \langle \hat{a}^\dagger\hat{a}\rangle_0$ | $\frac{E_++E_-}{2}-2\omega_{10}$ | $\omega_{\mathrm{cav}}^{\mathrm{ret}}$ | RWA $F_{\mathrm{ent,c}}$ | USC bare $F_{\mathrm{ent,c}}$ | USC retuned $c_{2,\mathrm{opt}}$ | USC retuned $F_{\mathrm{ent,c}}$ | USC ($2g_4$) ret. $F_{\mathrm{ent,c}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.01 | $1.00\times 10^{-4}$ | $-0.00010$ | 0.49990 | 0.98171 | 0.98168 | $-0.7079+0.0086i$ | 0.98170 | 0.97920 |
| 0.02 | $3.99\times 10^{-4}$ | $-0.00040$ | 0.49960 | 0.98171 | 0.98160 | $-0.7081+0.0173i$ | 0.98169 | 0.97279 |
| 0.05 | $2.47\times 10^{-3}$ | $-0.00262$ | 0.49739 | 0.98171 | 0.98089 | $-0.7094+0.0460i$ | 0.98148 | 0.95102 |
| 0.10 | $9.61\times 10^{-3}$ | $-0.01172$ | 0.48848 | 0.98171 | 0.97636 | $-0.7085+0.1098i$ | 0.97930 | 0.93632 |

In the high-$Q$ USC test ($g/\omega_h = 0.10$, $\kappa_{\mathrm{ex}}/\omega_h = 0.02$, $\sigma = 0.008$), both bare and retuned cases give $c_{2,\mathrm{opt}} = -0.455 \pm 0.015i$, $F_{\mathrm{ent,u}} = 0.7463$, $F_{\mathrm{ent,c}} = 0.9306$, $P_1 = 0.999999$, and inelastic excited-state population $p_{2,\mathrm{exc}} < 10^{-24}$. The stimulated-emission $IOO$ pathway that dominates TKC Fig. 2(c)–(d) requires $E_0 + \omega_{\mathrm{in}} > E_1$ and is therefore kinematically suppressed on cavity resonance $\omega_{\mathrm{in}} = \omega_{10}$.

---

## 8. Independent Cross-Checks and Convergence Tables

### 8.1 Exact 7-state Kiilerich–Mølmer (KM) ODE vs S-matrix formula (zero Fourier grids)
Method 2 evolves the 7-state cascaded non-Hermitian Schrödinger equation in basis $(n_u, n_a, n_h, n_v)$ with $n_u + n_a + 2n_h + n_v = 2$, eliminating all frequency-grid and convolution steps:

| Case ($g, \kappa_{\mathrm{ex}}, \kappa_i, \gamma_h, \Delta_h, \sigma$, pulse) | $c_{2,\mathrm{opt}}$ (S-matrix) | $c_{2,\mathrm{opt}}$ (KM 7-state) | $|c_{2,\mathrm{KM}} - c_{2,S_2}|$ |
|---|---:|---:|---:|
| $(1.0, 1.0, 0, 0, 0, 0.43$, Gauss$)$ | $-0.716025 + 0.000000i$ | $-0.716024 + 0.000000i$ | $1.52\times 10^{-6}$ |
| $(1.05, 1.0, 0, 0, 0, 0.50$, Kerr $f_{\mathrm{opt}})$ | $-0.745838 + 0.000000i$ | $-0.745832 + 0.000000i$ | $5.77\times 10^{-6}$ |
| $(1.0, 0.9, 0.1, 0.5, 0.3, 0.50$, Gauss$)$ | $-0.359941 + 0.182682i$ | $-0.359940 + 0.182682i$ | $1.36\times 10^{-6}$ |
| $(0.5, 1.0, 0, 0, 0, 0.40$, Gauss$)$ | $-0.232511 + 0.000000i$ | $-0.232511 + 0.000000i$ | $6.26\times 10^{-7}$ |
| $(1.5, 1.0, 0, 0, 0, 0.50$, Gauss$)$ | $-0.593876 + 0.000000i$ | $-0.593875 + 0.000000i$ | $1.73\times 10^{-6}$ |
| $(10.0, 1.0, 0, 0, 200.0, 0.50$, Kerr $f_{\mathrm{opt}})$ | $+0.204867 + 0.834439i$ | $+0.204870 + 0.834435i$ | $4.75\times 10^{-6}$ |

### 8.2 Grid, Time-Step, Narrowband, and Fock-Cutoff Convergence (+ One Refinement Beyond)

**S-matrix frequency grid** (lossless $g=1, \sigma=0.43$; lossy $g=1, \kappa_i=0.1, \gamma_h=0.5, \Delta_h=0.3, \sigma=0.5$; transmission $g=1, \sigma=0.1$):

| $(N_\omega, \omega_{\max})$ | $\Delta\omega$ | Lossless $P_2$ | Lossless $c_{2,\mathrm{opt}}$ | Lossy $P_2$ | Lossy $c_{2,\mathrm{opt}}$ | Trans. $P_2$ |
|---:|---:|---:|---:|---:|---:|---:|
| $(201, 6)$ | 0.0600 | 0.998769 | $-0.71602536$ | 0.482451 | $-0.359941+0.182682i$ | 0.648129 |
| $(401, 10)$ | 0.0500 | 0.999746 | $-0.71602536$ | 0.482933 | $-0.359941+0.182682i$ | 0.648149 |
| $(801, 14)$ | 0.0350 | 0.999909 | $-0.71602536$ | 0.483012 | $-0.359941+0.182682i$ | 0.648152 |
| $(1201, 18)$ | 0.0300 | 0.999958 | $-0.71602536$ | 0.483036 | $-0.359941+0.182682i$ | 0.648153 |
| $(1601, 22)$ | 0.0275 | 0.999977 | $-0.71602536$ | 0.483045 | $-0.359941+0.182682i$ | 0.648154 |

**Optimal Higgs pulse ($g=1.05, \Delta_h=0$):** $(201,8) \to -0.79738826$, $(401,10) \to -0.79738826$, $(601,12) \to -0.79738826$, $(801,14) \to -0.79738826$ ($F_{\mathrm{ent,u}}=0.90125985, F_{\mathrm{ent,c}}=0.99153188$ stable to 9 digits).

**KM 7-state time grid** (lossless $g=1, \sigma=0.43$, exact $O(\Delta t^2)$ convergence):

| $N_t$ | `max_step_fac` | $P_{1,\mathrm{KM}}$ | $c_{2,\mathrm{KM}}$ | $|c_{2,\mathrm{KM}} - c_{2,S_2}|$ |
|---:|---:|---:|---:|---:|
| 1000 | 0.16 | 0.999999991 | $-0.71592780$ | $9.76\times 10^{-5}$ |
| 2000 | 0.08 | 0.9999999997 | $-0.71600096$ | $2.44\times 10^{-5}$ |
| 4000 | 0.04 | 0.9999999999 | $-0.71601927$ | $6.09\times 10^{-6}$ |
| 8000 | 0.02 | 0.99999999999 | $-0.71602382$ | $1.54\times 10^{-6}$ |
| 16000 | 0.015 | 0.999999999997 | $-0.71602498$ | $3.82\times 10^{-7}$ |

**Kerr $U \to \infty$ supremum $J = \kappa\int |\alpha(t)|^4 dt \to 3/2$** ($O(\Delta t^2)$): $(\Delta t, T) = (0.10, 16) \to 1.5004994$ ($4.99\times 10^{-4}$), $(0.05, 16) \to 1.5001240$ ($1.24\times 10^{-4}$), $(0.025, 18) \to 1.5000311$ ($3.11\times 10^{-5}$), $(0.0125, 18) \to 1.5000077$ ($7.67\times 10^{-6}$).

**Narrowband two-sided $g^{(2)}(0)$ vs TKC Eq. (7)** ($g=0.5, \gamma=0.5, \gamma_h=0.4, \Delta_h=0.3, \omega_{\mathrm{in}}=0.12$; exact $= 0.090324$, $O(\sigma^2)$): $\sigma = 0.10 \to 0.171890$ ($9.03\times 10^{-1}$), $0.04 \to 0.102876$ ($1.39\times 10^{-1}$), $0.02 \to 0.093420$ ($3.43\times 10^{-2}$), $0.01 \to 0.091095$ ($8.54\times 10^{-3}$), $0.005 \to 0.090516$ ($2.13\times 10^{-3}$).

**USC Fock cutoff** ($g/\omega_h = 0.10, g_4 = g^2/\omega_h$):

| $(N_{\mathrm{cav}}, N_h, M_{\mathrm{sys}})$ | $n_0$ | $p_{2,0}$ | $p_{0,1}$ | $\omega_{10}$ | $E_-$ | $E_+$ |
|---|---:|---:|---:|---:|---:|---:|
| $(8, 4, 16)$ | 0.009559 | 0.000945 | 0.008798 | 0.519096 | 0.894557 | 1.160773 |
| $(10, 5, 24)$ | 0.009600 | 0.000942 | 0.008806 | 0.518802 | 0.892792 | 1.159571 |
| $(12, 6, 30)$ | 0.009608 | 0.000941 | 0.008807 | 0.518745 | 0.892387 | 1.159163 |
| $(14, 7, 36)$ | 0.009610 | 0.000941 | 0.008807 | 0.518734 | 0.892296 | 1.159047 |

---

## 9. Comparison to Prior Art and Remaining Open Issues

- **Talkington, Kass & Claassen**, *PRL 137, 196902 (2026)* (`arXiv:2604.15417`, full LaTeX source read): computes weak-drive $g^{(2)}(0)$ and $G^{(1)}$ in two-sided transmission for THz Higgs polaritons and poses multiphoton gates as an outlook (citing a forthcoming manuscript `talkington2026input`, "Manipulating quantum input light with cavity quantum materials" by Talkington, Chakraborty & Claassen; an APS meeting talk/abstract exists, but no arXiv/journal paper appeared through Dec. 2026). **New here:** exact two-photon $S_2$ matrix, explicit qubit encodings, two-sided transmission narrowband/unconditional no-go and polariton-tunneling characterization, exact one-sided bounds, realistic 2H-NbSe$_2$/1T-TaS$_2$ loss+thermal+GL budgets, and full USC wavepacket scattering.
- **Vadlamani, Lopez & Huang**, *arXiv:2612.10262 (Dec. 7, 2026)* (abstract read): uses active learning to optimize input pulse shapes (finding an exponentially rising pump from an 11-shape library) for deterministic **non-degenerate** $\chi^{(2)}$ quantum-Zeno-blockade CZ gates in lithium niobate microrings. Here we instead solve the **degenerate** two-photon Higgs polariton cavity (where a rising Lorentzian performs strictly worse than a Gaussian: $F_{\mathrm{ent,u}} = 0.681$ vs $0.863$), prove the exact $U \to \infty$ Kerr $\operatorname{sech}$-derived optimum ($3/2, -1/2$), and show the resonant Higgs polariton strictly surpasses it ($-0.7974, 0.9013/0.9915$).
- **Kass, Talkington & Claassen**, *PRB (2026)* (`arXiv:2606.11550`, abstract read): treats polarization-resolved $g^{(2)}$ diagnostics in spin models, not photonic logic gates.
- **Viswanathan & Gea-Banacloche**, *PRA 92, 042330 (2015)* (APS abstract/search summary only; full PDF not opened): reports multimode limitations of a $\chi^{(2)}$ conditional phase gate ($F < 0.4$ in free space, $F \simeq 0.6$ in a cavity, equivalent to $\chi^{(3)}$). Our exact analysis shows that with matched linear dispersion compensation in one-sided reflection, the resonant two-photon Higgs polariton reaches $F_{\mathrm{ent,u}} = 0.9013$ ($F_{\mathrm{ent,c}} = 0.9915$), exceeding the $U \to \infty$ Kerr bound $F_{\mathrm{ent,u}} \le 49/64 = 0.7656$ ($F_{\mathrm{ent,c}} \le 49/52 = 0.9423$) by exploiting the polariton-peak kernel $W(E) > \kappa$, while uncompensated dispersion collapses $F_{\mathrm{ent,u}}^{\mathrm{raw}}$ to $0.054$.
- **Brod, Combes & Gea-Banacloche**, *PRL 117, 080502 / PRA 94, 023833 (2016)* (`arXiv:1604.03914`, abstract read) and **Combes & Brod**, *PRA 98, 062313 (2018)* (`arXiv:1804.08531`, abstract read): overcome single-site Kerr distortion via counter-propagating cross-Kerr sites or engineered self-Kerr networks. We confirm that naive co-propagating cascades of identical Higgs cavities fail to beat a single cavity.
- **Li et al.**, *PRApplied 13, 044013 (2020)* (`arXiv:1909.10839`, abstract read) and **Heuck, Jacobs & Englund**, *PRL 124, 160501 (2020)* (`arXiv:1909.05751`, abstract read): use $\chi^{(2)}$ photonic molecules and dynamically coupled cavities, respectively. Here we quantify the exact internal-cooperativity threshold $\epsilon_2 = 2\pi/\sqrt{C_{\mathrm{int}}}$ for THz Higgs polaritons with realistic material damping $\gamma_h$ and intrinsic loss $\kappa_i$.
- **Xu & Fan**, *PRA 91, 043845 (2015)* (`arXiv:1502.06049`, abstract read): general few-photon input-output $S$-matrix framework; specialized here to degenerate $\chi^{(2)}$ two-photon Higgs cavities.

### Weakest Step and What Remains Open
1. **Microscopic coupling and quasiparticle pair-breaking continuum:** Our GL coupling estimate is order-of-magnitude ($\lambda_L$, $v_F$, $N(0)$ assumed, not extracted from a cavity-embedded 2H-NbSe$_2$ device), and we treat the Higgs mode as a damped bosonic pole without explicitly modeling the $2\Delta$ BCS pair-breaking continuum (which enters above $2.52$ meV in the dispersive dynamic gate and in the upper polariton branch).
2. **Dynamic switching & full non-Markovian bath:** The dynamic-cavity benchmarks assume ideal lossless wavepacket capture/release and omit finite switching loss and pulse-shaping infidelity; similarly, the USC ODE uses the standard dressed positive-frequency bath approximation (secular/Markov in the eigenbasis) rather than a full continuum non-Markovian simulation of the $IOO$ blue-wing tail.
3. **Counter-propagating / photonic-molecule THz architectures:** Whether counter-propagating cross-Higgs geometries (using $A_{1g}$ polarization modes) or multi-mode $\chi^{(2)}$ photonic molecules can approach $F_{\mathrm{ent,u}} \to 1$ passively under realistic THz $\gamma_h, \kappa_i$ remains open.

---

## Reproducibility

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  TMPDIR=.tmp \
  python3 submission/PC-014923/solve_smatrix.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  TMPDIR=.tmp \
  python3 submission/PC-014923/verify_independent.py
```

Outputs: `submission/PC-014923/data_smatrix_results.json` and `submission/PC-014923/data_independent_checks.json` (total runtime ~64 s on 1 CPU core, <3 GB RAM).
