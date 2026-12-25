# PC-011332: Connected Angular Energy-Flux Correlations in Hawking Radiation

**Verdict target:** `partial` (full 4D curved-space in-in one-loop bulk graviton exchange in Regge–Wheeler/Zerilli gauge remains open; see §4).

**Units:** $\hbar = c = k_B = 1$, keeping $G_N$ explicit in all analytic formulas. In the numerical tables, dimensionless quantities are evaluated at $G_N M = 1$ (and $G_N = 1, M = 1$ for $O(G_N M^2)^{-1}$ terms), with every factor of $(G_N M)$ and the dimensionless entropy parameter $G_N M^2$ displayed explicitly. For Reissner–Nordström (RN), $q \equiv Q/(\sqrt{G_N}\,M) \in [0, 1)$, so $r_\pm = G_N M(1 \pm \sqrt{1-q^2})$, $r_0 \equiv \sqrt{G_N}\,Q = G_N M q$, and the Bintanja–Kim–Kraus (BKK) coupling is $g \equiv G_N/(\pi r_0^3 T_H)$.

---

## Executive Summary & Main Results

We compute the connected two-detector energy-flux correlator $\langle E(\hat n_1) E(\hat n_2)\rangle_c(\theta_{12})$ at $\mathcal{I}^+$ for a minimally coupled massless scalar emitted by a 4D Schwarzschild ($q=0$) and Reissner–Nordström ($q \in \{0, 0.5, 0.8, 0.9, 0.95, 0.99, 0.999\}$) black hole in the quasi-stationary retarded-time window $1/T_H \ll \Delta u \ll t_{\text{evap}}$ (or $t_{\text{cool}} = (M - M_{\text{ext}})/P$ for RN).

1. **Part A — Exact free-field baseline (Unruh vacuum, Boulware-subtracted):**
   - For separated detectors ($\theta_{12} > 0$), the connected correlator comes purely from the thermal–thermal Hanbury Brown–Twiss (HBT) Wick contraction; the vacuum–thermal shot-noise cross term is strictly collinear ($\propto \delta_{S^2}(\hat n_1, \hat n_2)$):
     $$\langle E(\hat n_1) E(\hat n_2)\rangle_c^{(0)} = \Delta u_{\text{eff}}\left[\frac{v_H^{\text{shot}}}{4\pi}\,\delta_{S^2}(\hat n_1, \hat n_2) + \int_0^\infty \frac{d\omega}{2\pi}\,\omega^2 n_B(\omega)^2 \left(\sum_{\ell=0}^\infty \frac{2\ell+1}{4\pi}\Gamma_\ell(\omega) P_\ell(\cos\theta_{12})\right)^2\right],$$
     where $\Delta u_{\text{eff}} = \int_{-\infty}^\infty W(u)^2\,du$ ($\Delta u$ for top-hat, $\Delta u/\sqrt{2}$ for Gaussian). Integrating over $S^2\times S^2$ reproduces the exact Levitov–Lesovik total power variance $\Delta u_{\text{eff}}\sum_\ell (2\ell+1)\int_0^\infty\frac{d\omega}{2\pi}\omega^2\Gamma_\ell n_B(1+\Gamma_\ell n_B)$ to $\le 1.9\times 10^{-16}$.
   - Cross-terms $\ell \neq \ell'$ appear in the Legendre expansion $C_{\text{HBT}}^{(0)}(\theta_{12}) = \sum_{L=0}^\infty c_L^{(0)} P_L(\cos\theta_{12})$ (with odd $L$ allowed since $\ell+\ell'+L$ is even). On Schwarzschild, $P = 7.4386863\times 10^{-5}/(G_N M)^2$ (matching Page 1976, $7.44\times 10^{-5}$), $c_0^{(0)} = 8.7998210\times 10^{-10}\,\Delta u_{\text{eff}}/(G_N M)^3$, $c_1^{(0)}/c_0^{(0)} = 0.0563391$, $c_2^{(0)}/c_0^{(0)} = 0.00635246$, $c_3^{(0)}/c_0^{(0)} = 7.80456\times 10^{-5}$, and $C_{\text{HBT}}^{(0)}(0)/C_{\text{HBT}}^{(0)}(\pi) = 1.11878$ (much broader than the geometric-optics Airy estimate $2.909$).
   - In near-extremal RN ($r_0 T_H \ll 1$), higher HBT harmonics are sharply suppressed by exact greybody power laws: $c_L^{(0)}/c_0^{(0)} \propto (r_0 T_H)^{4L}$ with exact $\zeta$-function coefficients computed in closed form ($c_1^{(0)}/c_0^{(0)} \simeq 525.99\,(r_0 T_H)^4$, $c_2^{(0)}/c_0^{(0)} \simeq 1.3589\times 10^5\,(r_0 T_H)^8$).

2. **Part B — Leading gravitational corrections, angular structure, and near-extremal RN enhancement:**
   - **($\ell = 0$) Mass/temperature fluctuations & retarded backreaction, including $d\Gamma_\ell/dM$:** Both the canonical/Schwarzian term $\delta_M^{\text{can}} c_0 = \frac{(\Delta u)^2}{(4\pi)^2 C_Q}[T_H(\partial_{T_H} P)_Q]^2$ (reproducing `2607.12989` Eq. (6.23) in the near-extremal $s$-wave limit) and the microcanonical retarded backreaction term $\delta_M^{\text{mc}} c_0 = -\frac{(\Delta u)^2}{(4\pi)^2}(\partial_M P)_Q v_H$ are strictly isotropic ($L=0$).
     - On Schwarzschild, the greybody derivative $d\Gamma_\ell/dM$ cancels exactly half of the naive $n_B$-derivative ($+4P - 2P = 2P$), and $\delta_M^{\text{mc}} c_0/c_0^{(0)} = +0.3055\,(T_H\Delta u)/(G_N M^2)$ (positive, runaway heating), whereas $\delta_M^{\text{can}}$ is formal ($C = -8\pi G_N M^2 < 0$, pole at the Davies point $q = \sqrt{3}/2$).
     - On near-extremal RN ($C_Q \simeq 4\pi^2 r_0^3 T_H/G_N = 4\pi/g > 0$), $\delta_M^{\text{can}} c_0/c_0^{(0)} \simeq +1.320\,g\,(T_H\Delta u)$ and $\delta_M^{\text{mc}} c_0/c_0^{(0)} \simeq -1.264\,g\,(T_H\Delta u)$ (negative, cooling anti-correlation), parametrically enhanced over $c_0^{(0)}$ for $g^{-1} \ll T_H\Delta u \ll g^{-1}(r_0 T_H)^{-2}$. The $O(\Delta u/C_Q)$ static temperature-fluctuation shift of $c_L^{(0)}$ is $\delta_M^{\text{HBT}} c_0/c_0^{(0)} \simeq \frac{21}{4\pi} g = 1.671\,g$ (Schwarzschild: $-3/(8\pi G_N M^2) = -0.1194/(G_N M^2)$).
   - **($\ell = 1$ polar) Black-hole momentum recoil — exact $O(G_N, (\Delta u)^2)$ dipole $P_1(\cos\theta_{12})$ AND dominant $O(G_N^2, (\Delta u)^2)$ quadrupole $P_2(\cos\theta_{12})$:** By 3-momentum conservation and BMS Lorentz boosting at $\mathcal{I}^+$ (independently confirmed via continuous-time relativistic Monte Carlo: factor $4$ in Bondi $u$-window vs $3$ in lab $t$-window, with statistical error $\pm 0.072$),
     $$D^4(\hat n_2;\vec v) = 1 + 4\vec v\cdot\hat n_2 + \left(\frac{4}{3} + \frac{20}{3}P_2(\hat n_2\cdot\hat v)\right)v^2 + O(v^3).$$
     - At **$O(G_N, (\Delta u)^2)$**, $\delta_{\text{recoil}} \langle E(\hat n_1) E(\hat n_2)\rangle_c = -\frac{(\Delta u)^2}{(4\pi)^2}\frac{4P}{M}\,v_H^{(1)}\,P_1(\cos\theta_{12})$, with $v_H^{(1)} = v_H^{\text{shot}} + a_1^{(0)}$. **On 4D Schwarzschild**, $\delta_{\text{recoil}} c_1$ is **negative** (back-to-back anti-correlation), nearly **twice as large** as the isotropic mass backreaction ($\delta_{\text{recoil}} c_1 / \delta_M^{\text{mc}} c_0 = -1.9756$), and **overtakes and flips the sign of the positive free-field HBT dipole $c_1^{(0)}$ at $T_H\Delta u_* = 0.09335\,G_N M^2 = 5.24\times 10^{-4}\,T_H t_{\text{evap}}$** (only $0.052\%$ of the evaporation lifetime!). **On near-extremal RN**, $\delta_{\text{recoil}} c_1 / \delta_M^{\text{mc}} c_0 \simeq 4\pi^2(r_0 T_H)^2 \ll 1$ (no $1/C_Q$ enhancement relative to $c_0^{(0)}$), **yet relative to $c_1^{(0)}$ it is enhanced by $(r_0 T_H)^{-4}$**, flipping the sign of $c_1$ at $\Delta u_*/t_{\text{cool}} = 1.82\times 10^{-8}\,G_N M^2$ for $q = 0.999$.
     - At **$O(G_N^2, (\Delta u)^2)$**, the $O(v^2)$ kinematic recoil boost from single-photon emission generates a **dominant** positive quadrupole $\delta_{\text{rec}}^{(v^2)} c_2 = \frac{(\Delta u)^2}{(4\pi)^2}\frac{20}{3}\frac{P}{M^2}\,w_3^{\text{shot}}$ (plus isotropic $+\frac{4}{3}$ piece and subleading 3-point HBT/shot-noise contractions), which exceeds the rotational quadrupole $\delta_{\text{rot}}^{(O(g^2))} c_2$ everywhere: **$4.41\times$** on Schwarzschild, **$1.03\times 10^4\times$** at $q=0.990$, and **$2.66\times 10^6\times$** at $q=0.999$! Its exact near-extremal limit is $\delta_{\text{rec}}^{(v^2)} c_2 / F_0^2 \simeq \frac{800\pi^4}{63}\,g^2(r_0 T_H)^4(\Delta u)^2 = 1236.94\,g^2(r_0 T_H)^4(\Delta u)^2$, giving $\delta_{\text{rec}}^{(v^2)} c_2 / (c_2^{(0)} T_H\Delta u) \simeq 0.009435\,g^2/(r_0 T_H)^4$, which overtakes $c_2^{(0)}$ inside $1/T_H \ll \Delta u \ll t_{\text{cool}}$ whenever $S_0^{-1} \ll r_0 T_H \ll S_0^{-1/7}$. (On Schwarzschild, $\Delta u_*^{(v^2)}/t_{\text{evap}} = 1.86\times 10^{-4}\,G_N M^2 \gg 1$, so it never overtakes $c_2^{(0)}$.)
   - **($\ell = 1$ axial) Frame-dragging / angular-momentum fluctuations (Kerr–Newman $I = M r_+^2$, $\langle J_i J_j\rangle = I T_H \delta_{ij}$):**
     - By parity, $\delta^{(1)}\langle E(\hat n)\rangle_{\vec\Omega_H} = 0$, so **no** $(\Delta u)^2$ rotational term appears at $O(G_N^1)$ ($O(g^1)$).
     - **At $O(G_N^1)$ ($O(g^1)$) and $O(\Delta u)$**, averaging the Kerr–Newman HBT correlator over $\vec\Omega_H$ produces a non-isotropic correction across all $L \ge 0$ carrying the exact near-extremal scale $\frac{1}{I T_H} = \frac{G_N}{r_0^3 T_H} = \pi g$ (since $I_{\text{ext}} = r_0^3/G_N = \sqrt{G_N} Q^3$, matching `2003.02860` Eq. (2.43)): in the grand-canonical fixed-$(T_H, Q)$ ensemble at $q = 0.999$, $\delta_{\text{rot,TQ}}^{\text{HBT}} c_2 / c_2^{(0)} = +74.11/(G_N M^2) = +1.513\,g$ (Schwarzschild: $+1.367/(G_N M^2)$). At fixed $(M, Q)$, including the exact $O(\Omega_H^2)$ temperature shift $t_{2,\text{rel}} \equiv \frac{1}{T_H}(\partial T_H/\partial\Omega_H^2)_{M,Q} = -r_+^2(Q^4+r_+^4)/(r_+^2-Q^2)^2$ (asymptotically $-1/(8\pi^2 T_H^2)$) flips the sign of $\delta_{\text{rot,MQ}}^{\text{HBT}} c_2/c_2^{(0)}$ near extremality: $+1.006/(G_N M^2)$ at $q=0$, $-4.689/(G_N M^2)$ at $q=0.99$, and $-7.317/(G_N M^2) = -0.149\,g$ at $q=0.999$. Because this term scales as $O(\Delta u)$, not $(\Delta u)^2$, it stays $O(g)$ relative to $c_2^{(0)}$ for $g\ll 1$.
     - **At $O(G_N^2)$ ($O(g^2)$) and $O((\Delta u)^2)$**, the $O(\Omega_H^2)$ equatorial flux asymmetry yields a pure quadrupole $\delta_{\text{rot}}^{(O(g^2))} \langle E_1 E_2\rangle_c = \frac{4}{3}(\Delta u)^2 (T_H/I)^2 \mathcal{A}^2 P_2(\cos\theta_{12}) + \text{iso}$. Using our slow-rotation Kerr–Newman Teukolsky solver, the exact greybody shift reduces $\mathcal{A}$ to $31/70 = 0.4429$ of its naive fixed-$\Gamma$ value as $q\to 1$, with exact limit $\mathcal{A}_{\text{ext}} T_H^2 / F_0 = \frac{248\pi^2}{21}(r_0 T_H)^4 = 116.555\,(r_0 T_H)^4$ and $\delta_{\text{rot}}^{(O(g^2))} c_2 / (c_2^{(0)} T_H\Delta u) \simeq 1.364\,g^2$ ($1.292\,g^2$ at $q=0.999$). However, it is subdominant to $\delta_{\text{rec}}^{(v^2)} c_2$ by $(r_0 T_H)^4$ in near-extremal RN (and by $4.41\times$ on Schwarzschild).
   - **Dray–'t Hooft horizon shockwave & bulk scattering:** From Einstein–Maxwell equations on 4D RN (SymPy-verified including the background $T_{\mu\nu}^{\text{EM}}$), $(-\Delta_{S^2} + 2\kappa r_+) h(\Omega) = \frac{8\pi G_N}{A(0)}(-p_U)\delta^{(2)}(\Omega-\Omega')$ with $\mu^2 = 2\kappa r_+ = 4\pi r_+ T_H = (r_+ - r_-)/r_+$. Thus only the **$L=0$** shockwave harmonic receives the near-extremal $1/(r_0 T_H)$ enhancement (reproducing $g$), while all **$L \ge 1$** shockwave harmonics saturate at $(2L+1)/(L(L+1)) = O(1)$ (suppressed by $4\pi r_0 T_H$ relative to $L=0$).
   - **Answer to the two core questions of PC-011332:**
     1. *Schwarzschild ($q=0$):* Yes — the exact $O(G_N)$ polar momentum recoil ($\ell=1$, $P_1(\cos\theta_{12})$) is enhanced by $T_H\Delta u$ relative to the free-field connected HBT correlator and overtakes/reverses the sign of $c_1^{(0)}$ at $\Delta u/t_{\text{evap}} = 5.24\times 10^{-4}$ (deep inside $1/T_H \ll \Delta u \ll t_{\text{evap}}$). It remains suppressed relative to the disconnected term by $O((T_H\Delta u)/(G_N M^2)) = O(\Delta u/t_{\text{evap}}) \ll 1$. At $O(G_N^2, (\Delta u)^2)$, the $O(v^2)$ kinematic recoil quadrupole exceeds the rotational quadrupole by $4.41\times$, though neither overtakes $c_2^{(0)}$ during evaporation. The exact $O(G_N)$ bulk curved-space graviton-exchange 1-loop in-in integral for $L \ge 2$ remains open.
     2. *Near-extremal RN ($q\to 1$):* The $1/(r_0 T_H)$ Schwarzian enhancement **carries over** to the isotropic $L=0$ correlator at $O(g\,T_H\Delta u)$ (via $1/C_Q$, matching `2607.12989`) and to the **$L\ge 1$ harmonics of the $O(\Delta u)$ HBT correlator at $O(g)$** (via $1/(I T_H) = \pi g$ and $1/C_Q$, without a $T_H\Delta u$ factor; note sign reversal at fixed $(M,Q)$ due to $t_{2,\text{rel}}$). It does **not** carry over to the $L\ge 1$ Dray–'t Hooft shockwave modes (which saturate at $1/(L(L+1))$), nor to the recoil dipole relative to $c_0^{(0)}$ (though recoil beats $c_1^{(0)}$ by $(r_0 T_H)^{-4}\Delta u/t_{\text{cool}}$). At $O(G_N^2, (\Delta u)^2)$, the dominant $L=2$ contribution is the **$O(v^2)$ kinematic recoil quadrupole** $\delta_{\text{rec}}^{(v^2)} c_2/c_2^{(0)} \simeq 0.009435\,g^2 (r_0 T_H)^{-4} T_H\Delta u$ (exceeding $c_2^{(0)}$ for $S_0^{-1}\ll r_0 T_H \ll S_0^{-1/7}$ and dominating $\delta_{\text{rot}}^{(O(g^2))} c_2$ by $\sim (r_0 T_H)^{-4}$), while both remain suppressed relative to $\langle E\rangle^2$ by $g^2(r_0 T_H)^4$ and $g^2(r_0 T_H)^8$ respectively.

---

## 1. Literature Context & Novelty

We checked the following primary papers directly (opened PDF/HTML):
- **Herrmann, Koloğlu, Moult** (`arXiv:2412.05384`): poses Hawking-radiation energy correlators as an outlook question; no calculation.
- **Moult & Zhu** (`arXiv:2506.09119`): review restating Hawking EECs as open; cites `arXiv:2412.05267` (Aoude, O'Connell, Sergola — abstract opened: in-in single-particle spectrum + one-loop finite-size correction, no two-detector angular EEC).
- **Chicherin, Korchemsky, Sokatchev, Zhiboedov** (`arXiv:2512.23791`, App. F, Eq. (F.1)): notes leading factorized $\langle\mathrm{BH}|E(\vec n_1)\cdots E(\vec n_k)|\mathrm{BH}\rangle = (M/(4\pi))^k + \cdots$ for complete evaporation; leaves connected angular terms uncomputed.
- **Bintanja, Kim, Kraus (BKK)** (`arXiv:2607.12989`, Sec. 6.1–6.3, Eqs. (6.21)–(6.24), App. C–D): strictly $s$-wave truncation (`angular`: 0 hits; Sec. 7.3 explicitly leaves non-spherical fluctuations open). Computes the $O(g)$ connected four-point function (reproducing the temperature-fluctuation formula Eq. (6.23) with $C_Q \approx 4\pi^2\sqrt{G_N}Q^3 T_H$ by replacing the late-time in-in contour with a canonical thermal state, Fig. 7) and the one-loop two-point function Eq. (6.24).
- **Nambu & Noda** (`arXiv:2109.07044`, Phys. Rev. D 105, 045022 (2022)): computes the *field* spatial two-point correlation function $\langle\Phi(x_1)\Phi(x_2)\rangle$ (not $T_{uu}$ energy-flux correlators and no $O(G_N)$ backreaction) in Kerr–de Sitter for wave-optical imaging.
- **Iliesiu & Turiaci** (`arXiv:2003.02860`, Eqs. (2.24), (2.43), (3.4), (3.6)): derives the near-extremal RN 2D effective action with emergent $SO(3)$ gauge field, degeneracy $(2j+1)\chi_j(\mu_{SO(3)})$ (giving $(2j+1)^2$ at $\mu_{SO(3)}=0$, i.e. 3D rigid-top equipartition $\langle J_i J_j\rangle = I T_H \delta_{ij}$), and ground-state rotational energy $\frac{G_N}{2r_0^3} j(j+1)$.
- **Gaddam & Groenenboom** (`arXiv:2012.02355`, `arXiv:2012.02357`, abstracts opened): partial-wave near-horizon graviton-exchange S-matrix; does not compute $\langle E(\hat n_1) E(\hat n_2)\rangle_c(\theta_{12})$.
- **Konoplya & Zhidenko** (`arXiv:2610.24356`, abstract opened): review of greybody factors; no connected two-detector Hawking EEC.
- **Kováčik** (`arXiv:2102.06517`, abstract opened) and **Nomura, Varela, Weinberg** (`arXiv:1210.6348`, abstract opened): prior discussions of stochastic Hawking-radiation recoil velocities (for Planck-mass remnants) and late-time superpositions of black-hole positions and spins due to emission recoil; neither computes the angular energy-flux correlator $\langle E(\hat n_1) E(\hat n_2)\rangle_c(\theta_{12})$.
- **Page** (Phys. Rev. D 13, 198 (1976)): Schwarzschild massless scalar total power benchmark $P = 7.44\times 10^{-5}/(G_N M)^2$ (referenced via standard literature benchmark in our verification table; our direct computation gives $7.4386869\times 10^{-5}/(G_N M)^2$).

**What is new here:** To our knowledge from the literature searched, no prior paper computes (i) the exact free-field greybody-weighted connected angular energy-flux correlator $\langle E(\hat n_1) E(\hat n_2)\rangle_c^{(0)}(\theta_{12})$ and its Legendre coefficients $c_L^{(0)}$ on Schwarzschild and RN up to $q = 0.999$ (with exact near-extremal $\zeta$-function limits), (ii) the exact adiabatic $O(G_N)$ dipole recoil correlator $\delta_{\text{recoil}} c_1$ and its sign-flip crossover (plus the dominant $O(G_N^2, (\Delta u)^2)$ kinematic $v^2$ recoil quadrupole $\delta_{\text{rec}}^{(v^2)} c_2$), (iii) the exact slow-rotation Kerr–Newman rotational-fluctuation contributions to both the $O(g\,\Delta u)$ HBT correlator (including the fixed-$(M,Q)$ $t_{2,\text{rel}}$ shift) and the $O(g^2\,(\Delta u)^2)$ pure quadrupole (with exact $31/70$ greybody reduction and $(248\pi^2/21)(r_0 T_H)^4$ limit), and (iv) the exact RN Dray–'t Hooft shockwave partial-wave comparison establishing why only $L=0$ shockwave modes carry the $1/(r_0 T_H)$ enhancement.

---

## 2. Part A — Free-Field Connected Two-Detector Energy Correlator

### 2.1 Geometry, Observable, and Exact Mode-Sum Derivation

Consider the 4D Reissner–Nordström metric
$$ds^2 = -f(r)\,dt^2 + \frac{dr^2}{f(r)} + r^2 d\Omega_2^2, \qquad f(r) = \frac{(r - r_+)(r - r_-)}{r^2},$$
with $r_\pm = G_N M(1 \pm \sqrt{1-q^2})$, surface gravity $\kappa = (r_+ - r_-)/(2r_+^2)$, and Hawking temperature $T_H = \kappa/(2\pi)$. Rescaling the real massless scalar as $\phi = \Phi/r$, each partial wave obeys the Regge–Wheeler equation
$$\left(\frac{d^2}{dr_*^2} + \omega^2 - V_\ell(r)\right)\Phi_{\omega\ell}(r) = 0, \qquad V_\ell(r) = f(r)\left(\frac{\ell(\ell+1)}{r^2} + \frac{f'(r)}{r}\right).$$
At $\mathcal{I}^+$ ($u = t - r_*$, $r\to\infty$), $r^2 T_{uu}(u,r,\hat n) \to (\partial_u\Phi(u,\hat n))^2$, where the canonically normalized outgoing field is
$$\partial_u\Phi(u,\hat n) = \int_0^\infty d\omega\sqrt{\frac{\omega}{4\pi}}\sum_{\ell m}\left(-i\,b_{\omega\ell m} e^{-i\omega u} Y_{\ell m}(\hat n) + i\,b^\dagger_{\omega\ell m} e^{i\omega u} Y_{\ell m}^*(\hat n)\right),$$
with $b_{\omega\ell m} = \mathcal{T}_\ell(\omega) a^{\text{up}}_{\omega\ell m} + \tilde{\mathcal{R}}_\ell(\omega) a^{\text{in}}_{\omega\ell m}$ and $[b_{\omega\ell m}, b^\dagger_{\omega'\ell'm'}] = \delta(\omega-\omega')\delta_{\ell\ell'}\delta_{mm'}$. In the Unruh state $|\mathrm{U}\rangle$, $a^{\text{up}}$ is thermal at $T_H$ and $a^{\text{in}}$ is in the vacuum, so the phase of $\mathcal{T}_\ell$ cancels identically:
$$\langle b^\dagger_{\omega\ell m} b_{\omega'\ell'm'}\rangle_{\mathrm{U}} = \Gamma_\ell(\omega)\,n_B(\omega)\,\delta(\omega-\omega')\delta_{\ell\ell'}\delta_{mm'}, \qquad \Gamma_\ell(\omega) \equiv |\mathcal{T}_\ell(\omega)|^2, \qquad n_B(\omega) = \frac{1}{e^{\omega/T_H}-1}.$$

Define the windowed, Boulware-normal-ordered energy-flow operator $E(\hat n) = \int_{-\infty}^\infty du\,W(u)\,:(\partial_u\Phi(u,\hat n))^2:$, where $\int W(u)\,du = \Delta u$ and $\int W(u)^2\,du = \Delta u_{\text{eff}}$. Its one-point function is isotropic:
$$\langle E(\hat n)\rangle_{\mathrm{U}} = \Delta u\,F_0 = \frac{\Delta u}{4\pi}\,P, \qquad P = \sum_{\ell=0}^\infty (2\ell+1)\int_0^\infty\frac{d\omega}{2\pi}\,\omega\,\Gamma_\ell(\omega)\,n_B(\omega).$$

The full Wightman two-point function splits cleanly as $G(1,2) \equiv \langle\mathrm{U}|\partial_u\Phi(u_1,\hat n_1)\partial_u\Phi(u_2,\hat n_2)|\mathrm{U}\rangle = G_{\text{vac}}(1,2) + G_{\text{th}}(1,2)$, where
$$G_{\text{vac}}(1,2) = \int_0^\infty \frac{d\omega}{4\pi}\,\omega\,e^{-i\omega(u_{12}-i\epsilon)}\sum_{\ell=0}^\infty\frac{2\ell+1}{4\pi}P_\ell(\cos\theta_{12}) = -\frac{\delta_{S^2}(\hat n_1,\hat n_2)}{4\pi(u_{12}-i\epsilon)^2},$$
$$G_{\text{th}}(1,2) = \int_0^\infty \frac{d\omega}{4\pi}\,\omega\,(e^{-i\omega u_{12}} + e^{+i\omega u_{12}})\,n_B(\omega)\,\mathcal{G}(\omega,\theta_{12}), \qquad \mathcal{G}(\omega,\theta) \equiv \sum_{\ell=0}^\infty\frac{2\ell+1}{4\pi}\Gamma_\ell(\omega) P_\ell(\cos\theta).$$
Subtracting the pure Boulware vacuum connected piece $2G_{\text{vac}}(1,2)^2$ leaves
$$\langle E(\hat n_1) E(\hat n_2)\rangle_c^{(0)} = 2\int du_1\,du_2\,W(u_1)W(u_2)\Big[G_{\text{th}}(1,2)^2 + 2G_{\text{vac}}(1,2)G_{\text{th}}(1,2)\Big].$$
For $T_H\Delta u \gg 1$, $|\tilde W(\Omega)|^2 \to 2\pi\Delta u_{\text{eff}}\,\delta(\Omega)$ (the counter-rotating $|\tilde W(\omega_1+\omega_2)|^2$ terms vanish exponentially for smooth windows and as $O((T_H\Delta u)^{-1})$ for a top-hat window; verified numerically in Table 4). Collecting the $(+,-)$ and $(-,+)$ pairings gives $2\cdot\frac{1}{(4\pi)^2}\cdot 2\cdot(2\pi\Delta u_{\text{eff}}) = \frac{\Delta u_{\text{eff}}}{2\pi}$:
$$\langle E(\hat n_1) E(\hat n_2)\rangle_c^{(0)}(\theta_{12}) = \Delta u_{\text{eff}}\left[\frac{v_H^{\text{shot}}}{4\pi}\,\delta_{S^2}(\hat n_1,\hat n_2) + C_{\text{HBT}}^{(0)}(\theta_{12})\right],$$
where the collinear shot-noise rate is $v_H^{\text{shot}} = \sum_\ell (2\ell+1)\int_0^\infty\frac{d\omega}{2\pi}\omega^2\Gamma_\ell(\omega) n_B(\omega)$ and the smooth finite-angle HBT correlator is
$$C_{\text{HBT}}^{(0)}(\theta_{12}) = \int_0^\infty\frac{d\omega}{2\pi}\,\omega^2 n_B(\omega)^2 \big[\mathcal{G}(\omega,\theta_{12})\big]^2 = \sum_{L=0}^\infty c_L^{(0)}\,P_L(\cos\theta_{12}),$$
with exact Wigner-$3j$ Legendre coefficients (note: $\ell \neq \ell'$ cross-terms enter, and odd $L$ survive whenever $\ell+\ell'+L$ is even!):
$$c_L^{(0)} = \frac{2L+1}{(4\pi)^2}\,a_L^{(0)}, \qquad a_L^{(0)} \equiv \sum_{\ell,\ell'=0}^\infty (2\ell+1)(2\ell'+1)\begin{pmatrix}\ell & \ell' & L \\ 0 & 0 & 0\end{pmatrix}^2 \int_0^\infty\frac{d\omega}{2\pi}\,\omega^2 n_B(\omega)^2 \Gamma_\ell(\omega)\Gamma_{\ell'}(\omega).$$
**Exact variance check (Levitov–Lesovik):** Integrating over $S^2\times S^2$ gives $\int d\Omega_1 d\Omega_2\langle E_1 E_2\rangle_c^{(0)} = \Delta u_{\text{eff}}(v_H^{\text{shot}} + a_0^{(0)}) = \Delta u_{\text{eff}}\sum_\ell(2\ell+1)\int_0^\infty\frac{d\omega}{2\pi}\omega^2\Gamma_\ell n_B(1+\Gamma_\ell n_B)$ (note the exact $1 + \Gamma_\ell n_B$, not $1 + n_B$, from the $\mathcal{I}^-$ vacuum reflection term!).

### 2.2 Numerical Method & Exact Greybody Validation

Writing $\Phi(r) = e^{-i\omega r_*(r)} g(r)$ removes the logarithmic horizon oscillation and yields the smooth polynomial-coefficient ODE $f g'' + (f'-2i\omega)g' - (\ell(\ell+1)/r^2 + f'/r)g = 0$. We initialize at $r_+ + \epsilon_H(r_+-r_-)$ with a 14-term exact Frobenius expansion, integrate outward via `scipy` `DOP853` (`rtol=1e-10, atol=1e-12` in production) in $x=\ln((r-r_+)/r_+)$ and $\ln r$ (or $r$ at high $\omega$) to $R_{\max} = \max(45r_+, 18(\ell+2)/\omega)$, and match to a 14-term asymptotic $1/r$ expansion to extract $\Gamma_\ell(\omega) = 1/|A_{\text{in}}|^2$ without catastrophic cancellation even down to $\Gamma_8 \sim 10^{-84}$.

Cross-checks (`extra_checks.py`, `data_checks.json`):
1. **Independent `mpmath` (`dps=35`) solver:** $(q,\ell,\omega G_N M) = (0,0,0.2)$, $(0,2,0.8)$, $(0.9,1,0.08)$, $(0.999,0,0.0065)$ agree to relative errors $2.53\times 10^{-10}$, $3.51\times 10^{-10}$, $1.60\times 10^{-10}$, $1.25\times 10^{-10}$.
2. **Exact low-frequency RN hypergeometric matching formula** (derived via Gauss hypergeometric ${}_2F_1(\ell+1, \ell+1-2i\alpha; 1-2i\alpha; \frac{r-r_+}{r-r_-})$ with $\alpha = \frac{\omega}{4\pi T_H}$):
   $$\Gamma_\ell^{\text{RN}}(\omega) \underset{\omega r_+ \ll 1}{\simeq} 4\omega^2 r_+^2 \big[2\omega(r_+ - r_-)\big]^{2\ell} \left[\frac{(\ell!)^2}{(2\ell)!(2\ell+1)!}\right]^2 \prod_{n=1}^\ell \big(n^2 + 4\alpha^2\big).$$
   At $q = 0.9999$, $\omega r_+ = 4.439\times 10^{-5}$, numerical values match for $\ell = 0,1,2$ to $2.76\times 10^{-4}$ down to $\Gamma_2 = 2.285\times 10^{-36}$.
3. **Page (1976) Schwarzschild scalar luminosity & partial waves** ($\ell_{\max}=8$, $x_{\max}=24$, $N_\omega=56$): $P(G_N M)^2 = 7.4386863\times 10^{-5}$ ($\ell=0$: $90.076\%$, $\ell=1$: $9.660\%$, $\ell=2$: $0.2595\%$, $\ell=3$: $0.0045\%$, $\ell=4$: $0.00006\%$). Reference ($\ell_{\max}=10, x_{\max}=28, N_\omega=72$): $7.4386869\times 10^{-5}$. Also $v_H^{\text{shot}}(G_N M)^3 = 1.1212805\times 10^{-5}$, $v_H^{\text{HBT}}(G_N M)^3 = 1.3896120\times 10^{-7}$ ($v_H^{\text{HBT}}/v_H^{\text{shot}} = 0.012393$).
4. **Exact angular identities:** Levitov–Lesovik $|a_0 - v_H^{\text{HBT}}|/v_H^{\text{HBT}} \le 1.9\times 10^{-16}$; Wigner-$3j$ vs 64-point Gauss–Legendre angular projection $\le 1.7\times 10^{-14}$ across all $q$.

### 2.3 Table 1: Free-Field Baseline & Legendre Spectrum (`data_part_a.json`, $\Delta u_{\text{eff}} = 1$, $G_N M = 1$)

| $q$ | $T_H G_N M$ | $P(G_N M)^2$ | $c_0^{(0)}$ | $c_1^{(0)}/c_0^{(0)}$ | $c_2^{(0)}/c_0^{(0)}$ | $c_3^{(0)}/c_0^{(0)}$ | $c_4^{(0)}/c_0^{(0)}$ | $c_0^{(0)} T_H / F_0^2$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.000 | 3.9789e-2 | 7.438686e-5 | 8.799821e-10 | 5.6339e-2 | 6.3525e-3 | 7.8046e-5 | 3.1874e-6 | 0.99922 |
| 0.500 | 3.9584e-2 | 6.699242e-5 | 7.351295e-10 | 4.2388e-2 | 4.0869e-3 | 3.8013e-5 | 1.2661e-6 | 1.02388 |
| 0.800 | 3.7302e-2 | 4.466504e-5 | 3.592043e-10 | 1.7746e-2 | 9.7859e-4 | 3.9631e-6 | 6.3511e-8 | 1.06061 |
| 0.900 | 3.3648e-2 | 2.646957e-5 | 1.384588e-10 | 7.0538e-3 | 1.7968e-4 | 3.1104e-7 | 1.8259e-9 | 1.05003 |
| 0.950 | 2.8860e-2 | 1.280576e-5 | 3.585648e-11 | 2.3707e-3 | 1.7499e-5 | 1.1349e-8 | 1.4248e-11 | 0.99647 |
| 0.990 | 1.7243e-2 | 1.080147e-6 | 3.540292e-13 | 1.3393e-4 | 1.2895e-8 | 4.5402e-13 | 1.0893e-17 | 0.82626 |
| 0.999 | 6.5198e-3 | 1.107401e-8 | 1.031431e-16 | 1.3773e-6 | 9.2439e-13 | 2.8325e-19 | 6.2442e-26 | 0.86593 |

**Exact near-extremal RN $\zeta$-function limits ($r_0 T_H \to 0$):** Substituting the low-frequency $\Gamma_\ell^{\text{RN}}(\omega)$ with $x = \omega/(2\pi T_H)$, $J(k) = \int_0^\infty \frac{x^k\,dx}{e^{2\pi x}-1}$, $K(k) = \int_0^\infty \frac{x^k\,dx}{(e^{2\pi x}-1)^2}$ yields:
- $P \simeq \frac{2\pi^3}{15} r_0^2 T_H^4 = 4.134170\,r_0^2 T_H^4$, $\quad v_H^{\text{shot}}/(T_H P) \simeq \frac{360\zeta(5)}{\pi^4} = 3.832229$,
- $c_0^{(0)} T_H / F_0^2 \simeq 2\pi K(6)/J(3)^2 = 0.964802$,
- $c_1^{(0)}/c_0^{(0)} \simeq 525.9925\,(r_0 T_H)^4$ (at $q=0.999$: $765.30\,(r_0 T_H)^4$, vs $525.99(r_+/r_0)^4 = 629.1$ plus finite-$2\pi r_+ T_H$ corrections),
- $c_2^{(0)}/c_0^{(0)} \simeq 1.358900\times 10^5\,(r_0 T_H)^8$ (at $q=0.999$: $2.8540\times 10^5\,(r_0 T_H)^8$, vs $1.3589\times 10^5(r_+/r_0)^8 = 1.944\times 10^5$ plus finite-$2\pi r_+ T_H$ corrections).

### 2.4 Table 2: Schwarzschild Angular Profile vs Geometric-Optics Airy Approximation

At $q=0$ ($b_c = 3\sqrt{3}\,G_N M$), geometric optics gives $\mathcal{G}_{\text{geo}}(\omega,\theta) = \frac{\omega b_c}{2\pi}\frac{J_1(\omega b_c \theta)}{\theta}$:

| $\theta_{12}$ (deg) | 0 | 30 | 60 | 90 | 120 | 150 | 180 |
|---|---:|---:|---:|---:|---:|---:|---:|
| $C_{\text{HBT}}^{(0)}/c_0^{(0)}$ | 1.06277 | 1.05279 | 1.02734 | 0.99682 | 0.97107 | 0.95515 | 0.94994 |
| $C_{\text{HBT}}^{(0)}(\theta)/C_{\text{HBT}}^{(0)}(0)$ | 1.00000 | 0.99060 | 0.96666 | 0.93795 | 0.91371 | 0.89874 | 0.89383 |
| $C_{\text{Airy}}(\theta)/C_{\text{Airy}}(0)$ | 1.00000 | 0.96324 | 0.86376 | 0.72778 | 0.58386 | 0.45259 | 0.34375 |

Because $T_H b_c = \frac{3\sqrt{3}}{8\pi} = 0.2068 < 1$, wave diffraction dominates: the exact HBT peak contrast $C(0)/C(\pi) = 1.11878$ is far gentler than geometric optics ($2.909$).

### 2.5 Table 3: Convergence Table for Part A (incl. reference run one size beyond production)

| $q$ | Config ($\ell_{\max}, x_{\max}, N_\omega, \text{rtol}$) | $P(G_N M)^2$ | $c_0^{(0)}$ | $c_1^{(0)}$ | $c_2^{(0)}$ |
|---:|---|---:|---:|---:|---:|
| 0.000 | `l4_x16_N36_tol8` | 7.43808880e-5 | 8.79982161e-10 | 4.95773905e-11 | 5.59014977e-12 |
| 0.000 | `l6_x20_N48_tol9` | 7.43866682e-5 | 8.79982110e-10 | 4.95773830e-11 | 5.59006294e-12 |
| 0.000 | `l8_x24_N56_tol10` (PROD) | 7.43868634e-5 | 8.79982100e-10 | 4.95773841e-11 | 5.59005072e-12 |
| 0.000 | `l10_x28_N72_tol11` (REF) | 7.43868692e-5 | 8.79982101e-10 | 4.95773856e-11 | 5.59005281e-12 |
| 0.900 | `l8_x24_N56_tol10` (PROD) | 2.64695724e-5 | 1.38458804e-10 | 9.76662803e-13 | 2.48781982e-14 |
| 0.900 | `l10_x28_N72_tol11` (REF) | 2.64695746e-5 | 1.38458804e-10 | 9.76662804e-13 | 2.48781894e-14 |
| 0.999 | `l4_x16_N36_tol8` | 1.10708183e-8 | 1.03143057e-16 | 1.42058512e-22 | 9.52850283e-29 |
| 0.999 | `l6_x20_N48_tol9` | 1.10738844e-8 | 1.03143079e-16 | 1.42061267e-22 | 9.53440392e-29 |
| 0.999 | `l8_x24_N56_tol10` (PROD) | 1.10740118e-8 | 1.03143079e-16 | 1.42061281e-22 | 9.53448609e-29 |
| 0.999 | `l10_x28_N72_tol11` (REF) | 1.10740159e-8 | 1.03143078e-16 | 1.42061281e-22 | 9.53448682e-29 |

Relative error PROD vs REF: $P$: $7.87\times 10^{-8}$; $c_0^{(0)}$: $7.55\times 10^{-10}$; $q=0.999$ $c_2^{(0)}$: $7.62\times 10^{-8}$.

### 2.6 Table 4: Finite-Window Independence Check ($q=0$, resolved uniform $(s,d)$ grid, `data_checks.json`)

| $T_H\Delta u$ | Gaussian ($\theta=0$) / asym | Gauss $(+,+)$ | Gaussian ($\theta=\pi$) / asym | Top-hat ($\theta=0$) / asym | Top-hat $(+,+)$ |
|---:|---:|---:|---:|---:|---:|
| 5.0 | 0.98499 | 2.28e-5 | 0.98152 | 0.93448 | 1.01e-2 |
| 15.0 | 0.99828 | 1.61e-7 | 0.99789 | 0.97586 | 1.72e-3 |
| 40.0 | 0.99975 | 4.84e-9 | 0.99970 | 0.98669 | 3.38e-5 |
| 100.0 | 0.99996 | 3.07e-10 | 0.99995 | 0.98899 | 4.69e-7 |

(The counter-rotating $(+,+)$ piece drops rapidly with $T_H\Delta u$, and Gaussian converges exponentially to $\Delta u_{\text{eff}} C_{\text{HBT}}^{(0)}$ while top-hat exhibits the expected $O(1/(T_H\Delta u))$ edge tail.)

---

## 3. Part B — Leading Gravitational Corrections & Near-Extremal RN Analysis

### 3.1 Thermodynamic Coefficients (SymPy-Verified from Christodoulou–Ruffini Mass Formula)

From $M^2 = \frac{(G_N S/\pi + G_N Q^2)^2}{4 G_N^2 (G_N S/\pi)} + \frac{J^2}{G_N S/\pi}$ (with $G_N S/\pi = r_+^2$ at $J=0$):
$$C_Q \equiv \left(\frac{\partial M}{\partial T_H}\right)_Q = \frac{2\pi r_+^2(r_+^2 - G_N Q^2)}{G_N(3G_N Q^2 - r_+^2)}, \qquad I \equiv \left.\left(\frac{\partial J}{\partial \Omega_H}\right)\right|_{J=0} = M r_+^2 = \frac{r_+(r_+^2 + G_N Q^2)}{2G_N}.$$
- $C_Q$ changes sign at the Davies point $q = \sqrt{3}/2 \approx 0.8660$: Schwarzschild gives $C = -8\pi G_N M^2$; near-extremal RN gives $C_Q \simeq 4\pi^2 r_0^3 T_H/G_N = 4\pi/g$.
- $I$ is positive and smooth everywhere (identical at fixed $(S,Q)$, $(M,Q)$, and $(T_H,Q)$ at $J=0$): Schwarzschild gives $I = 4 G_N^2 M^3$; extremal RN gives $I = r_0^3/G_N = \sqrt{G_N} Q^3$, matching `2003.02860` Eq. (2.43) ($M_0(Q,j) = M_0(Q,0) + \frac{G_N}{2r_0^3}j(j+1)$). Hence $\frac{1}{I T_H} = \frac{G_N}{r_0^3 T_H} = \pi g$ in near-extremal RN!
- For a neutral scalar, $n_B(\omega)$ carries zero $\Phi_H$ chemical potential; $\delta Q$ enters only via $T_H(M,Q)$ and $\Gamma_\ell(\omega;M,Q)$, and $Q(\partial P/\partial Q)_M$ is reported in `data_part_b.json` (zero at $q=0$; dominated by $Q\partial_Q T_H$ as $q\to 1$).

### 3.2 (i) $\ell = 0$ Mass/Temperature Fluctuations & Retarded Backreaction

Two distinct physical setups must be kept sharply separated:
1. **Canonical / Schwarzian thermal ensemble (`2607.12989` Eq. (6.23) generalized to all $\ell$ with exact greybody factors):** With $\langle (\delta T_H)^2\rangle = T_H^2 / C_Q$ (thermodynamically stable for $C_Q > 0$, i.e. $q > \sqrt{3}/2$; formal saddle continuation for $q < \sqrt{3}/2$),
   $$\delta_M^{\text{can}} \langle E(\hat n_1) E(\hat n_2)\rangle_c = \frac{(\Delta u)^2}{(4\pi)^2 C_Q}\left[T_H\left(\frac{\partial P}{\partial T_H}\right)_Q\right]^2, \qquad T_H\left(\frac{\partial P}{\partial T_H}\right)_Q = \underbrace{\sum_\ell (2\ell+1)\int_0^\infty\frac{d\omega}{2\pi}\frac{\omega^2}{T_H}\Gamma_\ell n_B(1+n_B)}_{n_B\text{-derivative}} + \underbrace{C_Q\sum_\ell (2\ell+1)\int_0^\infty\frac{d\omega}{2\pi}\omega\left(\frac{\partial\Gamma_\ell}{\partial M}\right)_{\omega,Q} n_B}_{\text{greybody-derivative}}.$$
   - Exact consistency with `2607.12989` Eq. (6.23): for $s$-wave near-extremal RN ($\Gamma_0 = 4\omega^2 r_0^2$), $T_H\partial_{T_H}\ln\Gamma_0|_Q = 4\pi r_0 T_H \to 0$ and $[T_H\partial_{T_H} P]_Q = 4P$, giving $\delta_M^{\text{can}} c_0 / F_0^2 \simeq 16/C_Q = (4/\pi)g$, and $\delta_M^{\text{can}} c_0 / c_0^{(0)} \simeq \frac{4}{\pi \cdot 0.9648} g(T_H\Delta u) = 1.320\,g(T_H\Delta u)$ (for $\Delta u_{\text{eff}}=\Delta u$).
   - **Schwarzschild greybody cancellation:** Since $P \propto M^{-2} \propto T_H^2$, $T_H dP/dT_H = 2P$ exactly: the $n_B$-derivative gives $+4P$ (numerically $+3.9508 P$ at $\ell_{\max}=5, x_{\max}=22$ with exact $dP/dM$ cross-check error $0.0\times 10^0$) and the greybody derivative gives $-2P$ ($-1.9505 P$; sum $= 2.00035 P$).
2. **Microcanonical isolated evaporating black hole (fixed $M_0$, causal retarded backreaction):** Emitting total energy fluctuation $\delta H(u_1)$ in $u_1 < u_2$ shifts $M(u_2) = M_0 - H_{\text{rad}}(<u_2)$, yielding (verified by Itô variance of $dM = -P(M)dt - \sqrt{v_H}dW_t$: $\mathrm{Var}(H_\Delta) = v_H\Delta u - P'(M_0)v_H(\Delta u)^2 + \cdots$):
   $$\delta_M^{\text{mc}} \langle E(\hat n_1) E(\hat n_2)\rangle_c = -\frac{(\Delta u)^2}{(4\pi)^2}\left(\frac{\partial P}{\partial M}\right)_Q v_H, \qquad v_H = v_H^{\text{shot}} + v_H^{\text{HBT}}.$$
   Unlike $\delta_M^{\text{can}}$, this is smooth and finite across the Davies point $q = \sqrt{3}/2$! It is **positive** for $q < \sqrt{3}/2$ (runaway heating; Schwarzschild: $\delta_M^{\text{mc}} c_0 / F_0^2 = +0.3053/(G_N M^2)$) and **negative** for $q > \sqrt{3}/2$ (cooling anti-correlation; near-extremal RN: $\delta_M^{\text{mc}} c_0/c_0^{(0)} \simeq -1.264\,g(T_H\Delta u)$).
3. **Static $O(\Delta u / C_Q)$ temperature-fluctuation shift of $c_L^{(0)}$:** Averaging $C_{\text{HBT}}^{(0)}(\theta_{12}; T_H+\delta T_H)$ over $\langle(\delta T_H)^2\rangle = T_H^2/C_Q$ gives $\delta_M^{\text{HBT}} c_L = \frac{T_H^2}{2C_Q}\left(\frac{\partial^2 c_L^{(0)}}{\partial T_H^2}\right)_Q$. On Schwarzschild ($c_L^{(0)} \propto T_H^3$), this gives exactly $\frac{3}{C} = -\frac{3}{8\pi G_N M^2} = -0.119366/(G_N M^2)$ for all $L$ (numerically $-0.11937$). On near-extremal RN ($c_0^{(0)}\propto T_H^7$), it gives $\frac{21}{C_Q} = \frac{21}{4\pi} g = 1.6711\,g$ (numerically $+1.6246\,g$ at $q=0.999$). *Caveat:* as verified in `data_checks.json` (`bkk_624_vs_static`), the full one-loop two-point function of `2607.12989` Eq. (6.24) matches the leading $+2(\pi T_H u_{12})^2 G_0$ large-$u_{12}$ tail of $\frac{1}{2C_Q}T_H^2\partial_{T_H}^2 G_0$, but contains additional dynamical Schwarzian/KMS terms at $T_H u_{12}\sim O(1)$.

### 3.3 (ii) $\ell = 1$ Polar Black-Hole Momentum Recoil: $O(G_N)$ Dipole and $O(G_N^2)$ Quadrupole

When Hawking radiation carries momentum $\delta\vec P_{\text{rad}}(u_1)$ in $u_1 < u_2$, 3-momentum conservation gives the black hole a recoil velocity $\delta\vec v_{\text{BH}}(u_2) = -\frac{1}{M}\int_{u_0}^{u_2} du_1\int d\Omega_1'\,\hat n_1'\,\mathcal{F}(u_1,\hat n_1')$. Under a Bondi Lorentz boost at $\mathcal{I}^+$ with Doppler factor $D = [\gamma(1-\vec v\cdot\hat n)]^{-1}$, the rescaled field $\Phi$ has conformal weight $1$, so $r^2 T_{uu} = (\partial_u\Phi)^2$ transforms as
$$D^4(\hat n;\vec v) = \frac{(1 - v^2)^2}{(1 - \vec v\cdot\hat n)^4} = 1 + 4\vec v\cdot\hat n + \left(\frac{4}{3} + \frac{20}{3}P_2(\hat n\cdot\hat v)\right)v^2 + O(v^3)$$
(at $O(v)$, comprising $+3\vec v\cdot\hat n$ from lab-time aberration/Doppler shift and $+1\vec v\cdot\hat n$ from the retarded-time window boundary shift $u = t - \hat n\cdot\vec x_{\text{BH}}(t)$; in a lab $t$-window, $\gamma^{-1} D^3 = 1 + 3\vec v\cdot\hat n + 4 P_2(\hat n\cdot\hat v)\,v^2 + O(v^3)$).

1. **Exact adiabatic $O(G_N, (\Delta u)^2)$ dipole ($L=1$):** Correlating with $\mathcal{F}(u_1,\hat n_1)$ projects out $v_H^{(1)} = v_H^{\text{shot}} + a_1^{(0)}$:
   $$\delta_{\text{recoil}} \langle E(\hat n_1) E(\hat n_2)\rangle_c = -\frac{(\Delta u)^2}{(4\pi)^2}\,\frac{4P}{M}\,v_H^{(1)}\,P_1(\cos\theta_{12}).$$
   **Independent verification:** A continuous-time relativistic Monte Carlo simulation of a recoiling isotropic emitter (`extra_checks.py`, $N = 8\times 10^4$ trials, $x = P\Delta u/M = 0.04$, $1\sigma$ statistical uncertainty $\sqrt{2/(3N)}/x = 0.072$) measures the coefficient of $-(P/M)v_H^{(1)}(\Delta u)^2$ in $\mathrm{Var}(\vec P_{\text{rad}})$ as **$1.005 \pm 0.072$** in a lab $t$-window (leading analytic $1.000$, $O(x)$-corrected $0.973$; $0.44\sigma$ difference) and **$1.333 \pm 0.072$** in a Bondi $u$-window (leading analytic $4/3 = 1.333$, $O(x)$-corrected $1.286$; $0.66\sigma$ difference). A separate paired boundary diagnostic verified `E[P_e·x(T)]/(P/6 E[x(T)^2]) = 0.9976`, `E[P_l·x(T)]/(P/6 E[x(T)^2]) = 1.0042`, and `2 E[P_t·dP]/denom = 0.3379` (exact `1/3`).
2. **Dominant $O(G_N^2, (\Delta u)^2)$ kinematic $v^2$ recoil quadrupole ($L=2$):** A single emitted quantum of energy $\omega_1$ along $\hat n_1$ imparts $\delta\vec v_1 = -(\omega_1/M)\hat n_1$, which induces an $O(v^2)$ quadrupole $\frac{20}{3}(\omega_1^2/M^2) P_2(\cos\theta_{12}) F_0$ at $u_2 > u_1$. Integrating over $u_1 < u_2$ and adding $u_2 < u_1$ gives (along with the isotropic piece $+\frac{4}{3}\frac{(\Delta u)^2}{(4\pi)^2}\frac{P}{M^2} w_3^{\text{shot}}$):
   $$\delta_{\text{rec}}^{(v^2)} c_2 = \frac{(\Delta u)^2}{(4\pi)^2}\,\frac{20}{3}\,\frac{P}{M^2}\,w_3^{\text{shot}}, \qquad w_3^{\text{shot}} \equiv \sum_{\ell=0}^\infty (2\ell+1)\int_0^\infty\frac{d\omega}{2\pi}\,\omega^3\Gamma_\ell(\omega) n_B(\omega).$$
   (In a lab $t$-window, $20/3 \to 4$; subleading 3-point HBT/shot-noise contractions are suppressed by $O(v_H^{\text{HBT}}/v_H^{\text{shot}}) \sim 1\%$ on Schwarzschild and $O((r_0 T_H)^2)$ in near-extremal RN.) Using $w_3^{\text{shot}} \simeq \frac{16\pi^5}{63} r_0^2 T_H^6$, $P \simeq \frac{2\pi^3}{15} r_0^2 T_H^4$, and $M^{-2} \simeq \pi^2 g^2 r_0^4 T_H^2$, the exact near-extremal limit is:
   $$\frac{\delta_{\text{rec}}^{(v^2)} c_2}{F_0^2 (\Delta u)^2} \simeq \frac{800\pi^4}{63}\,g^2 (r_0 T_H)^4 = 1236.94\,g^2 (r_0 T_H)^4, \qquad \frac{\delta_{\text{rec}}^{(v^2)} c_2}{c_2^{(0)} T_H\Delta u} \simeq 0.009435\,\frac{g^2}{(r_0 T_H)^4}.$$
   This beats $c_2^{(0)}$ inside $1/T_H \ll \Delta u \ll t_{\text{cool}}$ whenever $S_0^{-1} \ll r_0 T_H \ll S_0^{-1/7}$ (a vastly wider regime than $S_0^{-1/3}$ for $\delta_{\text{rot}}^{(O(g^2))} c_2$).

### 3.4 Table 5: Mass Backreaction, Recoil Dipole & Crossover Windows (`data_part_b.json`)

All entries quote dimensionless coefficients at $\Delta u_{\text{eff}} = \Delta u$, with explicit powers of $G_N M^2$ shown in the column headers.

| $q$ | $C_Q/(G_N M^2)$ | $\frac{T_H\partial_{T_H}P}{P}$ | $\frac{\delta_M^{\text{can}}c_0}{F_0^2}(G_N M^2)$ | $\frac{\delta_M^{\text{mc}}c_0}{F_0^2}(G_N M^2)$ | $\frac{\delta_{\text{recoil}}c_1}{\delta_M^{\text{mc}}c_0}$ | $\frac{\delta_{\text{recoil}}c_1}{c_1^{(0)}}\frac{G_N M^2}{T_H\Delta u}$ | $T_H\Delta u_*^{\text{rec}}/(G_N M^2)$ | $\frac{\Delta u_*^{\text{rec}}}{t_{\text{cool}}}(G_N M^2)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.000 | -25.133 | +2.0004 | -0.1592 | +0.3053 | -1.9756 | -1.071e+1 | 9.335e-2 | 5.24e-4 |
| 0.500 | -25.882 | +1.7652 | -0.1204 | +0.2626 | -2.2956 | -1.389e+1 | 7.200e-2 | 2.44e-4 |
| 0.800 | -48.255 | -0.8277 | -0.0142 | -0.0673 | +8.6244 | -3.085e+1 | 3.242e-2 | 1.94e-4 |
| 0.900 | +44.040 | +9.0148 | +1.8453 | -0.8297 | +0.6535 | -7.321e+1 | 1.366e-2 | 1.07e-4 |
| 0.950 | +8.997 | +5.3959 | +3.2361 | -2.5492 | +0.1918 | -2.070e+2 | 4.832e-3 | 4.29e-5 |
| 0.990 | +1.608 | +4.9726 | +15.381 | -14.469 | +0.0223 | -2.914e+3 | 3.432e-4 | 2.15e-6 |
| 0.999 | +0.3367 | +4.4459 | +58.702 | -56.288 | +0.0020 | -9.321e+4 | 1.073e-5 | 1.82e-8 |

*(Note: $t_{\text{cool}} = (M - M_{\text{ext}})/P$ for $q>0$ and $t_{\text{evap}} = M/(3P)$ for $q=0$; for $q=0$, $T_H t_{\text{evap}} = 178.30\,G_N M^2$. The pole at $q = \sqrt{3}/2 \approx 0.866$ causes $T_H\partial_{T_H}P/P$ to flip sign across $q=0.800\to 0.900$, while $\delta_M^{\text{mc}} c_0$ and $\delta_{\text{recoil}} c_1$ vary completely smoothly.)*

### 3.5 (iii) $\ell = 1$ Axial Rotational / Frame-Dragging Fluctuations (Exact Slow-Rotation Kerr–Newman)

For a slowly rotating Kerr–Newman black hole with angular velocity $\vec\Omega_H = \Omega_H \hat e$ ($\langle \Omega_{H,i}\Omega_{H,j}\rangle = \frac{T_H}{I}\delta_{ij}$, $I = M r_+^2$), the scalar ($s=0$) Teukolsky radial equation for $u(r) = \sqrt{r^2+a^2}R(r)$ is (SymPy-verified):
$$\frac{d^2 u}{dr_*^2} + \left[\left(\omega - \frac{a m}{r^2+a^2}\right)^2 - \frac{\Delta}{\rho^4}\lambda_{\ell m} - \frac{\Delta}{\rho^8}\Big((a^2 r + r^3)\Delta' + (a^2 - 2r^2)\Delta\Big)\right]u = 0,$$
with $\Delta = r^2 - 2Mr + a^2 + Q^2$, $\rho^2 = r^2 + a^2$, $\lambda_{\ell m} = \ell(\ell+1) + a^2\omega^2\big(1 - \frac{2\ell^2+2\ell-2m^2-1}{(2\ell-1)(2\ell+3)}\big) - 2am\omega + O(a^4)$. Writing $F_{\ell m}(\omega;\Omega_H) \equiv \Gamma_{\ell m}(\omega;\Omega_H) n_B(\omega - m\Omega_H) = F_\ell^{(0)} + m\Omega_H F_\ell^{(1)} + \Omega_H^2(F_\ell^{(2,0)} + m^2 F_\ell^{(2,2)}) + O(\Omega_H^3)$ (exact quadratic $m$-dependence verified numerically at $\ell=2, m=0,1,2$ to $7.5\times 10^{-5}$ at $\epsilon_a = 5\times 10^{-3}$ and $4.8\times 10^{-6}$ at $\epsilon_a = 1.25\times 10^{-3}$; superradiance $\Gamma_{11} < 0$ verified at $\omega < \Omega_H$):

- **Parity rule:** $\sum_m m |Y_{\ell m}(\hat n)|^2 = 0$, so $\delta^{(1)}\langle E(\hat n)\rangle_{\vec\Omega_H} = 0$ identically; there is **no** $O(G_N^1)$ $(\Delta u)^2$ rotational correlation.
- **$O(G_N^1)$ ($O(g^1)$), $O(\Delta u)$ rotational HBT shift:** Using the exact $SO(3)$-averaged identities $\langle \sum_m m Y_{\ell m}(\hat n_1) Y_{\ell m}^*(\hat n_2) (\cdots)\rangle$ and $\langle m^2\rangle = \frac{1}{3}\ell(\ell+1)$:
  $$\delta_{\text{rot}}^{\text{HBT}} C_{\text{HBT}}(\theta_{12}) = \Delta u_{\text{eff}}\,\frac{T_H}{I}\int_0^\infty\frac{d\omega}{2\pi}\,\omega^2\Big\{2\mathcal{G}_0(\omega,\theta_{12})\mathcal{G}_2(\omega,\theta_{12}) + \sin^2\theta_{12}\,[\mathcal{G}_1(\omega,\theta_{12})]^2\Big\},$$
  with $\mathcal{G}_0 = \sum_\ell\frac{2\ell+1}{4\pi}F_\ell^{(0)} P_\ell$, $\mathcal{G}_1 = \sum_{\ell\ge 1}\frac{2\ell+1}{4\pi}F_\ell^{(1)} P_\ell'$, and $\mathcal{G}_2 = \sum_\ell\frac{2\ell+1}{4\pi}[3F_\ell^{(2,0)} + \ell(\ell+1)F_\ell^{(2,2)}]P_\ell$. Crucially, in the **fixed-$(M, Q)$** ensemble, turning on spin lowers $T_H(M,Q,a)$ at $O(\Omega_H^2)$ by the exact SymPy-verified factor
  $$t_{2,\text{rel}} \equiv \left.\frac{1}{T_H}\frac{\partial T_H}{\partial(\Omega_H^2)}\right|_{M,Q} = -\frac{r_+^2(G_N^2 Q^4 + r_+^4)}{(r_+^2 - G_N Q^2)^2} \qquad \Big(-4(G_N M)^2\text{ at }q=0,\; \simeq -\frac{1}{8\pi^2 T_H^2}\text{ as }q\to 1\Big),$$
  which adds $\Gamma_\ell^{(0)}(-x n_B'(x))\,t_{2,\text{rel}}$ to $F_\ell^{(2,0)}$ (absent at fixed $(T_H, Q)$ where $\delta T_H = 0$!). At $q = 0.999$, $t_{2,\text{rel}} = -273.54\,(G_N M)^2$ (vs $-1/(8\pi^2 T_H^2) = -297.95$), reversing the sign of $\delta_{\text{rot,MQ}}^{\text{HBT}} c_2/c_2^{(0)}$ from $+62.65$ to $-7.317$. (Exact mode-sum variance cross-check error $\le 3.6\times 10^{-16}$ across all $q$!)
- **$O(G_N^2)$ ($O(g^2)$), $O((\Delta u)^2)$ pure quadrupole:** Using $\sum_m m^2 |Y_{\ell m}(\theta,0)|^2 = \frac{2\ell+1}{4\pi}\frac{\ell(\ell+1)}{2}\sin^2\theta$ and Gaussian Wick contraction $\langle \Omega_i\Omega_j\Omega_k\Omega_l\rangle_c = (T_H/I)^2(\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk})$,
  $$\delta_{\text{rot}}^{(O(g^2))}\langle E(\hat n_1) E(\hat n_2)\rangle_c = \frac{4}{3}(\Delta u)^2\left(\frac{T_H}{I}\right)^2\mathcal{A}^2\,P_2(\cos\theta_{12}) + 6(\Delta u)^2\left(\frac{T_H}{I}\right)^2\mathcal{B}^2,$$
  where $\mathcal{A} = \frac{1}{4\pi}\sum_{\ell\ge 1}\frac{(2\ell+1)\ell(\ell+1)}{2}\int_0^\infty\frac{d\omega}{2\pi}\,\omega F_\ell^{(2,2)}(\omega)$.
  In the **near-extremal RN limit**, using $\Gamma_{1m}^{\text{KN}} \simeq \frac{1}{9} r_+^2 (r_+ - r_-)^2 \omega^3(\omega - m\Omega_H)[1 + (\frac{\omega - m\Omega_H}{2\pi T_H})^2]$, the greybody shift modifies the integrand from $n_B$-only $20J(3)+42J(5) = 1/6$ to full $12(J(3)+J(5)) = 31/420$ (exact ratio **$\frac{31}{70} = 0.442857$**!), giving the exact closed-form limit:
  $$\frac{\mathcal{A}_{\text{ext}}\,T_H^2}{F_0} = \frac{248\pi^2}{21}\,(r_0 T_H)^4 = 116.5553\,(r_0 T_H)^4, \qquad \frac{\delta_{\text{rot}}^{(O(g^2))} c_2}{c_2^{(0)}} \simeq 1.364\,g^2\,(T_H\Delta u).$$

### 3.6 Table 6: Rotational Sector, $O(v^2)$ Recoil Quadrupole & Shockwave Partial Waves (`data_part_b.json`)

*(Fixed-$(T_H,Q)$ is the grand-canonical ensemble; fixed-$(M,Q)$ includes both the $O(\Omega_H^2/T_H^2)$ shift of $(r_+ - r_-)$ and the $t_{2,\text{rel}}$ temperature shift in $n_B$, while $\mathcal{A}$ agrees to $0.002\%$ between the two at $q=0.999$.)*

| $q$ | $\frac{1}{IT_H}/g$ | $\frac{\mathcal{A}_{\text{MQ}} T_H^2}{F_0}$ | $\frac{\mathcal{A}_{\text{MQ}}}{\mathcal{A}_{n_B}}$ | $\frac{\delta_{\text{rot,MQ}}^{\text{HBT}} c_2}{c_2^{(0)}} G_N M^2$ | $\frac{\delta_{\text{rot,TQ}}^{\text{HBT}} c_2}{c_2^{(0)}} G_N M^2$ | $\frac{\delta_{\text{rot}}^{(g^2)} c_2}{c_2^{(0)}}\frac{(G_N M^2)^2}{T_H\Delta u}$ | $\frac{\delta_{\text{rec}}^{(v^2)} c_2}{c_2^{(0)}}\frac{(G_N M^2)^2}{T_H\Delta u}$ | $\frac{\delta_{\text{rec}}^{(v^2)} c_2}{\delta_{\text{rot}}^{(g^2)} c_2}$ | $\frac{T_H\Delta u_*^{(v^2)}}{(G_N M^2)^2}$ | $\mu^2 = 2\kappa r_+$ | $h_1/h_0$ | $h_2/h_0$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.000 | — | 2.8716e-2 | 0.5413 | +1.0061 | +1.3669 | 6.8458 | 3.0213e+1 | 4.413 | 3.310e-2 | 1.00000 | 0.33333 | 0.14286 |
| 0.500 | 0.1128 | 2.3102e-2 | 0.5381 | +1.0520 | +1.2602 | 8.9481 | 4.5441e+1 | 5.078 | 2.201e-2 | 0.92820 | 0.31699 | 0.13397 |
| 0.800 | 0.6283 | 1.1537e-2 | 0.5324 | +0.9992 | -2.6330$^*$ | 18.765 | 1.6696e+2 | 8.898 | 5.990e-3 | 0.75000 | 0.27273 | 0.11111 |
| 0.900 | 1.1108 | 5.1120e-3 | 0.5286 | +0.5118 | +18.233$^*$ | 38.385 | 7.8641e+2 | 2.049e+1 | 1.272e-3 | 0.60714 | 0.23287 | 0.09189 |
| 0.950 | 1.5642 | 1.6791e-3 | 0.5240 | -0.8243 | +13.445 | 87.299 | 6.8338e+3 | 7.828e+1 | 1.463e-4 | 0.47590 | 0.19221 | 0.07349 |
| 0.990 | 2.3412 | 4.4177e-5 | 0.4889 | -4.6888 | +23.709 | 484.53 | 4.9728e+6 | 1.026e+4 | 2.011e-7 | 0.24726 | 0.11003 | 0.03958 |
| 0.999 | 2.8698 | 3.0693e-7 | 0.4524 | -7.3174 | +74.111 | 3099.0 | 8.2366e+9 | 2.658e+6 | 1.214e-10 | 0.08559 | 0.04104 | 0.01406 |

*($^*$Near the Davies point $q = \sqrt{3}/2 \approx 0.866$, where $m_2, r_2$ at fixed $(T_H, Q)$ have a pole. At $q = 0.999$, $g = 48.969/(G_N M^2)$, so $\delta_{\text{rot,TQ}}^{\text{HBT}} c_2 / c_2^{(0)} = +1.513\,g$, $\delta_{\text{rot,MQ}}^{\text{HBT}} c_2 / c_2^{(0)} = -0.149\,g$, $\delta_{\text{rot}}^{(g^2)} c_2 / c_2^{(0)} = 1.292\,g^2(T_H\Delta u)$, and $\delta_{\text{rec}}^{(v^2)} c_2 / (c_2^{(0)} T_H\Delta u) = 0.006182\,g^2/(r_0 T_H)^4$, with $\Delta u_*^{(v^2)}/t_{\text{cool}} = 2.062\times 10^{-13}\,G_N M^2$. On Schwarzschild, $\Delta u_*^{(v^2)}/t_{\text{evap}} = 1.856\times 10^{-4}\,G_N M^2 \gg 1$.)*

**Part B convergence check (`x_max=26, N_w=48, l_max+2` vs PROD):**
- $q=0.0$: $T_H\partial_{T_H}P$: $1.48799\times 10^{-4}$ vs $1.48772\times 10^{-4}$ (0.018%); $\delta_{\text{recoil}} c_1$: $-2.11321\times 10^{-11}$ vs $-2.11326\times 10^{-11}$ (0.002%); $w_3^{\text{shot}}$: rel diff $1.74\times 10^{-5}$; $\mathcal{A}_{\text{MQ}}$: $1.07371\times 10^{-4}$ vs $1.07314\times 10^{-4}$ (0.053%); $\delta_{\text{rot,MQ}}^{\text{HBT}} c_2$: $5.61795\times 10^{-12}$ vs $5.57460\times 10^{-12}$ (0.78%, including $t_{2,\text{rel}}$).
- $q=0.99$: $T_H\partial_{T_H}P$: $5.37116\times 10^{-6}$ vs $5.37118\times 10^{-6}$ (0.0004%); $\delta_{\text{recoil}} c_1$: $-2.38228\times 10^{-15}$ vs $-2.38229\times 10^{-15}$ (0.0005%); $w_3^{\text{shot}}$: rel diff $1.59\times 10^{-5}$; $\mathcal{A}_{\text{MQ}}$: $1.27709\times 10^{-8}$ vs $1.28396\times 10^{-8}$ (0.53%); $\delta_{\text{rot,MQ}}^{\text{HBT}} c_2$: $-2.14043\times 10^{-20}$ vs $-2.14087\times 10^{-20}$ (0.021%, including $t_{2,\text{rel}}$).

### 3.7 (iv) Dray–'t Hooft Horizon Shockwave & Bulk $2\to 2$ Graviton Exchange

1. **Exact RN Dray–'t Hooft equation (SymPy-verified including background $T_{\mu\nu}^{\text{EM}}$):** For $ds^2 = -2A(UV)\,dU\,dV + 2A(UV)h(\Omega)\delta(U)\,dU^2 + r(UV)^2 d\Omega_2^2$, the linearized Einstein–Maxwell equation gives $T_{UU}^{\text{EM},(1)} = -2h\delta(U) T_{UV}^{\text{EM},(0)}$, cancelling the $A'(0)/A(0)$ term in $R_{UU}^{(1)}$ and leaving
   $$\big(-\Delta_{S^2} + 2\kappa r_+\big) h(\Omega) = \frac{8\pi G_N}{A(0)}(-p_U)\,\delta^{(2)}(\Omega-\Omega'), \qquad \mu^2 = 2\kappa r_+ = 4\pi r_+ T_H = 1 - \frac{G_N Q^2}{r_+^2} = \frac{r_+-r_-}{r_+}.$$
   In spherical harmonics ($\delta^{(2)}(\Omega-\Omega') = \sum_{L=0}^\infty \frac{2L+1}{4\pi} P_L(\cos\theta_{12})$), $h(\Omega) = \frac{2G_N(-p_U)}{A(0)}\sum_{L=0}^\infty \frac{2L+1}{L(L+1)+4\pi r_+ T_H} P_L(\cos\theta_{12})$. Setting the near-horizon $\mathrm{AdS}_2$ scale $A(0) = 2r_0^2$ and $p_U p_V = \frac{\omega_1\omega_2}{4\pi^2 T_H^2} e^{2\pi T_H\Delta t}$, the Legendre-expanded eikonal phase shift $\delta_{\text{eik}}(\theta_{12}) = \sum_{L=0}^\infty \delta_{\text{eik}}(L)\,P_L(\cos\theta_{12})$ has coefficients
   $$\delta_{\text{eik}}(L) = \frac{G_N\omega_1\omega_2}{4\pi^2 r_0^2 T_H^2}\,\frac{2L+1}{L(L+1) + 4\pi r_0 T_H}\,e^{2\pi T_H\Delta t}.$$
   - $L=0$: $\delta_{\text{eik}}(0) = g\,\frac{\omega_1\omega_2}{16\pi^2 T_H^2} e^{2\pi T_H\Delta t}$ (reproducing BKK's $g = G_N/(\pi r_0^3 T_H)$ coupling!).
   - $L \ge 1$: $\delta_{\text{eik}}(L) \simeq g\,\frac{4\pi r_0 T_H\,(2L+1)}{L(L+1)}\cdot\frac{\omega_1\omega_2}{16\pi^2 T_H^2}e^{2\pi T_H\Delta t}$ — **not** enhanced by $1/(r_0 T_H)$! (And in the equal-time outgoing energy correlator $\langle E(\hat n_1) E(\hat n_2)\rangle_c$, there is no trans-Planckian $e^{2\pi T_H\Delta t}$ collision factor.)
2. **Bulk $2\to 2$ tree-level graviton exchange:** For plane-wave asymptotic states $|p_1, p_2\rangle$, the $O(G_N)$ in-in commutator $\langle p_1,p_2|[E_1 E_2, T]|p_1,p_2\rangle = 0$ identically because $E(\hat n_i)$ is diagonal in momentum eigenstates. In flat space, two outgoing massless quanta created at $(u_1, \vec 0)$ and $(u_2, \vec 0)$ with $u_1 \neq u_2$ never cross each other's retarded creation lightcone ($r = t - u_i$), leaving only the static Coulomb/recoil fields of the source already accounted for in $\ell=0$ mass backreaction and $\ell=1$ polar recoil (plus real $2\to 2$ scattering at $O(G_N^2)$). In curved Schwarzschild/RN backgrounds, backscattering off curvature yields a finite-size $O(G_N)$ bulk graviton-exchange 1-loop in-in contribution (analogous to `2412.05267` for the 1-point spectrum) scaling as $O\big((G_N T_H/r_+)\,\Delta u\,T_H^3\big) = O\big((G_N M^2)^{-1} \Delta u\,T_H^3\big)$ on Schwarzschild and $O\big(g(r_0 T_H)^2 \Delta u\,T_H^3\Gamma_0^2\big)$ on near-extremal RN — suppressed relative to both the free-field HBT term and the $O(g)$ thermodynamic terms, and **not** computed here in Regge–Wheeler/Zerilli gauge.

---

## 4. Explicit Scope, Assumptions & What Remains Open

**Rigorously derived / numerically converged here:**
1. Exact free-field baseline $\langle E(\hat n_1) E(\hat n_2)\rangle_c^{(0)}(\theta_{12})$ and Legendre coefficients $c_L^{(0)}$ ($L\le 10$) for a minimally coupled massless scalar on 4D Schwarzschild and RN ($q \in [0, 0.999]$), with exact near-extremal $\zeta$-function asymptotics and 7–10 digit convergence.
2. Exact $O(G_N)$ $\ell=0$ mass/temperature backreaction (both canonical/Schwarzian matching `2607.12989` Eq. (6.23) and microcanonical retarded backreaction) including exact $d\Gamma_\ell/dM$ across all $\ell$.
3. Exact adiabatic $O(G_N)$ $\ell=1$ polar momentum-recoil dipole $\delta_{\text{recoil}} c_1$ in the Bondi $u$-window (confirmed by continuous-time relativistic Monte Carlo within $<0.7\sigma$) and its exact crossover window $\Delta u_*$, plus the dominant $O(G_N^2, (\Delta u)^2)$ single-photon $O(v^2)$ kinematic recoil quadrupole $\delta_{\text{rec}}^{(v^2)} c_2$ and its exact $\frac{800\pi^4}{63}\,g^2(r_0 T_H)^4$ limit.
4. Exact slow-rotation Kerr–Newman rotational-fluctuation results for both the $O(G_N\,\Delta u)$ HBT shift (confirming the $1/(I T_H) = \pi g$ enhancement at fixed $(T_H,Q)$ and the $t_{2,\text{rel}}$ sign reversal at fixed $(M,Q)$) and the $O(G_N^2\,(\Delta u)^2)$ pure $P_2(\cos\theta_{12})$ quadrupole (with exact $(248\pi^2/21)(r_0 T_H)^4$ limit and $31/70$ greybody reduction).
5. Exact RN Dray–'t Hooft shockwave equation and partial-wave decomposition proving parametric separation between $L=0$ and $L\ge 1$.

**Still open / caveats:**
- Complete 4D curved-space in-in one-loop bulk graviton-exchange evaluation of $\langle E(\hat n_1) E(\hat n_2)\rangle_c$ in Regge–Wheeler/Zerilli gauge (including curved-space backscattering of the exchanged graviton and dynamical Schwarzian corrections at $T_H u_{12}\sim O(1)$ beyond static $\delta T_H$, as seen in `2607.12989` Eq. (6.24)).
- Complete $O(G_N^2)$ evaluation at $L=2$ beyond the leading adiabatic single-photon $O(v^2)$ kinematic recoil $\delta_{\text{rec}}^{(v^2)} c_2$ and rotational quadrupole $\delta_{\text{rot}}^{(O(g^2))} c_2$ (specifically: real $2\to 2$ gravitational scattering in the bulk, curved-space radiation reaction / finite-size recoil corrections, and subleading 3-point HBT+shot-noise recoil contractions).
- Extension from minimally coupled massless scalar to photons ($s=1$) and gravitons ($s=2$), and to massive/charged radiation (where $\Phi_H \delta Q$ enters $n_B(\omega - e\Phi_H)$ directly!).
- Near-Davies-point ($|q - \sqrt{3}/2| \ll 1$) non-perturbative evaluation where fixed-$(T_H, Q)$ expands around a singular heat capacity.
- Note on `rot_sector` ensemble: $\langle J_i J_j\rangle = I T_H \delta_{ij}$ holds in the grand-canonical / `2003.02860` $(2j+1)^2$ thermal ensemble (in a fixed-$j=0$ pure collapse state with no bath, $\langle J_i J_j\rangle$ starts from zero and grows by random walk as $D_J u_0\,\delta_{ij}$, entering $\langle E_1 E_2\rangle_c$ at $O(G_N^2)$).
- Weakest numerical/analytic step: the adiabatic/semiclassical treatment of the $\ell=1$ polar recoil in the Bondi $u$-window uses the asymptotic BMS boost $D^4$ and assumes $1/T_H \ll \Delta u \ll t_{\text{evap}}$ (neglecting $O(r_+/\Delta u)$ curved-space transient/finite-size effects during emission and $O(G_N^2)$ radiation reaction). Numerically, the least tight quantities are $\delta_{\text{rot,MQ}}^{\text{HBT}} c_2$ at $q=0.0$ ($0.78\%$ PROD vs REF diff), $\mathcal{A}_{\text{MQ}}$ at $q=0.99$ ($0.53\%$), and `d^2 c_0/dT_H^2` at $q=0.999$ (`dTH_dM_err = 1.5e-3`).

---

## 5. Files & Reproduction Command

Files in `submission/PC-011332/`:
- `greybody.py` — RN/Schwarzschild Regge–Wheeler Frobenius + DOP853 + asymptotic Hankel solver, analytic low-$\omega$ RN formula, and independent `mpmath` solver.
- `part_a_free_eec.py` — Part A computation, Wigner-$3j$ Legendre expansion, convergence tables, writes `data_part_a.json`.
- `part_b_grav_corr.py` — Part B computation (mass/charge derivatives, momentum recoil, slow-rotation Kerr–Newman Teukolsky solver, Dray–'t Hooft shockwave, convergence checks), writes `data_part_b.json`.
- `extra_checks.py` — Independent verification (resolved window-independence check, `mpmath` `dps=35` cross-check, low-$\omega$ `q=0.9999`, exact $\zeta$-function limits, BKK Eq. (6.24) comparison, KN `eps_a`/`m` stability, continuous-time Monte Carlo recoil check, SymPy shockwave check), writes `data_checks.json`.
- `data_part_a.json`, `data_part_b.json`, `data_checks.json` — All numerical outputs quoted above.
- `solution.md` — This document.

**Reproduction command (from repository root):**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-011332/part_a_free_eec.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-011332/part_b_grav_corr.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-011332/extra_checks.py
```
(Total runtime ~34 min on 1 CPU core: Part A ~11 min, Part B ~19 min, extra checks ~4 min.)
