# Can Relic Neutrinos Provide the Noise for Continuous Spontaneous Localization? (PC-006180)

## Verdict and Summary

**No, for the coupling classes examined under existing laboratory, astrophysical, and cosmological limits.** Within standard $\Lambda$CDM cosmology, none of the listed couplings of the active Cosmic Neutrino Background (C$\nu$B) to ordinary matter—under the cited experimental, astrophysical, and cosmological constraints—can supply the noise required for Continuous Spontaneous Localization (CSL) at the benchmark parameters $(\lambda_{\rm CSL}, r_C) = (10^{-16}\,\text{s}^{-1},\,10^{-7}\,\text{m})$ (or Adler's enhanced range $\lambda \sim 10^{-8\pm 2}\,\text{s}^{-1}$). This is a partial negative result covering the coupling classes analyzed below, not a proof for every conceivable coupling or modification of quantum mechanics.

Specifically, we establish and numerically verify **three independent obstructions** (with quadrature convergence to 11 significant digits and machine-precision KMS checks in [`cnub_csl_analysis.py`](cnub_csl_analysis.py) / [`results.json`](results.json)):

1. **Foundational (unitarity) obstruction (§2):** Any standard QFT interaction $\hat{H}_{\rm int} = \int d^3x\,\hat{\mathcal{O}}_\nu(\mathbf{x})\hat{\mathcal{O}}_m(\mathbf{x})$ is Hermitian and linear. Tracing out the C$\nu$B yields at most environmental decoherence (an improper mixture), never single-trajectory objective collapse. Even a classical *Hermitian* random potential with the exact CSL white-noise correlator reproduces the Lindblad master equation and heating rate while leaving every realization unitary. Moreover, the Hermitian C$\nu$B bath satisfies detailed balance with effective temperature $T_{\nu,0} = 1.945\,\text{K}$ (for massless $\nu_1$) and $T_{\rm eff} \simeq 26\,\text{mK}$ (for non-relativistic $\nu_3$ with $m_3 = 50\,\text{meV}$), so it **cools** solids at room temperature (and Earth's interior) rather than heating them indefinitely like white-noise CSL.
2. **Spatial correlation length and phonon-frequency obstruction (§3):** Evaluating the exact C$\nu$B Wightman noise kernel $S_{\mathcal{O}_\nu}(\mathbf{q},\omega)$ with frozen-out Fermi–Dirac momenta and Pauli blocking shows that both scattering ($|\omega| < |\mathbf{q}|$) and pair-annihilation ($\omega \ge \sqrt{\mathbf{q}^2+4m_i^2}$) channels require $\max(p,p') \ge |\mathbf{q}|/2$. At the CSL wavevector $q_C = r_C^{-1} = 1.973\,\text{eV}$ ($\hbar = c = k_B = 1$), every bilinear C$\nu$B operator is exponentially suppressed by $f(p_{\min}) \le 10^{-2556}$ (scattering) and $10^{-2559}$ (pair annihilation). A Yukawa/massive mediator propagator $[(q^2-\omega^2+m_{\rm med}^2)^2]^{-1}$ is monotonically decreasing in $q$ for $t$-channel scattering and can only *lengthen* the spatial correlation length beyond $r_{\rm corr} \sim (2\langle p_\nu\rangle)^{-1} \simeq 1.87\times 10^{-4}\,\text{m}$ ($\lambda_{\rm dB} = 2.35\,\text{mm}$), never shorten it to $10^{-7}\,\text{m}$. While Mishra, Vinante, and Singh (2018) correctly noted that $\langle E_1\rangle/h = 1.28\times 10^{11}\,\text{Hz}$ (which *does* evade keV X-ray bounds such as XENONnT 2026), that is the timelike energy of massless $\nu_1$; elastic scattering transfers $|\mathbf{q}| \lesssim 2\langle p_\nu\rangle$, where the longitudinal acoustic phonon frequency in Ge ($v_s = 5400\,\text{m/s}$) is only $\nu_L \simeq 4.60\,\text{MHz}$, and $\nu_3\bar\nu_3$ pair annihilation ($\simeq 24.2\,\text{THz}$) is strictly timelike and cannot excite single acoustic phonons.
3. **Amplitude and cryogenic bulk heating bounds across the listed coupling classes (§4):** Matching the standard CSL single-nucleon momentum diffusion $D_{pp}^{\rm (CSL)} = \frac{3}{2}\lambda_{\rm CSL}\hbar^2/r_C^2 = 3.844\times 10^{-31}\,\text{eV}^3$ ($1.668\times 10^{-70}\,\text{kg}^2\text{m}^2\text{s}^{-3}$, equivalent to $H_{\rm CSL} = 2.977\times 10^{-17}\,\text{W/kg}$ in exact CODATA units; cf. MVS 2018's rounded $\simeq 0.32\,\lambda\,\text{J/kg}$) requires, even in the *most favorable* massless-mediator limit, $g_\nu g_N \ge 7.27\times 10^{-11}$ (scalar) or $7.25\times 10^{-11}$ (Dirac vector). Across the listed coupling classes under cited laboratory, astrophysical, and cosmological limits (SM $Z$, dim-6 NSI, light scalar Dirac/Majorana and $\tau$-philic, light vector Dirac/Majorana, pseudoscalar PP/PS/SP, axial-vector AA, spin-2 tensor, EM millicharge and magnetic dipole with Thomas–Fermi atomic screening, resonant $s$-channel $\nu_3\nu_3\to\phi$ at $m_\phi = 2m_3 = 0.1\,\text{eV}$ and $\nu_2\nu_2\to\phi$ at $17.2\,\text{meV}$, KATRIN $m_\nu = 0.45\,\text{eV}$, and local clustering/overdensity), the maximum allowed noise power falls **8 to 54 orders of magnitude below** standard CSL ($H_{\max} \le 3.6\times 10^{-25}\,\text{W/kg}$ even under the weakest spin-uncancelled AA bound; $H_{\max} \le 6.0\times 10^{-48}\,\text{W/kg}$ for allowed universal massless scalar, and $\le 1.3\times 10^{-36}\,\text{W/kg}$ for a $\tau$-philic scalar at $m_\phi = 1.1\,\text{eV}$ using only neutron-star cooling). We also explicitly compute C$\nu$B medium/Debye screening masses (arXiv:2403.09783) and show they cannot screen short-range Eöt-Wash (52 $\mu$m–3 mm) or stellar-cooling bounds.

**LISA Pathfinder force-noise ceiling and hypothetical anti-Hermitian CSL-like noise (§5):** Coherent elastic scattering of relic neutrinos off the $1.928\,\text{kg}$ LISA Pathfinder (LPF) Au–Pt test mass cannot reach LPF's measured Brownian force-noise level ($S_F^{\rm conv} = 3.15\times 10^{-30}\,\text{N}^2/\text{Hz}$, arXiv:2501.08971): even complete momentum reversal of every C$\nu$B neutrino striking the cube produces at most $S_{F,x}^{\rm retro} = 3.29\times 10^{-47}\,\text{N}^2/\text{Hz}$ (3D trace $9.87\times 10^{-47}\,\text{N}^2/\text{Hz}$), $\sim 16\text{--}17$ orders of magnitude below LPF, and the Born approximation breaks down far below $S_F^{\rm conv}$ for both massive and massless mediators (§5.1). Accordingly, LPF does not provide a standalone bound on relic-neutrino scattering, and our amplitude bounds rest on the listed couplings under the cited limits in §4. Separately, for a hypothetical non-QFT classical **anti-Hermitian** CSL-like noise field built with the C$\nu$B correlation length $r_C^{\rm eff} \simeq 1.87\times 10^{-4}\,\text{m}$ (bypassing fifth-force and stellar-cooling bounds), the standard CSL analysis of LPF (§5.2) does not depend on Born neutrino scattering and caps $\lambda_{\rm eff} \le 5.50\times 10^{-16}\,\text{s}^{-1}$ and bulk heating $H \le 4.70\times 10^{-23}\,\text{W/kg}$ ($1.58\times 10^{-6}\,H_{\rm CSL}$). That excludes Adler's latent-image collapse criterion ($\Gamma_{\rm latent} \le 3.9\times 10^{-13}\,\text{s}^{-1}$), though as an explicit caveat it would still suffice to collapse GRW's original $10\,\mu\text{m}$ dust grain ($\Gamma_{\rm dust} \simeq 9.9\times 10^{12}\,\text{s}^{-1}$) if one abandons both QFT unitarity and $r_C \sim 10^{-7}\,\text{m}$.

**Answer to the bulk-heating question:** Because none of the listed couplings under the cited limits supplies CSL-level noise, they produce no CSL-level heating; the resulting upper bounds on the cryogenic bulk heating power per unit mass $H$ in a solid (Ge absorber, $T_s = 1\,\text{mK}$) for each listed coupling class are tabulated in §4 (at most $3.6\times 10^{-25}\,\text{W/kg}$ under the weakest spin-uncancelled axial-vector AA bound, $1.3\times 10^{-36}\,\text{W/kg}$ for a $\tau$-philic $1.1\,\text{eV}$ scalar via neutron-star cooling alone, $4.9\times 10^{-40}\,\text{W/kg}$ for a $1\,\text{eV}$ Dirac vector, $2.7\times 10^{-44}\,\text{W/kg}$ for a universal massless Dirac vector, $6.0\times 10^{-48}\,\text{W/kg}$ for a universal massless scalar, and $4.1\times 10^{-57}\,\text{W/kg}$ for SM neutral-current scattering, against $H_{\rm CSL} = 2.98\times 10^{-17}\,\text{W/kg}$).

**Scope and assumptions:** Active Standard Model relic neutrinos with standard cosmological frozen-out Fermi–Dirac spectrum at $T_{\nu,0} = (4/11)^{1/3}T_{\rm CMB} = 1.9454\,\text{K} = 1.6764\times 10^{-4}\,\text{eV}$, $n_i = 112.0\,\text{cm}^{-3}$ per mass eigenstate (summing $\nu_L + \bar\nu_R$ for Dirac or 2 helicities for Majorana), benchmark normal ordering $m_1 = 0$, $m_2 = 8.6\,\text{meV}$, $m_3 = 50\,\text{meV}$ (as in arXiv:2510.00142), plus explicit checks at the KATRIN kinematic bound $m_\nu = 0.45\,\text{eV}$ and local overdensities $\eta$. Non-C$\nu$B dark-matter candidates (e.g., keV sterile neutrinos, ultralight bosons, or axions), couplings outside the listed perturbative Lorentz-invariant classes, and non-Lorentz-invariant/non-perturbative modifications of quantum mechanics or chameleon theories are outside the scope considered here.

---

## 1. Conventions and CSL Benchmarks

We work in natural units $\hbar = c = k_B = 1$ internally (energies in eV) and convert to SI with CODATA 2018 values: $\hbar = 1.054571817\times 10^{-34}\,\text{J s}$, $c = 2.99792458\times 10^8\,\text{m/s}$, $\hbar c = 1.973269804\times 10^{-7}\,\text{eV m}$, $m_N = \frac{1}{2}(m_p+m_n) = 0.938918754\,\text{GeV}$ ($1.67378\times 10^{-27}\,\text{kg}$), $G_F = 1.1663787\times 10^{-5}\,\text{GeV}^{-2}$, $\sin^2\theta_W = 0.23121$, and gravitational-strength Yukawa coupling $g_{\rm grav} \equiv \sqrt{4\pi G m_N^2/(\hbar c)} = 2.72619\times 10^{-19}$.

In mass-proportional CSL (following Adler & Vinante 2018, arXiv:1801.06857, Eqs. (A2)–(A19)), the smeared mass density $M(\mathbf{x}) = \sum_\ell m_\ell g(\mathbf{x}-\mathbf{x}_\ell)$ with Gaussian smearing $g(\mathbf{x}) = (2\pi r_C^2)^{-3/2} e^{-x^2/(2r_C^2)}$ couples to noise with correlator
$$\mathbb{E}\!\left[\frac{dW_t(\mathbf{x})}{dt}\frac{dW_{t'}(\mathbf{y})}{dt'}\right] = \delta^{(3)}(\mathbf{x}-\mathbf{y}) \int_{-\infty}^{\infty}\frac{d\omega}{2\pi}\,\gamma(\omega) e^{-i\omega(t-t')}, \qquad \gamma(\omega) = 8\pi^{3/2}r_C^3\,\lambda(\omega).$$
In momentum space, the single-nucleon effective Lindblad kernel is $\tilde\Gamma_{\rm CSL}(\mathbf{q},\omega) = 8\pi^{3/2}r_C^3\,\lambda(\omega)e^{-q^2 r_C^2}$. For white noise $\lambda(\omega)=\lambda$, a single nucleon acquires momentum diffusion and energy-gain rate per unit mass:
$$D_{pp}^{\rm (CSL)} \equiv \frac{d\langle\mathbf{p}^2\rangle}{dt} = \int\frac{d^3q}{(2\pi)^3}\,\tilde\Gamma_{\rm CSL}(\mathbf{q})\,(\hbar q)^2 = \frac{3}{2}\frac{\lambda\hbar^2}{r_C^2}, \qquad H_{\rm CSL} = \frac{D_{pp}^{\rm (CSL)}}{2m_N^2} = \frac{3}{4}\frac{\lambda\hbar^2}{m_N^2 r_C^2}.$$
For the standard GRW/CSL parameters $\lambda_{\rm CSL} = 10^{-16}\,\text{s}^{-1}$, $r_C = 10^{-7}\,\text{m}$ ($q_C = r_C^{-1} = 1.97327\,\text{eV}$):
$$D_{pp}^{\rm (CSL)} = 3.8444\times 10^{-31}\,\text{eV}^3 = 1.6682\times 10^{-70}\,\text{kg}^2\text{m}^2\text{s}^{-3}, \qquad H_{\rm CSL} = 0.29773\,\lambda_{\rm CSL}\,\text{J/kg} = 2.9773\times 10^{-17}\,\text{W/kg}.$$
(Mishra, Vinante, & Singh 2018 quote $\simeq 0.32\,\lambda\,\text{J/kg}$, a $\sim 7\%$ rounding of $0.2977$.) Note that XENONnT (arXiv:2506.05507, *Phys. Rev. Lett.* **136**, 120201 (2026)) excludes these standard values for *Markovian* (white-noise) CSL via 1–140 keV spontaneous X-ray emission, strengthening the earlier IGEX (arXiv:1710.01973) and Majorana Demonstrator (arXiv:2202.01343) limits.

---

## 2. Foundational Obstruction: Hermitian QFT vs. Anti-Hermitian Collapse Noise

Compare three distinct dynamical evolutions for a matter operator $\hat{M}(\mathbf{x}) = \sum_\ell m_\ell g(\mathbf{x}-\mathbf{x}_\ell)$:

1. **Standard QFT (Hermitian bath coupling):** $\hat{H}_{\rm tot} = \hat{H}_m + \hat{H}_\nu + \int d^3x\,\hat{V}(\mathbf{x})\hat{n}_N(\mathbf{x})$, where $\hat{V}(\mathbf{x}) = \int d^3y\,G_{\rm med}(\mathbf{x}-\mathbf{y})\hat{\mathcal{O}}_\nu(\mathbf{y})$ is Hermitian ($\hat{V}^\dagger = \hat{V}$). The joint evolution $U(t) = e^{-i\hat{H}_{\rm tot}t}$ is strictly linear and unitary: an initial superposition $\sum_k c_k |\psi_k\rangle_m |\chi_0\rangle_\nu$ maps to an entangled superposition $\sum_k c_k |\psi_k\rangle_m |\chi_k\rangle_\nu$ (never selecting one branch). Tracing out $\mathcal{H}_\nu$ yields in the Born–Markov limit a reduced density matrix governed by the *unsymmetrized* connected Wightman correlator
   $$S_V(\mathbf{q},\omega) = \int d^4x\,e^{i\omega t - i\mathbf{q}\cdot\mathbf{x}}\langle\hat{V}(\mathbf{x},t)\hat{V}(0,0)\rangle_{\rm conn} \ge 0.$$
   For a thermal bath at temperature $T_\nu$, this satisfies the KMS condition $S_V(\mathbf{q},+\omega) = e^{-\omega/T_\nu} S_V(\mathbf{q},-\omega)$ (with convention $\omega = E_{\nu,i} - E_{\nu,f} > 0$ denoting energy absorbed by the solid). Substituting into the generalized Adler–Vinante one-phonon rate for a solid at temperature $T_s$ with longitudinal acoustic dispersion $\omega_L(\mathbf{q}) = v_s|\mathbf{q}|$ and Bose occupation $n_L(\mathbf{q}) = (e^{\omega_L/T_s}-1)^{-1}$ gives:
   $$H_{\rm phonon}(T_s) = \frac{1}{2m_N^2}\int\frac{d^3q}{(2\pi)^3}\,q^2\Big[(n_L(\mathbf{q})+1)S_V(\mathbf{q},+\omega_L) - n_L(\mathbf{q})S_V(\mathbf{q},-\omega_L)\Big]. \tag{1}$$
   When $T_s = T_\nu$, the bracket vanishes identically ($H_{\rm phonon} = 0$); when $T_s > T_\nu$, **$H_{\rm phonon} < 0$** (the C$\nu$B *cools* the solid). White-noise CSL corresponds to the unphysical $T_\nu \to \infty$ limit $S_V(\mathbf{q},+\omega) = S_V(\mathbf{q},-\omega)$, which heats forever.
2. **Classical Hermitian stochastic potential:** $d|\psi_t\rangle = \left[-i\hat{H}_m\,dt - i\frac{\sqrt{\gamma}}{m_N}\int d^3x\,\hat{M}(\mathbf{x})\,dW_t(\mathbf{x}) - \frac{\gamma}{2m_N^2}\int d^3x\,d^3y\,K(\mathbf{x}-\mathbf{y})\hat{M}(\mathbf{x})\hat{M}(\mathbf{y})\,dt\right]|\psi_t\rangle$ (Itô form). Averaging over $W_t$ yields the **exact same** Lindblad master equation and heating rate $H_{\rm CSL}$ as CSL, yet for every single realization $W_t$ the propagator is unitary; when $[\hat{H}_m,\hat{M}]=0$, $|\langle \mathbf{x}|\psi_t\rangle|^2 = |\langle\mathbf{x}|\psi_0\rangle|^2$ for all $t$ (pure dephasing, zero collapse).
3. **Anti-Hermitian CSL stochastic coupling:** Replacing $-i\sqrt{\gamma}\hat{M}\,dW_t$ with $+\sqrt{\gamma}(\hat{M}-\langle\hat{M}\rangle_t)\,dW_t$ (plus nonlinear norm-preserving drift) is required to drive individual pure states toward localized eigenstates. This is not a standard QFT interaction of relic neutrinos; it modifies quantum mechanics itself.

Thus a standard Hermitian coupling of the C$\nu$B fails *by principle* to produce collapse. In §§3–5 we grant the stronger test: whether *either* Hermitian decoherence *or* an effective noise kernel driven by C$\nu$B operators (including a postulated anti-Hermitian CSL-like coupling) can match CSL's spatial correlation length, frequency spectrum, and noise strength.

---

## 3. Exact C$\nu$B Wightman Noise Kernel, Spatial Cutoff, and Frequency Spectrum

### 3.1 Exact formula with Pauli blocking

In the CMB rest frame, each relic mass eigenstate ($i=1,2,3$) has frozen-out relativistic Fermi–Dirac occupation $f(p) = (e^{p/T_{\nu,0}}+1)^{-1}$ (2 helicity states per flavor: $\nu_L + \bar\nu_R$ for Dirac or 2 helicities for Majorana, giving $n_i = \frac{3\zeta(3)}{2\pi^2}T_{\nu,0}^3 = 112.0\,\text{cm}^{-3} = 8.607\times 10^{-13}\,\text{eV}^3$). For any bilinear $\mathcal{O}_\nu = \bar\nu\Gamma\nu$, performing the azimuthal and polar delta-function integrals yields the exact connected Wightman correlator per flavor:
$$S_{\mathcal{O}_\nu}^{\rm scat}(q,\omega) = \frac{1}{8\pi q}\int_{p_{\min}(q,\omega)}^{\infty} dp\,\frac{p}{E_p}\,f(p)\,[1-f(p')]\,\mathcal{T}_\Gamma(p,p',q,\omega), \qquad |\omega| < q, \tag{2}$$
where $E_p = \sqrt{p^2+m_i^2}$, $E_{p'} = E_p - \omega$, $p' = \sqrt{E_{p'}^2 - m_i^2}$, and the spin-summed Dirac traces are $\mathcal{T}_S = 2(4m_i^2 + q^2 - \omega^2)$ (scalar $\bar\nu\nu$), $\mathcal{T}_{V_0} = 2(4E_p E_{p'} - q^2 + \omega^2)$ (Dirac vector $\bar\nu\gamma^0\nu$), $\mathcal{T}_{A_0}^{\rm Maj} = 2(4E_p E_{p'} - 4m_i^2 - q^2 + \omega^2)$ (Majorana axial $\frac{1}{2}\bar\nu\gamma^0\gamma_5\nu$), $\mathcal{T}_P = 2(q^2-\omega^2)$ (pseudoscalar $i\bar\nu\gamma_5\nu$), and $\mathcal{T}_{T_{00}} = \frac{1}{4}(E_p+E_{p'})^2\mathcal{T}_{V_0}$ (stress-energy $T_\nu^{00}$). (For Majorana scalar $\mathcal{L} = -\frac{1}{2}g_\nu\phi\bar\nu\nu$, the Feynman rule $-ig_\nu$ and 2 helicity states yield the same rate as Dirac.) Note $f(p) \le 1/2$, so Pauli blocking $[1-f(p')] \in [1/2, 1]$ is a mild $\mathcal{O}(1)$ suppression (numerically $0.8988$ for $m_3 = 50\,\text{meV}, m_\phi = 0.1\,\text{meV}$).

The timelike pair-annihilation channel ($\nu\bar\nu \to \text{excitation}$, $\omega > \sqrt{q^2+4m_i^2}$) has $E_1 + E_2 = \omega$ with $E_1 \in \frac{1}{2}[\omega - q\beta,\omega+q\beta]$, $\beta = \sqrt{1-4m_i^2/(\omega^2-q^2)}$, and weight $f(p_1)f(p_2)$ (no Pauli blocking).

**Numerical kernel checks:** At $q = 1\,\text{meV}, \omega = 10^{-5}\,\text{eV}$ for massless $\nu_1$, Eq. (2) satisfies the exact KMS relation $S(q,+\omega)/S(q,-\omega) = e^{-\omega/T_{\nu,0}} = 0.9420923056805377$ with relative error `0.0` (exact IEEE 754 float64 precision). For non-relativistic $\nu_3$ ($m_3 = 50\,\text{meV}$) at $q = 1\,\text{meV}, \omega = 10^{-7}\,\text{eV}$, the local effective temperature is $T_{\rm eff} = 26.14\,\text{mK}$, matching the mean kinetic temperature $T_{\rm kin} = \frac{\langle p^2\rangle}{3m_3} = \frac{12.939\,T_{\nu,0}^2}{3m_3} = 28.13\,\text{mK}$.

**Consequence for Eq. (1) (heating vs. cooling):** At $m_\phi = 0.1\,\text{meV}, g_\nu g_N = 1$ (per flavor, Ge $v_s = 5400\,\text{m/s}$):
- Massless $\nu_1$: $H_{\rm free} = 4.2626\,\text{W/kg}$, vs. $H_{\rm phonon}(1\,\text{mK}) = 4.2604\,\text{W/kg}$ (0.05% agreement!), $H_{\rm phonon}(10\,\text{mK}) = 4.2407$, $H_{\rm phonon}(30\,\text{mK}) = 4.1968$, and **$H_{\rm phonon}(300\,\text{K}) = -653.1\,\text{W/kg}$** (cooling).
- Massive $\nu_3$ ($50\,\text{meV}$): $H_{\rm free} = 1735.3\,\text{W/kg}$, vs. $H_{\rm phonon}(1\,\text{mK}) = 1614.0\,\text{W/kg}$ (7% finite-$T_s$ reduction since $1\,\text{mK}$ is $\sim 4\%$ of $T_{\rm eff}$), $H_{\rm phonon}(10\,\text{mK}) = 522.6$, **$H_{\rm phonon}(30\,\text{mK}) = -1902.9\,\text{W/kg}$** (already cooling just above $T_{\rm eff} = 26\,\text{mK}$!), and **$H_{\rm phonon}(300\,\text{K}) = -3.64\times 10^7\,\text{W/kg}$**.

### 3.2 Spatial correlation length obstruction

**Proposition (Exponential suppression at $r_C = 10^{-7}\,\text{m}$).** For any scattering transition $|\omega| < q$ of an on-shell C$\nu$B neutrino of mass $m_i$ with $\omega \ge 0$ (energy absorbed by matter), energy–momentum conservation enforces $\cos\theta \le 1$ and hence
$$E_p \ge E_{\min}(q,\omega) = \frac{\omega}{2} + \frac{q}{2}\sqrt{1 + \frac{4m_i^2}{q^2 - \omega^2}}, \qquad p_{\min} = \sqrt{E_{\min}^2 - m_i^2}. \tag{3}$$
For $\omega = \omega_L(q_C) = v_s q_C$ at $q_C = r_C^{-1} = 1.97327\,\text{eV}$ ($v_s = 5400\,\text{m/s}$ in Ge):
- $m_1 = 0$: $p_{\min} = 0.98665\,\text{eV} \implies f(p_{\min}) \le e^{-p_{\min}/T_{\nu,0}} = 10^{-2556.1}$.
- $m_3 = 50\,\text{meV}$: $p_{\min} = 0.98665\,\text{eV} \implies f(p_{\min}) \le 10^{-2556.1}$.
- Pair annihilation ($\omega \ge \sqrt{q_C^2 + 4m_3^2} = 1.9758\,\text{eV}$): $\max(p_1, p_2) \ge \omega/2 - O(m_3^2/\omega)$, giving $f(p_1)f(p_2) \le e^{-\omega_{\min}/(2T_{\nu,0})} = 10^{-2559.3}$ (actually $\le 10^{-5112}$ for $m_1 = 0$ since $p_1+p_2 = \omega \ge q_C$).
- Any $t$-channel mediator propagator $|G_{\rm med}(q,\omega)|^2 = [(q^2-\omega^2+m_{\rm med}^2)^2]^{-1}$ is strictly decreasing in $q$ for $q > |\omega|$, so it can only *increase* the correlation length, never shorten it.
- Higher-dimension $2k$-neutrino operators $(\bar\nu\nu)^k$ require $\sum_{j=1}^k p_j \ge q_C/2$, remaining suppressed by $\exp[-q_C/(2kT_{\nu,0})] = 10^{-2556/k}$.
- Even at the KATRIN mass bound $m_\nu = 0.45\,\text{eV}$ with Galactic virial velocity $v_{\rm vir} = 230\,\text{km/s}$, $p_{\rm vir} = m_\nu v_{\rm vir} = 0.345\,\text{meV} < \langle p_\nu\rangle = 0.528\,\text{meV}$, so gravitational clustering does not shorten the correlation length.

Hence the effective noise correlation length of any active C$\nu$B interaction satisfies $r_{\rm corr} \gtrsim (2\langle p_\nu\rangle)^{-1} = 1.87\times 10^{-4}\,\text{m}$ ($\lambda_{\rm dB} = 2\pi/\langle p_\nu\rangle = 2.35\,\text{mm}$), **more than $10^3\times$ larger than $r_C = 10^{-7}\,\text{m}$**.

### 3.3 Resolution of the $10^{11}\,\text{Hz}$ frequency-cutoff remark

The four distinct frequency scales of the C$\nu$B are:

| Scale | Formula | Value | Couples to acoustic phonons? |
|---|---|---|---|
| Mean $\nu_1$ energy | $\langle E_1\rangle/h = 3.151\,T_{\nu,0}/h$ | $127.7\,\text{GHz}$ ($\sim 10^{11}\,\text{Hz}$) | No (timelike $\omega = cq \gg v_s q$) |
| Elastic $\nu_3$ kinetic energy ($50\,\text{meV}$) | $\langle p\rangle^2/(2m_3 h)$ | $0.675\,\text{GHz}$ | Cutoff for $\omega$, not at $q_C$ |
| Virial $\nu$ ($0.45\,\text{eV}$, $230\,\text{km/s}$) | $\frac{1}{2}m_\nu v_{\rm vir}^2/h$ | $32.0\,\text{MHz}$ | $q \ll q_C$ |
| Acoustic phonon at $q = 2\langle p\rangle$ (Ge) | $v_s(2\langle p\rangle)/(2\pi)$ | $4.60\,\text{MHz}$ | Yes (actual scattering band) |
| Acoustic phonon at $q = q_C = r_C^{-1}$ (Ge / Cu) | $v_s q_C/(2\pi)$ | $8.59\,\text{GHz}$ / $6.37\,\text{GHz}$ | Kernel suppressed by $10^{-2556}$ |
| $\nu_3\bar\nu_3$ pair annihilation ($2m_3 = 0.1\,\text{eV}$) | $2m_3/h$ | $24.18\,\text{THz}$ | No (timelike $\omega > cq$) |

Thus, the $\sim 10^{11}\,\text{Hz}$ cutoff noted by Mishra, Vinante, and Singh (2018) genuinely **evades** keV X-ray bounds (IGEX arXiv:1710.01973, Majorana arXiv:2202.01343, XENONnT PRL 136, 120201 / arXiv:2506.05507), **but** it does not match the longitudinal acoustic phonon frequency at $q_C$ nor the elastic scattering frequency band ($\sim 5\,\text{MHz}$).

---

## 4. Quantitative Bounds Across the Listed Coupling Classes and Bulk Heating Power

We evaluate the exact single-nucleon momentum diffusion $D_{pp}^{\rm (1\,nuc)}$ (summed over all 3 NO mass eigenstates, $n_i = 112\,\text{cm}^{-3}$ each, including exact Pauli blocking) via
$$D_{pp}^{\rm (1\,nuc)} = \sum_{i=1}^3 \frac{g_{\rm prod}^2}{32\pi^3}\int_0^\infty dp\,\frac{p}{E_p}\,f(p)[1-f(p)]\int_{q_{\min}^2}^{4p^2} dq^2\,\frac{q^2\,\mathcal{T}_\Gamma(p,p,q,0)}{(q^2+m_{\rm med}^2)^2}, \tag{4}$$
with analytic contact limit for $m_{\rm med} > 20p_{\max}$ (eliminating float64 cancellation) and physical solid-size IR cutoff $q_{\min} = \pi/(5\,\text{cm}) = 1.240\times 10^{-5}\,\text{eV}$ for $m_{\rm med} < q_{\min}$ (lowest standing acoustic phonon in a $10\,\text{cm}$ Ge cube; modes $q < \pi/R$ excite rigid center-of-mass motion, not bulk heat). In §3.1 we verified that $H_{\rm free} = D_{pp}^{\rm (1\,nuc)}/(2m_N^2)$ agrees with the exact cryogenic ($T_s = 1\,\text{mK}$) phonon heating rate $H_{\rm phonon}$ to $0.05\%$ for $\nu_1$ and within $7\%$ (conservative upper bound!) for $\nu_3$.

### 4.1 C$\nu$B medium/Debye screening check (cf. arXiv:2403.09783)

Coherent forward scattering in the C$\nu$B generates a scalar effective mass $m_{\rm eff} = g_\nu\sqrt{\tilde n_\nu/m_\nu}$ (arXiv:2403.09783 Eqs. (2.8)–(2.9)) and a vector Debye screening mass $m_D = g_\nu\left[\int \frac{d^3p}{(2\pi)^3} g_s(-\partial f/\partial E)\right]^{1/2}$ (computed per flavor for $g_s=2$):

| $m_i$ (eV) | $m_{\rm eff}/g_\nu$ (eV) | $\lambda_{\rm eff}(g_\nu=1)$ | $m_D/g_\nu$ (eV) | $\lambda_D(g_\nu=1)$ |
|---|---|---|---|---|
| $0$ | $4.84\times 10^{-5}$ | $4.08\,\text{mm}$ | $6.84\times 10^{-5}$ | $2.88\,\text{mm}$ |
| $0.0086$ | $9.99\times 10^{-6}$ | $19.7\,\text{mm}$ | $3.18\times 10^{-4}$ | $0.62\,\text{mm}$ |
| $0.05$ | $4.15\times 10^{-6}$ | $47.6\,\text{mm}$ | $7.67\times 10^{-4}$ | $0.26\,\text{mm}$ |
| $0.45$ | $1.38\times 10^{-6}$ | $143\,\text{mm}$ | $2.30\times 10^{-3}$ | $0.086\,\text{mm}$ |

Under CMB/BBN bounds ($g_\nu \le 1.2\times 10^{-7}$ for light scalars, arXiv:1311.3873; $g_V \le 8\times 10^{-6}$ for light vectors, arXiv:1712.04792), the screened ranges are $\lambda_{\rm eff} \ge 340\,\text{m}$ (scalar) and $\lambda_D \ge 32\,\text{m}$ (vector, even for $m_3 = 50\,\text{meV}$). Thus **C$\nu$B screening eliminates LLR/MICROSCOPE/Sun bounds for large $g_\nu$ (as found in arXiv:2403.09783), but leaves Eöt-Wash short-range tests at $52\,\mu\text{m}\text{--}3\,\text{mm}$ (Lee et al. 2020, arXiv:2002.11761: $\alpha < 1$ for $\lambda \ge 38.6\,\mu\text{m}$, i.e., $g_N \le 2.726\times 10^{-19}$ for $m_{\rm med} \le 5.1\,\text{meV}$) completely unscreened.** Even at $g_\nu = 1$, stellar-cooling bounds (NS core $T_{\rm NS} \sim 10\,\text{keV} \gg m_{\rm eff}$) remain completely unscreened.

### 4.2 Scalar mediator scan ($\mathcal{L}_S = -g_\nu\phi\bar\nu\nu - g_N\phi\bar N N - \frac{1}{2}m_\phi^2\phi^2$)

Sources for bounds (all opened directly): $m_\phi \le 5.1\,\text{meV}$: Eöt-Wash (arXiv:2002.11761, $g_N \le 2.726\times 10^{-19}$); $5.1\,\text{meV} < m_\phi \le 100\,\text{eV}$: isolated neutron star cooling (Fiorillo et al. 2025, arXiv:2506.19906, $g_N \le 5\times 10^{-14}$, which holds flat for all $m_\phi \lesssim 100\,\text{eV}$); $100\,\text{eV} < m_\phi \le 1\,\text{keV}$: white dwarf cooling (Bottaro et al. 2023, arXiv:2303.00778, $g_N \le 7\times 10^{-13}$); $1 < m_\phi \le 10\,\text{keV}$: red-giant plasma mixing (Hardy & Lasenby 2017, arXiv:1611.05852 / arXiv:2506.19906, $g_N \le 1.1\times 10^{-12}$); $10\,\text{keV} < m_\phi \le 100\,\text{MeV}$: SN 1987A conservative $g_N \le 10^{-10}$ (note arXiv:2506.19906 is $>10^3\times$ stronger at $100\,\text{keV}$). For $g_\nu$: CMB free-streaming $g_\nu \le 1.2\times 10^{-7}$ for $m_\phi \le 1\,\text{eV}$ (Archidiacono & Hannestad 2014, arXiv:1311.3873), and an ultra-conservative perturbativity/$\tau$-philic ceiling $g_\nu \le 1.0$ for $m_\phi > 1\,\text{eV}$ (cf. Blinov et al. 2019, arXiv:1905.02727). The column "(no 5th / no CMB)" drops *both* Eöt-Wash and CMB bounds, setting $g_\nu = 1$ and using only stellar cooling ($g_N \le 5\times 10^{-14}$ for $m_\phi \le 100\,\text{eV}$).

| $m_\phi$ (eV) | $(g_\nu g_N)_{\rm req}$ | $(g_\nu g_N)_{\rm bnd}$ | $D_{pp}^{\max}/D_{pp}^{\rm CSL}$ | $H_{\max}$ (W/kg) | No-5th/No-CMB ratio | $\eta_{\rm req}$ |
|---|---|---|---|---|---|---|
| $0$ | $7.27\times 10^{-11}$ | $3.27\times 10^{-26}$ | $2.03\times 10^{-31}$ | $6.03\times 10^{-48}$ | $4.73\times 10^{-7}$ | $4.9\times 10^{30}$ |
| $10^{-14}$ | $7.27\times 10^{-11}$ | $3.27\times 10^{-26}$ | $2.03\times 10^{-31}$ | $6.03\times 10^{-48}$ | $4.73\times 10^{-7}$ | $4.9\times 10^{30}$ |
| $10^{-6}$ | $7.27\times 10^{-11}$ | $3.27\times 10^{-26}$ | $2.02\times 10^{-31}$ | $6.02\times 10^{-48}$ | $4.72\times 10^{-7}$ | $4.9\times 10^{30}$ |
| $10^{-4}$ | $1.21\times 10^{-10}$ | $3.27\times 10^{-26}$ | $7.32\times 10^{-32}$ | $2.18\times 10^{-48}$ | $1.71\times 10^{-7}$ | $1.4\times 10^{31}$ |
| $10^{-3}$ | $5.06\times 10^{-10}$ | $3.27\times 10^{-26}$ | $4.19\times 10^{-33}$ | $1.25\times 10^{-49}$ | $9.78\times 10^{-9}$ | $2.4\times 10^{32}$ |
| $5\times 10^{-3}$ | $5.49\times 10^{-9}$ | $3.27\times 10^{-26}$ | $3.56\times 10^{-35}$ | $1.06\times 10^{-51}$ | $8.31\times 10^{-11}$ | $2.8\times 10^{34}$ |
| $1.0$ | $1.97\times 10^{-4}$ | $6.00\times 10^{-21}$ | $9.27\times 10^{-34}$ | $2.76\times 10^{-50}$ | $6.44\times 10^{-20}$ | $1.1\times 10^{33}$ |
| $1.1$ | $2.38\times 10^{-4}$ | $5.00\times 10^{-14}$ | $4.40\times 10^{-20}$ | $1.31\times 10^{-36}$ | $4.40\times 10^{-20}$ | $2.3\times 10^{19}$ |
| $10$ | $1.97\times 10^{-2}$ | $5.00\times 10^{-14}$ | $6.44\times 10^{-24}$ | $1.92\times 10^{-40}$ | $6.44\times 10^{-24}$ | $1.6\times 10^{23}$ |
| $10^2$ | $1.97$ | $5.00\times 10^{-14}$ | $6.44\times 10^{-28}$ | $1.92\times 10^{-44}$ | $6.44\times 10^{-28}$ | $1.6\times 10^{27}$ |
| $10^3$ | $197$ | $7.00\times 10^{-13}$ | $1.26\times 10^{-29}$ | $3.76\times 10^{-46}$ | $1.26\times 10^{-29}$ | $7.9\times 10^{28}$ |
| $10^5$ | $1.97\times 10^6$ | $1.00\times 10^{-10}$ | $2.58\times 10^{-33}$ | $7.67\times 10^{-50}$ | $2.58\times 10^{-33}$ | $3.9\times 10^{32}$ |
| $10^6$ | $1.97\times 10^8$ | $1.00\times 10^{-10}$ | $2.58\times 10^{-37}$ | $7.67\times 10^{-54}$ | $2.58\times 10^{-37}$ | $3.9\times 10^{36}$ |
| $10^8$ | $1.97\times 10^{12}$ | $1.00\times 10^{-10}$ | $2.58\times 10^{-45}$ | $7.67\times 10^{-62}$ | $2.58\times 10^{-45}$ | $3.9\times 10^{44}$ |

(For $m_\phi \ge 10^3\,\text{eV}$, even $g_\nu = g_N = 1$ fails because $(g_\nu g_N)_{\rm req} \ge 197$! Notice also that in the trapping regime of SN 1987A/NS for $\nu_e$-coupled scalars with $m_\phi \ll 10\,\text{MeV}$, standalone CONUS+ Ge CE$\nu$NS data — $395\pm 106$ observed vs. $347\pm 59$ SM predicted, arXiv:2501.05206 — gives the conservative 95% CL estimate $g_\nu g_N \le 2.76\times 10^{-10}$, independently excluding $m_\phi \gtrsim 5\,\text{meV}$.)

### 4.3 Vector mediator scan ($\mathcal{L}_V = -g_\nu Z'_\mu\bar\nu\gamma^\mu\nu - g_N Z'_\mu\bar N\gamma^\mu N + \frac{1}{2}m_V^2 Z'_\mu Z'^\mu$)

Using Eöt-Wash (arXiv:2002.11761, $g_N \le 2.726\times 10^{-19}$ for $m_V \le 5.1\,\text{meV}$), conservative SN 1987A $g_N \le 10^{-10}$ for $m_V > 5.1\,\text{meV}$ (ignoring much stronger $B-L$/kinetic-mixing bounds and anomaly-enhanced $U(1)_B$ bounds from Dror, Lasenby, & Pospelov 2017, arXiv:1705.06726), and BBN $g_\nu \le 8\times 10^{-6}$ ($6\times 10^{-10}$ near $1\,\text{MeV}$; Huang, Ohlsson, & Zhou 2018, arXiv:1712.04792):

| $m_V$ (eV) | $(g_\nu g_N)_{\rm req}$ | $(g_\nu g_N)_{\rm bnd}$ | $D_{pp}^{\max}/D_{pp}^{\rm CSL}$ | $H_{\max}$ (W/kg) | $\eta_{\rm req}$ |
|---|---|---|---|---|---|
| $0$ | $7.25\times 10^{-11}$ | $2.18\times 10^{-24}$ | $9.06\times 10^{-28}$ | $2.70\times 10^{-44}$ | $1.1\times 10^{27}$ |
| $10^{-4}$ | $1.21\times 10^{-10}$ | $2.18\times 10^{-24}$ | $3.27\times 10^{-28}$ | $9.74\times 10^{-45}$ | $3.1\times 10^{27}$ |
| $10^{-3}$ | $5.06\times 10^{-10}$ | $2.18\times 10^{-24}$ | $1.86\times 10^{-29}$ | $5.54\times 10^{-46}$ | $5.4\times 10^{28}$ |
| $5\times 10^{-3}$ | $5.50\times 10^{-9}$ | $2.18\times 10^{-24}$ | $1.57\times 10^{-31}$ | $4.68\times 10^{-48}$ | $6.4\times 10^{30}$ |
| $1.0$ | $1.98\times 10^{-4}$ | $8.00\times 10^{-16}$ | $1.64\times 10^{-23}$ | $4.88\times 10^{-40}$ | $6.1\times 10^{22}$ |
| $10^2$ | $1.98$ | $8.00\times 10^{-16}$ | $1.64\times 10^{-31}$ | $4.88\times 10^{-48}$ | $6.1\times 10^{30}$ |
| $10^3$ | $198$ | $8.00\times 10^{-16}$ | $1.64\times 10^{-35}$ | $4.88\times 10^{-52}$ | $6.1\times 10^{34}$ |
| $10^6$ | $1.98\times 10^8$ | $6.00\times 10^{-20}$ | $9.21\times 10^{-56}$ | $2.74\times 10^{-72}$ | $1.1\times 10^{55}$ |
| $10^8$ | $1.98\times 10^{12}$ | $8.00\times 10^{-16}$ | $1.64\times 10^{-55}$ | $4.88\times 10^{-72}$ | $6.1\times 10^{54}$ |

Standalone CONUS+ (arXiv:2501.05206, conservative destructive-interference root) gives $g_\nu g_N \le 9.84\times 10^{-10}$ for $\nu_e$-universal vectors with $m_V \ll 10\,\text{MeV}$.

### 4.4 Remaining listed coupling classes (evaluated at most favorable mass $m_{\rm med}\to 0$ unless noted)

| Coupling class | Key suppression / bound used | $D_{pp}^{\max}/D_{pp}^{\rm CSL}$ | $H_{\max}$ (W/kg) |
|---|---|---|---|
| SM neutral current ($Z$, Ge) | Chiral $\nu_L+\bar\nu_R$, $(A-Z)/A = 0.56$ | $1.37\times 10^{-40}$ | $4.08\times 10^{-57}$ |
| Dim-6 4-fermion NSI ($\lvert\varepsilon\rvert \le 1$) | Contact $\sim G_F$ (CE$\nu$NS/osc.) | $5.49\times 10^{-40}$ | $1.63\times 10^{-56}$ |
| Vector, Majorana $\nu$ ($m_V=0$) | Axial $\bar\nu\gamma^0\gamma_5\nu$, $v_\nu^2$-suppressed; BBN + Eöt-Wash | $6.42\times 10^{-30}$ | $1.91\times 10^{-46}$ |
| Pseudoscalar-$\nu$ + Scalar-$N$ ($m_a=0$) | $q^2$-supp. on $\nu$; $g_\nu^P \le 1.2\times 10^{-7}$ (CMB), $g_N^S \le 2.73\times 10^{-19}$ | $1.87\times 10^{-34}$ | $5.56\times 10^{-51}$ |
| Scalar-$\nu$ + Pseudoscalar-$N$ ($m_a=0$) | $(q/2m_N)^2$-supp. on $N$; $g_N^P \le 10^{-9}$ (cf. arXiv:2111.09892: $\lvert g_{ann}\rvert<1.3\times 10^{-9}$, $\lvert g_{app}\rvert<1.5\times 10^{-9}$; $\sim 2.25\times$ rate) | $8.63\times 10^{-37}$ | $2.57\times 10^{-53}$ |
| Pure pseudoscalar PP ($m_a=0$) | $(q/2m_N)^2$ on $N$ + $q^2$ on $\nu$ + spin-dep. (same $1.3\text{--}1.5\times 10^{-9}$ note) | $7.96\times 10^{-40}$ | $2.37\times 10^{-56}$ |
| Axial-vector AA ($m_A=0$, upper bnd) | $g_\nu^A \le 8\times 10^{-6}$, $g_N^A \le 10^{-9}$ (cf. $1.3\text{--}1.5\times 10^{-9}$); ignores spin canc. & $(m_N/m_A)^2$ | $1.22\times 10^{-8}$ | $3.63\times 10^{-25}$ |
| Spin-2 tensor $h_{\mu\nu}T^{\mu\nu}$ (BBN) | $4/3$ vDVZ; $\Lambda_N \ge 3.98\times 10^{18}\,\text{GeV}$, $\Lambda_\nu \ge 124.8\,\text{GeV}$ | $1.93\times 10^{-42}$ | $5.76\times 10^{-59}$ |
| Spin-2 tensor (CMB only on $\Lambda_\nu$) | $\Lambda_\nu \ge 1.60\,\text{MeV}$ (ignores BBN & helicity-0) | $1.18\times 10^{-32}$ | $3.51\times 10^{-49}$ |
| EM millicharge ($\lvert q_\nu\rvert \le 10^{-12}\,e$) | Neutral Ge Thomas–Fermi screen $1-e^{-q^2 a_{\rm TF}^2/2}$ | $3.26\times 10^{-37}$ | $9.71\times 10^{-54}$ |
| EM magnetic dipole ($\mu_\nu \le 10^{-11}\,\mu_B$) | Neutral Ge Thomas–Fermi screen (exact Schwinger trace $8q^2p^2$) | $2.76\times 10^{-54}$ | $8.21\times 10^{-71}$ |
| Resonant $\nu_3\nu_3\to\phi$ ($m_\phi = 0.1\,\text{eV}$) | 100% $\rho_{\nu_3}$ converted, $g_N \le 5\times 10^{-14}$ (broadband) | $3.12\times 10^{-13}$ | $9.30\times 10^{-30}$ |
| Resonant $\nu_3\nu_3\to\phi$ (Doppler peak) | Narrowed by $\omega / (\langle p\rangle^2/(2m_3)) \simeq 3.6\times 10^4$ | $1.12\times 10^{-8}$ | $3.33\times 10^{-25}$ |
| Scalar, KATRIN $m_\nu = 0.45\,\text{eV}$ ($m_\phi=0$) | Single flavor, Eöt-Wash + CMB | $1.56\times 10^{-30}$ | $4.63\times 10^{-47}$ |
| $\tau$-philic scalar ($m_\phi=0$, dropping Eöt-Wash & CMB; NS only) | $\lvert U_{\tau i}\rvert^4$-weighted, $g_\nu=1$, NS $g_N\le 5\times 10^{-14}$ | $1.33\times 10^{-7}$ | $3.95\times 10^{-24}$ |

(For the resonant channel, note that $\omega = 2m_3 = 0.1\,\text{eV}$ lies far above acoustic phonons at $q \le 1\,\text{meV}$ and above Ge's optical phonon at $37\,\text{meV}$; the bound $H_{\rm res} = g_N^2 q^2 \rho_{\nu_3}/(2m_N^2 m_\phi^3)$ is derived by equating $\frac{1}{2}m_\phi^2\phi_0^2 = \rho_{\nu_3}$ and evaluating the peak resonant power $S_F(\omega)/(2m_N^2)$ with $\Delta\omega = m_\phi$ or Doppler width $\Delta\omega_D = \langle p\rangle^2/(2m_3)$. The analogous $\nu_2\nu_2\to\phi$ resonance at $m_\phi = 2m_2 = 17.2\,\text{meV}$—inside the Ge phonon band—gives $3.14\times 10^{-28}\,\text{W/kg}$ broadband / $3.33\times 10^{-25}\,\text{W/kg}$ Doppler peak, still 8 decades below $H_{\rm CSL}$; unscreened EM magnetic dipole–dipole scattering off nuclear ($2.2\,\mu_N$) or electronic ($\mu_B$) moments (one moment per Ge atom, rigid-atom mass $A_{\rm Ge}m_N$) yields $3.20\times 10^{-67}$ and $2.23\times 10^{-61}\,\text{W/kg}$ (44+ decades below $H_{\rm CSL}$), all reproduced in [`cnub_csl_analysis.py`](cnub_csl_analysis.py). Purely electron-coupled mediators face an extra $(m_e/m_N)^2 \simeq 3\times 10^{-7}$ suppression in mass-proportional CSL plus even tighter WD/RG/HB cooling bounds (e.g., $g_L \lesssim 4\times 10^{-16}$, arXiv:2303.00778). Neutrino-pair exchange forces — Ghosh et al., arXiv:2209.07082, arXiv:2405.16801 — produce a static deterministic potential, not temporal collapse noise. Note also that $\bar N \gamma_5 N$ and $\bar N \gamma^i \gamma_5 N$ vanish identically on spin-0 nuclei such as $^{28}$Si, $^{16}$O, $^{12}$C, and $^{74}$Ge.)

---

## 5. LISA Pathfinder Force-Noise Ceiling, Hypothetical Anti-Hermitian Noise, and Local Clustering

### 5.1 Why LISA Pathfinder does not directly bound relic-neutrino scattering

Consider the LISA Pathfinder (LPF) Au–Pt cubic test mass ($L = 4.6\,\text{cm}$, $m = 1.928\,\text{kg}$, $N = 1.152\times 10^{27}$ nucleons, nucleon number density $n_N = 9.093\times 10^{10}\,\text{eV}^3$, equal-volume sphere radius $R_{\rm eq} = L(3/4\pi)^{1/3} = 2.85\,\text{cm}$, test-mass separation $d_{\rm TM} = 0.38\,\text{m}$, conservative force-noise PSD $S_F^{\rm conv} = 3.15\times 10^{-30}\,\text{N}^2/\text{Hz}$, arXiv:2501.08971). Although coherent scattering off macroscopic bodies scales as $N^2$ in the Born regime, **LPF's Brownian force-noise floor cannot place a standalone bound on relic-neutrino scattering**, for two independent reasons (computed in `lpf_cnub_scattering_ceiling` of [`results.json`](results.json)):

1. **Geometric / unitarity ceiling for finite-range mediators ($m_{\rm med} R_{\rm eq} \gg 1$):** By energy–momentum conservation, elastic scattering of a relic neutrino of momentum $p$ off a macroscopic test mass can transfer at most $|\Delta\mathbf{p}| \le 2p$. Even if every C$\nu$B neutrino (all 3 NO mass eigenstates, conservatively omitting Pauli blocking) intersecting the cube's projected area $A_{\rm proj}(\hat{\mathbf{n}}) = L^2(|n_x|+|n_y|+|n_z|)$ underwent complete momentum reversal ($\Delta\mathbf{p} = -2\mathbf{p}$), the one-sided force-noise PSD along one axis is bounded by
   $$S_{F,x}^{\rm retro} = \frac{4 L^2}{\pi^2}\sum_{i=1}^3\int_0^\infty dp\,\frac{p^5}{E_i(p)}\,f(p) = 3.29\times 10^{-47}\,\text{N}^2/\text{Hz}$$
   (with $\nu_1$ contributing $2.95\times 10^{-47}$, $\nu_2$ $2.89\times 10^{-48}$, and $\nu_3$ $5.02\times 10^{-49}\,\text{N}^2/\text{Hz}$; specular reflection on the cube faces yields $1.65\times 10^{-47}\,\text{N}^2/\text{Hz}$, the 3D trace $2D_{pp,{\rm 3D}}^{\rm retro}$ is $9.87\times 10^{-47}\,\text{N}^2/\text{Hz}$, and Pauli blocking lowers $S_{F,x}^{\rm retro}$ slightly to $3.21\times 10^{-47}\,\text{N}^2/\text{Hz}$). This geometric ceiling is $1.04\times 10^{-17}$ of $S_F^{\rm conv} = 3.15\times 10^{-30}\,\text{N}^2/\text{Hz}$. Attempting to match $S_F^{\rm conv}$ by multiplying the single-nucleon Born rate by $N^2|F_R(q)|^2$ extrapolates roughly 17 orders of magnitude past unitarity: inside the Au–Pt cube, the static coherent neutrino potential $V_0 \simeq g_\nu g_N n_N / m_{\rm med}^2$ already gives eikonal phase shift $\chi_1 = V_0 R_{\rm eq} = 1$ at $g_\nu g_N = 7.60\times 10^{-17}$ ($m_{\rm med} = 1\,\text{eV}$), $7.60\times 10^{-23}$ ($1\,\text{meV}$), and $7.60\times 10^{-25}$ ($0.1\,\text{meV}$) (with $\chi_3 = V_0 R_{\rm eq}/v_3 = 1$ two decades lower), and exceeds the mean neutrino momentum $\langle p_\nu\rangle = 5.28\times 10^{-4}\,\text{eV}$ at $g_\nu g_N = 5.81\times 10^{-15}$ ($1\,\text{eV}$), $5.81\times 10^{-21}$ ($1\,\text{meV}$), and $5.81\times 10^{-23}$ ($0.1\,\text{meV}$). Right at the Born validity boundary $\chi_1 = 1$, the coherent Born force-noise PSD is only $S_F^{\rm Born}(\chi_1 = 1) = 2.02\times 10^{-48}$ ($1\,\text{eV}$), $1.84\times 10^{-48}$ ($1\,\text{meV}$), and $1.01\times 10^{-48}\,\text{N}^2/\text{Hz}$ ($0.1\,\text{meV}$)—at least 18 orders of magnitude below $S_F^{\rm conv}$ (and $\le 2.3\times 10^{-52}\,\text{N}^2/\text{Hz}$ at $\chi_3 = 1$). At the couplings required for CSL in §4 ($(g_\nu g_N)_{\rm req} = 1.97\times 10^{-4}$ at $1\,\text{eV}$), $V_0 \simeq 1.79\times 10^7\,\text{eV} \sim 3.4\times 10^{10}\langle p_\nu\rangle$, so the Born approximation does not apply.
2. **Massless ($1/r$) mediator beyond Born:** For $m_{\rm med} = 0$, the static potential at the center of the equal-volume sphere, $V_0 = \frac{3}{2}V(R_{\rm eq}) = \frac{3 g_\nu g_N N}{8\pi R_{\rm eq}}$, already reaches $\langle p_\nu\rangle$ at $g_\nu g_N = 5.56\times 10^{-25}$ (with $V(R_{\rm eq}) = \langle p_\nu\rangle$ at $8.33\times 10^{-25}$) and gives eikonal phase shift $\chi_1 = V_0 R_{\rm eq} = \frac{3}{2}\alpha_{\rm eff} = 1$ at $7.27\times 10^{-27}$ ($\chi_3 = 1$ at $7.68\times 10^{-29}$), where $S_F^{\rm Born}(\chi_1 = 1) = 2.15\times 10^{-49}\,\text{N}^2/\text{Hz} \ll S_F^{\rm conv}$. Extrapolating a Born $N^2|F_R(q)|^2$ rate to $S_F^{\rm conv}$ (or to the CSL-matching coupling $(g_\nu g_N)_{\rm req} = 7.27\times 10^{-11}$, where $V(R_{\rm eq}) = 4.61\times 10^{10}\,\text{eV}$ and $b_{90}(\nu_1) = 2.49\times 10^{12}\,\text{m}$) enters a deeply non-perturbative regime ($V(R_{\rm eq}) \gtrsim 10^4\,\text{eV} \gg m_3, \langle p_\nu\rangle$, Sommerfeld parameter $\alpha_{\rm eff}/v \gg 10^9$). Even though the classical point-charge Rutherford cross section has the same functional form as the Born cross section, momentum transfer $q \sim 1/R_{\rm eq}$ classically arises at impact parameters $b \sim (2\alpha_{\rm eff}/v)R_{\rm eq} \gg R_{\rm eq}$, so multiplying by the cube form factor $|F_R(q)|^2$ is inconsistent. Moreover, LPF measures the differential acceleration between two cubes separated by $d_{\rm TM} = 0.38\,\text{m}$: neutrinos passing at $b \gg d_{\rm TM}$ act predominantly as a common-mode force. Indeed, for a **repulsive** $1/r$ potential of arbitrary coupling strength with $b_{90} \gg d_{\rm TM}$, the exact hyperbolic-orbit tidal differential impulse integral $\int_0^\infty 2\pi b\,db\,|\Delta p_{\rm diff}|^2 \le C_{\rm tidal}\,p^2 d_{\rm TM}^2$ ($C_{\rm tidal} = 11.75$ non-relativistic, $10.69$ relativistic vector, $16\pi = 50.27$ relativistic scalar) is strictly independent of $\alpha_{\rm eff}$ and caps the one-sided differential force-noise PSD at $S_{F,{\rm tidal}}^{\rm rep} \le 4.04\times 10^{-45}\,\text{N}^2/\text{Hz}$ (vector) and $\le 1.73\times 10^{-44}\,\text{N}^2/\text{Hz}$ (scalar)—14–15 orders of magnitude below $S_F^{\rm conv}$ even as $\alpha_{\rm eff} \to \infty$ (while within $b \le d_{\rm TM}$, full momentum reversal gives at most $S_F^{\rm retro}(b \le d_{\rm TM}) = 4.70\times 10^{-45}\,\text{N}^2/\text{Hz}$). For an **attractive** $1/r$ potential at $V(R_{\rm eq}) \gtrsim 10^4\,\text{eV} \gg 2m_3$, relativistic plunging, scalar mass shift past zero / nonlinear screening, vector $\nu\bar\nu$ pair production, and external spacecraft/Earth/Sun potentials invalidate any isolated-cube perturbative limit.

Consequently, LPF does not supply a standalone, bound-free scattering limit on relic neutrinos, and the amplitude bounds in this work rest on the listed coupling classes under the cited experimental, astrophysical, and cosmological constraints in §4.

### 5.2 Hypothetical anti-Hermitian CSL-like C$\nu$B noise and macroscopic localization

Separately from physical neutrino scattering in §5.1, one may test a hypothetical non-QFT classical **anti-Hermitian** CSL-like noise field with the C$\nu$B correlation length $r_C^{\rm eff} = 1/(2\langle p_\nu\rangle) = 1.868\times 10^{-4}\,\text{m}$ (which acts directly on mass density and bypasses fifth-force and stellar-cooling bounds). This standard CSL calculation does not depend on Born neutrino scattering. Using the exact separable cube formula for CSL (matching Carlesso et al., *Phys. Rev. D* **94**, 124036 (2016)):
$$S_F = 2 D_{pp,x}^{\rm (CM)} = 16\pi^{3/2} r_C^3 \lambda N^2 \hbar^2 I_x I_y^2 \xrightarrow{r_C \ll L} \frac{16\pi\lambda\hbar^2 r_C^2 \rho^2 L^2}{m_N^2},$$
we obtain $\lambda_{\rm LPF}(10^{-7}\,\text{m}) = 1.91\times 10^{-9}\,\text{s}^{-1}$ from $S_F^{\rm conv} = 3.15\times 10^{-30}\,\text{N}^2/\text{Hz}$ (using the conservative single-cube bound $S_F^{\rm single} \le S_F^{\rm conv}$; the updated 2024 LPF acceleration-noise bound of Dai, Miao, & Ma, arXiv:2411.17588 — $\lambda_{\rm CSL} \le 8.3\times 10^{-11}\,\text{s}^{-1}$ at $r_C = 10^{-7}\,\text{m}$ — is $\sim 23\times$ tighter). At $r_C^{\rm eff} = 1.868\times 10^{-4}\,\text{m}$:
- $\lambda_{\rm LPF}(r_C^{\rm eff}) = 5.50\times 10^{-16}\,\text{s}^{-1}$ (and rotational noise in arXiv:2501.08971 tightens this by another factor of $\sim 2$ in this exact $r_C$ window),
- Bulk heating ceiling: $H_{\rm LPF}(r_C^{\rm eff}) = \frac{3}{4}\lambda_{\rm LPF}\hbar^2/(m_N^2 r_C^{\rm eff\,2}) = 4.70\times 10^{-23}\,\text{W/kg} = 1.58\times 10^{-6}\,H_{\rm CSL}$.
- Macroscopic localization rates $\Gamma(R,\Delta x)$ (exact sphere form factor $F_R(q) = 3j_1(qR)/(qR)$):
  - **Adler latent image** ($N = 10^5$, $\Delta x = 10^{-7}\,\text{m}$): $\Gamma = 3.94\times 10^{-13}\,\text{s}^{-1}$ (vs. $2.21\times 10^{-7}\,\text{s}^{-1}$ in standard CSL — 6 orders below standard CSL, 12+ orders below $1\,\text{s}^{-1}$).
  - **Human rod/cone** ($N = 10^8$, $\Delta x = 10^{-7}\,\text{m}$): $\Gamma = 3.94\times 10^{-7}\,\text{s}^{-1}$.
  - **GRW dust grain** ($R = 10\,\mu\text{m}$, $\Delta x = 10\,\mu\text{m}$, $\rho = 2\,\text{g/cm}^3$): $\Gamma = 9.86\times 10^{12}\,\text{s}^{-1}$ (caveat: *would* still localize a $10\,\mu\text{m}$ dust grain if one abandoned unitarity and $r_C \sim 10^{-7}\,\text{m}$ and invented an ad-hoc anti-Hermitian coupling with $r_C = 1.87\times 10^{-4}\,\text{m}$).
  - By contrast, for the **allowed Hermitian scalar C$\nu$B** ($m_\phi = 0, g_\nu = 1.2\times 10^{-7}, g_N = 2.73\times 10^{-19}$): $\Gamma_{\rm dust} = 1.27\times 10^{-12}\,\text{s}^{-1}$ (deeply inside the Born regime, $\alpha_{\rm eff}/v_3 = 1.23\times 10^{-9} \ll 1$; decoherence time $2.5\times 10^4\,\text{yr}$ vs. $5.6\times 10^{-11}\,\text{s}$ in CSL). For a much larger $1\,\text{cm}$ Ge sphere, the Born calculation gives environmental decoherence rates $\Gamma(1\,\text{cm}, \Delta x=10^{-7}\,\text{m}) = 223\,\text{s}^{-1}$ and $\Gamma(1\,\text{cm}, 1\,\text{cm}) = 2.03\times 10^{12}\,\text{s}^{-1}$ (an order-of-magnitude Born figure since $\alpha_{\rm eff}/v_3 = 3.28$ is marginal for $\nu_3$ at $R=1\,\text{cm}$, while $\nu_1,\nu_2$ remain perturbative; still $\ll 2.59\times 10^{14}$ and $1.31\times 10^{20}\,\text{s}^{-1}$ in CSL, and purely unitary entanglement/decoherence rather than collapse).

### 5.3 Local clustering / overdensity limits

For a Milky Way escape speed $v_{\rm esc} = 550\,\text{km/s}$ ($p_{\rm esc} = m_\nu v_{\rm esc}$), the Tremaine–Gunn Pauli phase-space limit ($f \le 1$, 2 helicities per flavor) caps $n_{\max} = p_{\rm esc}^3/(3\pi^2)$: $\eta_{\rm TG} = 0.030$ ($m=0.05\,\text{eV}$), $0.42$ ($0.12\,\text{eV}$), and $22.1$ ($0.45\,\text{eV}$; Liouville's theorem $f\le 1/2$ halves these to $\le 11.0$). KATRIN's direct tritium-capture limit is $\eta < 9.7\times 10^{10}$ at 90% CL (arXiv:2202.04587). Every listed scalar and vector coupling class under the cited bounds requires $\eta_{\rm req} \ge 2.3\times 10^{19}$ (scalar, $m_\phi = 1.1\,\text{eV}$), $\ge 4.9\times 10^{30}$ (scalar, $m_\phi = 0$), and $\ge 1.1\times 10^{27}$ (vector, $m_V = 0$), exceeding even KATRIN's direct bound by $\ge 8\text{--}20$ orders of magnitude (while even the conservative spin-uncancelled axial-vector AA upper bound requires $\eta_{\rm req} \ge 8.2\times 10^7$, exceeding the Tremaine–Gunn Pauli ceiling by $>10^6$).

---

## 6. Verification, Convergence, and Comparison with arXiv:2510.00142

- **Quadrature convergence** (scalar, $m_3 = 50\,\text{meV}$, $m_\phi = 0.1\,\text{meV}$, $g_\nu g_N = 1$):

| $(n_q, n_p)$ | $D_{pp}^{\rm (1\,nuc)}$ ($\text{eV}^3$) | $H_{\rm free}$ (W/kg) | $H_{\rm phonon}(1\,\text{mK})$ (W/kg) |
|---|---|---|---|
| $(32, 32)$ | $2.2407146320\times 10^{-11}$ | $1735.3063889$ | $1613.9662915$ |
| $(64, 64)$ | $2.2407330126\times 10^{-11}$ | $1735.3206236$ | $1613.9662534$ |
| $(128, 128)$ | $2.2407329929\times 10^{-11}$ | $1735.3206084$ | $1613.9662519$ |
| $(256, 256)$ | $2.2407329929\times 10^{-11}$ | $1735.3206084$ | $1613.9662519$ |

- **KMS check:** $S(q,+\omega)/S(q,-\omega) = e^{-\omega/T_{\nu,0}}$ matches to relative error `0.0` at $(n_p = 256)$.
- **Limiting case $H_{\rm phonon}(1\,\text{mK})$ vs. $H_{\rm free}$:** matches to $0.05\%$ for $\nu_1$ ($4.2604$ vs. $4.2626\,\text{W/kg}$).
- **Cross-check vs. Pinheiro (JHEP 2026, 148; arXiv:2510.00142):** For the Pino interferometer ($R=1\,\mu\text{m}$, Nb, $N=2.2\times 10^{13}$, $\Delta x = 290\,\text{nm}$, $t_{\rm exp}=0.483\,\text{s}$), our exact vector-mediated C$\nu$B rate gives $\mathrm{SNR}=1$ at $g_\nu g_n = 4.66\times 10^{-17}$ for $m_{Z'} = 1\,\text{meV}$ (deeply inside the Born regime: $2m_3 V_0 R^2 = 3.4\times 10^{-5} \ll 1$, matching arXiv:2510.00142's $\sim 10^{-17}$ flat low-mass reach; at $m_{Z'} = 1\,\text{eV}$ the Born formula gives $1.82\times 10^{-11}$, scaling as $m_{Z'}^2$, where $2m_3 V_0 R^2 \simeq 0.99$ reaches the edge of the Born regime). For Standard Model C$\nu$B decoherence, our exact first-principles calculation (checked by hand to 2 digits: $R_{\rm Pino} \approx 2.0\times 10^{-29}\,\text{s}^{-1}$ vs. numerical $2.82\times 10^{-29}\,\text{s}^{-1}$) yields $s/\sigma_s^T = 1.10\times 10^{-25}$ (Pino) and $3.12\times 10^{-32}$ (MAQRO), smaller than Table II of arXiv:2510.00142 ($1.3\times 10^{-22}$ and $3.7\times 10^{-27}$), whose Pino/MAQRO ratio differs by a factor of $\sim 68$ from exact $N^2 \Delta x^2 (1-Z/A)^2$ scaling (and uses $\sigma_s^T = 1.2\times 10^{-3}$ vs. $\sqrt{100\,\text{s}/1\,\text{yr}} = 1.78\times 10^{-3}$ for MAQRO). Both confirm SM C$\nu$B decoherence is completely negligible.
- **Limiting checks on LPF formulas:** At $r_C = 10^{-7}\,\text{m}$, our exact classical-CSL cube formula (§5.2) recovers $\lambda_{\rm LPF} = 1.91\times 10^{-9}\,\text{s}^{-1}$ from $S_F^{\rm conv} = 3.15\times 10^{-30}\,\text{N}^2/\text{Hz}$ (consistent with arXiv:2501.08971). For physical C$\nu$B scattering off the same cube (§5.1), exact geometric retroreflection gives $S_{F,x}^{\rm retro} = 3.29\times 10^{-47}\,\text{N}^2/\text{Hz}$ ($1.04\times 10^{-17}\,S_F^{\rm conv}$).

## 7. Reproduction Command

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 cnub_csl_analysis.py
```
Runtime: $\approx 25\,\text{s}$ on 1 CPU core (<100 MB RAM), regenerating [`results.json`](results.json).

## References (all opened directly)

1. R. Mishra, A. Vinante, and T. P. Singh, *Phys. Rev. A* **98**, 052121 (2018), [arXiv:1807.03067](https://arxiv.org/abs/1807.03067).
2. J. P. Pinheiro, *J. High Energ. Phys.* **2026**, 148 (2026), [arXiv:2510.00142](https://arxiv.org/abs/2510.00142).
3. S. L. Adler and A. Vinante, *Phys. Rev. A* **97**, 052119 (2018), [arXiv:1801.06857](https://arxiv.org/abs/1801.06857).
4. G. Chauhan and X.-J. Xu, [arXiv:2403.09783](https://arxiv.org/abs/2403.09783) (2024).
5. D. F. G. Fiorillo, A. Lella, et al., [arXiv:2506.19906](https://arxiv.org/abs/2506.19906) (2025).
6. S. Bottaro, A. Caputo, G. Raffelt, and E. Vitagliano, *JCAP* **07**, 071 (2023), [arXiv:2303.00778](https://arxiv.org/abs/2303.00778).
7. E. Hardy and R. Lasenby, *JHEP* **02**, 033 (2017), [arXiv:1611.05852](https://arxiv.org/abs/1611.05852).
8. J. G. Lee, E. G. Adelberger, T. S. Cook, S. M. Fleischer, and B. R. Heckel, *Phys. Rev. Lett.* **124**, 101101 (2020), [arXiv:2002.11761](https://arxiv.org/abs/2002.11761).
9. M. Archidiacono and S. Hannestad, *JCAP* **07**, 046 (2014), [arXiv:1311.3873](https://arxiv.org/abs/1311.3873).
10. G.-y. Huang, T. Ohlsson, and S. Zhou, *Phys. Rev. D* **97**, 075009 (2018), [arXiv:1712.04792](https://arxiv.org/abs/1712.04792).
11. N. Blinov, K. J. Kelly, G. Krnjaic, and S. D. McDermott, *Phys. Rev. Lett.* **123**, 191102 (2019), [arXiv:1905.02727](https://arxiv.org/abs/1905.02727).
12. J. M. Berryman et al., [arXiv:2203.01955](https://arxiv.org/abs/2203.01955) (2022).
13. M. Buschmann et al., *Phys. Rev. Lett.* **128**, 091102 (2022), [arXiv:2111.09892](https://arxiv.org/abs/2111.09892).
14. J. A. Dror, R. Lasenby, and M. Pospelov, *Phys. Rev. Lett.* **119**, 141803 (2017), [arXiv:1705.06726](https://arxiv.org/abs/1705.06726).
15. M. Ghosh, Y. Grossman, W. Tangarife, X.-J. Xu, and B. Yu, [arXiv:2209.07082](https://arxiv.org/abs/2209.07082) (2022/2024) and [arXiv:2405.16801](https://arxiv.org/abs/2405.16801) (2024).
16. CONUS+ Collaboration, [arXiv:2501.05206](https://arxiv.org/abs/2501.05206) (2025); V. De Romeri et al., [arXiv:2501.17843](https://arxiv.org/abs/2501.17843) (2025).
17. KATRIN Collaboration, *Phys. Rev. Lett.* **129**, 011806 (2022), [arXiv:2202.04587](https://arxiv.org/abs/2202.04587).
18. D. G. A. Altamura, A. Vinante, and M. Carlesso, [arXiv:2501.08971](https://arxiv.org/abs/2501.08971) (2025).
19. Y. Dai, H. Miao, and Y. Ma, [arXiv:2411.17588](https://arxiv.org/abs/2411.17588) (2024).
20. XENONnT Collaboration, *Phys. Rev. Lett.* **136**, 120201 (2026), [arXiv:2506.05507](https://arxiv.org/abs/2506.05507).
21. MAJORANA Collaboration (I. J. Arnquist et al.), *Phys. Rev. Lett.* **129**, 080401 (2022), [arXiv:2202.01343](https://arxiv.org/abs/2202.01343).
22. K. Piscicchia et al., [arXiv:1710.01973](https://arxiv.org/abs/1710.01973) (2017).
23. M. Carlesso, S. Donadi, L. Ferialdi, M. Paternostro, H. Ulbricht, and A. Bassi, *Nature Phys.* **18**, 243 (2022), [arXiv:2203.04231](https://arxiv.org/abs/2203.04231).
