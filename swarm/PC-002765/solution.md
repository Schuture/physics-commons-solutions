# PC-002765: Small-Scale Magnetic Field Amplitude from Second-Order Cosmological Perturbations Around $k = 10\,h\,\mathrm{kpc}^{-1}$

## 1. Executive Answer

For flat $\Lambda$CDM (Planck 2018 parameters: $h = 0.6736$, $\omega_b = 0.02237$, $\omega_c = 0.1200$, $T_0 = 2.7255\,\mathrm{K}$, $N_{\rm eff} = 3.046$, $Y_p = 0.2454$, $A_s = 2.100 \times 10^{-9}$, $n_s = 0.9649$, $k_{\rm pivot} = 0.05\,\mathrm{Mpc}^{-1}$) with initially adiabatic scalar perturbations and zero seed magnetic field, the target wavenumber is
$$k = 10\,h\,\mathrm{kpc}^{-1} = 10^{4}\,h\,\mathrm{Mpc}^{-1} = 6736\,\mathrm{Mpc}^{-1}\,.$$
We compute the power per logarithmic comoving wavenumber
$$Q(k, z) \equiv \sqrt{\frac{k^3 P_B(k, z)}{2\pi^2}}\qquad \left(\Delta_B^2(k,z) = Q^2(k,z)\right)$$
for the **comoving** magnetic field $a^2 \mathbf{B}_{\rm phys}$ ($a = 1$ today) in **Gaussian Gauss**, from deep radiation domination ($z \sim 10^8$) through recombination ($z_\star = 1090.28$) and post-recombination photon–baryon sourcing down to $z = 10$ (prior to reionization).

### Summary at $k = 10\,h\,\mathrm{kpc}^{-1} = 6736\,\mathrm{Mpc}^{-1}$

| Mechanism / Approximation | $Q(k, z=10)$ [G, comoving $a^2 B_{\rm phys}$] | $\Delta_B^2 = Q^2$ [$\mathrm{G}^2$] | $B_{\rm phys}(z=10)$ [G] | Dominant sourcing epoch | Status of 2nd-order PT & local $\delta_{x_e}$ |
|---|---:|---:|---:|---|---|
| **Perturbed-recomb. Compton drag + non-perturbative TH10 $v_{bc}$** (primary estimate, 3D Maxwellian-avg.) | **$5.18 \times 10^{-26}$** (1$\sigma$: $4.89\times 10^{-26}$) | $2.68 \times 10^{-51}$ | $6.26 \times 10^{-24}$ | $z \approx 1100 \to 150$ (99.7% frozen by $z=100$) | Density/velocity controlled ($\sigma_m < 0.2$ at $z \ge 100$); **extrapolates local $\delta_{x_e}$ equation beyond its $k \lesssim 10^3\,\mathrm{Mpc}^{-1}$ validity bound** |
| Same, **pure 2nd order** ($v_{bc} = 0$, no advection suppression; `k_tab=320` limit) | $1.03 \times 10^{-25}$ (`160k`: $9.75\times 10^{-26}$) | $1.06 \times 10^{-50}$ | $1.24 \times 10^{-23}$ | $z \approx 1100 \to 150$ | Overestimates by $\sim 2.0\times$ due to omitted $v_{bc}$ phase advection; same $k \lesssim 10^3\,\mathrm{Mpc}^{-1}$ local-$\delta_{x_e}$ caveat |
| Same, adding pre-$z=1090$ sourcing in quadrature ($Q_{z>1090} = 3.08\times 10^{-27}$ G) | $5.19 \times 10^{-26}$ | $2.69 \times 10^{-51}$ | $6.28 \times 10^{-24}$ | $z \approx 1300 \to 150$ | Same caveat |
| **Biermann battery** (exact 5D complex TH10 $v_{bc}$ avg., $\delta_e = \delta_b + \delta_{x_e}$, `literature_and_diagnostics.py`) | $4.56 \times 10^{-27}$ ($z=20$: $1.63\times 10^{-27}$, $z=30$: $8.24\times 10^{-28}$) | $2.08 \times 10^{-53}$ | $5.51 \times 10^{-25}$ | $z \approx 50 \to 10$ | **Marginal at $z=10$** ($\sigma_m(<k,z=10) = 1.57$, $z_{\rm NL}=16.8$); controlled at $z \ge 30$ |
| Biermann battery (signed-real-RMS TH10 $v_{bc}$ approx., $\delta_e = \delta_b + \delta_{x_e}$, `higher_order_vbc.py`) | $9.32 \times 10^{-27}$ ($z=30$: $2.79\times 10^{-27}$) | $8.69 \times 10^{-53}$ | $1.13 \times 10^{-24}$ | $z \approx 50 \to 10$ | Overestimates high-$k$ $v_{bc}$ boost by $\sim 2\times$ vs exact 5D complex average |
| Biermann battery ($\delta_e = \delta_b$, no $\delta_{x_e}$, real-RMS TH10 avg.) | $2.23 \times 10^{-26}$ ($v_{bc}=0$: $1.23\times 10^{-26}$) | $4.97 \times 10^{-52}$ | $2.70 \times 10^{-24}$ | $z \approx 50 \to 10$ | Marginal at $z=10$ |
| **Combined Compton drag ($\delta_{x_e}$+TH10) + Biermann (5D complex / real-RMS)** (quadrature) | **$5.20 \times 10^{-26}$** (real-RMS: $5.26\times 10^{-26}$) | $2.70 \times 10^{-51}$ | $6.29 \times 10^{-24}$ | $z \approx 1100 \to 10$ | Dominated ($99.2\%$ of $Q^2$; $96.9\%$ real-RMS) by $z \ge 100$ drag |
| **Unperturbed-$x_e$ Compton drag** (Regime II, $z = 10^4 \to 10$, $\delta_{x_e}=0$) | $7.75 \times 10^{-32}$ | $6.00 \times 10^{-63}$ | $9.38 \times 10^{-30}$ | $z \approx 1300 \to 100$ | Suppressed $1.3 \times 10^6\times$ below $\delta_{x_e}$ channel (baryon Jeans cutoff) |
| **Pre-recomb. RD tight-coupling Harrison** (Regime I, $z = 10^8 \to 10^4$, $\delta_{x_e}=0$) | Peak $\sim 1.1\times 10^{-29}$ at $\eta=\eta_D$; decays to $7.2\times 10^{-34}$ ($2.5\eta_D$) and $2.3\times 10^{-40}$ ($3.5\eta_D$) | $\ll 10^{-67}$ | $\ll 10^{-38}$ | $z_D \approx 1.4\times 10^6$ | Unwinds exponentially via photon shear viscosity under exact Harrison relation |

**Headline result and validity caveat:** Under our local perturbed-recombination model with non-perturbative Tseliakhovich–Hirata (2010) streaming-velocity resummation, the comoving magnetic field amplitude at $k = 10\,h\,\mathrm{kpc}^{-1}$ ($6736\,\mathrm{Mpc}^{-1}$) and $z = 10$ is
$$Q(10\,h\,\mathrm{kpc}^{-1}, z = 10) \approx 5.2 \times 10^{-26}\,\mathrm{G}\qquad \left(\Delta_B^2 \approx 2.7 \times 10^{-51}\,\mathrm{G}^2\right),$$
**subject to the essential caveat highlighted by [Lee & Ali-Haïmoud (2024)](https://arxiv.org/abs/2404.03655) (citing [Venumadhav & Hirata 2015](https://arxiv.org/abs/1409.1240)) that the local ionization-perturbation equation is strictly valid only for $k \lesssim 10^3\,\mathrm{Mpc}^{-1}$—well below our target $k = 6736\,\mathrm{Mpc}^{-1}$—because finite Ly-$\alpha$ and ionizing-continuum photon propagation between crests and troughs modifies $\delta_{x_e}$ on smaller scales.** Accordingly, this headline figure is an **extrapolation** of the local perturbed-recombination equation into the non-local radiative-transfer regime, with a conservative systematic uncertainty factor of **$\sim 2\text{--}3\times$** (spanning roughly $\sim 2\text{--}15 \times 10^{-26}\,\mathrm{G}$ across Ly-$\alpha$ escape-rate brackets; see Section 7 and `lyalpha_sobolev_tests.py`). Specifically, at $k = 6736\,\mathrm{Mpc}^{-1}$, $\lambda_{\rm phys}/L_{\rm Sobolev} = 0.191\text{--}0.182$ across $z = 1100\text{--}700$ (crossing unity at $k \approx 1250\,\mathrm{Mpc}^{-1}$), and varying the Ly-$\alpha$ Sobolev escape-rate perturbation $\delta\ln K_H$ shifts $Q(v_{bc}=0)$ by $-37.8\%$ (isotropic $-\theta_b/(3H)$), $+39.3\%$ (non-local $\delta C_r = 0$), and $-63.1\%$ (1D $-\theta_b/H$), while shifting the TH10 $v_{bc}$-averaged result by $+47.8\%$ ($\delta C_r = 0$), $+53.0\%$ (isotropic $-\theta_b/(3H)$), and $+193\%$ (1D $-\theta_b/H$). Even at the $k = 1000\,\mathrm{Mpc}^{-1}$ local validity boundary ($\lambda_{\rm phys}/L_{\rm Sobolev} = 1.29$), including the isotropic Sobolev velocity-gradient term of [Lee & Ali-Haïmoud (2024)](https://arxiv.org/abs/2404.03655) Eq. (1) shifts $Q_{\rm TH10}$ from $6.21\times 10^{-26}$ to $2.53\times 10^{-26}\,\mathrm{G}$ ($-59.3\%$). Secondary uncertainties include the $\sim 12\text{--}17\%$ TH10 matching residual at $z=1090$, the $-16.5\%$ He-recombination sensitivity, and $\mathcal{O}(1)$ nonlinear-collapse uncertainty on the subdominant $z \le 30$ Biermann contribution. By comparison, unperturbed-$x_e$ Compton drag alone yields $7.75 \times 10^{-32}\,\mathrm{G}$, roughly six orders of magnitude smaller.

**Central physical mechanism:** Standard second-order Compton drag at $k \sim 10\,h\,\mathrm{kpc}^{-1}$ is **not** dominated by the $\delta_\gamma \Delta v_{\gamma b}$ slip or $v_b \Pi_\gamma$ anisotropic-stress sources (which Silk-damp and Jeans-suppress to $7.8 \times 10^{-32}\,\mathrm{G}$). Instead, within the local perturbed-recombination model, it is overwhelmingly dominated (by $\sim 10^5\text{--}10^6\times$ in amplitude) by the **squeezed coupling between small-scale ionization fluctuations $\delta_{x_e}(\mathbf{k}_1 \approx \mathbf{k})$ and the large-scale photon–baryon streaming velocity $\Delta\mathbf{v}_{\gamma b}(\mathbf{k}_2 \sim 0.01\text{--}0.3\,\mathrm{Mpc}^{-1})$** (peak $q$-bin $0.03\text{--}0.1\,\mathrm{Mpc}^{-1}$, matching the BAO streaming-velocity peak $k_{\rm peak} = 0.0301\,\mathrm{Mpc}^{-1}$, $\sigma_{v_{bc}}(z=1090) = 29.56\,\mathrm{km/s}$). Because $\int k v_{bc}\,d\eta \gg 1$, third- and higher-order advection is **non-perturbative** at $k = 10\,h\,\mathrm{kpc}^{-1}$; solving it via the Tseliakhovich–Hirata (2010) baryon-frame ODE averaged over the 3D Maxwellian $P(\mathbf{v}_{bc})$ reduces the baseline ($\delta\ln K_H = 0$) $Q$ by a factor $0.444$ (from $1.17\times 10^{-25}$ to $5.18\times 10^{-26}\,\mathrm{G}$). Because $99.7\%$ of this field is frozen in by $z = 100$ (where $\Delta_m = 0.0826$, $\sigma_m < 0.2$, $\Delta_b = 2.6\times 10^{-4}$, $\Delta_{x_e} = 8.3\times 10^{-5}$), density and velocity perturbation theory is **controlled** once $v_{bc}$ advection is resummed, leaving non-local Ly-$\alpha$/continuum radiative transfer during recombination as the dominant open theoretical uncertainty at $k = 6736\,\mathrm{Mpc}^{-1}$.

---

## 2. Governing Equations, Units, and Exact Identities

All internal Boltzmann lengths and conformal times $\eta$ are in $\mathrm{Mpc}$ ($c=1$, $a=1$ today). Electromagnetic constants are in Gaussian CGS ($\omega_p^2 = 4\pi n_e e^2/m_e$). Metric signature is conformal Newtonian (Poisson) gauge following Ma & Bertschinger (1995), normalized to primordial curvature perturbation $\zeta_{\rm in} = -1$ with $\Delta_\zeta^2(k) = A_s (k/k_{\rm pivot})^{n_s - 1}$.

### 2.1 Generalized Ohm's Law and Exact $\delta_{x_e}$ Entry
From electron, proton, and neutral-H momentum equations (keeping the exact prefactor $(1-\beta^3)/(1+\beta) = 0.999456$ with $\beta = m_e/m_p$, and verifying tight e–p Coulomb and p–H charge-exchange coupling in Section 6):
- Dividing the electron momentum balance by $e n_e = e \bar{n}_e (1 + \delta_b + \delta_{x_e})$ cancels $\delta_e$ from the Compton drag term identically, giving the electric field (matching [Carrilho & Malik 2019](https://arxiv.org/abs/1902.00459), Eq. 29 and [Fidler, Pettinari & Pitrou 2016](https://arxiv.org/abs/1511.07801), Eq. 1):
  $$E_{\underline{k}} = \frac{1-\beta^3}{1+\beta}\frac{4\sigma_T \rho_\gamma}{3 e}\left[(1+\delta_\gamma - 2\psi)(v_{\gamma k} - v_{b k}) - \frac{3}{4} v_b^l \Pi_{\gamma, lk}\right] - \frac{\partial_k p_e}{a e n_e}\,.$$
- Adding proton and neutral-H momentum equations (tight p–H coupling, $|v_p - v_H|/|v_\gamma - v_b| \sim 10^{-6}$ at $z=100\text{--}500$) and dividing by $\rho_b = \bar{\rho}_b (1 + \delta_b)$ leaves $\delta_{x_e}$ uncancelled because $n_e/\rho_b \propto x_e(1+\delta_{x_e})$:
  $$(\partial_\eta + \mathcal{H}) v_{b k} = \frac{\kappa'}{R}(1 + \delta_{x_e})\left[(1+\delta_\gamma + \phi - 2\psi)(v_{\gamma k} - v_{b k}) - \frac{3}{4} v_b^l \Pi_{\gamma, lk}\right] - \frac{\partial_k p_b}{\rho_b} - \partial_k \psi\,,$$
  where $\kappa' = a n_e \sigma_T$ and $R = 3\rho_b/(4\rho_\gamma)$.
- Faraday's law in the tetrad frame ([Carrilho & Malik 2019](https://arxiv.org/abs/1902.00459), Eqs. 31–32) yields:
  $$\partial_\eta (a^2 B_{\underline{i}}) = C_0(a)\,\epsilon_{ijk}\partial^j\left[\Delta v_{\gamma b, \text{v}}^{k} + (\delta_\gamma + \phi - 2\psi)\Delta v_{\gamma b}^{,k} + \frac{3}{4} v_{b,l} D^{lk}\Pi_\gamma\right] - a \frac{k_B \bar{T}_b}{e} \epsilon_{ijk} (\partial^j \delta_e)(\partial^k \delta_{T_b})\,,$$
  with $C_0(a) = \frac{1-\beta^3}{1+\beta}\frac{4\sigma_T \rho_{\gamma 0}}{3 e} a^{-2}$ (`E_drag_pref0_G` $= 7.7095 \times 10^{-28}\,\mathrm{G}$, $C_0(a=1) = 7.7053 \times 10^{-28}\,\mathrm{G}$) and Biermann prefactor $k_B T_0 / (e\,\mathrm{Mpc}) = 2.5389 \times 10^{-31}\,\mathrm{G}\cdot\mathrm{Mpc}$.

### 2.2 Linear-LHS Photon Flux Formulation & Exact Harrison Identity
To avoid catastrophic $1/k$ cancellation in the photon free-streaming term, `mag_second_order.py` evolves the exact energy-flux photon vector variable $q_{g,x}^{(2)} = \frac{3}{4} F_{\gamma,1,x}^{(2)} = v_{g,x}^{(2)} + (\delta_\gamma v_{g,x}^{(1)})$ coupled to $(v_{b,x}^{(2)}, q_{2,x}^{(2)})$:
$$\begin{aligned}
(\partial_\eta + \mathcal{H}) v_{b,x}^{(2)} &= \frac{\kappa'}{R}\left[(q_{g,x}^{(2)} - v_{b,x}^{(2)}) + (v_b \tilde\delta_\gamma)_x + \mathrm{aniso}_x + (\delta_{x_e}\Delta v_{\gamma b})_x\right],\\
\partial_\eta q_{g,x}^{(2)} + \frac{1}{5} k q_{2,x}^{(2)} &= -\kappa'\left[(q_{g,x}^{(2)} - v_{b,x}^{(2)}) + (v_b \tilde\delta_\gamma)_x + \mathrm{aniso}_x + (\delta_{x_e}\Delta v_{\gamma b})_x + (\delta_b \Delta v_{\gamma b})_x\right],\\
\partial_\eta q_{2,x}^{(2)} - k q_{g,x}^{(2)} &= -\left(0.9\kappa' + \frac{3}{\eta}\right) q_{2,x}^{(2)} + 0.9\kappa'\,q_{2,\rm src}^{(2)}\,.
\end{aligned}$$
All geometric projections and the exact $\delta_{x_e}$ cancellation / tight-coupling cancellation are verified symbolically with SymPy in `verify_independent.py`. In deep RD ($x_e = \text{const}$, $p_e = 0$), Ohm's law integrates identically to the **exact Harrison relation**:
$$a^2 B_y(\eta) = \left(\frac{C_0(a) R(a)}{a \kappa'(a)}\right) a k v_{b,x}^{(2)}(\eta) = \frac{1-\beta^3}{1+\beta}\frac{\bar\rho_b c^2}{e \bar{n}_e\,\mathrm{Mpc}}\,a k v_{b,x}^{(2)}(\eta)\,,$$
verified numerically to ratio **`1.000000000000`** in both `rd_and_highk_probe.py` ($z = 5000$) and `verify_independent.py` ($a = 2\times 10^{-4}$). This explains the exact tight-coupling cancellation of `aniso` and `slip` to $\mathcal{O}(R)$ (resolving the printed sign error $1 + 1/(1+R)$ in [Saga et al. 2015](https://arxiv.org/abs/1504.03790) Eq. 88 — exact value is $1 - 1/(1+R) = R/(1+R)$) and allows us to compute Regime I without $10^5\times$ numerical cancellation.

### 2.3 Why $\delta_{x_e} \times \Delta v_{\gamma b}$ Dominates at $k = 10\,h\,\mathrm{kpc}^{-1}$
An ablation in `solve_pc002765.py` confirms the mechanism cleanly:
- Turning off $\delta_{x_e}$ in the 2nd-order magnetogenesis equation (`dxe_in_lin_only`) drops $Q(10\,h\,\mathrm{kpc}^{-1}, z=10)$ from $9.75\times 10^{-26}\,\mathrm{G}$ to **$8.02 \times 10^{-32}\,\mathrm{G}$** (matching $\delta_{x_e}=0$: $7.75 \times 10^{-32}\,\mathrm{G}$).
- A $q$-bin decomposition of the convolution integral at $k = 6736\,\mathrm{Mpc}^{-1}$ (`literature_and_diagnostics.py`, quadrature sum $9.70\times 10^{-26}\,\mathrm{G}$) shows that essentially $100\%$ of the variance comes from squeezed triangles with $q \equiv k_2 \ll k_1 \approx k$:

| $q$-bin [$\mathrm{Mpc}^{-1}$] | $Q_{\rm bin}$ [G] |
|---|---:|
| $[10^{-4}, 3\times 10^{-3}]$ | $4.27 \times 10^{-28}$ |
| $[3\times 10^{-3}, 10^{-2}]$ | $1.21 \times 10^{-26}$ |
| $[10^{-2}, 3\times 10^{-2}]$ | **$5.89 \times 10^{-26}$** |
| $[3\times 10^{-2}, 10^{-1}]$ | **$6.54 \times 10^{-26}$** |
| $[10^{-1}, 3\times 10^{-1}]$ | $3.52 \times 10^{-26}$ |
| $[3\times 10^{-1}, 1.0]$ | $1.50 \times 10^{-26}$ |
| $[1.0, 10.0]$ | $7.20 \times 10^{-27}$ |
| $[10.0, 10^2]$ | $1.16 \times 10^{-27}$ |
| $[10^2, 10^3]$ | $1.57 \times 10^{-28}$ |
| $[10^3, 10^4]$ | $1.44 \times 10^{-29}$ |

Physically, the CMB radiation wind $\Delta \mathbf{v}_{\gamma b}(\mathbf{L})$ (coherent over Mpc scales) pushes uniformly per free electron, so a small-scale spatial modulation $\delta_{x_e}(\mathbf{x})$ produces a spatially varying acceleration per baryon $\propto x_e(\mathbf{x})\,\Delta\mathbf{v}_{\gamma b}$, directly spinning up baryon vorticity $\nabla \times \mathbf{v}_b^{(2)} \propto k\,\delta_{x_e}\,\Delta v_{\gamma b}$ between $z \approx 1100$ and $z \approx 150$. That vortical baryon velocity changes the electron drift relative to the CMB, giving $\partial_\eta(a^2 \mathbf{B}) = -k C_0(a)\mathbf{v}_{b,\perp}^{(2)}$.

---

## 3. Code Verification and Literature Benchmarks

1. **Background & recombination (`recomb.py`, Planck 2018 RecFast 3-level atom):** $z_{\rm eq} = 3401.97$, $k_{\rm eq} = 0.01038\,\mathrm{Mpc}^{-1}$, $z_\star(\tau=1) = 1090.28$, $r_s(z_\star) = 144.408\,\mathrm{Mpc}$ (Planck 2018: $144.43\,\mathrm{Mpc}$), $\eta_0 = 14174.5\,\mathrm{Mpc}$, $\eta_\star = 280.40\,\mathrm{Mpc}$.
2. **Independent linear Einstein–Boltzmann cross-check (`boltzmann.py` `scipy` vs `boltzmann_fast.py` Numba IMEX):** At $k = 0.1\,\mathrm{Mpc}^{-1}$, $z = 100$ ($\ell_{\max,\gamma}=100$, $\ell_{\max,\nu}=25$, polarization + $\delta_{x_e}$ on):
   - `scipy`: $\delta_\gamma = -0.194610$, $v_\gamma = -0.008689$, $\Pi_\gamma = -0.006808$, $\delta_b = -158.6636$, $\delta_{x_e} = +30.8084$
   - `numba`: $\delta_\gamma = -0.194013$, $v_\gamma = -0.008605$, $\Pi_\gamma = -0.007209$, $\delta_b = -158.5174$, $\delta_{x_e} = +30.7839$ (0.09% agreement on $\delta_b$ and $\delta_{x_e}$).
3. **Exact finite-difference check of perturbed recombination (`_dxe_coeffs`):** Analytical Jacobian vs direct finite difference of the Peebles/RecFast $\dot x_H$ rate matches to **5 digits** at $z = 1100$ and $z = 900$, and to machine precision for $z \le 500$.
4. **Benchmark vs [Fidler, Pettinari & Pitrou (2016)](https://arxiv.org/abs/1511.07801) and [Carrilho & Malik (2019)](https://arxiv.org/abs/1902.00459) (SONG):**
   - $Q(k = 0.5\,\mathrm{Mpc}^{-1}, z = 10)$: **`1.031e-29 G`** ($\delta_{x_e}$ on) vs `1.05e-29 G` reported in [Carrilho & Malik (2019)](https://arxiv.org/abs/1902.00459) Sec. 3.2 (**1.8% agreement**; turning $\delta_{x_e}$ off gives $2.923\times 10^{-30}\,\mathrm{G}$). Caveat: `SONG`'s default parameter sets `has_perturbed_recombination_stz = _FALSE_`, and neither [Fidler et al. (2016)](https://arxiv.org/abs/1511.07801) nor [Carrilho & Malik (2019)](https://arxiv.org/abs/1902.00459) explicitly states whether perturbed recombination was enabled. Visually, Fig. 2 (left, `Ad`) of [Carrilho & Malik (2019)](https://arxiv.org/abs/1902.00459) dips near $k \approx 0.25\,\mathrm{Mpc}^{-1}$ and rises to $1.05\times 10^{-29}\,\mathrm{G}$ at $0.5\,\mathrm{Mpc}^{-1}$ (matching our $\delta_{x_e}$-on shape, not $\delta_{x_e}$-off), while at $k = 0.067\,\mathrm{Mpc}^{-1}$ ($0.1\,h\,\mathrm{Mpc}^{-1}$) our solver gives $9.55\times 10^{-30}\,\mathrm{G}$, roughly $1.5\times$ above $\sim 6\times 10^{-30}\,\mathrm{G}$ read from Fig. 2 (left).
   - Smoothed field $B_\lambda(\lambda = 3\,\mathrm{Mpc}, z = 10)$: **`1.658e-29 G`** vs `~2e-29 G` at a few Mpc in [Fidler et al. (2016)](https://arxiv.org/abs/1511.07801) Abstract/Conclusion.
   - Super-horizon causal slope ($z = 1100$, $k = 10^{-3}\text{--}2.3\times 10^{-3}\,\mathrm{Mpc}^{-1}$): **`3.481`** ($\delta_{x_e}$ on), **`3.483`** ($\delta_{x_e}$ off) vs exact analytic limit $3.500$ (slightly lowered by $n_s = 0.9649$).
5. **Benchmark vs [Saga, Ichiki, Takahashi & Sugiyama (2015)](https://arxiv.org/abs/1504.03790) (WMAP9, $n_s = 1.0$, $z = 1100$, $\delta_{x_e}=0$):**
   - At $k = 0.5\,h\,\mathrm{Mpc}^{-1}$: $B_{\rm rec} = 8.974\times 10^{-25}\,\mathrm{G}$ ($Q_{\rm com} = 7.403\times 10^{-31}\,\mathrm{G}$), vs Saga's quoted $B_{\rm rec} \approx 5.0\times 10^{-24}\,\mathrm{G}$ ($\sim 5.6\times$ difference, consistent with Saga's printed sign bug in Eq. 88 and/or $1/\sqrt{2\pi^2} \approx 0.225$ convention). At $k = 30\,h\,\mathrm{Mpc}^{-1}$, exact cancellation reduces $B_a = 1.33\times 10^{-21}\,\mathrm{G}$ and $B_2 = 1.34\times 10^{-21}\,\mathrm{G}$ by $140\times$ to $B_{\rm tot} = 9.50\times 10^{-24}\,\mathrm{G}$ (and note [Fidler et al. 2016](https://arxiv.org/abs/1511.07801) footnote 2 confirming Saga's $B_{\rm rec}$ must be multiplied by $(1+z_{\rm rec})^{-2} \sim 10^{-6}$ to compare to comoving fields today).
6. **Comparison vs [Naoz & Narayan (2013)](https://arxiv.org/abs/1304.5792) (Biermann battery):**
   - **Important unit conversion:** In [Naoz & Narayan (2013)](https://arxiv.org/abs/1304.5792), $\mathbf{B}$ is the **physical** magnetic field $B_{\rm phys}$ (their Eq. 7 evolves $a^2 \mathbf{B}$, explicitly noting below Eq. 7 that they do not rescale to $\tilde{\mathbf{B}} = a^2 \mathbf{B}$; their Eq. 13 consistently evolves $a^2 \beta$ for the physical-field integrand $\beta$), whereas our $Q(k,z)$ and comoving dimensional bound $(c k_B \bar{T}_b/e)\,t\,k^2\,|\delta_b \delta_{T_b}|$ are for the **comoving** field $a^2 B_{\rm phys} = (1+z)^{-2} B_{\rm phys}$.
   - Converting [Naoz & Narayan (2013)](https://arxiv.org/abs/1304.5792) Fig. 2 consistently by $(1+z)^{-2}$ (verified in `verify_independent.py`):
     - At $k = 1000\,\mathrm{Mpc}^{-1}, z = 100$ ($(1+z)^2 = 10201$): Naoz & Narayan Fig. 2 gives $B_{\rm phys} \approx (2.0\text{--}2.3)\times 10^{-25}\,\mathrm{G}$, corresponding to comoving $a^2 B_{\rm phys} \approx (2.0\text{--}2.3)\times 10^{-29}\,\mathrm{G}$. This lies **$\sim 60\times$ below** the comoving dimensional upper bound ($1.29\times 10^{-27}\,\mathrm{G}$; physical $1.38\times 10^{-23}\,\mathrm{G}$) and **$\sim 10\times$ below** our own $v_{bc}=0$ Biermann result ($1.98\times 10^{-28}\,\mathrm{G}$ comoving / $2.11\times 10^{-24}\,\mathrm{G}$ physical for $\delta_e = \delta_b + \delta_{x_e}$; $4.27\times 10^{-28}\,\mathrm{G}$ comoving for $\delta_e = \delta_b$).
     - At $k = 1000\,\mathrm{Mpc}^{-1}, z = 30$ ($(1+z)^2 = 961$): Fig. 2 gives $B_{\rm phys} \approx (2.5\text{--}4.6)\times 10^{-25}\,\mathrm{G}$, or comoving $(2.6\text{--}4.8)\times 10^{-28}\,\mathrm{G}$, again cleanly below the comoving dimensional bound ($5.49\times 10^{-26}\,\mathrm{G}$) and below our result ($1.20\times 10^{-27}\,\mathrm{G}$ comoving at $v_{bc}=0$; $7.07\times 10^{-27}\,\mathrm{G}$ with 5D $v_{bc}$).
     - At $k = 1000\,\mathrm{Mpc}^{-1}, z = 10$ ($(1+z)^2 = 121$): Fig. 2 gives $B_{\rm phys} \approx 6.5\times 10^{-25}\,\mathrm{G}$, or comoving $5.4\times 10^{-27}\,\mathrm{G}$, cleanly below the bound ($8.29\times 10^{-25}\,\mathrm{G}$) and below our result ($1.19\times 10^{-26}\,\mathrm{G}$ comoving at $v_{bc}=0$; $2.67\times 10^{-26}\,\mathrm{G}$ with 5D $v_{bc}$).
   - As diagnosed by [Lee & Ali-Haïmoud (2024)](https://arxiv.org/abs/2404.03655), Naoz & Narayan (2013) obtain a lower amplitude than both our solver and [Lee & Ali-Haïmoud (2024)](https://arxiv.org/abs/2404.03655) primarily because they set $\delta_e = \delta_{x_e}$ rather than $\delta_e = \delta_b + \delta_{x_e}$ (omitting the dominant $\delta_b$ term as well as $\delta_{T_b}$ in Eq. 5), and because they replaced complex transfer functions with angle-averaged RMS magnitudes $\langle|\mathcal{T}_\alpha|^2\rangle^{1/2}$ prior to integrating $P_B$ (their Fig. 2 also exhibits an anomalous $k^{1.7}$ small-$k$ slope and a solid/dashed legend-vs-caption swap).
7. **Comparison vs [Lee & Ali-Haïmoud (2024)](https://arxiv.org/abs/2404.03655) (Biermann battery with perturbed recombination and $v_{bc}$):**
   - [Lee & Ali-Haïmoud (2024)](https://arxiv.org/abs/2404.03655) compute the Biermann-battery magnetic field on $k = 10\text{--}10^4\,\mathrm{Mpc}^{-1}$ using `CLASS` + modified `HyRec-2` down to $z = 1060$, sub-horizon TH10 equations with perturbed recombination ($\delta_{n_e} = \delta_b + \delta_{x_e}$, including the isotropic Sobolev term $\frac{\partial\ln C}{\partial\ln R_{\rm Ly\alpha}}(\frac{\theta_b}{3H}-\delta_b)$ in their Eq. 1), and exact 5D complex angular averaging of $P_B(\mathbf{k}, \mathbf{v}_{bc})$ over $\hat{\mathbf{k}}$, $\hat{\mathbf{k}}_1$, and the 3D Maxwellian $P(\mathbf{v}_{bc})$ (while neglecting photon drag, Appendix A.1). They report **physical** fields in $\mathrm{nG}$ ($1\,\mathrm{nG} = 10^{-9}\,\mathrm{G}$), finding an integrated physical rms $\langle B_{\rm phys}^2\rangle^{1/2} \simeq (4\text{--}5)\times 10^{-15}\,\mathrm{nG}$ over $20 \lesssim z \lesssim 100$ (peaking at $\simeq 5.1\times 10^{-15}\,\mathrm{nG}$ near $z \approx 60$, and $\simeq 3.7\text{--}4\times 10^{-15}\,\mathrm{nG}$ at $z = 20$, corresponding to comoving $a^2 B_{\rm rms} \approx 8.5\times 10^{-27}\,\mathrm{G}$), and showing that complex $v_{bc}$ transfer phases change the small-$k$ scaling from $Q \propto k^{7/2}$ ($v_{bc}=0$) to $k^{5/2}$ ($v_{bc}\neq 0$).
   - **Direct cross-check (`literature_and_diagnostics.py`):** Implementing Eqs. (9)–(15) & Appendix B of [Lee & Ali-Haïmoud (2024)](https://arxiv.org/abs/2404.03655) with our TH10 transfer functions ($\delta\ln K_H = 0$):
     - Linear transfers $(1+z)T_{n_e}$ and $(1+z)T_{T_b}$ at $k = 100, 1000\,\mathrm{Mpc}^{-1}, z = 20$ match their Fig. 1 to $\sim 1\text{--}2\%$ for both $v_\parallel = 0$ ($-134{,}819 / -78{,}958$ at $k=100$; $-38{,}249 / -23{,}250$ at $k=1000$) and $v_\parallel = 17\,\mathrm{km/s}$ ($+17{,}678 + 119{,}848i$ at $k=100$; $+23{,}596 + 27{,}350i$ at $k=1000$, with opposite imaginary sign from our baryon-frame $+\mathbf{v}_{bc}$ convention).
     - At $v_{bc} = 0, z = 20$, our Biermann spectrum agrees with their Fig. 2 (dashed orange) within $\sim 5\text{--}15\%$ across all scales: $1.05\times 10^{-17}\,\mathrm{nG}$ vs $\sim 1.1\times 10^{-17}\,\mathrm{nG}$ at $k = 100\,\mathrm{Mpc}^{-1}$, $1.43\times 10^{-15}\,\mathrm{nG}$ (comoving $3.23\times 10^{-27}\,\mathrm{G}$) vs $\sim 1.5\text{--}1.6\times 10^{-15}\,\mathrm{nG}$ at $k = 1000\,\mathrm{Mpc}^{-1}$, and $7.69\times 10^{-16}\,\mathrm{nG}$ (comoving $1.74\times 10^{-27}\,\mathrm{G}$) vs $\sim 6.5\times 10^{-16}\,\mathrm{nG}$ at $k = 6736\,\mathrm{Mpc}^{-1}$.
     - With full 5D complex $v_{bc}$ averaging (cross-checked against fine quadrature and direct-solve Monte Carlo), we reproduce their exact $k^{7/2} \to k^{5/2}$ small-$k$ slope transition ($3.43 \to 2.35$ over $k = 10\text{--}100\,\mathrm{Mpc}^{-1}$ at $z = 20$), their $k = 100\,\mathrm{Mpc}^{-1}$ ($4.14\times 10^{-16}$ vs $\sim 4.0\times 10^{-16}\,\mathrm{nG}$) and $k = 6736\,\mathrm{Mpc}^{-1}$ ($7.16\times 10^{-16}$ vs $\sim 7.5\text{--}8\times 10^{-16}\,\mathrm{nG}$, comoving $1.63\times 10^{-27}\,\mathrm{G}$) amplitudes at $z = 20$, and their physical rms redshift peak at $z \approx 60$. Near the $k \sim 1000\,\mathrm{Mpc}^{-1}$ $v_{bc}$-averaged peak our RecFast-based TH10 calculation sits $\sim 1.8\text{--}1.9\times$ above their Fig. 2–3 ($5.40\times 10^{-15}\,\mathrm{nG}$ vs $\sim 3\times 10^{-15}\,\mathrm{nG}$ at $z=20$, giving integrated physical rms $7.20\times 10^{-15}\,\mathrm{nG}$ at $z=20$ and $1.05\times 10^{-14}\,\mathrm{nG}$ at $z=60$, vs $3.74\times 10^{-15}$ and $5.14\times 10^{-15}\,\mathrm{nG}$ in their Fig. 3), where sensitivity near the baryon Jeans / Mach-cone peak reflects differences between our RecFast + molecular-weight-perturbed TH10 system ($z_{\rm match} = 1090$) and their `CLASS` + `HyRec-2` setup ($z_{\rm ini} = 1060$) rather than $\delta\ln K_H$ (which shifts the $k=1000, z=20$ Biermann amplitude by $<0.1\%$).
     - Crucially, [Lee & Ali-Haïmoud (2024)](https://arxiv.org/abs/2404.03655) explicitly caution (Sec. II.A & III.B, citing [Venumadhav & Hirata 2015](https://arxiv.org/abs/1409.1240)) that the local ionization-perturbation equation can only be trusted for $k \lesssim 10^3\,\mathrm{Mpc}^{-1}$—directly applying to our target $k = 6736\,\mathrm{Mpc}^{-1}$ as well. Moreover, because they neglect photon drag, our calculation adds the perturbed-recombination Compton-drag channel ($\delta_{x_e}\times\Delta\mathbf{v}_{\gamma b}$), which under the extrapolated local equation exceeds the Biermann channel at $k = 6736\,\mathrm{Mpc}^{-1}$ by roughly an order of magnitude ($\sim 5.2\times 10^{-26}\,\mathrm{G}$ vs $4.56\times 10^{-27}\,\mathrm{G}$ comoving at $z = 10$).
8. **Independent zero-shared-code verification (`verify_independent.py`):** Standalone script sharing zero physics code with `recomb.py`, `boltzmann_fast.py`, `mag_second_order.py`, or `higher_order_vbc.py`:
   - SymPy algebra confirms exact $\delta_{x_e}$ and $\delta_b$ cancellation in $E_{\rm drag}$, exact $\delta_{x_e}$ retention in baryon Euler, exact tight-coupling cancellation $R/(1+R)$, and exact squeezed angular factor $2/3$.
   - Independent CODATA 2018 constants match `E_drag_pref0_G` and `E_biermann_pref0_G_Mpc` to machine precision ($0.00$ relative difference) and verify the Harrison ratio to 12 digits (`1.000000000000`).
   - An independent `scipy` `ln(a)`-domain Einstein–Boltzmann + RecFast + squeezed-limit solver reproduces $Q_{\delta x_e}(v_{bc}=0, z=100)$ (where $99.5\%$ of the $z=10$ drag field is frozen) to **`+3.36%`** at $k = 100\,h\,\mathrm{Mpc}^{-1}$ (`4.419e-27` vs `4.275e-27 G`) and **`+3.59%`** at $k = 10\,h\,\mathrm{kpc}^{-1}$ (`1.060e-25` vs `1.023e-25 G`), and an independent direct Biermann integrator agrees with `mag_second_order.py` to `0.2–4.4%` across $k = 100, 1000, 6736\,\mathrm{Mpc}^{-1}$ and $z = 100, 30, 20, 10$.

---

## 4. Full Spectrum and Redshift Evolution ($k = 0.01$ to $10^4\,h\,\mathrm{Mpc}^{-1}$)

### 4.1 Regime I: Deep Radiation Domination ($z = 10^8 \to 10^4$, $\delta_{x_e} = 0$)
Raw numerical evolution of `mag_second_order.py` at fixed `nz` suffers severe acoustic-oscillation aliasing. Using the exact Harrison tight-coupling solver `rd_harrison_exact_jit` with phase-resolved step $d(k\eta) = 0.1$ (zero $Q_a - Q_2$ cancellation):
- At $k = 10^4\,h\,\mathrm{Mpc}^{-1}$ ($z_D \approx 1.4\times 10^6$), $Q_{\rm RD}(\eta)$ peaks at **`1.10e-29 G`** around $\eta = \eta_D$ (converged to $<1\%$ across `std`, `fine`, `end3.5`, `q128`), then **unwinds exponentially** as photon shear viscosity damps the coupled photon–baryon vector velocity $v_{b,x}^{(2)}$:
  - $\eta = 2.5\,\eta_D$: $Q = 7.15\times 10^{-34}\,\mathrm{G}$ (`dke=0.3`: $7.12\times 10^{-34}$, `dke=0.1`: $7.15\times 10^{-34}$, `q128`: $6.18\times 10^{-34}$)
  - $\eta = 3.5\,\eta_D$: $Q = 2.33\times 10^{-40}\,\mathrm{G}$.
- Thus the surviving pre-recombination RD contribution at $k = 10\,h\,\mathrm{kpc}^{-1}$ is negligible ($\ll 10^{-33}\,\mathrm{G}$).

### 4.2 Regime II Production Spectrum ($z = 10^4 \to 10$, Planck 2018, `160 k x 240 z`, `192 x 48` quadrature)

| $k$ [$h\,\mathrm{Mpc}^{-1}$] | $Q_{\delta x_e}(1100)$ | $Q_{\delta x_e}(100)$ | $Q_{\delta x_e}(10)$ | $Q_{\delta x_e,\rm TH10}(10)$ | $Q_{\rm no\,\delta x_e}(10)$ | $Q_{\rm Bier,\delta_e,\rm 5D}(10)$ | $Q_{\rm Bier,\delta_e,\rm RMS}(10)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.01$ | $7.17\times 10^{-33}$ | $2.53\times 10^{-31}$ | $2.52\times 10^{-31}$ | — | $2.16\times 10^{-31}$ | — | — |
| $0.10$ | $5.20\times 10^{-31}$ | $9.53\times 10^{-30}$ | $9.55\times 10^{-30}$ | — | $9.32\times 10^{-30}$ | — | — |
| $0.50$ | $8.21\times 10^{-31}$ | $5.73\times 10^{-30}$ | $5.86\times 10^{-30}$ | — | $2.68\times 10^{-30}$ | — | — |
| $1.00$ | $1.46\times 10^{-31}$ | $1.55\times 10^{-29}$ | $1.59\times 10^{-29}$ | — | $3.19\times 10^{-30}$ | — | — |
| $10.0$ | $2.46\times 10^{-30}$ | $2.98\times 10^{-28}$ | $3.04\times 10^{-28}$ | $3.55\times 10^{-28}$ | $5.68\times 10^{-30}$ | — | $4.75\times 10^{-32}$ |
| $100$ | $3.51\times 10^{-29}$ | $4.28\times 10^{-27}$ | $4.37\times 10^{-27}$ | $5.07\times 10^{-27}$ | $8.06\times 10^{-30}$ | $9.05\times 10^{-28}$ | $1.18\times 10^{-28}$ |
| $300$ | $1.20\times 10^{-28}$ | $1.45\times 10^{-26}$ | $1.48\times 10^{-26}$ | $1.64\times 10^{-26}$ | $8.69\times 10^{-30}$ | — | $2.33\times 10^{-27}$ |
| $1000$ | $4.49\times 10^{-28}$ | $5.08\times 10^{-26}$ | $5.17\times 10^{-26}$ | $4.78\times 10^{-26}$ | $6.11\times 10^{-30}$ | $2.57\times 10^{-26}$ | $1.48\times 10^{-26}$ |
| $3000$ | $1.40\times 10^{-27}$ | $1.13\times 10^{-25}$ | $1.14\times 10^{-25}$ | $8.22\times 10^{-26}$ | $9.49\times 10^{-31}$ | $1.90\times 10^{-26}$ | $1.68\times 10^{-26}$ |
| **$10000$** | **$3.08\times 10^{-27}$** | **$9.70\times 10^{-26}$** | **$9.75\times 10^{-26}$** | **$5.18\times 10^{-26}$** | **$7.75\times 10^{-32}$** | **$4.56\times 10^{-27}$** | **$9.32\times 10^{-27}$** |

*(All values in Gaussian Gauss for comoving $a^2 B_{\rm phys}$. Column $Q_{\rm Bier,\delta_e,\rm 5D}$ gives exact 5D complex $v_{bc}$-averaged Biermann from `literature_and_diagnostics.py` at $k = 67.36, 673.6, 2020.8, 6736\,\mathrm{Mpc}^{-1}$, while $Q_{\rm Bier,\delta_e,\rm RMS}$ gives the signed-real-RMS TH10 approximation from `higher_order_vbc.py`. Note: at $k = 10\,h\,\mathrm{Mpc}^{-1}$, the TH10 run uses $z_{\rm match}=1090$ with a $100$-pt BAO velocity grid, giving a $\sim 12\text{--}17\%$ matching offset relative to the full `160k`/`320k` 2nd-order runs; and all $\delta_{x_e}$ entries at $k > 10^3\,\mathrm{Mpc}^{-1}$ extrapolate the local ionization-perturbation equation beyond its validity bound.)*

### 4.3 Spectral Slopes $d\ln Q / d\ln k$ at $z = 10$

| Spectrum | $[10, 10^2]\,h/\mathrm{Mpc}$ | $[10^2, 10^3]\,h/\mathrm{Mpc}$ | $[10^3, 3\times 10^3]\,h/\mathrm{Mpc}$ | $[3\times 10^3, 10^4]\,h/\mathrm{Mpc}$ |
|---|---:|---:|---:|---:|
| $Q_{\delta x_e}$ ($v_{bc}=0$) | $+1.157$ | $+1.073$ | $+0.717$ | $-0.127$ |
| $Q_{\delta x_e,\rm TH10}$ (avg.) | $+1.154$ | $+0.974$ | $+0.494$ | $-0.384$ |
| $Q_{\rm no\,\delta x_e}$ | $+0.152$ | $-0.120$ | $-1.696$ | $-2.080$ |
| $Q_{\rm Bier,\delta_e,\rm RMS}$ (avg.) | $+3.397$ | $+2.098$ | $+0.114$ | $-0.491$ |
| $Q_{\rm Bier,\delta_b,\rm RMS}$ (avg.) | $+3.403$ | $+2.182$ | $+0.318$ | $-0.314$ |

*(With exact 5D complex $v_{bc}$ averaging in `literature_and_diagnostics.py`, the small-$k$ Biermann slope over $k = 10\text{--}100\,\mathrm{Mpc}^{-1}$ at $z=20$ flattens from $+3.43$ at $v_{bc}=0$ to $+2.35$, matching [Lee & Ali-Haïmoud 2024](https://arxiv.org/abs/2404.03655)'s analytic $k^{7/2}\to k^{5/2}$ transition, and steepens to $-1.186$ over $3000\text{--}10000\,h\,\mathrm{Mpc}^{-1}$ at $z=10$.)*

### 4.4 Redshift Build-up at $k = 10\,h\,\mathrm{kpc}^{-1}$ (`results_data.npz`, `solve_pc002765.py`)
- $Q_{\delta x_e}$ ($v_{bc}=0$) grows sharply across recombination and freezes out by $z = 100$:
  $z=1995$: $3.13\times 10^{-35}$ $\to$ $1300$: $2.27\times 10^{-28}$ $\to$ $1095$: $3.08\times 10^{-27}$ $\to$ $1000$: $8.76\times 10^{-27}$ $\to$ $700$: $5.01\times 10^{-26}$ $\to$ $497$: $7.53\times 10^{-26}$ $\to$ $297$: $9.08\times 10^{-26}$ $\to$ $149$: $9.62\times 10^{-26}$ $\to$ $101$: $9.70\times 10^{-26}$ $\to$ $10$: $9.75\times 10^{-26}\,\mathrm{G}$.
- TH10 $v_{bc}$-averaged drag: $z=996$: $5.49\times 10^{-27}$ $\to$ $700$: $3.19\times 10^{-26}$ $\to$ $507$: $4.27\times 10^{-26}$ $\to$ $296$: $4.93\times 10^{-26}$ $\to$ $147$: $5.13\times 10^{-26}$ $\to$ $101$: $5.16\times 10^{-26}$ $\to$ $10$: $5.18\times 10^{-26}\,\mathrm{G}$.
- Conversely, Biermann builds predominantly at late times ($v_{bc}=0$):
  $z=101$: $1.93\times 10^{-29}$ $\to$ $49$: $1.49\times 10^{-28}$ $\to$ $31$: $6.01\times 10^{-28}$ $\to$ $15$: $3.27\times 10^{-27}$ $\to$ $10$: $6.69\times 10^{-27}\,\mathrm{G}$ (5D complex $v_{bc}$-avg.: $z=100$: $6.68\times 10^{-29}$ $\to$ $30$: $8.24\times 10^{-28}$ $\to$ $20$: $1.63\times 10^{-27}$ $\to$ $10$: $4.56\times 10^{-27}\,\mathrm{G}$).

---

## 5. Convergence and Physics Ablation Tests (at $k = 10\,h\,\mathrm{kpc}^{-1}$, $z = 10$)

Every numerical knob was tested **one size beyond** the production setting (`solve_pc002765.py`, plus `k_tab=260, 320` in `literature_and_diagnostics.py`):

| Test / Parameter | $Q_{\delta x_e}$ ($v_{bc}=0$) [G] | $Q_{\rm Bier,\delta_e}$ ($v_{bc}=0$) [G] | Change vs Prod |
|---|---:|---:|---:|
| **PROD** (`160k, 240z, 192x48, cfl=0.08`) | $9.7518\times 10^{-26}$ | $6.6865\times 10^{-27}$ | ref |
| `k_tab = 100` | $8.6848\times 10^{-26}$ | $6.7055\times 10^{-27}$ | $-10.9\%$ |
| `k_tab = 140` | $9.6090\times 10^{-26}$ | $6.7012\times 10^{-27}$ | $-1.5\%$ |
| `k_tab = 200` | $1.0181\times 10^{-25}$ | $6.6701\times 10^{-27}$ | $+4.4\%$ |
| `k_tab = 260` (`literature_and_diagnostics.py`) | $1.0276\times 10^{-25}$ | $6.6661\times 10^{-27}$ | $+5.4\%$ |
| **`k_tab = 320`** (`literature_and_diagnostics.py`) | **$1.0283\times 10^{-25}$** | **$6.6620\times 10^{-27}$** | **$+0.07\%$ vs 260** |
| `quad = (64, 16)` | $1.0731\times 10^{-25}$ | $6.6937\times 10^{-27}$ | $+10.0\%$ |
| `quad = (128, 32)` | $9.5292\times 10^{-26}$ | $6.6873\times 10^{-27}$ | $-2.3\%$ |
| **`quad = (256, 64)`** | **$9.7556\times 10^{-26}$** | **$6.6860\times 10^{-27}$** | **$+0.04\%$** |
| `nz = 125` | $9.8095\times 10^{-26}$ | $6.7262\times 10^{-27}$ | $+0.59\%$ |
| **`nz = 385`** | **$9.7367\times 10^{-26}$** | **$6.6787\times 10^{-27}$** | **$-0.15\%$** |
| `cfl=0.15, dlna=0.012` | $9.7793\times 10^{-26}$ | $6.7367\times 10^{-27}$ | $+0.28\%$ |
| **`cfl=0.04, dlna=0.003`** | **$9.7333\times 10^{-26}$** | **$6.6598\times 10^{-27}$** | **$-0.19\%$** |
| `lmax_g = 30 / 60 / 150 / 300` (all $k$, `140k`) | $9.5348\times 10^{-26}$ (all 4) | $6.7086\times 10^{-27}$ (all 4) | $0.00\%$ |
| `z_max = 3e3 / 3e4` | $9.7518 / 9.7517\times 10^{-26}$ | $6.6866 / 6.6865\times 10^{-27}$ | $<0.001\%$ |
| `recomb = peebles` | $9.9335\times 10^{-26}$ | $7.0428\times 10^{-27}$ | $+1.9\%$ / $+5.3\%$ |
| `recomb = recfast_nohe` | $8.1472\times 10^{-26}$ | $5.0919\times 10^{-27}$ | $-16.5\%$ / $-23.8\%$ |
| `with_pol = False` | $9.8127\times 10^{-26}$ | $6.6865\times 10^{-27}$ | $+0.62\%$ |
| `n_s = 1.0` | $1.1982\times 10^{-25}$ | $9.6146\times 10^{-27}$ | $+22.9\%$ / $+43.8\%$ |
| `baryon_pressure = False` | $6.7254\times 10^{-25}$ | $1.8504\times 10^{-28}$ | $+590\%$ / $-97\%$ |
| `include_metric = False` | $9.7518\times 10^{-26}$ | $6.6865\times 10^{-27}$ | $<0.001\%$ |
| `dxe_in_lin_only (no mag xe_s)` | $8.0151\times 10^{-32}$ | $1.2010\times 10^{-26}$ | $-100\%$ (proves mechanism) |

- **$\ell_{\max,\gamma}$ convergence at $k = 0.5\,\mathrm{Mpc}^{-1}, z = 100$:** $\delta_\gamma, v_\gamma, \Pi_\gamma, \delta_b$ agree to **6 significant digits** for $\ell_{\max,\gamma} = 300, 600, 1000$.
- **TH10 $(n_v, n_\mu)$ convergence at $k = 10\,h\,\mathrm{kpc}^{-1}$:** `(6, 12)`: $5.0151\times 10^{-26}$ $\to$ `(8, 24)`: $5.1589\times 10^{-26}$ $\to$ `(10, 40)`: **$5.1769\times 10^{-26}$** $\to$ `(14, 56)`: **$5.1711\times 10^{-26}\,\mathrm{G}$** (**0.11%**).
- **5D complex Biermann quadrature convergence at $k = 1000\,\mathrm{Mpc}^{-1}, v_{bc} = 17\,\mathrm{km/s}, z = 20$:** `(56, 20, 10, 6)` gives $7.524\times 10^{-15}\,\mathrm{nG}$ vs `(96, 40, 16, 12)` giving $7.485\times 10^{-15}\,\mathrm{nG}$ ($0.5\%$), matching a zero-symmetry Monte-Carlo check (`7.325e-15 nG`) within 2% MC noise.

---

## 6. Higher-Order Effects, Streaming Velocity, and Plasma Validity

### 6.1 Non-Perturbative Streaming Velocity $v_{bc}$ (Tseliakhovich–Hirata 2010)
From our linear transfer table, $\sigma_{v_{bc}}(z=1090) = 29.56\,\mathrm{km/s}$ (peaking at $k_{\rm peak} = 0.0301\,\mathrm{Mpc}^{-1}$), decaying as $1/a$ ($15.33\,\mathrm{km/s}$ at $z=500$, $3.13$ at $z=100$, $0.34$ at $z=10$). Meanwhile $\sigma_{v_{\gamma b}}$ grows from $3.36\,\mathrm{km/s}$ at $z=1090$ to $26.82$ ($z=500$), $71.26$ ($z=100$), and $219.70\,\mathrm{km/s}$ ($z=10$, reflecting the linear-theory bulk velocity relative to the CMB).

In `higher_order_vbc.py`, we solve the exact rotating-phase baryon-frame TH10 ODE for $(\delta_c, \theta_c, \delta_b, \theta_b, \delta_{T_b}, \delta_{x_e})$ coupled to the exact conditional decomposition $\mathbf{v}_{\gamma b}(z) = \alpha(z)\mathbf{v}_{bc}(z_{\rm match}) + \mathbf{v}_{\gamma b,\perp}(z)$, averaged over the 3D Maxwellian $P(v_{bc})$ and $\mu = \hat{\mathbf{k}}\cdot\hat{\mathbf{v}}_{bc}$:
- For `k = 6736 Mpc^-1` (baseline $\delta\ln K_H = 0$), $|\delta_{x_e}(z=700)|$ drops sharply for $|\mu| \ge 0.30$ while staying unsuppressed for $|\mu| < 0.25$, reducing $Q_{\delta x_e}$ by a factor **`0.444`** (`1.167e-25` $\to$ `5.177e-26 G`).
- For **Biermann**, retaining full complex transfer phases in the 5D angular average (`literature_and_diagnostics.py`, following [Lee & Ali-Haïmoud 2024](https://arxiv.org/abs/2404.03655)) boosts large scales ($k \lesssim 10^3\,\mathrm{Mpc}^{-1}$) and changes the small-$k$ slope from $k^{7/2}$ to $k^{5/2}$, while mildly suppressing $k = 10\,h\,\mathrm{kpc}^{-1}$ at $z=10$ (`6.85e-27` $\to$ `4.56e-27 G`). By contrast, the signed-real-RMS approximation in `higher_order_vbc.py` discards $\mathrm{Im}(X_{eT})$ (retaining $k^{3.4}$ at small $k$) and over-counts the Mach-cone resonance at high $k$ (`9.32e-27 G`).

### 6.2 Nonlinearity and Third-Order Perturbation Estimate

| $k$ [$h\,\mathrm{Mpc}^{-1}$] | $\Delta_m(z=30/10)$ | $\sigma_m(<k, z=30/10)$ | $\Delta_b(z=30/10)$ | $\sigma_b(<k, z=10)$ | $\Delta_{x_e}(z=1000/10)$ | $z_{\rm NL}(\Delta_m=1)$ | $z_{\rm NL}(\sigma_m=1)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $10$ | $0.143 / 0.401$ | $0.188 / 0.527$ | $0.1301 / 0.3872$ | $0.509$ | $1.90\times 10^{-5} / 2.89\times 10^{-2}$ | $4.0$ | $5.3$ |
| $100$ | $0.204 / 0.573$ | $0.326 / 0.914$ | $0.1833 / 0.5469$ | $0.882$ | $2.73\times 10^{-5} / 4.09\times 10^{-2}$ | $5.7$ | $9.1$ |
| $1000$ | $0.218 / 0.586$ | $0.467 / 1.302$ | $0.0708 / 0.2779$ | $1.161$ | $3.46\times 10^{-5} / 1.82\times 10^{-2}$ | $5.9$ | $13.7$ |
| **$10000$** | **$0.237 / 0.602$** | **$0.578 / 1.570$** | **$0.0015 / 0.0095$** | **$1.176$** | **$1.46\times 10^{-5} / 4.07\times 10^{-4}$** | **$6.0$** | **$16.8$** |

- **3rd-order SPT correction estimate:** For the **primary $\delta_{x_e}$ Compton-drag field**, $99.7\%$ is generated at $z \ge 100$ where $\Delta_m(10\,h\,\mathrm{kpc}^{-1}) \le 0.0826$ and $\sigma_m \lesssim 0.17$, implying standard 1-loop/3rd-order fractional corrections of only $\mathcal{O}(\sigma_m^2) \sim 3\%$ once $v_{bc}$ advection is resummed. For the **subdominant Biermann field**, sourcing peaks at $z = 30 \to 10$ where $\sigma_m$ grows from $0.58$ to $1.57$ ($z_{\rm NL}(\sigma_m=1) = 16.8$), so 3rd-order / nonlinear CDM collapse yields $\mathcal{O}(1)$ corrections at $z = 10$ (while $z \ge 30$ remains controlled at $\sim 30\%$).

### 6.3 Plasma Microphysics Validity at $k = 10\,h\,\mathrm{kpc}^{-1}$ (`plasma_checks.py`)
- **e–p Coulomb locking:** $\nu_{ep}/H = 1.2\times 10^9\text{--}1.9\times 10^{12} \gg 1$ across all $z \in [10, 10^7]$.
- **e–H vs e–p collisions:** $\nu_{eH}/\nu_{ep} \le 0.062$ everywhere (peaks at $z = 500$; drops to $9.1\times 10^{-7}$ at $z = 10$).
- **p–H charge exchange:** On neutral H, $\nu_{Hp}/H = 5.0\times 10^5$ ($z=900$), $8.8\times 10^3$ ($z=500$), $133$ ($z=100$), $18.7$ ($z=30$), $3.54$ ($z=10$); proton–neutral drift satisfies $|v_p - v_H|/|v_\gamma - v_b| \sim 2\times 10^{-6} \ll 1$ throughout the drag-sourcing era ($z = 1100\text{--}100$). Only at $z \approx 10$ does $\nu_{Hp}/(k c_s) = 0.39$ begin to soften acoustic coupling.
- **Ohmic/resistive diffusion & Debye scale:** $k_{\rm phys}^2 \eta_{\rm res}/H \le 3.1\times 10^{-11}$ (negligible) and $\lambda_D / L_{\rm phys} \le 2.7\times 10^{-15}$ (ideal fluid limit holds overwhelmingly).

---

## 7. Weakest Step, Ly-$\alpha$ Escape-Rate Tests, and Limitations

1. **#1 Weakest step — breakdown of the local ionization-perturbation equation above $k \sim 10^3\,\mathrm{Mpc}^{-1}$ and Ly-$\alpha$ Sobolev $K_H$ sensitivity (`lyalpha_sobolev_tests.py`):**
   As emphasized by [Lee & Ali-Haïmoud (2024)](https://arxiv.org/abs/2404.03655) and shown in [Venumadhav & Hirata (2015)](https://arxiv.org/abs/1409.1240), the local Peebles/RecFast ionization-perturbation equation holds strictly only for scales larger than the Ly-$\alpha$ photon propagation distance, i.e. **$k \lesssim 10^3\,\mathrm{Mpc}^{-1}$**. Quantitatively (`lyalpha_sobolev_tests.py`), the physical wavelength to thermal Sobolev length ratio $\lambda_{\rm phys}/L_{\rm Sobolev}$ (with $L_{\rm Sobolev} = \sqrt{2 k_B T_b / m_H}/H$) crosses unity at $k = 1286 \to 1229\,\mathrm{Mpc}^{-1}$ over $z = 1100\text{--}700$. At our target $k = 6736\,\mathrm{Mpc}^{-1}$, $\lambda_{\rm phys}/L_{\rm Sobolev} = 0.191 \to 0.182 \ll 1$, while $92.2\%$ of the baseline $v_{bc}=0$ field is sourced at $z > 700$ ($Q(z < 700\text{ only}) = 8.36\times 10^{-27}\,\mathrm{G}$ vs $1.066\times 10^{-25}\,\mathrm{G}$).

   To bracket the resulting systematic uncertainty and map the transition across $k_{\rm Sob} \approx 1250\,\mathrm{Mpc}^{-1}$, `lyalpha_sobolev_tests.py` tests five Ly-$\alpha$ escape-rate prescriptions—(0) unperturbed $K_H$ (`boltzmann_fast.py` baseline), (1) local isotropic Sobolev velocity gradient $\delta\ln K_H = -\theta_b/(3H)$ (matching [Lee & Ali-Haïmoud 2024](https://arxiv.org/abs/2404.03655) Eq. 1), (2) non-local photon-averaging limit $\delta C_r = 0$, (3) 1D longitudinal Sobolev gradient $\delta\ln K_H = -\theta_b/H$, and (4) a phenomenological Sobolev-length smoothed prescription multiplying the local isotropic $\delta C_r$ by $W_{\rm Sob}(k,z) = [1 + (L_{\rm Sobolev}/\lambda_{\rm phys})^2]^{-1}$ (recovering mode 1 for $k \ll k_{\rm Sob}$ and mode 2 for $k \gg k_{\rm Sob}$)—for both $v_{bc} = 0$ and non-perturbative TH10 $v_{bc}$ across $k = 300, 1000, 3000,$ and $6736\,\mathrm{Mpc}^{-1}$:

| Wavenumber & Prescription | $\delta_{x_e}(1000)$ ($v_{bc}=0$) | $Q(v_{bc}=0, z=10)$ [G] | Shift ($v_{bc}=0$) | $Q_{\rm TH10}(z=10)$ [G] | Shift (TH10) |
|---|---:|---:|---:|---:|---:|
| **$k = 300\,\mathrm{Mpc}^{-1}$** ($\lambda_{\rm phys}/L_{\rm Sob} = 4.29$, local regime) | | | | | |
| Baseline ($\delta\ln K_H = 0$) | $+0.8217$ | $2.334\times 10^{-26}$ | ref | $2.419\times 10^{-26}$ | ref |
| Isotropic Sobolev ($-\theta_b/(3H)$, LAH24 Eq. 1) | $-0.0850$ | $1.319\times 10^{-26}$ | $-43.5\%$ | $1.172\times 10^{-26}$ | $-51.5\%$ |
| Non-local averaging ($\delta C_r = 0$) | $+1.1582$ | $2.770\times 10^{-26}$ | $+18.7\%$ | $2.913\times 10^{-26}$ | $+20.4\%$ |
| 1D longitudinal ($-\theta_b/H$) | $-1.8975$ | $1.762\times 10^{-26}$ | $-24.5\%$ | $1.651\times 10^{-26}$ | $-31.8\%$ |
| Sobolev-smoothed isotropic ($W_{\rm Sob}$) | $-0.0211$ | $1.383\times 10^{-26}$ | $-40.8\%$ | $1.258\times 10^{-26}$ | $-48.0\%$ |
| **$k = 1000\,\mathrm{Mpc}^{-1}$** ($\lambda_{\rm phys}/L_{\rm Sob} = 1.29$, validity boundary) | | | | | |
| Baseline ($\delta\ln K_H = 0$) | $+0.9165$ | $7.581\times 10^{-26}$ | ref | $6.214\times 10^{-26}$ | ref |
| Isotropic Sobolev ($-\theta_b/(3H)$, LAH24 Eq. 1) | $-0.0790$ | $3.946\times 10^{-26}$ | $-47.9\%$ | $2.527\times 10^{-26}$ | $-59.3\%$ |
| Non-local averaging ($\delta C_r = 0$) | $+1.2930$ | $9.174\times 10^{-26}$ | $+21.0\%$ | $7.826\times 10^{-26}$ | $+25.9\%$ |
| 1D longitudinal ($-\theta_b/H$) | $-2.0602$ | $6.286\times 10^{-26}$ | $-17.1\%$ | $5.832\times 10^{-26}$ | $-6.2\%$ |
| Sobolev-smoothed isotropic ($W_{\rm Sob}$) | $+0.4355$ | $5.777\times 10^{-26}$ | $-23.8\%$ | $4.463\times 10^{-26}$ | $-28.2\%$ |
| **$k = 3000\,\mathrm{Mpc}^{-1}$** ($\lambda_{\rm phys}/L_{\rm Sob} = 0.43$, non-local) | | | | | |
| Baseline ($\delta\ln K_H = 0$) | $+0.8262$ | $1.325\times 10^{-25}$ | ref | $8.409\times 10^{-26}$ | ref |
| Isotropic Sobolev ($-\theta_b/(3H)$, LAH24 Eq. 1) | $+0.0439$ | $5.580\times 10^{-26}$ | $-57.9\%$ | $5.246\times 10^{-26}$ | $-37.6\%$ |
| Non-local averaging ($\delta C_r = 0$) | $+1.1740$ | $1.732\times 10^{-25}$ | $+30.7\%$ | $1.166\times 10^{-25}$ | $+38.7\%$ |
| 1D longitudinal ($-\theta_b/H$) | $-1.4643$ | $1.231\times 10^{-25}$ | $-7.1\%$ | $9.866\times 10^{-26}$ | $+17.3\%$ |
| Sobolev-smoothed isotropic ($W_{\rm Sob}$) | $+0.9944$ | $1.539\times 10^{-25}$ | $+16.2\%$ | $1.050\times 10^{-25}$ | $+24.9\%$ |
| **$k = 6736\,\mathrm{Mpc}^{-1}$** ($\lambda_{\rm phys}/L_{\rm Sob} = 0.19$, extrapolated) | | | | | |
| Baseline ($\delta\ln K_H = 0$) | $+0.4181$ | $1.066\times 10^{-25}$ | ref | $5.301\times 10^{-26}$ | ref |
| Isotropic Sobolev ($-\theta_b/(3H)$, LAH24 Eq. 1) | $+0.1918$ | $6.629\times 10^{-26}$ | **$-37.8\%$** | $8.112\times 10^{-26}$ | **$+53.0\%$** |
| Non-local averaging ($\delta C_r = 0$) | $+0.6062$ | $1.485\times 10^{-25}$ | **$+39.3\%$** | $7.833\times 10^{-26}$ | **$+47.8\%$** |
| 1D longitudinal ($-\theta_b/H$) | $-0.2455$ | $3.940\times 10^{-26}$ | **$-63.1\%$** | $1.554\times 10^{-25}$ | **$+193.1\%$** |
| Sobolev-smoothed isotropic ($W_{\rm Sob}$) | $+0.5908$ | $1.454\times 10^{-25}$ | **$+36.4\%$** | $7.796\times 10^{-26}$ | **$+47.1\%$** |

   Notice three crucial physical lessons from this table: (i) at $k = 6736\,\mathrm{Mpc}^{-1}$ with $v_{bc} \neq 0$, rapid advection oscillations drive $|\theta_b/\mathcal{H}| \gg |\delta_b|$ for $|\mu| \gtrsim 0.3$, causing the unsmoothed local Sobolev velocity-gradient terms to *amplify* $Q_{\rm TH10}$ ($+53\%$ isotropic, $+193\%$ 1D, with unphysical TH10 suppression ratios $1.08$ and $11.3$) instead of suppressing it—directly illustrating the breakdown of the local Sobolev approximation above $k \sim 10^3\,\mathrm{Mpc}^{-1}$; (ii) deep inside the local regime ($k = 300\,\mathrm{Mpc}^{-1}$) and at the validity boundary ($k = 1000\,\mathrm{Mpc}^{-1}$), the local isotropic Sobolev term reduces $Q_{\rm TH10}$ by $-51.5\%$ and $-59.3\%$, respectively; (iii) damping $\delta C_r$ smoothly on the Sobolev length (`sobolev_smoothed_iso`) eliminates the unphysical high-$k$ velocity-gradient divergence (maintaining smooth TH10 suppression $0.86 \to 0.69 \to 0.60 \to 0.49$ across $k = 300 \to 6736\,\mathrm{Mpc}^{-1}$ and a matching high-$k$ slope $d\ln Q/d\ln k = -0.368$ over $3000\text{--}6736\,\mathrm{Mpc}^{-1}$) and transitions cleanly from the local isotropic result ($1.26\times 10^{-26}\,\mathrm{G}$ at $k=300$) to the non-local $\delta C_r = 0$ limit ($7.80\times 10^{-26}\,\mathrm{G}$, $+47.1\%$ at $k=6736$). Consequently, while the perturbed-recombination drag channel remains $\sim 10^5\text{--}10^6\times$ larger than unperturbed-$x_e$ drag, pinning down the amplitude at $k = 6736\,\mathrm{Mpc}^{-1}$ better than a factor of **$\sim 2\text{--}3\times$** ($\sim 2\text{--}15\times 10^{-26}\,\mathrm{G}$; or $\sim 2\text{--}8\times 10^{-26}\,\mathrm{G}$ excluding the unphysical 1D local divergence) requires full non-local Ly-$\alpha$ and ionizing-continuum radiative transfer ([Venumadhav & Hirata 2015](https://arxiv.org/abs/1409.1240)).
2. **TH10 matching, orthogonal-wind covariance, and recombination model approximations ($\sim 2\text{--}17\%$):** The TH10 module initializes from the full Boltzmann transfer functions at $z_{\rm match} = 1090$, drops radiation perturbations below $z_{\rm match}$, and treats the orthogonal residual $\mathbf{v}_{\gamma b,\perp}(z)$ as temporally coherent across $z$, producing a $+13\%$ offset at $v_{bc} = 0$ relative to `k_tab=320` ($1.17\times 10^{-25}$ vs $1.03\times 10^{-25}\,\mathrm{G}$). Replacing the coherent-$\sigma_\perp(z)$ approximation by the **exact two-time orthogonal wind covariance** $\langle|\mathcal{L}[v_{\gamma b,\perp}]|^2\rangle = \int d\ln q\,\Delta_\zeta^2(q)\,|\mathcal{L}[\Delta v_{\gamma b}(q)]|^2 - \sigma_{v_{bc}}^2|\mathcal{L}[\alpha]|^2$ in `lyalpha_sobolev_tests.py` removes that $v_{bc}=0$ offset (`1.177e-25` $\to$ `1.018e-25 G`, $-13.5\%$, within $1.0\%$ of `k_tab=320`), while shifting the TH10 $v_{bc}$-averaged headline at $k = 6736\,\mathrm{Mpc}^{-1}$ by only **$-2.4\%$** (`5.301e-26` $\to$ `5.172e-26 G`, `sup = 0.508`; vs $-12.9\%$ at $k=300$ and $-12.1\%$ at $k=1000\,\mathrm{Mpc}^{-1}$). Varying $z_{\rm match}$ in `lyalpha_sobolev_tests.py` shifts $Q_{\rm TH10}$ by only $+1.7\%$ at $z_{\rm match} = 1061.6$ (`5.39e-26` vs `5.30e-26 G`), $-13.9\%$ at $1149.2$ (`4.57e-26 G`), and $-29.9\%$ if free-streaming $v_{bc}\propto 1/a$ is pushed into the partially coupled era at $1297.1$ (`3.72e-26 G`); switching `recfast` to `recfast_nohe` shifts $Q$ by $-16.5\%$ (vs `peebles` $+1.9\%$).
3. **Nonlinear breakdown below $z \approx 17$:** While $Q_{\delta x_e,\rm TH10}$ is safely frozen by $z = 100$, the Biermann contribution continues growing to $z = 10$ where $\sigma_m(<10\,h\,\mathrm{kpc}^{-1}) = 1.57 > 1$ (and first minihalos / reionization will subsequently amplify the field dramatically). Our $Q_{\rm Bier}(z=10)$ should therefore be treated as a linear+TH10 estimate valid to order unity; $z \ge 30$ is quantitatively cleaner.
4. **Excluded effects:** Pre-reionization X-ray/UV heating, flux freezing ($\mathbf{v}\times\mathbf{B}$, third-order in $\Phi$ and $\sim 10^{-4}\text{--}10^{-6}\times$ smaller at these amplitudes), and relativistic second-order corrections at $k \ll \mathcal{H}$ (negligible at $k = 6736\,\mathrm{Mpc}^{-1}$ since `include_metric=False` changes $Q$ by $<0.001\%$).

---

## 8. Reproduction

All code and saved summary data are included in this directory:
- `recomb.py` — background flat-$\Lambda$CDM and RecFast/Peebles recombination history
- `boltzmann.py` — independent `scipy` reference linear Einstein–Boltzmann solver
- `boltzmann_fast.py` — Numba IMEX linear Einstein–Boltzmann solver (with $\delta_{x_e}$, $\delta_{T_b}$, polarization)
- `mag_second_order.py` — second-order comoving magnetic field solver (`q_g` linear-LHS formulation + Biermann)
- `higher_order_vbc.py` — non-perturbative TH10 $v_{bc}$ solver, real-RMS Biermann+$v_{bc}$, and nonlinearity diagnostics
- `plasma_checks.py` — microphysical collision, resistivity, and Debye validity checks
- `rd_and_highk_probe.py` — exact Harrison identity verification and Regime I/II probes
- `solve_pc002765.py` — unified production, benchmark, and convergence driver (`results_data.npz`, `summary.json`)
- `lyalpha_sobolev_tests.py` — Ly-$\alpha$ Sobolev length diagnostics and five escape-rate systematic tests (including Sobolev-length smoothed $\delta C_r$) across $k = 300, 1000, 3000,$ and $6736\,\mathrm{Mpc}^{-1}$ for both $v_{bc}=0$ and TH10 $v_{bc}$ (`lyalpha_sobolev_summary.json`)
- `literature_and_diagnostics.py` — exact 5D complex-phase Biermann+$v_{bc}$ comparison vs [Lee & Ali-Haïmoud (2024)](https://arxiv.org/abs/2404.03655) and [Naoz & Narayan (2013)](https://arxiv.org/abs/1304.5792), $q$-bin decomposition, and `k_tab=260, 320` convergence rows (`literature_and_diagnostics_summary.json`)
- `verify_independent.py` — standalone zero-shared-code SymPy, CODATA 2018, `scipy` $\ln a$ squeezed-limit drag, and direct Biermann verification (`verify_independent_summary.json`)

Exact reproduction commands ($\le 2$ CPU threads):
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 -u solve_pc002765.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 -u lyalpha_sobolev_tests.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 -u literature_and_diagnostics.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 -u verify_independent.py
```

## References (All Directly Opened)
1. R. Durrer and A. Neronov, *Astron. Astrophys. Rev.* **21**, 62 (2013), [arXiv:1303.7121](https://arxiv.org/abs/1303.7121)
2. S. Naoz and R. Narayan, *Phys. Rev. Lett.* **111**, 051303 (2013), [arXiv:1304.5792](https://arxiv.org/abs/1304.5792)
3. T. Venumadhav and C. M. Hirata, *Phys. Rev. D* **91**, 123009 (2015), [arXiv:1409.1240](https://arxiv.org/abs/1409.1240)
4. S. Saga, K. Ichiki, K. Takahashi, and N. Sugiyama, *Phys. Rev. D* **91**, 123510 (2015), [arXiv:1504.03790](https://arxiv.org/abs/1504.03790)
5. C. Fidler, G. Pettinari, and C. Pitrou, *J. Cosmol. Astropart. Phys.* (2016), [arXiv:1511.07801](https://arxiv.org/abs/1511.07801)
6. P. Carrilho and K. A. Malik, *J. Cosmol. Astropart. Phys.* (2019), [arXiv:1902.00459](https://arxiv.org/abs/1902.00459)
7. N. Lee and Y. Ali-Haïmoud, *Phys. Rev. D* **109**, 103536 (2024), [arXiv:2404.03655](https://arxiv.org/abs/2404.03655)
