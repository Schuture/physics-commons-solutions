# PC-002765: Small-Scale Magnetic Field Amplitude from Second-Order Cosmological Perturbations Around $k = 10\,h\,\mathrm{kpc}^{-1}$

## 1. Executive Answer

For flat $\Lambda$CDM (Planck 2018 parameters: $h = 0.6736$, $\omega_b = 0.02237$, $\omega_c = 0.1200$, $T_0 = 2.7255\,\mathrm{K}$, $N_{\rm eff} = 3.046$, $Y_p = 0.2454$, $A_s = 2.100 \times 10^{-9}$, $n_s = 0.9649$, $k_{\rm pivot} = 0.05\,\mathrm{Mpc}^{-1}$) with initially adiabatic scalar perturbations and zero seed magnetic field, the target wavenumber is
$$k = 10\,h\,\mathrm{kpc}^{-1} = 10^{4}\,h\,\mathrm{Mpc}^{-1} = 6736\,\mathrm{Mpc}^{-1}\,.$$
We compute the power per logarithmic comoving wavenumber
$$Q(k, z) \equiv \sqrt{\frac{k^3 P_B(k, z)}{2\pi^2}}\qquad \left(\Delta_B^2(k,z) = Q^2(k,z)\right)$$
for the **comoving** magnetic field $a^2 \mathbf{B}_{\rm phys}$ ($a = 1$ today) in **Gaussian Gauss**, from deep radiation domination ($z \sim 10^8$) through recombination ($z_\star = 1090.28$) and post-recombination photon–baryon sourcing down to $z = 10$ (prior to reionization).

### Summary at $k = 10\,h\,\mathrm{kpc}^{-1} = 6736\,\mathrm{Mpc}^{-1}$

| Mechanism / Approximation | $Q(k, z=10)$ [G, comoving $a^2 B_{\rm phys}$] | $\Delta_B^2 = Q^2$ [$\mathrm{G}^2$] | $B_{\rm phys}(z=10)$ [G] | Dominant sourcing epoch | Status of 2nd-order PT |
|---|---:|---:|---:|---|---|
| **Perturbed-recomb. Compton drag + non-perturbative TH10 $v_{bc}$** (primary physical result, 3D Maxwellian-avg.) | **$5.18 \times 10^{-26}$** (1$\sigma$: $4.89\times 10^{-26}$) | $2.68 \times 10^{-51}$ | $6.26 \times 10^{-24}$ | $z \approx 1100 \to 150$ (99.7% frozen by $z=100$) | **Controlled** ($\sigma_m < 0.2$ at $z \ge 100$); $v_{bc}$ advection solved non-perturbatively |
| Same, **pure 2nd order** ($v_{bc} = 0$, no advection suppression; `k_tab=320` limit) | $1.03 \times 10^{-25}$ (`160k`: $9.75\times 10^{-26}$) | $1.06 \times 10^{-50}$ | $1.24 \times 10^{-23}$ | $z \approx 1100 \to 150$ | Overestimates by $\sim 2.0\times$ due to omitted $v_{bc}$ phase advection |
| Same, adding pre-$z=1090$ sourcing in quadrature ($Q_{z>1090} = 3.08\times 10^{-27}$ G) | $5.19 \times 10^{-26}$ | $2.69 \times 10^{-51}$ | $6.28 \times 10^{-24}$ | $z \approx 1300 \to 150$ | Controlled |
| **Biermann battery** ($\nabla \delta_e \times \nabla \delta_{T_b}$, TH10 $v_{bc}$ avg., $\delta_e = \delta_b + \delta_{x_e}$) | $9.32 \times 10^{-27}$ ($z=30$: $2.79\times 10^{-27}$) | $8.69 \times 10^{-53}$ | $1.13 \times 10^{-24}$ | $z \approx 50 \to 10$ | **Marginal at $z=10$** ($\sigma_m(<k,z=10) = 1.57$, $z_{\rm NL}=16.8$); controlled at $z \ge 30$ |
| Biermann battery ($\delta_e = \delta_b$, no $\delta_{x_e}$, TH10 $v_{bc}$ avg.) | $2.23 \times 10^{-26}$ ($v_{bc}=0$: $1.23\times 10^{-26}$) | $4.97 \times 10^{-52}$ | $2.70 \times 10^{-24}$ | $z \approx 50 \to 10$ | Marginal at $z=10$ |
| **Combined Compton drag ($\delta_{x_e}$+TH10) + Biermann ($\delta_e$)** (quadrature) | $5.26 \times 10^{-26}$ | $2.77 \times 10^{-51}$ | $6.36 \times 10^{-24}$ | $z \approx 1100 \to 10$ | Dominated (96.9% of $Q^2$) by controlled $z \ge 100$ drag |
| **Unperturbed-$x_e$ Compton drag** (Regime II, $z = 10^4 \to 10$, $\delta_{x_e}=0$) | $7.75 \times 10^{-32}$ | $6.00 \times 10^{-63}$ | $9.38 \times 10^{-30}$ | $z \approx 1300 \to 100$ | Suppressed $1.3 \times 10^6\times$ below $\delta_{x_e}$ channel (baryon Jeans cutoff) |
| **Pre-recomb. RD tight-coupling Harrison** (Regime I, $z = 10^8 \to 10^4$, $\delta_{x_e}=0$) | Peak $\sim 1.1\times 10^{-29}$ at $\eta=\eta_D$; decays to $7.2\times 10^{-34}$ ($2.5\eta_D$) and $2.3\times 10^{-40}$ ($3.5\eta_D$) | $\ll 10^{-67}$ | $\ll 10^{-38}$ | $z_D \approx 1.4\times 10^6$ | Unwinds exponentially via photon shear viscosity under exact Harrison relation |

**Headline result:** At $k = 10\,h\,\mathrm{kpc}^{-1}$ ($6736\,\mathrm{Mpc}^{-1}$) and $z = 10$, the comoving magnetic field amplitude is
$$Q(10\,h\,\mathrm{kpc}^{-1}, z = 10) \approx 5.2 \times 10^{-26}\,\mathrm{G}\qquad \left(\Delta_B^2 \approx 2.7 \times 10^{-51}\,\mathrm{G}^2\right),$$
**with a conservative systematic uncertainty factor of $\sim 2\text{--}3\times$ (spanning roughly $\sim 2\text{--}8 \times 10^{-26}\,\mathrm{G}$ at $z=10$)**, dominated by the omitted **Ly-$\alpha$ Sobolev $K_H$ velocity-gradient term** during recombination ($\lambda_{\rm phys}/L_{\rm Sobolev} = 0.19$ across $z = 1100\text{--}700$, shifting $Q$ by $-34\%$ for $-\theta_b/(3H)$, $+35\%$ for non-local $\delta C_r=0$, and $-71\%$ for 1D $-\theta_b/H$; see Section 7), alongside the $\sim 12\text{--}17\%$ TH10 matching residual at $z=1090$, the $-16.5\%$ He-recombination sensitivity, and $\mathcal{O}(1)$ uncertainty on the subdominant $z \le 30$ Biermann contribution from nonlinear CDM collapse. By comparison, the unperturbed-$x_e$ Compton drag alone is $7.75 \times 10^{-32}\,\mathrm{G}$, roughly six orders of magnitude smaller.

**Central physical discovery:** Standard second-order Compton drag at $k \sim 10\,h\,\mathrm{kpc}^{-1}$ is **not** dominated by the $\delta_\gamma \Delta v_{\gamma b}$ slip or $v_b \Pi_\gamma$ anisotropic-stress sources (which Silk-damp and Jeans-suppress to $7.8 \times 10^{-32}\,\mathrm{G}$). Instead, it is completely dominated (by a factor of $\sim 10^5\text{--}10^6$ in amplitude) by the **squeezed coupling between small-scale perturbed-recombination ionization fluctuations $\delta_{x_e}(\mathbf{k}_1 \approx \mathbf{k})$ and the large-scale photon–baryon streaming velocity $\Delta\mathbf{v}_{\gamma b}(\mathbf{k}_2 \sim 0.01\text{--}0.3\,\mathrm{Mpc}^{-1})$** (peak $q$-bin $0.03\text{--}0.1\,\mathrm{Mpc}^{-1}$, matching the BAO streaming-velocity peak $k_{\rm peak} = 0.0301\,\mathrm{Mpc}^{-1}$, $\sigma_{v_{bc}}(z=1090) = 29.56\,\mathrm{km/s}$). Because $\int k v_{bc}\,d\eta \gg 1$, third- and higher-order advection is **non-perturbative** at $k = 10\,h\,\mathrm{kpc}^{-1}$; solving it exactly via the Tseliakhovich–Hirata (2010) baryon-frame ODE averaged over the 3D Maxwellian $P(\mathbf{v}_{bc})$ reduces $Q$ by a factor $0.444$ (from $1.17\times 10^{-25}$ to $5.18\times 10^{-26}\,\mathrm{G}$). Because $99.7\%$ of this field is frozen in by $z = 100$ (where $\Delta_m = 0.0826$, $\sigma_m < 0.2$, $\Delta_b = 2.9\times 10^{-4}$, $\Delta_{x_e} = 8.3\times 10^{-5}$), the calculation is **perturbatively controlled** in density and velocity once $v_{bc}$ advection is resummed.

---

## 2. Governing Equations, Units, and Exact Identities

All internal Boltzmann lengths and conformal times $\eta$ are in $\mathrm{Mpc}$ ($c=1$, $a=1$ today). Electromagnetic constants are in Gaussian CGS ($\omega_p^2 = 4\pi n_e e^2/m_e$). Metric signature is conformal Newtonian (Poisson) gauge following Ma & Bertschinger (1995), normalized to primordial curvature perturbation $\zeta_{\rm in} = -1$ with $\Delta_\zeta^2(k) = A_s (k/k_{\rm pivot})^{n_s - 1}$.

### 2.1 Generalized Ohm's Law and Exact $\delta_{x_e}$ Entry
From electron, proton, and neutral-H momentum equations (neglecting $m_e/m_p$ corrections except in the exact prefactor $(1-\beta^3)/(1+\beta) = 0.999455$ with $\beta = m_e/m_p$, and verifying tight e–p Coulomb and p–H charge-exchange coupling in Section 6):
- Dividing the electron momentum balance by $e n_e = e \bar{n}_e (1 + \delta_b + \delta_{x_e})$ cancels $\delta_e$ from the Compton drag term identically, giving the electric field (matching [Carrilho & Malik 2019](https://arxiv.org/abs/1902.00459), Eq. 29 and [Fidler, Pettinari & Pitrou 2016](https://arxiv.org/abs/1511.07801), Eq. 1):
  $$E_{\underline{k}} = \frac{1-\beta^3}{1+\beta}\frac{4\sigma_T \rho_\gamma}{3 e}\left[(1+\delta_\gamma - 2\psi)(v_{\gamma k} - v_{b k}) - \frac{3}{4} v_b^l \Pi_{\gamma, lk}\right] - \frac{\partial_k p_e}{a e n_e}\,.$$
- Adding proton and neutral-H momentum equations (tight p–H coupling, $|v_p - v_H|/|v_\gamma - v_b| \sim 10^{-6}$ at $z=100\text{--}500$) and dividing by $\rho_b = \bar{\rho}_b (1 + \delta_b)$ leaves $\delta_{x_e}$ uncancelled because $n_e/\rho_b \propto x_e(1+\delta_{x_e})$:
  $$(\partial_\eta + \mathcal{H}) v_{b k} = \frac{\kappa'}{R}(1 + \delta_{x_e})\left[(1+\delta_\gamma + \phi - 2\psi)(v_{\gamma k} - v_{b k}) - \frac{3}{4} v_b^l \Pi_{\gamma, lk}\right] - \frac{\partial_k p_b}{\rho_b} - \partial_k \psi\,,$$
  where $\kappa' = a n_e \sigma_T$ and $R = 3\rho_b/(4\rho_\gamma)$.
- Faraday's law in the tetrad frame ([Carrilho & Malik 2019](https://arxiv.org/abs/1902.00459), Eqs. 31–32) yields:
  $$\partial_\eta (a^2 B_{\underline{i}}) = C_0(a)\,\epsilon_{ijk}\partial^j\left[\Delta v_{\gamma b, \text{v}}^{k} + (\delta_\gamma + \phi - 2\psi)\Delta v_{\gamma b}^{,k} + \frac{3}{4} v_{b,l} D^{lk}\Pi_\gamma\right] - a \frac{k_B \bar{T}_b}{e} \epsilon_{ijk} (\partial^j \delta_e)(\partial^k \delta_{T_b})\,,$$
  with $C_0(a) = \frac{1-\beta^3}{1+\beta}\frac{4\sigma_T \rho_{\gamma 0}}{3 e} a^{-2}$ (`E_drag_pref0_G` $= 7.7095 \times 10^{-28}\,\mathrm{G}$) and Biermann prefactor $k_B T_0 / (e\,\mathrm{Mpc}) = 2.5389 \times 10^{-31}\,\mathrm{G}\cdot\mathrm{Mpc}$.

### 2.2 Linear-LHS Photon Flux Formulation & Exact Harrison Identity
To avoid catastrophic $1/k$ cancellation in the photon free-streaming term, `mag_second_order.py` evolves the exact energy-flux photon vector variable $q_{g,x}^{(2)} = \frac{3}{4} F_{\gamma,1,x}^{(2)} = v_{g,x}^{(2)} + (\delta_\gamma v_{g,x}^{(1)})$ coupled to $(v_{b,x}^{(2)}, q_{2,x}^{(2)})$:
$$\begin{aligned}
(\partial_\eta + \mathcal{H}) v_{b,x}^{(2)} &= \frac{\kappa'}{R}\left[(q_{g,x}^{(2)} - v_{b,x}^{(2)}) + (v_b \tilde\delta_\gamma)_x + \mathrm{aniso}_x + (\delta_{x_e}\Delta v_{\gamma b})_x\right],\\
\partial_\eta q_{g,x}^{(2)} + \frac{1}{5} k q_{2,x}^{(2)} &= -\kappa'\left[(q_{g,x}^{(2)} - v_{b,x}^{(2)}) + (v_b \tilde\delta_\gamma)_x + \mathrm{aniso}_x + (\delta_{x_e}\Delta v_{\gamma b})_x + (\delta_b \Delta v_{\gamma b})_x\right],\\
\partial_\eta q_{2,x}^{(2)} - k q_{g,x}^{(2)} &= -\left(0.9\kappa' + \frac{3}{\eta}\right) q_{2,x}^{(2)} + 0.9\kappa'\,q_{2,\rm src}^{(2)}\,.
\end{aligned}$$
All Wigner-3j geometric projections (`Y^{1,0}_{1,1}`, `Y^{1,2}_{1,1}`, and `0.2 k q2_eq`) were verified symbolically with SymPy. In deep RD ($x_e = \text{const}$, $p_e = 0$), Ohm's law integrates identically to the **exact Harrison relation**:
$$a^2 B_y(\eta) = \left(\frac{C_0(a) R(a)}{a \kappa'(a)}\right) a k v_{b,x}^{(2)}(\eta) = \frac{1-\beta^3}{1+\beta}\frac{\bar\rho_b c^2}{e \bar{n}_e\,\mathrm{Mpc}}\,a k v_{b,x}^{(2)}(\eta)\,,$$
verified numerically in `rd_and_highk_probe.py` to ratio **`1.00000000`** ($C_0 R/\kappa' = 2.48406921\times 10^{-22}\,\mathrm{G}$ at $a = 2\times 10^{-4}$). This both explains the exact tight-coupling cancellation of `aniso` and `slip` to $\mathcal{O}(R)$ (resolving the printed sign error $1 + 1/(1+R)$ in [Saga et al. 2015](https://arxiv.org/abs/1504.03790) Eq. 88 — exact value is $1 - 1/(1+R) = R/(1+R)$) and allows us to compute Regime I without $10^5\times$ numerical cancellation.

### 2.3 Why $\delta_{x_e} \times \Delta v_{\gamma b}$ Dominates at $k = 10\,h\,\mathrm{kpc}^{-1}$
An ablation in `solve_pc002765.py` confirms the mechanism cleanly:
- Turning off $\delta_{x_e}$ in the 2nd-order magnetogenesis equation (`dxe_in_lin_only`) drops $Q(10\,h\,\mathrm{kpc}^{-1}, z=10)$ from $9.75\times 10^{-26}\,\mathrm{G}$ to **$8.02 \times 10^{-32}\,\mathrm{G}$** (matching $\delta_{x_e}=0$ completely: $7.75 \times 10^{-32}\,\mathrm{G}$).
- A $q$-bin decomposition of the convolution integral at $k = 6736\,\mathrm{Mpc}^{-1}$ (`task-439`) shows that essentially $100\%$ of the variance comes from squeezed triangles with $q \equiv k_2 \ll k_1 \approx k$:

| $q$-bin [$\mathrm{Mpc}^{-1}$] | $Q_{\rm bin}$ [G] |
|---|---:|
| $[10^{-4}, 3\times 10^{-3}]$ | $4.34 \times 10^{-28}$ |
| $[3\times 10^{-3}, 10^{-2}]$ | $1.23 \times 10^{-26}$ |
| $[10^{-2}, 3\times 10^{-2}]$ | **$5.96 \times 10^{-26}$** |
| $[3\times 10^{-2}, 10^{-1}]$ | **$6.66 \times 10^{-26}$** |
| $[10^{-1}, 3\times 10^{-1}]$ | $3.19 \times 10^{-26}$ |
| $[3\times 10^{-1}, 1.0]$ | $1.46 \times 10^{-26}$ |
| $[1.0, 10.0]$ | $7.33 \times 10^{-27}$ |
| $[10.0, 10^2]$ | $1.19 \times 10^{-27}$ |
| $[10^2, 10^3]$ | $1.61 \times 10^{-28}$ |
| $[10^3, 10^4]$ | $1.48 \times 10^{-29}$ |

Physically, the CMB radiation wind $\Delta \mathbf{v}_{\gamma b}(\mathbf{L})$ (coherent over Mpc scales) pushes uniformly per free electron, so a small-scale spatial modulation $\delta_{x_e}(\mathbf{x})$ produces a spatially varying acceleration per baryon $\propto x_e(\mathbf{x})\,\Delta\mathbf{v}_{\gamma b}$, directly spinning up baryon vorticity $\nabla \times \mathbf{v}_b^{(2)} \propto k\,\delta_{x_e}\,\Delta v_{\gamma b}$ between $z \approx 1100$ and $z \approx 150$. That vortical baryon velocity changes the electron drift relative to the CMB, giving $\partial_\eta(a^2 \mathbf{B}) = -k C_0(a)\mathbf{v}_{b,\perp}^{(2)}$.

---

## 3. Code Verification and Literature Benchmarks

1. **Background & recombination (`recomb.py`, Planck 2018 RecFast 3-level atom):** $z_{\rm eq} = 3401.97$, $k_{\rm eq} = 0.01038\,\mathrm{Mpc}^{-1}$, $z_\star(\tau=1) = 1090.28$, $r_s(z_\star) = 144.408\,\mathrm{Mpc}$ (Planck 2018: $144.43\,\mathrm{Mpc}$), $\eta_0 = 14174.5\,\mathrm{Mpc}$, $\eta_\star = 280.40\,\mathrm{Mpc}$.
2. **Independent linear Einstein–Boltzmann cross-check (`boltzmann.py` `scipy` vs `boltzmann_fast.py` Numba IMEX):** At $k = 0.1\,\mathrm{Mpc}^{-1}$, $z = 100$ ($\ell_{\max,\gamma}=100$, $\ell_{\max,\nu}=25$, polarization + $\delta_{x_e}$ on):
   - `scipy`: $\delta_\gamma = -0.194610$, $v_\gamma = -0.008689$, $\Pi_\gamma = -0.006808$, $\delta_b = -158.6636$, $\delta_{x_e} = +30.8084$
   - `numba`: $\delta_\gamma = -0.194013$, $v_\gamma = -0.008605$, $\Pi_\gamma = -0.007209$, $\delta_b = -158.5174$, $\delta_{x_e} = +30.7839$ (0.09% agreement on $\delta_b$ and $\delta_{x_e}$!).
3. **Exact finite-difference check of perturbed recombination (`_dxe_coeffs`):** Analytical Jacobian vs direct finite difference of the Peebles/RecFast $\dot x_H$ rate matches to **5 digits** at $z = 1100$ (`rate/Hc = 10.9905 vs 10.9905`, `sb = -7.5203 vs -7.5203`, `sT = +7.9116 vs +7.9116`, `sg = +35.7793 vs +35.7792`), $z = 900$ (`12.6628 vs 12.6628`), and $z \le 500$ (exact to machine precision).
4. **Benchmark vs [Fidler, Pettinari & Pitrou (2016)](https://arxiv.org/abs/1511.07801) and [Carrilho & Malik (2019)](https://arxiv.org/abs/1902.00459) (SONG):**
   - $Q(k = 0.5\,\mathrm{Mpc}^{-1}, z = 10)$: **`1.031e-29 G`** ($\delta_{x_e}$ on) vs `1.05e-29 G` reported in [Carrilho & Malik (2019)](https://arxiv.org/abs/1902.00459) Sec. 3.2 (**1.8% agreement!**; turning $\delta_{x_e}$ off gives $2.923\times 10^{-30}\,\mathrm{G}$). **Important caveat:** independent inspection of `SONG/source/input2.c` (`L2050`) shows `has_perturbed_recombination_stz = _FALSE_` by default, and neither [Fidler et al. (2016)](https://arxiv.org/abs/1511.07801) nor [Carrilho & Malik (2019)](https://arxiv.org/abs/1902.00459) explicitly states whether perturbed recombination was enabled. Visually, Fig. 2 (left, `Ad`) of [Carrilho & Malik (2019)](https://arxiv.org/abs/1902.00459) dips near $k \approx 0.25\,\mathrm{Mpc}^{-1}$ and rises to $1.05\times 10^{-29}\,\mathrm{G}$ at $0.5\,\mathrm{Mpc}^{-1}$ (matching our $\delta_{x_e}$-on shape, not $\delta_{x_e}$-off), while at $k = 0.067\,\mathrm{Mpc}^{-1}$ ($0.1\,h\,\mathrm{Mpc}^{-1}$) our solver gives $9.55\times 10^{-30}\,\mathrm{G}$, roughly $1.5\times$ above $\sim 6\times 10^{-30}\,\mathrm{G}$ read from Fig. 2 (left).
   - Smoothed field $B_\lambda(\lambda = 3\,\mathrm{Mpc}, z = 10)$: **`1.658e-29 G`** vs `~2e-29 G` at a few Mpc in [Fidler et al. (2016)](https://arxiv.org/abs/1511.07801) Abstract/Conclusion.
   - Super-horizon causal slope ($z = 1100$, $k = 10^{-3}\text{--}2.3\times 10^{-3}\,\mathrm{Mpc}^{-1}$): **`3.481`** ($\delta_{x_e}$ on), **`3.483`** ($\delta_{x_e}$ off) vs exact analytic limit $3.500$ (slightly lowered by $n_s = 0.9649$).
5. **Benchmark vs [Saga, Ichiki, Takahashi & Sugiyama (2015)](https://arxiv.org/abs/1504.03790) (WMAP9, $n_s = 1.0$, $z = 1100$, $\delta_{x_e}=0$):**
   - At $k = 0.5\,h\,\mathrm{Mpc}^{-1}$: $B_{\rm rec} = 8.974\times 10^{-25}\,\mathrm{G}$ ($Q_{\rm com} = 7.403\times 10^{-31}\,\mathrm{G}$), vs Saga's quoted $B_{\rm rec} \approx 5.0\times 10^{-24}\,\mathrm{G}$ ($\sim 5.6\times$ difference, consistent with Saga's printed sign bug in Eq. 88 and/or $1/\sqrt{2\pi^2} \approx 0.225$ convention). At $k = 30\,h\,\mathrm{Mpc}^{-1}$, exact cancellation reduces $B_a = 1.33\times 10^{-21}\,\mathrm{G}$ and $B_2 = 1.34\times 10^{-21}\,\mathrm{G}$ by $140\times$ to $B_{\rm tot} = 9.50\times 10^{-24}\,\mathrm{G}$ (and note [Fidler et al. 2016](https://arxiv.org/abs/1511.07801) footnote 2 confirming Saga's $B_{\rm rec}$ must be multiplied by $(1+z_{\rm rec})^{-2} \sim 10^{-6}$ to compare to comoving fields today).
6. **Comparison vs [Naoz & Narayan (2013)](https://arxiv.org/abs/1304.5792) (Biermann battery):**
   - Our Biermann implementation matches an independent 20-line direct integration of Eqs. (13)–(14) of Naoz & Narayan (2013) to **$0.0\text{--}2.6\%$** across $k = 100\text{--}1000\,\mathrm{Mpc}^{-1}$ and $z = 100, 30, 10$ (e.g., at $k = 1000\,\mathrm{Mpc}^{-1}, z = 10, \delta_{x_e}=0$: $1.73\times 10^{-26}$ vs $1.70\times 10^{-26}\,\mathrm{G}$; with $\delta_{x_e}$: $1.17\times 10^{-26}$ vs $1.14\times 10^{-26}\,\mathrm{G}$).
   - At $k = 1000\,\mathrm{Mpc}^{-1}, z = 100$, our result ($4.3\times 10^{-28}\,\mathrm{G}$) sits cleanly beneath the exact dimensional upper bound $(c k_B \bar{T}_b/e)\,t\,k^2\,|\delta_b \delta_{T_b}| \approx 1.38\times 10^{-27}\,\mathrm{G}$. By contrast, Fig. 2 of [Naoz & Narayan (2013)](https://arxiv.org/abs/1304.5792) plots $\sim 2.5\times 10^{-25}\,\mathrm{G}$ at $k = 1000\,\mathrm{Mpc}^{-1}, z = 100$ and $\sim 7\times 10^{-25}\,\mathrm{G}$ at $z = 30$, roughly $180\text{--}500\times$ larger than this bound (also noting an extra $a^2$ typo in their Eq. 13, solid/dashed swap in Fig. 2's caption/legend, and $\delta_e = \delta_{x_e}$ omitting $\delta_{T_b}$ in Eq. 5).
7. **Independent swarm verification (`env-scout`, `.tmp/verify_PC002765.py`, zero shared physics code):** Confirmed all prefactors/Wick factor/Harrison identity to 11 digits, confirmed exact $\delta_{x_e}$ cancellation in `E_drag` directly against `SONG/source/perturbations2.c` (`L11386–11428`, `L11740–11765`), and reproduced $Q_{\delta x_e}(v_{bc}=0, z=10)$ to **$2.2\%$** at both $k = 10\,h\,\mathrm{kpc}^{-1}$ (`1.0507e-25` vs `1.0283e-25 G`) and $k = 100\,h\,\mathrm{Mpc}^{-1}$ (`4.4632e-27` vs `4.369e-27 G`). Also identified the omitted Ly-$\alpha$ Sobolev $K_H$ systematic quantified in Section 7.

---

## 4. Full Spectrum and Redshift Evolution ($k = 0.01$ to $10^4\,h\,\mathrm{Mpc}^{-1}$)

### 4.1 Regime I: Deep Radiation Domination ($z = 10^8 \to 10^4$, $\delta_{x_e} = 0$)
Raw numerical evolution of `mag_second_order.py` at fixed `nz` suffers severe acoustic-oscillation aliasing (dropping from $7.04\times 10^{-29}$ at `nz=160` to $2.27\times 10^{-29}$ at `nz=400` and $5.83\times 10^{-30}$ at `nz=1000` for $k=10^4\,h\,\mathrm{Mpc}^{-1}$). Using the exact Harrison tight-coupling solver `rd_harrison_exact_jit` with phase-resolved step $d(k\eta) = 0.1$ (zero $Q_a - Q_2$ cancellation):
- At $k = 10^4\,h\,\mathrm{Mpc}^{-1}$ ($z_D \approx 1.4\times 10^6$), $Q_{\rm RD}(\eta)$ peaks at **`1.10e-29 G`** around $\eta = \eta_D$ (converged to $<1\%$ across `std`, `fine`, `end3.5`, `q128`), then **unwinds exponentially** as photon shear viscosity damps the coupled photon–baryon vector velocity $v_{b,x}^{(2)}$:
  - $\eta = 2.5\,\eta_D$: $Q = 7.15\times 10^{-34}\,\mathrm{G}$ (`dke=0.3`: $7.12\times 10^{-34}$, `dke=0.1`: $7.15\times 10^{-34}$, `q128`: $6.18\times 10^{-34}$)
  - $\eta = 3.5\,\eta_D$: $Q = 2.33\times 10^{-40}\,\mathrm{G}$.
- Thus the surviving pre-recombination RD contribution at $k = 10\,h\,\mathrm{kpc}^{-1}$ is completely negligible ($\ll 10^{-33}\,\mathrm{G}$).

### 4.2 Regime II Production Spectrum ($z = 10^4 \to 10$, Planck 2018, `160 k x 240 z`, `192 x 48` quadrature)

| $k$ [$h\,\mathrm{Mpc}^{-1}$] | $Q_{\delta x_e}(1100)$ | $Q_{\delta x_e}(100)$ | $Q_{\delta x_e}(10)$ | $Q_{\delta x_e,\rm TH10}(10)$ | $Q_{\rm no\,\delta x_e}(10)$ | $Q_{\rm Bier,\delta_e,\rm TH10}(10)$ | $Q_{\rm Bier,\delta_b,\rm TH10}(10)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.01$ | $7.17\times 10^{-33}$ | $2.53\times 10^{-31}$ | $2.52\times 10^{-31}$ | — | $2.16\times 10^{-31}$ | — | — |
| $0.10$ | $5.20\times 10^{-31}$ | $9.53\times 10^{-30}$ | $9.55\times 10^{-30}$ | — | $9.32\times 10^{-30}$ | — | — |
| $0.50$ | $8.21\times 10^{-31}$ | $5.73\times 10^{-30}$ | $5.86\times 10^{-30}$ | — | $2.68\times 10^{-30}$ | — | — |
| $1.00$ | $1.46\times 10^{-31}$ | $1.55\times 10^{-29}$ | $1.59\times 10^{-29}$ | — | $3.19\times 10^{-30}$ | — | — |
| $10.0$ | $2.46\times 10^{-30}$ | $2.98\times 10^{-28}$ | $3.04\times 10^{-28}$ | $3.55\times 10^{-28}$ | $5.68\times 10^{-30}$ | $4.75\times 10^{-32}$ | $5.98\times 10^{-32}$ |
| $100$ | $3.51\times 10^{-29}$ | $4.28\times 10^{-27}$ | $4.37\times 10^{-27}$ | $5.07\times 10^{-27}$ | $8.06\times 10^{-30}$ | $1.18\times 10^{-28}$ | $1.51\times 10^{-28}$ |
| $300$ | $1.20\times 10^{-28}$ | $1.45\times 10^{-26}$ | $1.48\times 10^{-26}$ | $1.64\times 10^{-26}$ | $8.69\times 10^{-30}$ | $2.33\times 10^{-27}$ | $3.12\times 10^{-27}$ |
| $1000$ | $4.49\times 10^{-28}$ | $5.08\times 10^{-26}$ | $5.17\times 10^{-26}$ | $4.78\times 10^{-26}$ | $6.11\times 10^{-30}$ | $1.48\times 10^{-26}$ | $2.30\times 10^{-26}$ |
| $3000$ | $1.40\times 10^{-27}$ | $1.13\times 10^{-25}$ | $1.14\times 10^{-25}$ | $8.22\times 10^{-26}$ | $9.49\times 10^{-31}$ | $1.68\times 10^{-26}$ | $3.26\times 10^{-26}$ |
| **$10000$** | **$3.08\times 10^{-27}$** | **$9.70\times 10^{-26}$** | **$9.75\times 10^{-26}$** | **$5.18\times 10^{-26}$** | **$7.75\times 10^{-32}$** | **$9.32\times 10^{-27}$** | **$2.23\times 10^{-26}$** |

*(All values in Gaussian Gauss for comoving $a^2 B_{\rm phys}$. Note: at $k = 10\,h\,\mathrm{Mpc}^{-1}$, the TH10 run uses $z_{\rm match}=1090$ with a $100$-pt BAO velocity grid, giving a $\sim 12\text{--}17\%$ matching offset relative to the full `160k`/`320k` 2nd-order runs.)*

### 4.3 Spectral Slopes $d\ln Q / d\ln k$ at $z = 10$

| Spectrum | $[10, 10^2]\,h/\mathrm{Mpc}$ | $[10^2, 10^3]\,h/\mathrm{Mpc}$ | $[10^3, 3\times 10^3]\,h/\mathrm{Mpc}$ | $[3\times 10^3, 10^4]\,h/\mathrm{Mpc}$ |
|---|---:|---:|---:|---:|
| $Q_{\delta x_e}$ ($v_{bc}=0$) | $+1.157$ | $+1.073$ | $+0.717$ | $-0.127$ |
| $Q_{\delta x_e,\rm TH10}$ (avg.) | $+1.154$ | $+0.974$ | $+0.494$ | $-0.384$ |
| $Q_{\rm no\,\delta x_e}$ | $+0.152$ | $-0.120$ | $-1.696$ | $-2.080$ |
| $Q_{\rm Bier,\delta_e,\rm TH10}$ (avg.) | $+3.397$ | $+2.098$ | $+0.114$ | $-0.491$ |
| $Q_{\rm Bier,\delta_b,\rm TH10}$ (avg.) | $+3.403$ | $+2.182$ | $+0.318$ | $-0.314$ |

### 4.4 Redshift Build-up at $k = 10\,h\,\mathrm{kpc}^{-1}$ (`task-435`, $v_{bc}=0$)
- $Q_{\delta x_e}$ grows sharply at recombination and freezes out completely by $z = 100$:
  $z=2000$: $2.61\times 10^{-35}$ $\to$ $1300$: $2.01\times 10^{-28}$ $\to$ $1100$: $2.40\times 10^{-27}$ $\to$ $1000$: $7.77\times 10^{-27}$ $\to$ $700$: $4.83\times 10^{-26}$ $\to$ $501$: $7.25\times 10^{-26}$ $\to$ $296$: $8.82\times 10^{-26}$ $\to$ $152$: $9.35\times 10^{-26}$ $\to$ $99$: $9.44\times 10^{-26}$ $\to$ $10$: $9.48\times 10^{-26}\,\mathrm{G}$ (TH10 avg.: $z=100$: $5.16\times 10^{-26}$ $\to$ $z=10$: $5.18\times 10^{-26}\,\mathrm{G}$).
- Conversely, Biermann builds predominantly at late times:
  $z=100$: $2.03\times 10^{-29}$ $\to$ $51$: $1.33\times 10^{-28}$ $\to$ $30$: $6.34\times 10^{-28}$ $\to$ $15$: $3.32\times 10^{-27}$ $\to$ $10$: $6.72\times 10^{-27}\,\mathrm{G}$ (TH10 avg. at $z=30$: $2.79\times 10^{-27}\,\mathrm{G}$; $z=10$: $9.32\times 10^{-27}\,\mathrm{G}$).

---

## 5. Convergence and Physics Ablation Tests (at $k = 10\,h\,\mathrm{kpc}^{-1}$, $z = 10$)

Every numerical knob was tested **one size beyond** the production setting:

| Test / Parameter | $Q_{\delta x_e}$ ($v_{bc}=0$) [G] | $Q_{\rm Bier,\delta_e}$ ($v_{bc}=0$) [G] | Change vs Prod |
|---|---:|---:|---:|
| **PROD** (`160k, 240z, 192x48, cfl=0.08`) | $9.7518\times 10^{-26}$ | $6.6865\times 10^{-27}$ | ref |
| `k_tab = 100` | $8.6848\times 10^{-26}$ | $6.7055\times 10^{-27}$ | $-10.9\%$ |
| `k_tab = 140` | $9.6090\times 10^{-26}$ | $6.7012\times 10^{-27}$ | $-1.5\%$ |
| `k_tab = 200` | $1.0181\times 10^{-25}$ | $6.6701\times 10^{-27}$ | $+4.4\%$ |
| `k_tab = 260`* | $1.0276\times 10^{-25}$ | $6.6661\times 10^{-27}$ | $+5.4\%$ |
| **`k_tab = 320`*** | **$1.0283\times 10^{-25}$** | **$6.6620\times 10^{-27}$** | **$+0.07\%$ vs 260** |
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

- **$\ell_{\max,\gamma}$ convergence at $k = 0.5\,\mathrm{Mpc}^{-1}, z = 100$:** $\delta_\gamma, v_\gamma, \Pi_\gamma, \delta_b$ agree to **6 significant digits** for $\ell_{\max,\gamma} = 300, 600, 1000$ ($\delta_\gamma = -1.89094\times 10^{-2}$, $v_\gamma = -1.58418\times 10^{-6}$, $\Pi_\gamma = -2.71434\times 10^{-6}$, $\delta_b = -366.46463$).
- **TH10 $(n_v, n_\mu)$ convergence at $k = 10\,h\,\mathrm{kpc}^{-1}$:** `(6, 12)`: $5.0151\times 10^{-26}$ $\to$ `(8, 24)`: $5.1589\times 10^{-26}$ $\to$ `(10, 40)`: **$5.1769\times 10^{-26}$** $\to$ `(14, 56)`: **$5.1711\times 10^{-26}\,\mathrm{G}$** (**0.11%!**). `cfl_vbc = 0.12` vs `0.04` agrees to $\le 0.4\%$ even at the $\mu = 0.50$ Mach-cone resonance (`|db(10)| = 714.2` vs `711.3`).
- **TH10 $z_{\rm match}$ sensitivity:** $z_{\rm match} = 1090$ ($4.94\times 10^{-26}$ at `6x10`) vs $z_{\rm match} = 1050$ ($4.97\times 10^{-26}$) agrees to $0.8\%$.
- *\*Standalone follow-up check:* `solve_pc002765.py` and `summary.json` tabulate `k_tab = 100, 140, 160, 200`; the `k_tab = 260, 320` rows were computed separately by calling `solve_pc002765.run_regime_II(bg, [6736.0], n_ktab=nk, n_q=192, n_mu=48, cfl=0.08, dt_lna_max=0.006)`.

---

## 6. Higher-Order Effects, Streaming Velocity, and Plasma Validity

### 6.1 Non-Perturbative Streaming Velocity $v_{bc}$ (Tseliakhovich–Hirata 2010)
From our linear transfer table, $\sigma_{v_{bc}}(z=1090) = 29.56\,\mathrm{km/s}$ (peaking at $k_{\rm peak} = 0.0301\,\mathrm{Mpc}^{-1}$), decaying as $1/a$ ($15.33\,\mathrm{km/s}$ at $z=500$, $3.13$ at $z=100$, $0.34$ at $z=10$). Meanwhile $\sigma_{v_{\gamma b}}$ grows from $3.36\,\mathrm{km/s}$ at $z=1090$ to $26.82$ ($z=500$), $71.26$ ($z=100$), and $219.70\,\mathrm{km/s}$ ($z=10$, reflecting the linear-theory bulk velocity relative to the CMB).

In `higher_order_vbc.py`, we solve the exact rotating-phase baryon-frame TH10 ODE for $(\delta_c, \theta_c, \delta_b, \theta_b, \delta_{T_b}, \delta_{x_e})$ coupled to the exact conditional decomposition $\mathbf{v}_{\gamma b}(z) = \alpha(z)\mathbf{v}_{bc}(z_{\rm match}) + \mathbf{v}_{\gamma b,\perp}(z)$, averaged over the 3D Maxwellian $P(v_{bc})$ and $\mu = \hat{\mathbf{k}}\cdot\hat{\mathbf{v}}_{bc}$:
- For `k = 6736 Mpc^-1`, $|\delta_{x_e}(z=700)|$ drops by $\sim 25\times$ for $|\mu| \ge 0.30$ while staying unsuppressed for $|\mu| < 0.25$, reducing $Q_{\delta x_e}$ by a factor **`0.444`** (`1.167e-25` $\to$ `5.177e-26 G`).
- For **Biermann**, `v_bc` excites a Mach-cone resonance around $\mu \approx c_s / v_{bc} \approx 0.50$ (`|db(10)|` enhanced $2.6\times$ relative to $\mu = 0$), breaking the near-barotropic cancellation at $k = 10\text{--}100\,h\,\mathrm{Mpc}^{-1}$ (15$\times$ boost there) and moderately boosting $k = 10\,h\,\mathrm{kpc}^{-1}$ ($6.82\times 10^{-27} \to 9.32\times 10^{-27}\,\mathrm{G}$ with $\delta_e = \delta_b + \delta_{x_e}$).

### 6.2 Nonlinearity and Third-Order Perturbation Estimate

| $k$ [$h\,\mathrm{Mpc}^{-1}$] | $\Delta_m(z=30/10)$ | $\sigma_m(<k, z=30/10)$ | $\Delta_b(z=30/10)$ | $\sigma_b(<k, z=10)$ | $\Delta_{x_e}(z=1000/10)$ | $z_{\rm NL}(\Delta_m=1)$ | $z_{\rm NL}(\sigma_m=1)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $10$ | $0.143 / 0.401$ | $0.188 / 0.527$ | $0.1301 / 0.3872$ | $0.509$ | $1.90\times 10^{-5} / 2.89\times 10^{-2}$ | $4.0$ | $5.3$ |
| $100$ | $0.204 / 0.573$ | $0.326 / 0.914$ | $0.1833 / 0.5469$ | $0.882$ | $2.73\times 10^{-5} / 4.09\times 10^{-2}$ | $5.7$ | $9.1$ |
| $1000$ | $0.218 / 0.586$ | $0.467 / 1.302$ | $0.0708 / 0.2779$ | $1.161$ | $3.46\times 10^{-5} / 1.82\times 10^{-2}$ | $5.9$ | $13.7$ |
| **$10000$** | **$0.237 / 0.602$** | **$0.578 / 1.570$** | **$0.0015 / 0.0095$** | **$1.176$** | **$1.46\times 10^{-5} / 4.07\times 10^{-4}$** | **$6.0$** | **$16.8$** |

- **3rd-order SPT correction estimate:** For the **primary $\delta_{x_e}$ Compton-drag field**, $99.7\%$ is generated at $z \ge 100$ where $\Delta_m(10\,h\,\mathrm{kpc}^{-1}) \le 0.0826$ and $\sigma_m \lesssim 0.17$, implying standard 1-loop/3rd-order fractional corrections of only $\mathcal{O}(\sigma_m^2) \sim 3\%$ (once non-perturbative $v_{bc}$ advection is resummed!). For the **subdominant Biermann field**, sourcing peaks at $z = 30 \to 10$ where $\sigma_m$ grows from $0.58$ to $1.57$ ($z_{\rm NL}(\sigma_m=1) = 16.8$), so 3rd-order / nonlinear CDM collapse yields $\mathcal{O}(1)$ corrections at $z = 10$ (while $z \ge 30$ remains controlled at $\sim 30\%$).

### 6.3 Plasma Microphysics Validity at $k = 10\,h\,\mathrm{kpc}^{-1}$ (`plasma_checks.py`)
- **e–p Coulomb locking:** $\nu_{ep}/H = 1.8\times 10^9\text{--}1.9\times 10^{12} \gg 1$ across all $z \in [10, 10^7]$.
- **e–H vs e–p collisions:** $\nu_{eH}/\nu_{ep} \le 0.062$ everywhere (peaks at $z = 500$; drops to $9.1\times 10^{-7}$ at $z = 10$).
- **p–H charge exchange:** On neutral H, $\nu_{Hp}/H = 5.0\times 10^5$ ($z=900$), $8.8\times 10^3$ ($z=500$), $133$ ($z=100$), $18.7$ ($z=30$), $3.54$ ($z=10$); proton–neutral drift satisfies $|v_p - v_H|/|v_\gamma - v_b| \sim 2\times 10^{-6} \ll 1$ throughout the drag-sourcing era ($z = 1100\text{--}100$). Only at $z \approx 10$ does $\nu_{Hp}/(k c_s) = 0.39$ begin to soften acoustic coupling.
- **Ohmic/resistive diffusion & Debye scale:** $k_{\rm phys}^2 \eta_{\rm res}/H \le 3.1\times 10^{-11}$ (negligible) and $\lambda_D / L_{\rm phys} \le 2.7\times 10^{-15}$ (ideal fluid limit holds overwhelmingly).

---

## 7. Weakest Step and Limitations

1. **#1 Weakest step — omitted Ly-$\alpha$ Sobolev $K_H$ velocity-gradient term ($\sim 2\text{--}3\times$ systematic band):** Independent verification (`env-scout`) showed that at $k = 10\,h\,\mathrm{kpc}^{-1}$, the physical wavelength satisfies $\lambda_{\rm phys}/L_{\rm Sobolev} = 0.19$ across $z = 1100\text{--}700$, while $\sim 92\%$ of the final $B(z=10)$ amplitude originates from $v_b^{(2)}$ built at $z > 700$ ($Q(z < 700\text{ only}) = 8.36\times 10^{-27}\,\mathrm{G}$ vs $1.047\times 10^{-25}\,\mathrm{G}$). In `boltzmann_fast.py`, `_dxe_coeffs` holds the Peebles Ly-$\alpha$ escape parameter $K_H$ unperturbed. Test brackets by `env-scout` at $v_{bc} = 0$ yield: isotropic Sobolev $\delta\ln K_H = -\theta_b/(3H)$ shifts $\delta_{x_e}(z=1000)$ from $0.418 \to 0.211$ and $Q(v_{bc}=0)$ from $1.047\times 10^{-25} \to 6.917\times 10^{-26}\,\mathrm{G}$ (**$-34\%$**); non-local averaging $\delta C_r = 0$ gives $1.412\times 10^{-25}\,\mathrm{G}$ (**$+35\%$**); and 1D longitudinal $-\theta_b/H$ gives $3.000\times 10^{-26}\,\mathrm{G}$ (**$-71\%$**). The order of magnitude ($\sim 5.2\times 10^{-26}\,\mathrm{G}$, still $\sim 10^5\text{--}10^6\times$ above unperturbed-$x_e$ drag) is robust, but pinning down the amplitude below a factor of $\sim 2\text{--}3$ (**$\sim 2\text{--}8\times 10^{-26}\,\mathrm{G}$**) requires non-local Ly-$\alpha$ radiative transfer at $k = 10\,h\,\mathrm{kpc}^{-1}$.
2. **TH10 matching and model approximations ($\sim 12\text{--}17\%$):** The TH10 module initializes from the full Boltzmann transfer functions at $z_{\rm match} = 1090$ and drops radiation perturbations below $z_{\rm match}$, producing a $\sim 12\%$ matching offset at $v_{bc} = 0$ relative to `k_tab=320` ($1.17\times 10^{-25}$ vs $1.03\times 10^{-25}\,\mathrm{G}$), and treats the orthogonal residual $\mathbf{v}_{\gamma b,\perp}(z)$ as temporally coherent across $z$; switching `recfast` to `recfast_nohe` shifts $Q$ by $-16.5\%$ (vs `peebles` $+1.9\%$). In the subdominant Biermann-with-TH10 diagnostic, reducing the angle-averaged complex $(\delta_b, \delta_{T_b}, \delta_{x_e})$ to signed real RMS transfers discards $\mathrm{Im}(\delta_e \delta_{T_b}^*)$ phase shifts near the Mach cone.
3. **Nonlinear breakdown below $z \approx 17$:** While $Q_{\delta x_e,\rm TH10}$ is safely frozen by $z = 100$, the Biermann contribution continues growing to $z = 10$ where $\sigma_m(<10\,h\,\mathrm{kpc}^{-1}) = 1.57 > 1$ (and first minihalos / reionization will subsequently amplify the field dramatically). Our $Q_{\rm Bier}(z=10)$ should therefore be treated as a linear+TH10 estimate valid to order unity; $z \ge 30$ is quantitatively cleaner.
4. **Excluded effects:** Pre-reionization X-ray/UV heating, flux freezing ($\mathbf{v}\times\mathbf{B}$, third-order in $\Phi$ and $\sim 10^{-4}\text{--}10^{-6}\times$ smaller at these amplitudes), and relativistic second-order corrections at $k \ll \mathcal{H}$ (negligible at $k = 6736\,\mathrm{Mpc}^{-1}$ since `include_metric=False` changes $Q$ by $<0.001\%$).

---

## 8. Reproduction

All code and outputs live in `submission/PC-002765/`:
- `recomb.py` — background flat-$\Lambda$CDM and RecFast/Peebles recombination history
- `boltzmann.py` — independent `scipy` reference linear Einstein–Boltzmann solver
- `boltzmann_fast.py` — Numba IMEX linear Einstein–Boltzmann solver (with $\delta_{x_e}$, $\delta_{T_b}$, polarization)
- `mag_second_order.py` — second-order comoving magnetic field solver (`q_g` linear-LHS formulation + Biermann)
- `higher_order_vbc.py` — non-perturbative TH10 $v_{bc}$ solver, Biermann+$v_{bc}$, and nonlinearity diagnostics
- `plasma_checks.py` — microphysical collision, resistivity, and Debye validity checks
- `rd_and_highk_probe.py` — exact Harrison identity verification and initial Regime I/II probes
- `solve_pc002765.py` — unified production, benchmark, and convergence driver
- `results_data.npz`, `summary.json` — saved numerical spectra and diagnostic tables

Exact reproduction command ($\le 2$ CPU threads, $\approx 15\,$min wall time):
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 -u submission/PC-002765/solve_pc002765.py
```

## References (All Directly Opened)
1. R. Durrer and A. Neronov, *Astron. Astrophys. Rev.* **21**, 62 (2013), [arXiv:1303.7121](https://arxiv.org/abs/1303.7121)
2. S. Naoz and R. Narayan, *Phys. Rev. Lett.* **111**, 051303 (2013), [arXiv:1304.5792](https://arxiv.org/abs/1304.5792)
3. S. Saga, K. Ichiki, K. Takahashi, and N. Sugiyama, *Phys. Rev. D* **91**, 123510 (2015), [arXiv:1504.03790](https://arxiv.org/abs/1504.03790)
4. C. Fidler, G. Pettinari, and C. Pitrou, *J. Cosmol. Astropart. Phys.* (2016), [arXiv:1511.07801](https://arxiv.org/abs/1511.07801)
5. P. Carrilho and K. A. Malik, *J. Cosmol. Astropart. Phys.* (2019), [arXiv:1902.00459](https://arxiv.org/abs/1902.00459)
