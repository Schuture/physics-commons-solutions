# PC-007917: Separating Viscous, Frictional (Sliding), and Elastic (Recoverable Contact) Stress in Oscillatory Shear Near Jamming

## Summary of Results

We introduce **Rate-Jump + Twin Minor-Loop (RJTML) Stress Spectroscopy**, an intracycle boundary-observable protocol $(\gamma(t), \dot{\gamma}(t), \sigma(t))$ valid on both sides of jamming and when contacts survive reversal, together with exact mathematical theorems and particle-resolved validation in 2D (Hookean and Hertzian disks, $N=64\text{–}256$) and 3D (Hookean spheres, $N=32\text{–}64$).

What is established **exactly** (and verified to machine precision $10^{-17}\text{–}10^{-14}$ in simulation):

1. **Theorem 1 (Exact Rate-Jump Virtual-Work Decomposition & Cessation Bias):** At any phase $t$ of oscillatory shear, a rate jump $\dot{\gamma}\to\dot{\gamma}'$ (at fixed configuration) separates the total shear stress identically into a pure hydrodynamic viscous term $\sigma_H^{\text{pure}}(t) = \eta_H^{\text{pure}}(t)\dot{\gamma}(t)$ and a virtual-work residual stress $\sigma_{\text{res}}(t) = \sigma_C(t) + \sigma_{H\leftarrow C}(t) = \frac{1}{V}\sum_c(-v_{n,c}^{\text{unit}}f_{n,c} + v_{t,c}^{\text{unit}}f_{t,c})$, including when 100% of contacts survive reversal. We prove that conventional cessation/reversal protocols measure $\sigma_{\text{res}}(t)$, **not** the raw Irving-Kirkwood contact stress $\sigma_C(t)$; the contact-driven hydrodynamic recoil bias $\sigma_{H\leftarrow C}(t) = -\frac{1}{V}\mathbf{u}_{\text{rate}}^T\mathbf{F}_C$ reaches $19\text{–}34\%$ of $\sigma_C$ near/below jamming and $+67\%$ of $\sigma_C$ at $\phi=0.86, \omega=1.0, \delta_r=10^{-3}$, and even a $1.4\text{–}1.6\%$ recoil leakage creates $21\text{–}34\%$ error on $\sigma_H$ when $\sigma_C \gg \sigma_H$.
2. **Theorem 2 (Exact Asymmetric Fast-Probe Sliding Modulus, 2D & 3D):** Fast infinitesimal strain steps $\pm\varsigma\,\delta\gamma$ ($\varsigma=\text{sgn}(\dot{\gamma})$, $\eta_0|\dot{\gamma}_p|/k_n \gg 1$) give $\Delta G^{\text{fast}}(t) \equiv G_-^{\text{fast}}(t) - G_+^{\text{fast}}(t)$ with exact cancellation of the geometric stiffness $G_{\text{geom}}(t)$, given by an exact **signed** sum over **all** contacts at the Coulomb cone $|f_t|=\mu f_n$ (contacts sliding on $+\varsigma\delta\gamma$ contribute $+1$; contacts sticking on $+\varsigma\delta\gamma$ and sliding on $-\varsigma\delta\gamma$ contribute $-1$, so individual terms can be negative for strongly compressing cone contacts; normal power-law $f_n\propto\delta^\alpha$ enters via $1/\alpha$, i.e. $1$ for Hookean and $2/3$ for Hertzian). We derive and verify the exact 3D circular-Coulomb-cone radial-only projection $(\hat{\mathbf{f}}_{t,c}\cdot\mathbf{v}_{t,c}^{\text{unit}})$. With this exact formula, `dG_obs` matches `dG_exact` to **`4.5e-8 – 1.7e-7` (2D Hookean & Hertzian) and `6.1e-7` (3D Hookean)** in `reproduce_verify.py`, and the fast-probe crossover converges to within $0.6\text{–}2.1\%$ already at $\eta_0\dot{\gamma}_p/k_n \ge 10^{-2}$.
3. **Theorem 3 (Exact Non-Identifiability Boundary & LP Bounds):** We prove via an exact two-slider counterexample that **no instantaneous probe** $(\dot{\gamma}\to\dot{\gamma}', \pm\delta\gamma\to 0)$ can uniquely separate sliding from sticking tangential stress. Furthermore, using exact linear programming (`scipy.optimize.linprog`, HiGHS) on the twin minor-loop data at $0.5\%, 1\%, 3\%$ tolerances, we show transparently that **strict $r_c=1$ sliding stress is not uniquely point-identified from finite-tolerance twin minor loops alone** because near-yield sticking contacts ($r_c\in[0.90, 1)$) mimic $r_c=1$ on finite grids.
4. **Theorem 4 (Twin Minor-Loop Return-Stress Spectroscopy & 3-Way/4-Way Reconstruction):** Executing two symmetric fast minor loops $L_+(s): 0\to +\varsigma s\to 0$ and $L_-(s): 0\to -\varsigma s\to 0$ yields closed-form deficits $(D_+(s), D_-(s))$ whose:
   - small-$s$ limit equals $\Delta G^{\text{fast}}(t)$ **exactly** even with normal-force Coulomb coupling;
   - large-$s$ antisymmetric combination $M(S)=\frac{1}{2}[D_+(S)-D_-(S)]$ gives a **parameter-free normal vs. tangential contact stress split** $\sigma_{\text{res},t}^{\text{tot}} \approx \varsigma M(S)$, $\sigma_{\text{res},n} \approx \sigma_{\text{res}} - \varsigma M(S)$ (without knowing $k_n, k_t, \mu$; $r = 0.9966\text{–}0.9997$ in 5 of 6 full-cycle regimes and $r=0.9380$ at $\phi=0.80, \gamma_0=0.05$);
   - full curve $(D_+(s), D_-(s))$ plus $\Delta G^{\text{fast}}$ admits a universal regularized NNLS inversion (**RJTML-NNLS**) separating total elastic ($\sigma_{\text{res},n}+\sigma_{\text{res},t}^{\text{stick}}$) from frictional sliding stress (and further splitting normal vs. sticking tangential) intracycle across unjammed, shear-jamming, jammed, surviving-contact, and nonlinear Hertzian regimes.

**Honest scope & verdict nuance:** Theorems 1–4 resolve the theoretical and boundary-protocol separation problem for overdamped, non-Brownian, frictional soft-sphere suspensions with Cundall-Strack contacts—pinpointing both what is exact/identifiable ($\sigma_H^{\text{pure}}$, $\sigma_{\text{res}}$, $\sigma_{H\leftarrow C}$, $\Delta G^{\text{fast}}$, large-$S$ normal/tangential split $M(S)$, and regularized elastic vs. frictional waveforms) and the exact mathematical obstacle to parameter-free point-identification of strict $r_c=1$ sliding stress under finite tolerance. We do **not** validate on laboratory rheometer data, inertia, Brownian forces, rolling/adhesive friction, or full-cycle 3D NNLS reconstructions (3D is tested on two snapshots for Theorems 1–2 plus one $L_\pm(s)$ curve).

---

## 1. Exact Overdamped Rayleighian Formulation (2D and 3D)

Consider $N$ non-Brownian frictional soft particles (bidisperse $1:1.4$ radii, 50/50 by number) in a constant-volume Lees-Edwards periodic domain of volume $V$ ($A$ in 2D) immersed in a Newtonian solvent of viscosity $\eta_0$, subjected to simple shear strain $\gamma(t)$ with imposed shear rate $\dot{\gamma}(t)$. Let $\mathbf{u} = (\tilde{\mathbf{v}}_1,\dots,\tilde{\mathbf{v}}_N,\tilde{\boldsymbol{\omega}}_1,\dots,\tilde{\boldsymbol{\omega}}_N)$ denote the non-affine translational and rotational velocities relative to the affine shear field $(\dot{\gamma} y_i \hat{\mathbf{x}}, -\frac{1}{2}\dot{\gamma}\hat{\mathbf{z}})$.

For each close pair $c=(i,j)$ with Lees-Edwards separation $\mathbf{r}_{ij}=\mathbf{x}_j-\mathbf{x}_i = r_c\mathbf{n}_c$, surface gap $h_c = r_c - (a_i+a_j)$, overlap $\delta_{n,c} = -h_c$, lever arms $\ell_i = a_i r_c/(a_i+a_j)$, $\ell_j = a_j r_c/(a_i+a_j)$, and (in 2D) unit tangent $\mathbf{t}_c = (-n_y, n_x)$, the affine unit-rate relative surface velocities are:
$$e_{n,c} = r_c n_x n_y, \qquad e_{t,c} = \tfrac{1}{2}r_c(n_x^2 - n_y^2) \quad (\text{2D}),$$
and in 3D $\mathbf{e}_{t,c} = \mathbf{e}_c - (\mathbf{e}_c\cdot\mathbf{n}_c)\mathbf{n}_c$ with $\mathbf{e}_c = \frac{1}{2}(r_y, r_x, 0)$. The kinematic operators $\mathbf{c}_{n,c}, \mathbf{c}_{t,c}$ satisfy $v_{n,c} = \mathbf{c}_{n,c}^T\mathbf{u} + e_{n,c}\dot{\gamma}$ (opening positive, $\dot{\delta}_{n,c}=-v_{n,c}$) and $v_{t,c} = \mathbf{c}_{t,c}^T\mathbf{u} + e_{t,c}\dot{\gamma}$ (in 2D, $\mathbf{c}_{n,c}=(-\mathbf{n}_c,0,+\mathbf{n}_c,0)$ and $\mathbf{c}_{t,c}=(-\mathbf{t}_c,-\ell_i,+\mathbf{t}_c,-\ell_j)$; in 3D, $\mathbf{C}_{t,c}$ is the $3\times 12$ tangent-plane projection implemented in `sim3d_check.py`).

### Hydrodynamic Dissipation & Contact Forces
The hydrodynamic Rayleigh dissipation function (Stokes drag $6\pi\eta_0 a_i, 8\pi\eta_0 a_i^3$, Einstein background $\eta_{\text{bg}}=\eta_0(1+2.5\phi)$, and regularized pairwise lubrication for $h_c < h_{\text{cut}}=0.5\bar{a}$ with effective gap $h_{\text{eff}} = \max(h_c,0)+\delta_r\bar{a}$, $R_n = 6\pi\eta_0 a_*^2(h_{\text{eff}}^{-1}-h_{\max}^{-1})$, $R_t = \pi\eta_0\bar{a}_{\text{pair}}\ln(h_{\max}/h_{\text{eff}})$ where $a_*=a_ia_j/(a_i+a_j)$, $\bar{a}_{\text{pair}}=2a_*$) is strictly positive-definite:
$$\mathcal{D}_H(\mathbf{u},\dot{\gamma}) = \frac{1}{2}\mathbf{u}^T\mathbf{R}_{UU}\mathbf{u} - \dot{\gamma}\,\mathbf{u}^T\mathbf{R}_{UE} + \frac{1}{2}\dot{\gamma}^2 R_{EE}.$$
Active contacts ($\delta_{n,c}>0$) carry Hookean repulsion $f_{n,c}=k_n\delta_{n,c}$ (or Hertzian $f_{n,c}=k_H\delta_{n,c}^{3/2}$ with $k_H = k_n/\sqrt{0.01\bar{a}}$, tangent stiffness $k_{n,\text{eff}}=\frac{3}{2}k_H\delta_{n,c}^{1/2}$, $k_{t,\text{eff}}=(k_t/k_n)k_{n,\text{eff}}$; default $k_t/k_n=2/7$) and Cundall-Strack tangential springs $f_{t,c}=k_{t,\text{eff}}\xi_{t,c}$ clamped to the Coulomb cone $|f_{t,c}|\le\mu f_{n,c}$. (In 3D, $\boldsymbol{\xi}_{t,c}$ is projected onto the tangent plane perpendicular to $\mathbf{n}_c$.)

Overdamped force/torque balance is:
$$\mathbf{R}_{UU}\mathbf{u} = \mathbf{R}_{UE}\dot{\gamma} + \mathbf{F}_C(\mathbf{x},\boldsymbol{\xi}), \qquad \mathbf{F}_C = \sum_{c\in\mathcal{C}}\bigl(+f_{n,c}\mathbf{c}_{n,c} - f_{t,c}\mathbf{c}_{t,c}\bigr)$$
(with $\mathbf{C}_{t,c}^T\mathbf{f}_{t,c}$ in 3D).

### Exact Instantaneous Power Balance
The symmetric Irving-Kirkwood shear stress $\sigma = \sigma_H + \sigma_C$ is:
$$\sigma_H = \frac{1}{V}\frac{\partial\mathcal{D}_H}{\partial\dot{\gamma}} = \frac{1}{V}\bigl(R_{EE}\dot{\gamma} - \mathbf{R}_{UE}^T\mathbf{u}\bigr), \qquad \sigma_C = \frac{1}{V}\sum_{c\in\mathcal{C}}\bigl(-e_{n,c}f_{n,c} + e_{t,c}f_{t,c}\bigr).$$
Using $\mathbf{F}_C^T\mathbf{u} = \sum_c[f_{n,c}(v_{n,c}-e_{n,c}\dot{\gamma}) - f_{t,c}(v_{t,c}-e_{t,c}\dot{\gamma})]$ and force balance, the $\mathbf{F}_C^T\mathbf{u}/V$ term cancels identically between $\sigma_H\dot{\gamma}$ and $\sigma_C\dot{\gamma}$, yielding the **exact instantaneous power balance**:
$$\sigma(t)\,\dot{\gamma}(t) = \underbrace{P_H(t)}_{2\mathcal{D}_H/V \ge 0} + \underbrace{P_{\text{slide}}(t)}_{\frac{1}{V}\sum_{\text{sl}} f_{t,c}v_{\text{slip},c} \ge 0} + \underbrace{\frac{dU_{\text{el}}}{dt}}_{\frac{1}{V}\sum_c(f_{n,c}\dot{\delta}_{n,c}+f_{t,c}\dot{\xi}_{t,c})}.$$
Here a contact at the Coulomb cone ($|f_{t,c}|=\mu f_{n,c}$) is **actively sliding** iff $f_{t,c}v_{\text{slip},c}>0$, where $v_{\text{slip},c} = v_{t,c} - \frac{1}{\alpha}s_c\mu k_{n,\text{eff}}(-v_{n,c})/k_{t,\text{eff}}$ ($s_c=\text{sgn}(f_{t,c})$, with $\alpha=1$ for Hookean and $\alpha=3/2$ for Hertzian); otherwise it is **sticking** (including unloading off the cone). (In `sim2d_fast.py` / `sim3d_check.py`, using $f_t v_{\text{slip}}>0$ directly rather than also requiring $f_t v_t>0$ handles opening-cone contacts cleanly; zero such edge-case contacts occurred in the three tested snapshots.)

---

## 2. Theoretical Results (Theorems 1–4)

### Theorem 1: Exact Rate-Jump Virtual-Work Decomposition & Cessation Bias
Since $\mathbf{R}_{UU}\succ 0$, solving force balance yields $\mathbf{u} = \mathbf{u}_{\text{rate}}\dot{\gamma} + \mathbf{R}_{UU}^{-1}\mathbf{F}_C$, where $\mathbf{u}_{\text{rate}}=\mathbf{R}_{UU}^{-1}\mathbf{R}_{UE}$ is the purely hydrodynamic unit-rate non-affine velocity field. Substituting into $\sigma = \sigma_H + \sigma_C$ gives **identically** at every instant $t$ (regardless of $\phi$, contact survival, or normal contact law):
$$\sigma(t) = \underbrace{\eta_H^{\text{pure}}(t)\,\dot{\gamma}(t)}_{\sigma_H^{\text{pure}}(t)} + \underbrace{\sigma_{\text{res}}(t)}_{\sigma_C(t) + \sigma_{H\leftarrow C}(t)},$$
where
$$\eta_H^{\text{pure}}(t) = \frac{1}{V}\bigl(R_{EE}-\mathbf{R}_{UE}^T\mathbf{R}_{UU}^{-1}\mathbf{R}_{UE}\bigr) = \left.\frac{\partial\sigma}{\partial\dot{\gamma}}\right|_{\mathbf{x},\boldsymbol{\xi}} > 0, \qquad \sigma_{H\leftarrow C}(t) = -\frac{1}{V}\mathbf{u}_{\text{rate}}^T\mathbf{F}_C,$$
and
$$\sigma_{\text{res}}(t) = \sigma_C(t) - \frac{1}{V}\mathbf{u}_{\text{rate}}^T\mathbf{F}_C = \frac{1}{V}\sum_{c\in\mathcal{C}}\bigl(-v_{n,c}^{\text{unit}}f_{n,c} + v_{t,c}^{\text{unit}}f_{t,c}\bigr) = \sigma_{\text{res},n} + \sigma_{\text{res},t}^{\text{stick}} + \sigma_{\text{res},t}^{\text{slide}},$$
with $v_{n,c}^{\text{unit}}=\mathbf{c}_{n,c}^T\mathbf{u}_{\text{rate}}+e_{n,c}$ and $v_{t,c}^{\text{unit}}=\mathbf{c}_{t,c}^T\mathbf{u}_{\text{rate}}+e_{t,c}$ (and $\mathbf{v}_{t,c}^{\text{unit}}\cdot\mathbf{f}_{t,c}$ in 3D).

**Proof:** Substitute $\mathbf{F}_C = \sum_c(f_{n,c}\mathbf{c}_{n,c} - f_{t,c}\mathbf{c}_{t,c})$ into $\sigma_C - \frac{1}{V}\mathbf{u}_{\text{rate}}^T\mathbf{F}_C$; combining $(e_{n,c}+\mathbf{c}_{n,c}^T\mathbf{u}_{\text{rate}})=v_{n,c}^{\text{unit}}$ and $(e_{t,c}+\mathbf{c}_{t,c}^T\mathbf{u}_{\text{rate}})=v_{t,c}^{\text{unit}}$ completes the proof. $\square$

**Consequences:**
1. An instantaneous boundary rate jump $\dot{\gamma}\to\dot{\gamma}'$ (e.g., cessation $\dot{\gamma}\to 0$) at fixed $(\mathbf{x},\boldsymbol{\xi})$ measures $\eta_H^{\text{pure}}(t) = (\sigma(t^-)-\sigma(t^+))/\dot{\gamma}(t^-)$ and $\sigma_{\text{res}}(t) = \sigma(t^+)$ **exactly**, without requiring contacts to open at reversal.
2. **Bias of conventional cessation/reversal (Ong et al. 2020; Wang et al. 2024; Orsi et al. 2026):** Instantaneous cessation isolates $\sigma_{\text{res}} = \sigma_C + \sigma_{H\leftarrow C}$, **not** $\sigma_C$. The recoil stress $\sigma_{H\leftarrow C}$ vanishes identically only in static jammed force balance ($\mathbf{F}_{C,i}=0$ on every particle). Near/below jamming or when the lubrication relaxation time $\tau_{\text{rel}}\sim\eta_0/(k_n\delta_r)$ competes with $\omega^{-1}$, $|\sigma_{H\leftarrow C}|/|\sigma_C|$ becomes $O(0.2\text{–}0.7)$ (Sec. 4–5). Moreover, when $\sigma_C \gg \sigma_H$ deep in the jammed state, even a $1.4\text{–}1.6\%$ recoil leakage yields $21\text{–}34\%$ error on $\sigma_H$.
3. Even when $\sigma_{H\leftarrow C}=0$ in static equilibrium, $\mathbf{F}_{C,i}^n = -\mathbf{F}_{C,i}^t \ne 0$, so $(\sigma_{\text{res},n},\sigma_{\text{res},t}^{\text{stick}},\sigma_{\text{res},t}^{\text{slide}})$ are the *hydrodynamic-mode virtual-work projections* of contact forces and differ from raw Irving-Kirkwood components $(\sigma_{C,n},\sigma_{C,t}^{\text{stick}},\sigma_{C,t}^{\text{slide}})$. We report both transparently.

### Theorem 2: Exact Asymmetric Fast-Probe Tangent Modulus (2D & 3D)
From the paused state at phase $t$ with prior shear direction $\varsigma=\text{sgn}(\dot{\gamma}(t))$, apply infinitesimal fast strain steps $\pm\varsigma\,\delta\gamma$ at rate $|\dot{\gamma}_p| \gg k_n/\eta_0$ so hydrodynamic forces lock non-affine motion onto $\mathbf{u} \approx \mathbf{u}_{\text{rate}}\dot{\gamma}_p$. Define the one-sided post-step residual tangent moduli:
$$G_+^{\text{fast}}(t) = \lim_{\delta\gamma\to 0^+}\frac{\varsigma[\sigma_{\text{res}}(+\varsigma\delta\gamma)-\sigma_{\text{res}}(0)]}{\delta\gamma}, \qquad G_-^{\text{fast}}(t) = \lim_{\delta\gamma\to 0^+}\frac{\varsigma[\sigma_{\text{res}}(0)-\sigma_{\text{res}}(-\varsigma\delta\gamma)]}{\delta\gamma}.$$
Assuming the active contact set and the side on which each cone contact slides are constant over $O(\delta\gamma)$, consider a general normal contact law $f_n \propto \delta^\alpha$ ($\alpha=1$ Hookean, $\alpha=3/2$ Hertzian) with $k_{n,\text{eff}}=\alpha f_n/\delta$ and $k_{t,\text{eff}}\propto \delta^{\alpha-1}$, so $dk_{t,\text{eff}}/d\delta = (\alpha-1)k_{t,\text{eff}}/\delta$. Interior contacts ($|f_{t,c}|<\mu f_{n,c}$) respond elastically on both $\pm\varsigma\delta\gamma$, so their contributions (and the smooth configuration derivative $G_{\text{geom}}(t)$) cancel **identically** in $G_-^{\text{fast}} - G_+^{\text{fast}}$.

For any contact at the Coulomb cone $|f_{t,c}|=\mu f_{n,c}$ ($s_c=\text{sgn}(f_{t,c})$), the sticking trial force rate includes the stiffness-variation term:
$$\dot{f}_t^{\text{el}} = k_{t,\text{eff}} v_t + \frac{f_t}{k_{t,\text{eff}}}\frac{dk_{t,\text{eff}}}{d\delta}(-v_n) = k_{t,\text{eff}} v_t - \frac{\alpha-1}{\alpha}s_c\mu k_{n,\text{eff}}v_n,$$
while the Coulomb cone evolves at $s_c\mu\dot{f}_n = -s_c\mu k_{n,\text{eff}}v_n$. Their difference is:
$$\dot{f}_t^{\text{el}} - s_c\mu\dot{f}_n = k_{t,\text{eff}}v_t + \frac{1}{\alpha}s_c\mu k_{n,\text{eff}}v_n$$
(giving $1/\alpha=1$ for Hookean and $1/\alpha=2/3$ for Hertzian). Thus every cone contact slides on **exactly one** of the two half-steps $\pm\varsigma\delta\gamma$ according to the sign of
$$q_c \equiv \varsigma\bigl(s_c k_{t,\text{eff}}v_{t,c}^{\text{unit}} + \tfrac{1}{\alpha}\mu k_{n,\text{eff}}v_{n,c}^{\text{unit}}\bigr), \qquad \sigma_c^{\text{slide}} \equiv \text{sgn}(q_c)\in\{+1,-1\}$$
($+1$: slides on $+\varsigma\delta\gamma$, sticks on $-\varsigma\delta\gamma$; $-1$: sticks on $+\varsigma\delta\gamma$, slides on $-\varsigma\delta\gamma$). Taking the difference $G_-^{\text{fast}}-G_+^{\text{fast}}$ cancels $G_{\text{geom}}(t)$, normal elastic stiffness, and all interior contacts identically, leaving the **exact signed sum over all cone contacts**:
$$\Delta G^{\text{fast}}_{\text{2D}}(t) \equiv G_-^{\text{fast}}(t) - G_+^{\text{fast}}(t) = \frac{1}{V}\sum_{c:|f_{t,c}|=\mu f_{n,c}}\sigma_c^{\text{slide}}\bigl[k_{t,\text{eff}}(v_{t,c}^{\text{unit}})^2 + \tfrac{1}{\alpha}s_c\mu k_{n,\text{eff}}v_{n,c}^{\text{unit}}v_{t,c}^{\text{unit}}\bigr].$$
Notice that a strongly compressing cone contact ($v_n^{\text{unit}}<0$) with $\varsigma s_c v_t^{\text{unit}}>0$ and $q_c<0$ sticks on $+\varsigma\delta\gamma$ and slides on $-\varsigma\delta\gamma$, so its term is **negative** ($\sigma_c^{\text{slide}}=-1$; e.g., in Hookean $\phi=0.80$, three such missed cone contacts accounted for the entire prior $1.51\%$ offset, reducing error to $1.7\times 10^{-7}$!).

**3D extension (circular Coulomb cone):** For a 3D contact at $|\mathbf{f}_t|=\mu f_n$ with unit radial vector $\hat{\mathbf{f}}_t = \mathbf{f}_t/|\mathbf{f}_t|$ and radial velocity $v_{\parallel,c} = \hat{\mathbf{f}}_{t,c}\cdot\mathbf{v}_{t,c}^{\text{unit}}$, projecting the trial step onto the circular cone of radius $\mu(f_n+\Delta f_n)$ leaves the azimuthal component elastically stiff ($k_{t,\text{eff}}$, canceling identically between $G_-$ and $G_+$) and softens only the radial component. Defining $q_c = \varsigma(k_{t,\text{eff}}v_{\parallel,c}+\frac{1}{\alpha}\mu k_{n,\text{eff}}v_{n,c}^{\text{unit}})$ and $\sigma_c^{\text{slide}}=\text{sgn}(q_c)$ yields:
$$\Delta G^{\text{fast}}_{\text{3D}}(t) = \frac{1}{V}\sum_{c:|\mathbf{f}_{t,c}|=\mu f_{n,c}}\sigma_c^{\text{slide}}\bigl[k_{t,\text{eff}}v_{\parallel,c}^2 + \tfrac{1}{\alpha}\mu k_{n,\text{eff}}v_{n,c}^{\text{unit}}v_{\parallel,c}\bigr]. \quad \square$$
*(In `sim3d_check.py`, only Hookean contacts $\alpha=1$ are simulated.)*

### Theorem 3: Instantaneous Non-Identifiability Counterexample & Finite-Tolerance LP Bounds
**Proposition (No instantaneous probe separates sliding from sticking stress):** Consider two parallel 1D Coulomb-spring sliders with $k_1=k_2=1$, yield capacities $(y_1,y_2)=(10,b)$, and initial extensions $(a,b)$ under forward shear $\dot{\gamma}>0$ (so slider 1 sticks and slider 2 slides). Compare:
- **State A:** $(a,b)=(0,2)$ $\implies$ $\sigma_{\text{stick}}=0,\;\sigma_{\text{slide}}=2$,
- **State B:** $(a,b)=(1,1)$ $\implies$ $\sigma_{\text{stick}}=1,\;\sigma_{\text{slide}}=1$.

Both states share the **exact same** instantaneous boundary observables $(\sigma_H, \sigma_C, G_+, G_-) = (\eta_H\dot{\gamma},\,2,\,1,\,2)$. Hence no combination of rate jumps and infinitesimal $\pm\delta\gamma$ probes can distinguish them. $\square$

A finite reverse unloading step breaks the degeneracy via the reverse-yield knee $s_{c,-} = 2|f_{t,c}|/(k_t|v_{t,c}^{\text{unit}}|)$: State A yields in reverse at $s_{\text{knee}}=4.0$ ($\frac{1}{2}\Delta k\,s_{\text{knee}}=2.0000$), while State B yields at $s_{\text{knee}}=2.0$ ($\frac{1}{2}\Delta k\,s_{\text{knee}}=1.0000$).

**Finite-tolerance LP identifiability bounds:** For a continuous distribution $w(r,s_y)\ge 0$ fitted to twin minor-loop data $(D_+(s), D_-(s))$ within relative tolerance $\epsilon$ and $|\sum_{\text{sl}} w_j - \Delta G_0| \le 0.05\,\Delta G_0$, solving $\min/\max \sum_{\text{sl}} w_j s_{y,j}$ via HiGHS linear programming (`compute_lp_slide_bounds` in `rjtml_protocol.py`) gives rigorous bounds on strict $r_c=1$ sliding stress (Table 2). Even at $\epsilon=0.5\%$, these bounds remain wide because (i) near-yield sticking contacts $r_c\in[0.90,1)$ have $s_+=(1-r_c)s_y\ll s_y$ indistinguishable from $r_c=1$ on a discrete grid, and (ii) for $s_y \gtrsim s_{\max}=0.25$ where $D_+$ has not saturated at $2s_y$, a slider contributes $D_+(s_{\max})=s_{\max}w \le s_y w$ rather than $2s_y w$, so the LP upper bound reaches $\sim 2\sigma_{\text{res},t}^{\text{tot}}$ at `sy_max_fac=1.0` ($s_y\le 0.25$) and widens dramatically further when `sy_max_fac=4.0` ($s_y\le 1.0$, matching the NNLS basis upper cutoff!).

### Theorem 4: Twin Minor-Loop Return-Stress Spectroscopy ($L_\pm(s)$)
From the paused state at phase $t$ ($\varsigma=\text{sgn}(\dot{\gamma}(t))$), execute two fast symmetric minor loops of strain amplitude $s>0$ (using a saved state or repeated phase in steady LAOS):
- $L_+(s):\; 0\to +\varsigma s\to 0$, recording $D_+(s) \equiv \varsigma[\sigma_{\text{res}}(0) - \sigma_{\text{res}}^{\text{end},+}(s)]$;
- $L_-(s):\; 0\to -\varsigma s\to 0$, recording $D_-(s) \equiv \varsigma[\sigma_{\text{res}}^{\text{end},-}(s) - \sigma_{\text{res}}(0)]$.

For any collection of uncoupled Coulomb-spring contacts with constant $(f_{n,c}, v_{t,c}^{\text{unit}})$, yield force $f_{y,c}=\mu f_{n,c}$, loading ratio $r_c = (\varsigma\,\text{sgn}(v_{t,c}^{\text{unit}})f_{t,c})/f_{y,c}\in[-1,1]$, yield strain $s_{y,c}=f_{y,c}/(k_{t,\text{eff}}|v_{t,c}^{\text{unit}}|)$, and tangential stiffness weight $w_c = k_{t,\text{eff}}(v_{t,c}^{\text{unit}})^2/V$ (so $\varsigma\sigma_{t,c}=r_c s_{y,c} w_c$):
- **Normal elastic contacts:** $D_{+,c}(s)=D_{-,c}(s)\equiv 0$ (perfectly reversible).
- **Actively sliding contacts ($r_c=+1$):**
  $$D_{+,c}(s) = w_c\min(s, 2s_{y,c}), \qquad D_{-,c}(s) \equiv 0.$$
- **Sticking contacts ($|r_c|<1$):** with $s_{+,c}=(1-r_c)s_{y,c}$ and $s_{-,c}=(1+r_c)s_{y,c}$,
  $$D_{+,c}(s) = w_c\,\text{clip}\bigl(s - s_{+,c},\,0,\,(1+r_c)s_{y,c}\bigr), \qquad D_{-,c}(s) = w_c\,\text{clip}\bigl(s - s_{-,c},\,0,\,(1-r_c)s_{y,c}\bigr).$$

**Proof:** On $L_+(s)$, the contact force moves from $r_c f_y$ to $f_1 = \min(r_c f_y + k_t|v_t|s, +f_y)$ and returns to $f_2 = \max(f_1 - k_t|v_t|s, -f_y)$. For $s\le s_+$, $f_2 = r_c f_y$ so $D_+=0$; for $s_+\le s\le 2s_y$, $f_2=f_y-k_t|v_t|s$ so $D_+=w_c(s-s_+)$; for $s\ge 2s_y$, $f_2=-f_y$ so $D_+=w_c(1+r_c)s_y$. Replacing $r_c\to -r_c$ yields $D_-(s)$; setting $r_c=+1$ gives the sliding branch identically. $\square$

**Three exact consequences:**
1. **Exact small-$s$ limit (including normal-force Coulomb coupling):** On an infinitesimal closed loop $L_+(s)$ with varying $f_n$, normal overlap returns identically to $\delta_n(0)$ ($\Delta f_n^{\text{end}}=0$), while a sliding contact follows $\Delta f_t(s)=-s_c\mu k_n\varsigma v_n^{\text{unit}}s$ on the forward leg and unloads elastically by $-\varsigma k_t v_t^{\text{unit}}s$ on the return leg, staying strictly inside the cone by the sliding criterion. On $L_-(s)$, both legs are elastic, giving $D_-(s)=O(s^2)$. Hence:
   $$\lim_{s\to 0^+}\frac{D_+(s)-D_-(s)}{s} = \Delta G^{\text{fast}}(t)$$
   **identically** (in 2D and, with radial projection, in 3D).
2. **Parameter-free large-$S$ normal vs. tangential split:** Defining $M(s) \equiv \frac{1}{2}[D_+(s)-D_-(s)]$ and $Y(s) \equiv \frac{1}{2}[D_+(s)+D_-(s)]$, for $S \ge 2\max_c s_{y,c}$:
   $$M(S) = \varsigma\,\sigma_{\text{res},t}^{\text{tot}}(t), \qquad \sigma_{\text{res},n}(t) = \sigma_{\text{res}}(t) - \varsigma M(S), \qquad Y(S) = \frac{1}{V}\sum_c |v_{t,c}^{\text{unit}}|\mu f_{n,c},$$
   requiring zero knowledge of $k_n, k_t, \mu$ or contact geometry.
3. **RJTML-NNLS 3-way/4-way inversion (`rjtml_protocol.py`):** Discretizing $w(r,s_y)\ge 0$ over `r_stick = linspace(-0.85, 0.90, 9)` plus `r=+1`, and `sy_grid = geomspace(s_grid[0], 4*s_grid[-1], 24)`, we solve a single universal scale-invariant nonnegative least-squares problem fitting $(D_+(s), D_-(s))$ weighted by $1/\max(\sqrt{D_+^2+D_-^2},\,10^{-8}d_{\text{scale}})$, enforcing $\sum_{\text{sl}} w_j = \max(0,\Delta G_0)$ ($\lambda_{\Delta G}=10$), with mild Tikhonov regularization ($\lambda_{\text{reg}}=10^{-2}$). We report **both**:
   - `yield_sym` (default, **unbiased in $r$**): penalizes $w\cdot s_y$;
   - `r_weighted` (sensitivity comparison): penalizes $w\cdot|r|\cdot s_y$ (slightly disfavors $r=1$ relative to $|r|<1$, reducing near-yield spillover in 2D packings but introducing mild downward bias on synthetic sliding tests).

*Caveat on real suspensions:* During finite-$s$ loops, $(f_n, v_t^{\text{unit}})$ vary slightly, contacts can open/close, and particle rearrangements occur (especially below jamming at large $s$), producing the finite residual errors in $M(S)$ and NNLS below.

---

## 3. Literature Position & Novelty Check

All cited works in `.tmp/PC-007917/refs/` (exact 30 search queries logged in `triage_notes.md`):
- **Directly opened full text:**
  - Brown & Jaeger, *Rep. Prog. Phys.* 77, 046602 (2014) (`ropp_2014.pdf`): explicitly pose the problem verbatim — *"Especially in highly concentrated, non-Brownian suspensions the onset of jamming due to 'frustrated dilation' will generate situations where friction can play a large role in addition to viscous and elastic forces. Separating out these forces may require a new interpretation of the non-linear response to oscillatory shear."*
  - Ong et al., *J. Rheol.* 64, 343 (2020), `doi:10.1122/1.5144520` (`mit_1_5144520.pdf`): LAOS reversal + cessation separates $(\sigma_C, \sigma_B, \sigma_H)$ in CST silica/glycerol ($\phi=0.48, \gamma_0=5$); does not split $\sigma_C$ into elastic vs. sliding, assumes reversal drives $\sigma_C\to 0$, and notes denser/DST samples require modified protocols.
  - Pradipto & Hayakawa, `arXiv:1904.02929v3` (2019): quasi-2D LBM two-amplitude oscillatory protocol yields linear $(G', G'')$ only, no intracycle elastic vs. sliding separation.
  - Orsi, Shah, Padmanabhan, Curwen & Morris, `arXiv:2510.21032v3` (8 Jan 2026): LAOS on dark chocolate pastes using contact-stress decomposition (citing Wang et al. / "Yanjie et al. [74]" for $\eta_H = \min(\partial\sigma/\partial\dot{\gamma})$ post-reversal); Sec. 2.7.4 notes surviving adhesive contacts break the minimum rule, restricting decomposition to $\gamma_0=100\%$.
- **Directly opened arXiv abstracts only:** Dong & Trulsson (`2011.13215`), Pan et al. (`2306.13416`), Acharya et al. (`2503.12681`).
- **NOT directly opened (disclosed):** Cambridge repository bitstream `d00fed8b-15da-442f-9367-2b3519292b72` returned HTTP 500 (metadata: Ness, Xing & Eiser, *Soft Matter* 13, 3664, 2017); `doi:10.1122/8.0000790` (Wang et al., *J. Rheol.* 68, 623, 2024) is paywalled (known only via search summary and Orsi et al. Sec. 2.7.4). Open-source code reference found: `github.com/ryseto/LF_DEM`.

To our knowledge, combining exact rate-jump virtual-work separation (quantifying $\sigma_{H\leftarrow C}$), asymmetric fast-probe modulus $\Delta G^{\text{fast}}$, and twin minor-loop return-stress spectroscopy $L_\pm(s)$ with exact identifiability bounds has not previously been proposed for dense suspensions.

---

## 4. Verification of Exact Identities (Synthetic, 2D, and 3D)

### 4.1 Synthetic Counterexample & 100-Slider Benchmark (`rjtml_protocol.py`)
Running `run_synthetic_checks()` (exact values reproduced by `reproduce_verify.py`):
- **State A** $(a,b)=(0,2)$: $\sigma_C=2.0, G_+=1.0, G_-=2.0$, true slide $=2.0$; reverse-unload knee $s_{\text{knee}}=4.0$, $\Delta k=1.0000$, knee-recovered slide $=2.0000$; NNLS (`yield_sym`) $=1.9568$ (`stk=0.0456`, `rel_fit=0.0382`).
- **State B** $(a,b)=(1,1)$: $\sigma_C=2.0, G_+=1.0, G_-=2.0$, true slide $=1.0$; reverse-unload knee $s_{\text{knee}}=2.0$, $\Delta k=1.0000$, knee-recovered slide $=1.0000$; NNLS (`yield_sym`) $=0.9997$ (`rel_fit=0.0003`).
- **100-slider continuous distribution** (20 sliders at $r=1$, 80 uniform in $[-0.8, 0.99]$, $y\in[0.005, 0.5]$ log-uniform): `true_slide=1.5774`, `true(r>=0.95)=1.6991`, `true(r>=0.90)=1.8533`, `true_stick=1.2913`, `true_tot_t=2.8687`, `M_max=2.8687` (exact!).
  - `yield_sym`: `sld=1.0319, stk=1.8435, tot=2.8754` ($0.23\%$ err on total tangential, `rel_fit=0.00101`).
  - `r_weighted`: `sld=0.9985, stk=1.8766, tot=2.8752` ($0.22\%$ err on total tangential, `rel_fit=0.00100`).
  *(Note honestly: both penalties underestimate strict `r=1` sliding here by $\sim 35\%$ because `r_max=0.90` + regularization shifts some weight to $r=0.90$, consistent with Theorem 3, while matching total tangential stress to $0.2\%$ and `dG0=31.36`.)*

### 4.2 Particle-Resolved 2D & 3D Checks
In 2D (`sim2d_fast.py`, vectorized sparse resistance solve with exact implicit Coulomb sliding coupling $-\varsigma\mu\Delta t k_{n,\text{eff}}\mathbf{c}_t\mathbf{c}_n^T$ and adaptive substepping) and 3D (`sim3d_check.py`, 6 DOFs/particle, tangent-plane parallel transport), exact identities hold to machine precision:
- **2D (`reproduce_verify.py` & `conv_part1.json`):** power-balance residual $0.00\text{–}5.6\times 10^{-17}$ across $k_n=200\text{–}10000$ and $\delta_r=10^{-3}\text{–}10^{-1}$; virtual-work identity $|\sigma_{\text{res}}-\sigma_{\text{res}}^{\text{vw}}|\le 7.1\times 10^{-15}$. With the exact signed cone-contact sum and Hertzian $1/\alpha=2/3$ factor in `sim2d_fast.py`, fresh `reproduce_verify.py` checks ($N=64, k_n=1000, \delta\gamma=10^{-8}, \dot{\gamma}_p=10^6 k_n$) give `power_res` $\le 6.5\times 10^{-19}$, $|\eta_{H,\text{fd}}-\eta_H^{\text{pure}}|\le 4.3\times 10^{-14}$, `vw_err` $\le 8.9\times 10^{-16}$, and exact `dG_obs` vs `dG_exact`:
  - Hookean $\phi=0.80$: `51.823260` vs `51.823251` (**`rel = 1.72e-7`**);
  - Hookean $\phi=0.86$: `56.796996` vs `56.796993` (**`rel = 4.46e-8`**);
  - Hertzian $\phi=0.84$: `95.749167` vs `95.749161` (**`rel = 6.00e-8`**).
- **3D sphere suspension (`check_3d.json`, $N=64$, Hookean $k_n=1000, \mu=0.5, \delta_r=10^{-2}$, plus fresh $N=32$ check in `reproduce_verify.py`):**
  - Fresh `reproduce_verify.py` 3D $N=32, \phi=0.60$ (using the fixed signed 3D formula, $\delta\gamma=10^{-8}, \dot{\gamma}_p=10^6 k_n$): `power_res=1.39e-17`, `vw_err=6.66e-16`, `dG_obs=18.125694` vs `dG_ex=18.125683` (**`rel = 6.12e-7`**).
  - Saved `check_3d.json` $N=64, \phi=0.58$ ($122$ contacts, $45$ sliding, $z=3.81$): `power_res=0.00`, $\sigma_H=0.2775$, $\sigma_H^{\text{pure}}=0.3380$, $\sigma_C=1.1046$, $\sigma_{H\leftarrow C}=-0.0605$ ($\sigma_{H\leftarrow C}/\sigma_C=-5.5\%$), `sr_n=0.4057, sr_stk=0.4512, sr_sld=0.1872`, `Gp=48.16, Gm=69.80`, `dG_obs=21.64` vs pre-fix `dG_exact=21.99`, `M_max(0.15)=0.4817` (which is **24.5% below** `sr_t=0.6383` because $s_{\max}=0.15$ is still below saturation for the largest-$s_y$ contacts).
  - Saved `check_3d.json` $N=64, \phi=0.64$ ($185$ contacts, $32$ sliding, $z=5.78$): `power_res=6.94e-18`, $\sigma_H=0.6263$, $\sigma_H^{\text{pure}}=0.5805$, $\sigma_C=3.3244$, $\sigma_{H\leftarrow C}=+0.0457$ ($+1.4\%$), `sr_n=1.4981, sr_stk=1.5200, sr_sld=0.3520`, `Gp=104.23, Gm=124.10`, `dG_obs=19.87` vs pre-fix `dG_exact=19.86`. *(Note: `check_3d.json` predates the signed `-dg`-sliding fix, which accounts for the $1.6\%$ offset at $\phi=0.58$; `sim3d_check.py`'s `__main__` now writes to its own directory, zero `.tmp/` path.)*

---

## 5. Full 12-Phase Intracycle Validation (6 Regimes, Both Sides of Jamming)

All 6 saved datasets (`loops_*.npz`, $N=128$, $k_n=1000$, $\delta_r=10^{-2}$, `s_grid = geomspace(1e-5, 0.25, 16)`, 12 evenly spaced phases $\omega t/\pi \in [0, 2)$ in the 3rd cycle) were evaluated with the **identical universal hyperparameters** (`lam_reg=1e-2, lam_dg=10.0, r_max=0.90, n_r=9, n_sy=24, sy_max_fac=4.0, row_floor_frac=1e-8`). Error metric `e` is $\text{RMS}(\hat{x}-x)/\text{RMS}(x)$; `r` is Pearson correlation.

**Table 1 — Summary across all 6 full-cycle regimes (virtual-work ground truth, plus raw IK comparison and LP bounds at $\omega t = 0.33\pi$):**

| Regime (`tag`) | Surv. range | $z$ range | $f_{\text{sl}}$ range | $\frac{\text{RMS}(\sigma_{H\leftarrow C})}{\text{RMS}(\sigma_C)}$ | $\frac{\text{RMS}(\sigma_H^{\text{pure}}-\sigma_H)}{\text{RMS}(\sigma_H)}$ | $\Delta G$ err (`r`) | $M(S)\!\to\!\sigma_{\text{res},t}$: `r` (`e`) | `yield_sym` `EL` `e` (`r`) | `yield_sym` `SLD` `e` (`r`) | `r_weighted` `EL` `e` (`r`) | `r_weighted` `SLD` `e` (`r`) | `sym` fit |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `p75_g20` (unjammed) | `[0.06,1.00]` | `[0.12,1.83]` | `[0.07,0.94]` | 0.3377 | 0.1279 | 0.0163 (`0.9996`) | `0.9966` (`0.165`) | `0.096` (`0.998`) | `0.362` (`0.957`) | `0.057` (`0.999`) | `0.214` (`0.979`) | 0.0796 |
| `p80_g05` (SJ onset) | `[0.17,1.00]` | `[0.36,2.11]` | `[0.07,0.64]` | 0.1944 | 0.4264 | 0.0523 (`0.9936`) | `0.9380` (`0.483`) | `0.079` (`0.999`) | `0.542` (`0.975`) | `0.045` (`0.999`) | `0.310` (`0.950`) | 0.0272 |
| `p80_mu02` (low $\mu$) | `[0.21,1.00]` | `[0.81,3.03]` | `[0.29,0.85]` | 0.1976 | 0.5331 | 0.0269 (`0.9966`) | `0.9990` (`0.059`) | `0.084` (`0.998`) | `0.340` (`0.977`) | `0.116` (`0.998`) | `0.472` (`0.970`) | 0.0079 |
| `p86_om1` (jammed, fast) | `[0.83,1.00]` | `[3.73,3.98]` | `[0.02,0.16]` | 0.0711 | 0.1169 | 0.0161 (`0.9997`) | `0.9973` (`0.172`) | `0.104` (`0.997`) | `1.058` (`0.946`) | `0.026` (`1.000`) | `0.261` (`0.985`) | 0.0004 |
| `p86_om01` (jammed, slow) | `[0.86,1.00]` | `[3.88,4.03]` | `[0.01,0.10]` | 0.0142 | 0.2147 | 0.0068 (`1.0000`) | `0.9978` (`0.199`) | `0.136` (`0.995`) | `1.712` (`0.949`) | `0.030` (`1.000`) | `0.379` (`0.932`) | 0.0001 |
| `p84_hertz` (Hertzian) | `[0.79,1.00]` | `[3.52,3.66]` | `[0.04,0.18]` | 0.0162 | 0.3414 | 0.0597 (`0.9981`) | `0.9997` (`0.143`) | `0.131` (`0.997`) | `1.640` (`0.962`) | `0.052` (`1.000`) | `0.647` (`0.947`) | 0.0001 |

6-cycle arithmetic means: `yield_sym` `EL e=0.105`, `SLD e=0.942`; `r_weighted` `EL e=0.054`, `SLD e=0.381`. *(Note on saved `dG_err` column: `truths[:,11]` in pre-saved `loops_*.npz` and `conv_part{1,2}.json` was recorded using the pre-fix positive-only Hookean formula, omitting $-\varsigma\delta\gamma$-sliding cone contacts and the Hertzian $1/\alpha=2/3$ factor; this accounts for `p84_hertz` `dG_err=0.060` and `1–5%` offsets in `conv_part1/2`. The boundary observable `dG_obs` and `solve_rjtml_nnls` inputs are completely unaffected, and the fixed `dG_exact` in `sim2d_fast.py` / `sim3d_check.py` agrees with `dG_obs` to $4.5\times 10^{-8}\text{–}6.1\times 10^{-7}$ in `reproduce_verify.py`.)*

Additional `yield_sym` normal / sticking / raw-IK metrics (computed directly from `loops_*.npz`):
- Normal (`n_e` / `n_r`): `p75_g20` `0.230/1.000`, `p80_g05` `0.536/0.994`, `p80_mu02` `0.045/0.999`, `p86_om1` `0.194/0.997`, `p86_om01` `0.141/0.998`, `p84_hertz` `0.157/1.000`.
- Sticking (`st_e` / `st_r`): `p75_g20` `0.424/0.973`, `p80_g05` `0.966/0.195`, `p80_mu02` `0.534/0.931`, `p86_om1` `0.358/0.984`, `p86_om01` `0.414/0.960`, `p84_hertz` `0.372/0.984`.
- `n_M` (parameter-free $\sigma_{\text{res}}-\varsigma M(S)$): `r = 0.9972–0.9998`, `e = 0.027–0.442`.
- Raw Irving-Kirkwood comparison (`yield_sym` vs raw $\sigma_{C,n}+\sigma_{C,t}^{\text{stick}}$ and $\sigma_{C,t}^{\text{slide}}$): elastic `e = 0.139–0.459` (`r = 0.991–0.998`); sliding `r = 0.936–0.963`, `e = 0.721–5.257` (reflecting both near-yield overshoot and the virtual-work projection difference from raw IK).

**Table 2 — Exact LP identifiability bounds on strict $r_c=1$ sliding stress at $\omega t = 0.33\pi$ (`idx=2`, `dg_tol=5%`), showing both `sy_max_fac=1.0` ($s_y\le 0.25$, default in `compute_lp_slide_bounds`) and `sy_max_fac=4.0` ($s_y\le 1.0$, matching the NNLS basis):**

| Regime | True $\sigma_{\text{res},t}^{\text{slide}}$ | True $\sigma_{\text{res},t}^{\text{tot}}$ | `fac=1.0`, $\epsilon=0.5\%$ | `fac=1.0`, $\epsilon=1\%$ | `fac=1.0`, $\epsilon=3\%$ | `fac=4.0`, $\epsilon=0.5\%$ | `fac=4.0`, $\epsilon=3\%$ |
|---|---:|---:|---|---|---|---|---|
| `p75_g20` | 0.0912 | 0.2916 | infeasible | infeasible | `[0.0002, 0.3325]` | infeasible | `[0.0002, 0.5892]` |
| `p80_g05` | 0.0489 | 0.1507 | `[0.0003, 0.2426]` | `[0.0003, 0.2499]` | `[0.0003, 0.2791]` | `[0.0003, 0.3676]` | `[0.0003, 0.5235]` |
| `p80_mu02` | 0.3508 | 0.5155 | `[0.0015, 0.6487]` | `[0.0009, 0.6704]` | `[0.0009, 0.7435]` | `[0.0013, 0.8798]` | `[0.0009, 1.2453]` |
| `p86_om1` | 1.2510 | 5.6544 | `[0.0359, 7.2471]` | `[0.0057, 8.0960]` | `[0.0006, 9.9057]` | `[0.0735, 19.5307]` | `[0.0006, 34.7225]` |
| `p86_om01` | 0.8089 | 3.5598 | `[0.0004, 7.7908]` | `[0.0004, 8.0434]` | `[0.0004, 8.7907]` | `[0.0004, 26.7735]` | `[0.0004, 32.6576]` |
| `p84_hertz` | 0.3366 | 3.1232 | `[0.0005, 3.4450]` | `[0.0005, 3.6522]` | `[0.0005, 4.4301]` | `[0.0005, 7.3252]` | `[0.0005, 12.0208]` |

*Interpretation of the `yield_sym` overshoot (`sl_e=1.06–1.71` in jammed regimes):* This is a genuine physical overlap, not a coding bug. Jammed packings contain strongly loaded near-yield sticking contacts ($r_c\in[0.90,1)$) whose minor-loop deficits nearly match $r_c=1$ (`sym` fits the boundary data to `0.01–0.04%` relative residual!). Direct evidence appears in `conv_part2.json`: e.g. at $\phi=0.86, N=128$, seed 42 has strict `sr_sld=1.250` while `r>=0.90` carries **`2.106`**, right next to `yield_sym=2.332` and `r_weighted=1.504` (same pattern in seed 43: `1.109` vs `r90=1.436`, `sym=2.088`, `rw=1.256`; seed 44: `1.101` vs `r90=1.471`, `sym=1.935`, `rw=1.336`). Even on the unbiased `yield_sym` prior, total elastic stress stays within `7.9–13.6%` (`r >= 0.995`), and `r_weighted` cuts `SLD` error to `0.21–0.65` and `EL` error to `0.026–0.116` at the cost of a mild bias favoring $|r|<1$. (In `p75_g20`, `fit=0.080` and LP is infeasible below $3\%$ because finite-$s$ contact opening/rearrangement below jamming breaks the constant-$f_n$ Masing idealization.)

**Table 3 — Selected 12-phase intracycle waveform: `p86_om1` (jammed, 83–100% surviving contacts across reversal!):**

Format: `true (yield_sym / r_weighted)` for `sld`; `true (yield_sym)` for `n, stk`; `obs (exact)` for `dG`.

| $\omega t/\pi$ | $\varsigma$ | Surv. | $\sigma_{\text{tot}}$ | $\sigma_H^{\text{pure}}$ | $\sigma_{H\leftarrow C}$ | $\sigma_{\text{res}}$ | $\sigma_{\text{res},n}$ | $\sigma_{\text{res},t}^{\text{stk}}$ | $\sigma_{\text{res},t}^{\text{sld}}$ | $M(S)$ | $\Delta G$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | +1 | — | +8.280 | +5.200 | +0.634 | +3.079 | +0.504 (+0.057) | +2.143 (+1.656) | +0.433 (+1.366 / +0.665) | +2.719 | 40.38 (40.35) |
| 0.17 | +1 | — | +11.578 | +4.219 | +0.411 | +7.359 | +2.547 (+2.800) | +3.941 (+3.248) | +0.871 (+1.312 / +1.025) | +4.416 | 57.21 (57.39) |
| 0.33 | +1 | — | +11.702 | +2.296 | -0.043 | +9.406 | +3.752 (+4.588) | +4.403 (+2.969) | +1.251 (+1.850 / +1.376) | +4.798 | 61.95 (62.18) |
| 0.50 | +1 | 1.00 | +9.327 | 0.000 | -0.373 | +9.327 | +4.057 (+5.130) | +4.488 (+2.423) | +0.782 (+1.775 / +1.135) | +4.332 | 59.83 (60.29) |
| **0.67** | **-1** | **0.98** | +5.051 | -2.312 | -0.507 | **+7.363** | +3.458 (+4.424) | +3.906 (+2.950) | **-0.001 (-0.012 / -0.005)** | +3.155 | **3.20 (3.42)** |
| 0.83 | -1 | 0.98 | -0.859 | -4.230 | -0.719 | +3.372 | +1.887 (+2.378) | +1.567 (+1.401) | -0.082 (-0.407 / -0.034) | +1.117 | 13.27 (13.28) |
| 1.00 | -1 | 0.95 | -6.803 | -5.225 | -0.704 | -1.578 | -0.294 (-0.539) | -1.136 (-0.224) | -0.148 (-0.815 / -0.211) | -1.028 | 18.40 (18.57) |
| 1.17 | -1 | 0.88 | -10.194 | -4.575 | -0.333 | -5.619 | -2.857 (-3.281) | -2.079 (-1.070) | -0.683 (-1.268 / -0.525) | -2.210 | 52.13 (52.13) |
| 1.33 | -1 | 0.83 | -10.317 | -2.516 | +0.042 | -7.800 | -4.346 (-4.958) | -2.819 (-1.694) | -0.635 (-1.148 / -0.551) | -2.738 | 41.53 (41.56) |
| 1.50 | -1 | 0.84 | -7.992 | 0.000 | +0.273 | -7.992 | -4.851 (-5.327) | -2.747 (-1.375) | -0.395 (-1.291 / -0.560) | -2.506 | 26.89 (28.96) |
| **1.67** | **+1** | **0.84** | -3.520 | +2.608 | +0.402 | **-6.128** | -4.099 (-4.590) | -2.019 (-1.666) | **-0.010 (+0.128 / +0.000)** | -1.528 | **1.51 (1.84)** |
| 1.83 | +1 | 0.89 | +2.426 | +4.558 | +0.567 | -2.133 | -2.151 (-2.729) | -0.030 (+0.013) | +0.049 (+0.584 / +0.063) | +0.412 | 9.02 (9.11) |

Notice the crisp post-reversal signature at $\omega t = 0.67\pi$ and $1.67\pi$: **98% and 84% of contacts survive reversal** while carrying massive residual elastic stress ($\sigma_{\text{res}} = +7.363$ and $-6.128$), yet sliding stress collapses instantaneously (`+0.782 -> -0.001` and `-0.395 -> -0.010`), reflected directly in the $20\times$ drop in $\Delta G^{\text{fast}}$ (`59.83 -> 3.20` and `26.89 -> 1.51`).

*(All 6 full 12-phase waveforms, including `p80_g05`, are stored in `loops_*.npz` and evaluated by `reproduce_verify.py`.)*

---

## 6. Convergence & Sensitivity Checks (`conv_part1.json` & `conv_part2.json`)

### 6.1 Time step, minor-loop substep, probe rate, roughness $\delta_r$, and stiffness $k_n$ (`conv_part1.json`)
- **Cycle time step (`n_steps = 60, 120, 240`, $\omega t = 0.33\pi$):**
  - $\phi=0.80$: $\sigma_{\text{tot}} = 0.4473, 0.4449, 0.4427$ ($0.5\%$); $\sigma_H^{\text{pure}} = 0.1009, 0.1009, 0.1008$ ($0.05\%$); `sl_hat` $= 0.0543, 0.0534, 0.0540$ (true `0.0492–0.0482`).
  - $\phi=0.86$: $\sigma_{\text{tot}} = 11.7063, 11.7020, 11.6998$ ($0.02\%$); $\sigma_H^{\text{pure}} = 2.2958, 2.2961, 2.2963$ ($0.01\%$); `sl_hat` $= 1.890, 1.896, 1.887$ (true `1.251`).
- **Minor-loop substep (`ds_sub = 1e-2, 4e-3, 1.5e-3, 5e-4`):**
  - $\phi=0.86$: `Dp_max` $= 14.294, 14.191, 14.154, 14.144$; `Dm_max` $= 4.666, 4.586, 4.567, 4.554$ (clean $<1\%$ convergence).
  - $\phi=0.80$ (**honest caveat**): `Dp_max` $= 0.537, 0.508, 0.517, 0.533$, while **`Dm_max` shifts `0.630 -> 0.387 -> 0.297 -> 0.268`**, showing that below jamming large-$s$ reverse loops require `ds_sub <= 1.5e-3` (explaining the larger `M(S)` error in `p80_g05`, which used coarser substeps).
- **Probe-rate crossover ($\hat{\dot{\gamma}}_p = \eta_0\dot{\gamma}_p/k_n \in [10^{-4}, 10^3]$):**
  - $\phi=0.86$: `dG_rel` $= +92.8\%$ ($10^{-4}$), $+8.8\%$ ($10^{-3}$), **$+0.55\%$ ($10^{-2}$)**, $-0.28\%$ ($10^{-1}$), $-0.37\%$ ($10^3$); `M_max` $= 7.28, 6.32, 5.11, 4.83, 4.81, 4.81$ (within $0.6\%$ of asymptote at $\hat{\dot{\gamma}}_p=10^{-1}$).
  - $\phi=0.80$: `dG_rel` $= +10.0\%$ ($10^{-4}$), $-1.0\%$ ($10^{-3}$), **$-2.1\%$ ($10^{-2}$)**, $-2.2\%$ ($10^{-1}$), $-2.3\%$ ($10^3$); `M_max` $= 0.503, 0.081, 0.049, 0.043, 0.042, 0.041$.
  - *Practical implication:* Only $\eta_0\dot{\gamma}_p/k_n \gtrsim 10^{-2}\text{–}10^{-1}$ is needed, far less extreme than $10^4$.
- **Lubrication roughness cutoff (`delta_r = 1e-1, 1e-2, 1e-3`):**
  - Theorems 1 & 2 hold accurately at all $\delta_r$ (`vw_err <= 3.6e-15`).
  - At $\phi=0.86, \omega=1.0, \delta_r=10^{-3}$, lubrication relaxation slows as $1/\delta_r$, driving **$\sigma_{H\leftarrow C}/\sigma_C = +0.6690$** ($\sigma_H=13.00$ vs $\sigma_H^{\text{pure}}=9.54$, $\sigma_C=5.18$) — a dramatic demonstration of cessation bias! Still `dG_obs=372.63 vs dG_ex=370.24` ($0.64\%$) and `M_max=8.584 vs sr_t=9.086`.
- **Normal stiffness (`k_n = 200, 1000, 5000, 10000`, $\phi=0.86, \omega=0.1$, shear number $\eta_0\dot{\gamma}/k_n = 2.5\times 10^{-5}\to 5\times 10^{-7}$):**
  - `dG_rel` $= 0.21\%, 0.04\%, 0.82\%, 0.69\%$; `power_res <= 2.8e-17`; `vw_err <= 7.1e-15`.
  - Cessation bias drops $7.3\times$: $\sigma_{H\leftarrow C}/\sigma_C = -0.0271, -0.0215, -0.0052, -0.0037$ (approaching static jammed equilibrium as $k_n\to\infty$).
  - `M_max/k_n` tracks `sr_t/k_n`: `0.00418/0.00490`, `0.00300/0.00356`, `0.00283/0.00322`, `0.00194/0.00215`.

### 6.2 Finite-size, amplitude, friction, stiffness-ratio, and multi-seed sweeps (`conv_part2.json`)
All points evaluated at $\omega t = 0.33\pi$ (3rd cycle, `n_steps=80`, `k_n=1000`, `delta_r=1e-2`, `s_grid=geomspace(1e-5, 0.25, 12)`). Note: key `n512_thm12` in `conv_part2.json` is empty (`[]`) — $N=512$ was omitted due to compute time, so finite-size scaling spans $N=64, 128, 256$.

| Sweep | Parameters | $z$ | $f_{\text{sl}}$ | Surv. | $\sigma_{H\leftarrow C}/\sigma_C$ | $\Delta G$ err | $M/\sigma_{\text{res},t}$ | `sr_sld` | `r90` | `sym` | `rw` | `el` (`hat/true`) | `vw_err` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| FSS | $\phi=0.80, N=64$ | 2.62 | 0.20 | 0.67 | -0.0964 | 0.054 | 0.952 | 0.086 | 0.144 | 0.163 | 0.100 | 0.572/0.648 | `0.0e+00` |
| FSS | $\phi=0.80, N=128$ | 2.06 | 0.21 | 0.34 | -0.1695 | 0.024 | 0.146 | 0.050 | 0.060 | 0.051 | 0.024 | 0.300/0.300 | `5.6e-17` |
| FSS | $\phi=0.80, N=256$ | 2.34 | 0.20 | 0.38 | -0.1372 | 0.009 | 0.284 | 0.047 | 0.074 | 0.067 | 0.029 | 0.450/0.471 | `1.1e-16` |
| FSS | $\phi=0.86, N=64$ | 3.50 | 0.18 | 0.95 | -0.0506 | 0.000 | 1.010 | 1.705 | 1.891 | 2.076 | 1.533 | 3.147/3.518 | `0.0e+00` |
| FSS | $\phi=0.86, N=128$ | 3.86 | 0.15 | 0.95 | -0.0017 | 0.004 | 0.852 | 1.250 | 2.106 | 2.332 | 1.504 | 7.030/8.113 | `0.0e+00` |
| FSS | $\phi=0.86, N=256$ | 3.60 | 0.16 | 0.93 | +0.0140 | 0.011 | 0.918 | 0.836 | 1.254 | 1.580 | 0.798 | 5.117/5.860 | `0.0e+00` |
| Amp | $\phi=0.80, \gamma_0=0.01$ | 3.11 | 0.08 | 0.95 | -0.0281 | 0.006 | 0.867 | 0.094 | 0.097 | 0.254 | 0.055 | 0.189/0.350 | `0.0e+00` |
| Amp | $\phi=0.80, \gamma_0=0.05$ | 2.06 | 0.21 | 0.34 | -0.1695 | 0.024 | 0.146 | 0.050 | 0.060 | 0.051 | 0.024 | 0.300/0.300 | `5.6e-17` |
| Amp | $\phi=0.80, \gamma_0=0.20$ | 2.75 | 0.18 | 0.42 | -0.1318 | 0.068 | 0.747 | 0.184 | 0.241 | 0.338 | 0.177 | 1.983/2.136 | `0.0e+00` |
| Amp | $\phi=0.80, \gamma_0=0.50$ | 2.70 | 0.20 | 0.44 | -0.2360 | 0.000 | 0.831 | 0.362 | 0.446 | 0.400 | 0.238 | 1.765/1.804 | `0.0e+00` |
| $\mu$ | $\phi=0.80, \mu=0.2$ | 2.03 | 0.38 | 0.32 | -0.2388 | 0.004 | 0.237 | 0.053 | 0.059 | 0.035 | 0.031 | 0.217/0.199 | `1.1e-16` |
| $\mu$ | $\phi=0.80, \mu=1.0$ | 2.69 | 0.03 | 0.68 | -0.0489 | 0.024 | 0.533 | 0.014 | 0.014 | 0.162 | 0.075 | 1.217/1.364 | `4.4e-16` |
| $\mu$ | $\phi=0.86, \mu=0.2$ | 3.95 | 0.37 | 0.93 | -0.0648 | 0.001 | 0.904 | 1.982 | 2.221 | 1.358 | 1.075 | 5.773/5.150 | `0.0e+00` |
| $\mu$ | $\phi=0.86, \mu=1.0$ | 3.91 | 0.04 | 0.96 | +0.0509 | 0.033 | 0.633 | 0.332 | 0.447 | 0.928 | 0.446 | 9.053/9.649 | `1.8e-15` |
| $k_t/k_n$ | $\phi=0.80, 1.0$ | 2.16 | 0.17 | 0.37 | -0.1970 | 0.003 | 0.198 | 0.020 | 0.040 | 0.046 | 0.023 | 0.224/0.249 | `1.1e-16` |
| $k_t/k_n$ | $\phi=0.86, 1.0$ | 3.75 | 0.25 | 0.92 | -0.0273 | 0.000 | 0.943 | 2.057 | 2.786 | 2.603 | 1.676 | 7.102/7.647 | `0.0e+00` |
| Seed | $\phi=0.80$, s43 | 2.98 | 0.16 | 0.70 | -0.0632 | 0.028 | 0.756 | 0.089 | 0.115 | 0.205 | 0.100 | 1.121/1.237 | `2.2e-16` |
| Seed | $\phi=0.80$, s44 | 2.30 | 0.16 | 0.50 | -0.1647 | 0.000 | 0.736 | 0.065 | 0.084 | 0.073 | 0.034 | 0.362/0.371 | `5.6e-17` |
| Seed | $\phi=0.86$, s43 | 3.91 | 0.13 | 0.95 | +0.0085 | 0.008 | 0.843 | 1.109 | 1.436 | 2.088 | 1.256 | 9.253/10.232 | `1.8e-15` |
| Seed | $\phi=0.86$, s44 | 3.91 | 0.15 | 0.90 | -0.0864 | 0.001 | 0.959 | 1.101 | 1.471 | 1.935 | 1.336 | 3.984/4.818 | `8.9e-16` |

*(Baseline $\mu=0.5, k_t/k_n=2/7, \text{seed}=42$ rows for $\phi=0.80$ and $\phi=0.86$ are shown under FSS $N=128$; exact full records are in `conv_part2.json`.)*
- **3-seed disorder summary (seeds 42, 43, 44; $N=128$):**
  - $\phi=0.80$: `dG_rel = 0.017 ± 0.012`, `M/t = 0.546 ± 0.283`, `el_err_sym = 0.039`, `sl_hat/sld = 1.48`, `sl_rw/sld = 0.71`.
  - $\phi=0.86$: `dG_rel = 0.004 ± 0.003`, `M/t = 0.885 ± 0.052`, `el_err_sym = 0.134`, `sl_hat/sld = 1.84`, `sl_rw/sld = 1.18`.
- **Key takeaways:** Exact virtual-work identity (`vw_err <= 1.8e-15`) and Theorem 2 (`dG_rel <= 0.068`, typically `<0.02`) hold across every tested $N=64\text{–}256$, $\gamma_0=0.01\text{–}0.50$, $\mu=0.2\text{–}1.0$, $k_t/k_n\in\{2/7,1.0\}$, and seed. Note the expected non-uniqueness in sparse/high-$\mu$ snapshots (e.g., $\phi=0.80, \mu=1.0$: `sr_sld=0.014` vs `sym=0.162, rw=0.075`) and near-jamming finite-$s$ rearrangement sensitivity (`M/t = 0.146–0.284` for $\phi=0.80, \gamma_0=0.05, N=128\text{–}256$).

---

## 7. Honest Limitations, `weakest_step`, and `still_open`

1. **Non-uniqueness of strict $r_c=1$ sliding stress under finite tolerance (`weakest_step`):** As proved by Theorem 3 and Table 2, near-yield sticking contacts ($r_c\in[0.90,1)$) overlap with $r_c=1$ on finite minor-loop grids; `yield_sym` overshoots strict $r_c=1$ in jammed states (`sl_e = 1.06–1.71`), while `r_weighted` reduces this error (`0.21–0.65`) at the cost of a mild bias favoring $|r|<1$. Strict $r_c=1$ sliding stress is therefore only bounded or regularized, not point-identified parameter-free.
2. **Virtual-work vs. raw Irving-Kirkwood components:** Boundary rate jumps cleanly yield $\sigma_H^{\text{pure}}$ and $\sigma_{\text{res}}=\sigma_C+\sigma_{H\leftarrow C}$, NOT raw $\sigma_C$ when $\sigma_{H\leftarrow C}\ne 0$. Even when $\sigma_{H\leftarrow C}=0$, $(\sigma_{\text{res},n},\sigma_{\text{res},t}^{\text{stick}},\sigma_{\text{res},t}^{\text{slide}})$ differ from raw IK components $(\sigma_{C,n},\sigma_{C,t}^{\text{stick}},\sigma_{C,t}^{\text{slide}})$.
3. **Finite-$s$ departures from uncoupled Masing idealization:** Opening/closing contacts, rearrangements, and varying $f_n$ during large-$s$ loops cause `fit = 0.080` (and LP infeasibility below $3\%$) in `p75_g20`, `M(S)` error `0.483` (and `ds_sub` sensitivity in `Dm_max`) in `p80_g05`, and non-zero `M(S)` error (`0.059–0.199`) in the other regimes.
4. **Experimental feasibility caveats (`still_open`):** Implementing fast minor loops $L_\pm(s)$ at $\eta_0\dot{\gamma}_p/k_n \gtrsim 10^{-2}$ without instrument inertia, compliance, edge fracture, or slip — and using reproducible LAOS cycles instead of cloned simulation states — has not been tested experimentally.
5. **Unmodeled physics (`still_open`):** Inertial effects ($\text{St}>0$), Brownian stress, adhesive/attractive forces, rolling/twisting friction, non-spherical particles, finite-rate $L_\pm(s)$ relaxation, and full 12-phase 3D cycle NNLS reconstructions (3D was verified on two snapshots for Theorems 1–2 and one $L_\pm(s)$ curve).

---

## 8. Reproduction & File Inventory

All files in `submission/PC-007917/` are self-contained (zero `.tmp/` dependencies):
- `reproduce_verify.py` — standalone verification script (synthetic State A/B + 100-slider checks, fresh 2D/3D Theorem 1–2 checks, full 6-cycle RJTML-NNLS + `M(S)` + cessation-bias + LP check, JSON inventory check).
- `rjtml_protocol.py` — boundary-only RJTML-NNLS, LP bounds, twin minor-loop executor, and synthetic tests.
- `sim2d_fast.py` — vectorized 2D Lees-Edwards overdamped frictional soft-disk simulator (Hookean & Hertzian, implicit Coulomb coupling).
- `sim3d_check.py` — standalone 3D Lees-Edwards frictional sphere simulator (6 DOFs/particle).
- `loops_{p75_g20,p80_g05,p80_mu02,p86_om1,p86_om01,p84_hertz}.npz` — saved 12-phase twin-loop datasets (`s_grid, Dps, Dms, dG0s, sgns, truths, phs, survs`).
- `check_3d.json`, `conv_part1.json`, `conv_part2.json` — saved 3D and convergence/sensitivity sweep data.
- `triage_notes.md` — exact search queries and opened vs. inaccessible literature log.

**Exact reproduce command (1 CPU core, `<2 GB RAM`, ~33 s measured):**
```bash
cd submission/PC-007917 && OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 reproduce_verify.py
```
