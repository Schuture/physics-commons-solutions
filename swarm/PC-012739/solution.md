# Coupled ion and carrier transport across protective photoelectrode coatings (PC-012739)

**Partial result.** In this model of an illuminated Si/a-TiO₂/NiFe photoanode, OH⁻ entering the film removes conducting defects. The resistance of the passivated region rises, redistributing the voltage that drives further ion entry. Thinning can restore some current while reducing protection. We calculate the interfacial photovoltage, useful current and chemical loss rates together in one dimension for an intact (pinhole-free) coating. Separate axisymmetric pore calculations evaluate electrolyte access resistance and local OH⁻ supply for localized corrosion.

Two modeling limitations materially affect the result. First, the front coefficient used for the operating map requires an assumed ion mobility proportional to the unoccupied site fraction, $b(c)=b_0(1-c/c_{\max})$. Second, the 1000 h operating map in §5.3 classifies **uniform intact-film** failure modes only (initial ohmic limitation, self-passivation, uniform dissolution and survival within the horizon). We do **not** include a pinhole-shunt $V_{\rm oc}$ boundary for the buried $n$–$p^+$ junction: a pore through the oxide alone reaches the $p^+$ emitter and sits in parallel with the oxide/catalyst rather than the buried junction (§§2.4, 5.4), so it does not lower $V_{\rm oc}$ as an emitter-bypassing ohmic shunt would. Localized pitting, undercutting and delamination at coating pores remain outside the 1D map. Kinetics, defect transport and lifetimes need independent calibration for this device.

## 1. Connection to the open problem

We consider the oxygen evolution reaction (OER) on n-Si with an atomic-layer-deposited (ALD) amorphous TiO₂ coating and a NiFe catalyst in 1.0 M KOH at 298.15 K. We represent AM1.5G illumination by $J_L=350$ A m$^{-2}$ (35 mA cm$^{-2}$). The main example uses a buried $n$–$p^+$ Si junction at 1.53 V vs the reversible hydrogen electrode (RHE). We also examine a metal–oxide–semiconductor (MOS) junction and other biases.

The earlier platform record motivates distinct parts of the model.

- [Dong et al. (2023)](https://www.nature.com/articles/s41467-023-37154-z) connect residual Cl and stoichiometry of ALD TiO₂ with Si photoanode durability. Their treated device operated for about 600 h. We use the direction of that effect, with an assumed acceleration coefficient.
- [Zhou et al. (2026)](https://www.nature.com/articles/s41467-026-68665-0) studied repeated oxide/metal layers on a Si photocathode for nitrate reduction. Section 5.5 examines a limiting resistance model. We do not transfer a photocathode lifetime to the photoanode.
- The [2021 coating review](https://doi.org/10.3389/fenrg.2021.799776) and the [operando review, §6.4](https://doi.org/10.1007/s44308-026-00041-2) motivate considering ion entry, carrier transport and degradation in the same operating state.

For electronic transport, [Mills, Lin and Boettcher (2014)](https://doi.org/10.1103/PhysRevLett.112.148304) and [Lin, Bachman and Boettcher (2015)](https://doi.org/10.1021/acs.jpclett.5b00904) motivate the catalyst screening limits. The Si/oxide examples draw on [Hu et al. (2014)](https://doi.org/10.1126/science.1251428), [Scheuermann et al. (2016)](https://doi.org/10.1038/nmat4451) and [Moehl et al. (2017)](https://doi.org/10.1021/acsami.7b12564). [Nunez et al. (2019)](https://doi.org/10.1021/acs.jpcc.9b04434) support defect-mediated hopping. We use their solid-state defect-density and AC conductivity scales as representative electronic inputs. Their transfer to a working alkaline device is an assumption.

[Ros et al. (2019)](https://doi.org/10.1021/acsami.9b05724) motivate testing passivation of conducting paths. [Kriegel et al. (2020)](https://doi.org/10.1039/D0TA04878J), [Buabthong et al. (2020)](https://doi.org/10.1039/D0EE02032J) and [Palmolahti et al. (2024)](https://doi.org/10.1016/j.surfcoat.2024.131546) motivate separating dissolution, pinholes and microstructure. These comparisons span substrates, phases and processing conditions. We have no joint measurement of all the inputs for one film series. We ask what follows **given** these inputs, including how a change in conductivity or ion transport would affect operation.

## 2. Model and assumptions

### 2.1 Coordinates and timescales

Use SI units internally. The Si back contact is at $x=0$, its surface at $x=L_{\rm Si}$ and the catalyst side of the oxide at $x=L_{\rm Si}+L(t)$. The oxide coordinate is $\xi=(x-L_{\rm Si})/L(t)$. Write $V_T=k_BT/e$ and $V_{\rm app}=E_{\rm RHE}-1.23$ V, positive in the anodic direction.

We solve a succession of steady electronic problems as the film evolves. As a scale check, at $L=50$ nm, $\sigma_{e,0}=3\times10^{-4}$ S/m and $N_{d,0}=10^{25}$ m$^{-3}$, $L^2 eN_{d,0}/(\sigma_{e,0}V_T)=5.20\times10^{-4}$ s and $\epsilon_0\epsilon_{\rm ox}/\sigma_{e,0}=8.85\times10^{-7}$ s. The ion estimate $L^2/(40D_{\rm ion})$ is 0.625 s at $10^{-16}$ m$^2$/s and $6.25\times10^4$ s at $10^{-21}$ m$^2$/s. This supports time separation for those initial conditions. It should be checked again for less conductive films or faster ions.

### 2.2 Carriers, resistance and interfacial photovoltage

[model1d_electronic.py](model1d_electronic.py) implements steady Si Poisson and electron/hole drift–diffusion with Scharfetter–Gummel fluxes, Beer–Lambert generation normalized to $e\int G\,dx=J_L$, and midgap Shockley–Read–Hall recombination. The back contact fixes the majority density and blocks hole flux. At the surface $J_n=-e S_n(n-n_{\rm eq})$ and $J_p=e S_p(p-p_{\rm eq})$. For MOS sweeps the cheaper alternative uses an ideal thermionic diode and a depletion-width approximation. Section 4 compares the two at selected points. For the **buried** junction we use an illuminated diode directly,

$$
J=J_L-J_{0,b}\big[\exp(V_d/(n_{\rm id}V_T))-1\big].
$$

The model identifies useful current with the catalyst current $J$. The catalyst overpotential $\eta$ obeys Butler–Volmer kinetics. The operating interfacial photovoltage and junction voltage are

$$
J=J_{0,\rm OER}\big[e^{\alpha_a\eta/V_T}-e^{-\alpha_c\eta/V_T}\big],\quad
V_{\rm ph}=\eta-V_{\rm app},\quad V_d=V_{\rm ph}+J R_{\rm ox}.
$$

Thus $V_{\rm ph}$ is a signed, loaded voltage and can be negative at an anodic bias. The open-circuit photovoltage is $V_{\rm oc}=-V_{\rm app}|_{J=0}$; for the intact buried diode it is $V_0=n_{\rm id}V_T\ln(1+J_L/J_{0,b})=0.58243$ V. The circuit assumes unit useful Faradaic yield and neglects feedback of a separate Si corrosion current on terminal current.

The oxide area resistance combines conduction via defects with a parallel Wentzel–Kramers–Brillouin (WKB) tunneling path,

$$
R_{\rm hop}=L\int_0^1\frac{d\xi}{\sigma_e(N_d)},\qquad
R_{\rm ox}=\left[R_{\rm hop}^{-1}+A_{\rm tun} e^{-\beta L}\right]^{-1}+R_{\rm int},\qquad
\beta=2\sqrt{2m_t^*\Phi_t}/\hbar .
$$

Here $\Phi_t$ is in joules in the formula. $R_{\rm int}=0$ unless an optional SiOₓ interlayer is present, in which case $R_{\rm int}=e^{\beta_{\rm int}d_{\rm int}}/A_{\rm tun}$. With $h_d=N_d/N_{d,0}$ the baseline is $\sigma_e=\sigma_p+(\sigma_{e,0}-\sigma_p)h_d$. A Miller–Abrahams variant replaces $h_d$ by $h_d\exp[-6(h_d^{-1/3}-1)]$ with value zero at $h_d=0$.

For a MOS junction the barrier in eV is represented numerically by
$\Phi_{B,0}+\chi\eta-\Delta\psi_{\rm ox,es}-\Delta\psi_{\rm int}-Q_{\rm tot}/C_H$,
where the drops here are electrostatic and $Q_{\rm tot}$ includes semiconductor and net oxide charge per area. A linear screening model on a catalyst of thickness $L_{\rm cat}$ gives

$$
\chi=1-\frac{C_v}{C_v+C_{\rm ion}}
       \left[1-\operatorname{sech}\left(L_{\rm cat}\sqrt{(C_v+C_{\rm ion})/\epsilon_{\rm cat}}\right)\right],
\qquad C_{\rm ion}=\epsilon_{\rm cat}/\lambda_{\rm ion}^2 .
$$

It follows by solving $-\epsilon_{\rm cat}\psi''+(C_v+C_{\rm ion})\psi=C_v\eta$
with $\psi'(0)=0$ and $\psi(L_{\rm cat})=0$, using absolute permittivity. The sweeps also prescribe $\chi$ between dense ($0$) and adaptive ($1$) limits. In buried mode the junction parameters stay fixed. An unscreened depletion estimate at $0.85-V_d$ supplies a background surface field $E_s$ to the oxide. Section 5.2 tests setting this field to zero in the ion equations.

### 2.3 Ion mobility, passivation and chemical loss

**Kinetic choice.** Let $u=c/c_{\max}$ for the single mobile ion, $z=-1$ for OH⁻, and $b(c)$ be the *per-ion* mobility multiplying the electrochemical force. A lattice-gas chemical potential, up to an additive constant, and its associated particle flux are

$$
\mu=k_BT\ln\frac{u}{1-u}+ze\psi,\qquad j=-b(c)c\,\partial_x\mu.
$$

The partition law fixes the equilibrium activity. It leaves the mobility to be specified. Write $D=b_0 k_BT$ for a dilute diffusivity. With constant $b=b_0$, the one-species reduction of [Kilic, Bazant and Ajdari (2007), Eqs. (11)–(14)](https://math.mit.edu/~bazant/papers/pdf/Kilic_2007_Phys_Rev_E_DD4.pdf#page=4) gives

$$
j_{\rm const}=-D\left[\frac{\partial_x c}{1-u}+\frac{z}{V_T}c\,\partial_x\psi\right].
$$

**We assume $b(c)=b_0(1-c/c_{\max})$ for the front law and the single-ion simulation.** A possible rationale is a hop that requires a vacant receiving site, with mean availability $1-u$. This is a modeling choice without independent calibration for OH⁻ in amorphous TiO₂. Multiplying the chemical-potential gradient by this mobility cancels the factor $1/(1-u)$ in diffusion and reduces drift,

$$
j_{\rm vac}=-D\left[\partial_x c+\frac{z}{V_T}c(1-u)\,\partial_x\psi\right].
$$

This distinction controls §3. The two expressions share an equilibrium chemical potential but give different fluxes under a field. The concentration-independent mobility in the cited paper does not imply the vacancy factor.

**Transient equations.** [model1d_transient.py](model1d_transient.py) uses an arbitrary Lagrangian–Eulerian (ALE) formulation on the moving mesh. In coordinate $\xi$ the ion balance and the recession law are

$$
\left.\partial_t(Lc_s)\right|_\xi+
\partial_\xi\left(j_s-\xi\dot L c_s\right)=L R_s,\qquad
-\dot L=v_0\exp\left[\beta_{\rm Cl} f_{\rm Cl}+
\alpha_{\rm diss}\frac{\max(\Delta\psi_H,0)}{V_T}\right].
$$

The film starts ion-free with uniform active defect density. In the irreversible example one OH⁻ neutralizes one active defect, $D^++{\rm OH}^-\to P^0$, so $R_-=-k_{\rm pass}c_-N_d$. The defect update is

$$
\left.\partial_t N_d\right|_\xi=-k_{\rm pass}c_-N_d+k_{\rm act}(N_{d,0}-N_d).
$$

The code updates defects at fixed fractional depth on the shrinking mesh. This is a simplified thinning model. It does not track a stationary solid lattice being removed slice by slice. The stripping term in the reduced map (§5.3) is an additional approximation. The optional reactivation example in the single-ion model uses an external source of active defects without returning OH⁻.

At $\xi=1$ the imposed one-species partition relation is
$c_s/(c_{\max}-c_s)=[c_{\rm eq}/(c_{\max}-c_{\rm eq})]\exp(-z_s\Delta\psi_H/V_T)$.
For buried Si the field drop in this relation is $\Delta\psi_H=(1-\chi)\eta+Q_{\rm sc}/C_H$. For MOS the charge is $Q_{\rm tot}$. At $\xi=0$ a first-order sink gives

$$
j_-(0)=-k_{\rm Si}c_-(0)\exp\!\left[\alpha_{\rm Si}\frac{\max(\Delta\psi_H,0)}{V_T}\right],
\qquad
r_{\rm corr,Si}=\frac{V_{m,\rm Si}}{4N_A}|j_-(0)|.
$$

Here $j_-$ is a particle flux and the conversion assumes four OH⁻ per oxidized Si. Oxide recession $v_{\rm diss}$, Si recession $r_{\rm corr,Si}$ and the first sampled breakthrough time $t_{\rm bt}$ with $c_-(0)\ge10^{24}$ m$^{-3}$ are separate quantities. The last is only a concentration marker.

**Two field models.** In the mixed ionic–electronic conductor (MIEC) approximation, electronic carriers compensate charge locally. Only OH⁻ moves. Its potential relative to the outer edge is
$\psi_{\rm bg}+JL\int_\xi^1 d\xi'/\sigma_e(\xi')$, with
$\psi_{\rm bg}=L(1-\xi)(\epsilon_{\rm Si}E_s+Q_f)/\epsilon_{\rm ox}$ using absolute permittivities. The ohmic field approximation is most natural when hopping dominates. A backward-Euler finite-volume step uses Scharfetter–Gummel drift fluxes, upwind mesh motion and damped Picard iteration.

The alternative branch, labeled `mpnp`, is an approximate modified Poisson–Nernst–Planck model. It solves Poisson's equation
$-\partial_x(\epsilon_{\rm ox}\partial_x\psi_{\rm es})=e(c_+-c_-)$
with an imposed field at the Si side and zero relative potential at the outer edge. It couples ion concentrations and $\psi_{\rm es}$ by Newton iteration at a lagged ohmic potential. $D_+=\gamma_+ D_-$ and the Si side blocks K⁺. The drift multiplier is approximated by $1-(c_++c_-)/c_{\max}$ with a numerical floor of $10^{-6}$. With both species present, the code keeps diagonal Fickian diffusion, omits shared-site cross gradients and uses separate edge partitions. These approximations preclude identification with a full two-species lattice-gas derivation. The constant-mobility comparison in §3 is analytic. Disabling steric terms in the code also changes partitioning and would describe a different model.

### 2.4 Pore geometry, electrolyte access and buried-junction circuit topology

[model2d_pinhole.py](model2d_pinhole.py) solves $\nabla\cdot(\kappa\nabla\phi)=0$ by finite volumes in an axisymmetric electrolyte reservoir above a cylindrical pore of radius $a$ and depth $L$ piercing an insulating coating. The pore base disk and far top are equipotentials, and the cell wall is insulating. The geometric tests prescribe the cell radius and reservoir height to verify the pore-plus-access series estimate $R_{\rm pin}=[L/(\pi a^2)+1/(4a)]/\kappa_{\rm el}$ (§§4.3, 5.4) and the corresponding steady aqueous OH⁻ diffusion resistance $R_{\rm geom}=L/(\pi a^2)+1/(4a)$ for localized Si corrosion at the exposed pore base.

**Why an oxide-only pore does not shunt $V_{\rm oc}$ on a buried $n$–$p^+$ junction.** In the buried $n$–$p^+$-Si / a-TiO₂ / NiFe stack, the $n$–$p^+$ homojunction connects the $n$-Si base (node $B$) to the $p^+$ Si emitter (node $E$), typically hundreds of nanometers thick. A pore through the oxide alone terminates on the $p^+$ emitter ($E$), not on the $n$-Si base ($B$). Both the intact oxide+catalyst branch (area fraction $1-f$, $R_{\rm ox}$ in series with $\eta_{\rm OER}$) and the oxide-only pore branch (density $\rho_{\rm pin}$, $p^+$-Si/electrolyte interfacial impedance $Z_{p^+\text{-Si/el}}$ in series with $R_{\rm pin}$) therefore connect $E$ to the bulk electrolyte (node $S$) **in parallel with each other and in series with the buried junction**. By Kirchhoff's current law at node $B$, the junction current equals the external terminal current $J=I_{\rm junc}$. At open circuit ($J=0$), $I_{\rm junc}=0$ identically, so $V_d=V_0$ regardless of $\rho_{\rm pin}$ or $R_{\rm pin}$ (absent a separate galvanic corrosion mixed-potential loop between bare $p^+$-Si and NiFe, $V_{\rm oc}=V_0$; see [CHECKS.md](CHECKS.md)). A parallel-to-junction ohmic shunt $J=(1-f)i-\rho_{\rm pin}V_{\rm ph}/R_{\rm pin}$ would instead require a path penetrating through the entire $p^+$ emitter to the $n$-Si base while neglecting $n$-Si/electrolyte interfacial kinetics (band bending, anodic $\mathrm{SiO}_x$ passivation and electrochemical overpotential). Because neither assumption is supported for an as-deposited ALD oxide pore of depth $L_0$, we withdraw the earlier buried-junction pinhole shunt circuit and shunt boundary from the operating map (§5.3) and from §5.4. On a buried $n$–$p^+$ stack, the primary role of oxide-only pores in 1.0 M KOH is exposing the $p^+$-Si surface to local aqueous electrolyte ingress, chemical/electrochemical pitting and coating undercutting.

### 2.5 Control quantities

The electronic cost of thickness scales as $J_L L/(\sigma_{e,0}V_T)$ for hopping and $\beta L$ for tunneling. In the MOS branch dielectric division also depends on $\epsilon_{\rm Si}L/(\epsilon_{\rm ox}W_d)$, with depletion width $W_d$. Ion drift depends on $\mathrm{Pe}=\Delta\psi_{\rm ox}/V_T$ and the trap-to-site ratio $\nu=N_{d,0}/c_{\max}$. In the intact-film operating map, the ratio $\sigma_p/\sigma_{e,0}$ sets the minimum thickness $L_{\rm pass,min}=(\sigma_p/\sigma_{e,0})L_{\rm ohm}$ above which full passivation can reduce current below $J_L/2$. At an exposed pore base, local aqueous OH⁻ depletion scales with $J_{\rm corr}(L+\pi a/4)/(F_{\rm Far}D_{\rm OH,aq}c_b)$.

### 2.6 Parameter choices

[params.py](params.py) gives defaults. [regime_model.py](regime_model.py) sets the operating scenario explicitly. Variants are identified with their results.

| Input | Value or role |
|---|---|
| $V_T$, $J_L$, $J_{0,b}$, $n_{\rm id}$ | 25.693 mV, 350 A/m², $5\times10^{-8}$ A/m², 1 |
| Si parameters | $N_D=10^{22}$ m$^{-3}$, $\epsilon_r=11.7$, $E_g=1.12$ eV, $\tau_n=\tau_p=10$ μs, $S_n=S_p=100$ m/s, $\Phi_{B,0}=0.85$ eV |
| $N_{d,0}$, $\sigma_{e,0}$ | $10^{25}$ m$^{-3}$, $3\times10^{-4}$ S/m, representative scales from [Nunez et al., Fig. 3 and transport analysis](https://research-information.bris.ac.uk/ws/files/199597062/ManuscriptRevised.pdf) |
| Oxide electrical choices | $\epsilon_r=30$, $\sigma_p/\sigma_{e,0}=0.01$, $\Phi_t=1.5$ eV, $m_t^*=0.4m_0$, $A_{\rm tun}=1.2\times10^6$ S/m² |
| OER and solution | $J_{0,\rm OER}=5.56\times10^{-5}$ A/m², $\alpha_a=1.48$, $\alpha_c=0.50$, $C_H=0.20$ F/m², $\kappa_{\rm el}=21$ S/m, $D_{\rm OH,aq}=5.3\times10^{-9}$ m²/s |
| Ion and defect assumptions | $c_{\max}=10^{26}$ m$^{-3}$, $c_{\rm eq}=10^{25}$ m$^{-3}$, $k_{\rm pass}=10^{-26}$ m³/s for the main run, $k_{\rm act}=0$, variable $D_{\rm ion}$ |
| Corrosion assumptions | $v_0=0.05$ nm/h, $f_{\rm Cl}=\alpha_{\rm diss}=0$, $k_{\rm Si}=10^{-13}$ m/s, $\alpha_{\rm Si}=0.5$, $V_{m,\rm Si}=1.206\times10^{-5}$ m³/mol |
| Pore geometry inputs (§§5.4–5.5) | $a=50$ nm for 2D resistance crowding; $a=5$–$500$ nm for local OH⁻ depletion; $\rho_0=10^4$ cm$^{-2}$, $a=50$ nm for multilayer overlap (§5.5) |

## 3. Conditional passivation front law

### 3.1 Assumptions and balance

Consider the voltage-limited stage of the single-ion MIEC model, prior to breakthrough. We idealize the wet region as a uniformly resistive skin of thickness $\ell_p$ carrying almost all of an approximately fixed positive potential drop $\Delta\psi_{\rm ox}$. Let $y=L_{\rm Si}+L-x$ increase inward from the electrolyte. Assume a saturated OH⁻ reservoir, a dry unpassivated region ahead, one ion consumed per defect, negligible dissolution and reactivation, and fast irreversible passivation. The reaction zone must remain thin on the scale of $\ell_p$. In particular, compare the ion reaction time $1/(k_{\rm pass}N_{d,0})$ to the shorter **drift** transit time $\ell_p^2/(D_{\rm ion}\mathrm{Pe})$, requiring the former to be much smaller. Such an ordering may fail at startup. Use the drift-only interior approximation $\mathrm{Pe}=\Delta\psi_{\rm ox}/V_T\gg1$ and put

$$
K_{\rm drift}=D_{\rm ion}\mathrm{Pe},\qquad
\nu=N_{d,0}/c_{\max},\qquad
F(u)=u\,b(c)/b_0 .
$$

Then for $0<y<\ell_p$ the interior and front balances are

$$
\partial_t u+\frac{K_{\rm drift}}{\ell_p}\partial_y F(u)=0,
\qquad
(u_f+\nu)\dot\ell_p=\frac{K_{\rm drift}}{\ell_p}F(u_f),\qquad
u_f=u(\ell_p^-,t).
$$

The front consumes $\nu$ in addition to filling the newly wetted volume with $u_f$, both in units of $c_{\max}$. For constant $\lambda=K/K_{\rm drift}$, $\ell_p\dot\ell_p=K$, hence $\ell_p^2=2Kt$ for the similarity solution starting at zero. A later crossover at $(t_c,\ell_c)$ gives $\ell_p^2-\ell_c^2=2K(t-t_c)$ in the same approximation.

### 3.2 Two mobilities at the same saturated supply

**Vacancy-dependent mobility.** Assume $b/b_0=1-c/c_{\max}=1-u$. Then $F=u(1-u)$. The saturated reservoir supplies the maximum current $F(1/2)=1/4$ to an initially empty film in the drift model. In the rarefaction connecting the reservoir to lower occupancies, characteristics of speed proportional to $F'=1-2u<0$ point out of the film. The inward solution therefore starts at the sonic trace $u(0^+)=1/2$. The value 1 is the reservoir state. Imposing it directly as the interior trace would give zero drift flux. At finite Péclet number diffusion mediates the transition.

With $s=y/\ell_p$ and $u=U(s)$ the expanding fan satisfies

$$
[1-2U-\lambda s]U'=0,\qquad
U(s)=\tfrac12(1-\lambda s),\quad 0<s<1 .
$$

Matching $u_f=(1-\lambda)/2$ to the front balance gives $\lambda^2-(2+4\nu)\lambda+1=0$. The root with nonnegative front occupancy is

$$
\boxed{\lambda_{\rm vac}=(\sqrt{1+\nu}-\sqrt{\nu})^2
      =1+2\nu-2\sqrt{\nu+\nu^2}
      =\frac{1}{(\sqrt{1+\nu}+\sqrt{\nu})^2}} .
$$

Total ion balance gives the same flux,
$\lambda_{\rm vac}(\nu+\int_0^1 U\,ds)=\lambda_{\rm vac}(\nu+1/2-\lambda_{\rm vac}/4)=1/4$.

**Constant mobility.** With $b=b_0$, $F=u$ and the drift-only inflow carries a uniform concentration $u_b$ behind the front. Therefore $(u_b+\nu)\lambda=u_b$. Taking $u_b\to1^-$ gives

$$
\boxed{\lambda_{\rm const}=\frac{1}{1+\nu}} .
$$

This is the saturated drift result for the mobility choice of [Kilic, Bazant and Ajdari](https://doi.org/10.1103/PhysRevE.75.021503). The reactive front balance here is an additional assumption for the coating. The comparison takes the drift approximation first. The constant-mobility diffusion term in §2.3 is singular at full occupancy, so this calculation alone does not justify discarding it uniformly at a saturated boundary in a finite-field problem.

**What the factor of four compares.** At fixed depth and fixed $K_{\rm drift}$ the required time scales as $1/\lambda$. Hence

$$
\frac{t_{\rm vac}}{t_{\rm const}}=
\frac{\lambda_{\rm const}}{\lambda_{\rm vac}}=
\left(1+\sqrt{\frac{\nu}{1+\nu}}\right)^2 .
$$

At the map's $\nu=0.1$, $\lambda_{\rm vac}=0.5367$, $\lambda_{\rm const}=0.9091$ and this time ratio is **1.694**. Only as $\nu\to\infty$ does it approach four, since $\lambda_{\rm vac}\sim1/(4\nu)$ and $\lambda_{\rm const}\sim1/\nu$. At fixed time the constant-mobility front then travels twice as far. Within either model, the time to a fixed depth grows about **tenfold per decade** of large $\nu$ (§6).

The ion balance in [CHECKS.md](CHECKS.md) also gives a construction of the moving front. A conservative finite-volume test of the two drift equations at 1600 cells gives maximum relative differences of 0.678% and 0.176% from $\lambda_{\rm vac}$ and $\lambda_{\rm const}$ over the six ratios below. This checks the limiting equations separately from the finite-field approximation.

### 3.3 Link to current and finite-field comparison

In the initial photocurrent-limited stage, the drift-only field in the passivated skin is approximately $J_L/\sigma_p$. Then $\dot\ell_p\simeq D_{\rm ion}\lambda J_L/(\sigma_p V_T)$. In the later voltage-limited stage, if the skin dominates the resistance and the available voltage varies slowly, $J\simeq\sigma_p\Delta V_{\rm av}/\ell_p$, giving an approximate $t^{-1/2}$ dependence. This exponent alone cannot distinguish the two mobilities.

For the two-stage **estimate** in Fig. 2a, the code adds $D_{\rm ion}\lambda/\ell_p$ to the early drift rate and uses $K=D_{\rm ion}\lambda(1+\Delta V_{\rm av}/V_T)$ in the later stage. This is a phenomenological interpolation. The resistance estimate is $R=L_0/\sigma_{e,0}+\ell_p(1/\sigma_p-1/\sigma_{e,0})$, with $J=\min(J_L,\Delta V_{\rm av}/R)$ and $\Delta V_{\rm av}=V_0+V_{\rm app}-\eta(0.1J_L)$ for this illustration. The map uses a different current target in §5.3.

We reran the six finite-field cases with $L_0=100$ nm, $V_{\rm app}=0.50$ V, $D_{\rm ion}=10^{-21}$ m²/s, $k_{\rm pass}=5\times10^{-26}$ m³/s, $N_{\rm ox}=121$, zero dissolution and zero Si sink. $N_{d,0}$ varies at fixed $c_{\max}$ and $\sigma_{e,0}$. The numerical model uses the same assumption $b/b_0=1-u$. For each run we use the stored time closest to mean passivated fraction 0.5, define $\ell_{\rm eff}=L\int_0^1{\bf 1}_{N_d<N_{d,0}/2}\,d\xi$, and compute

$$
\widehat\lambda=\frac{\ell_{\rm eff}^2}{2tD_{\rm ion}[\Delta\psi_{\rm ox}(t)/V_T]}.
$$

| $\nu$ | Sample (h) | Passivated fraction | $\widehat\lambda$ | $\lambda_{\rm vac}$ | Relative difference from $\lambda_{\rm vac}$ | $\lambda_{\rm const}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.05 | 13.36 | 0.499 | 0.6927 | 0.6417 | 7.93% | 0.9524 |
| 0.10 | 16.86 | 0.501 | 0.5674 | 0.5367 | 5.73% | 0.9091 |
| 0.25 | 20.00 | 0.446 | 0.3750 | 0.3820 | 1.82% | 0.8000 |
| 0.50 | 36.93 | 0.501 | 0.2591 | 0.2679 | 3.29% | 0.6667 |
| 1 | 60.21 | 0.500 | 0.1589 | 0.1716 | 7.37% | 0.5000 |
| 2 | 105.11 | 0.501 | 0.0910 | 0.1010 | 9.88% | 0.3333 |

For the [original samples](data/transient_mechanisms.json) in Fig. 6a the Péclet numbers are 36.81–36.89 and surface occupancies are about 0.9992. The $\nu=0.25$ run ends at 20 h, before the mean reaches one half. Extending it to 30 h at the same 0.25 h step cap gives a sample at 24.86 h with fraction 0.5001 and $\widehat\lambda=0.3849$, a 0.76% difference from the vacancy drift law.

**Resolution and sampling.** We repeated the six cases at 241 nodes, halving the initial step from 5 to 2.5 s and the respective step caps from 0.25, 0.25, 0.25, 0.50, 1 and 2 h. We kept the 1.04 growth factor, extended the $\nu=0.25$ run as above, and used the same nearest-sample rule. [The refined samples](data/front_checks.json) have $\mathrm{Pe}\simeq36.9$.

| $\nu$ | Refined time (h) | Passivated fraction | Refined $\widehat\lambda$ | Relative difference from $\lambda_{\rm vac}$ |
|---:|---:|---:|---:|---:|
| 0.05 | 13.68 | 0.5011 | 0.6936 | 8.08% |
| 0.10 | 16.93 | 0.4997 | 0.5512 | 2.71% |
| 0.25 | 24.93 | 0.4999 | 0.3743 | 2.00% |
| 0.50 | 36.71 | 0.4996 | 0.2542 | 5.13% |
| 1.00 | 59.61 | 0.4999 | 0.1566 | 8.75% |
| 2.00 | 105.56 | 0.5002 | 0.0899 | 11.01% |

The **1.8–9.9%** differences for the original samples become **2.0–11.0%** on refinement. Comparing the two grids at near-half passivation, including the extended 121-node case, changes $\widehat\lambda$ by at most 2.9% relative to the coarser estimate. The comparison with the drift law combines finite-field, transient, front-location and discretization effects. These sample differences give neither an error bound for the law nor experimental evidence selecting a mobility.

A separate fixed-thickness MIEC run at $V_{\rm app}=0.30$ V, $\nu=0.1$ and $k_{\rm pass}=10^{-26}$ m³/s gives a log–log current slope of $-0.5023$ over 2–40 h. At 25 h the simulation gives $J=3.53$ mA/cm² and $\ell_{\rm eff}=55.3$ nm. The vacancy and constant-mobility **interpolations** give $(3.85,50.2)$ and $(2.97,65.4)$ in the same units. The right panel of Fig. 6 compares the drift fan to a finite-field profile using the numerical front position. Deviations near the boundary and the reaction zone are visible.

![Figure 6. Conditional front coefficients for two mobility choices and the simulated concentration and active defect profiles.](figs/fig6_bikerman_stefan_theorem.png)

## 4. Numerical checks

The tables use [data/verification_convergence.json](data/verification_convergence.json). Mesh differences refer to the indicated numerical reference. They measure sensitivity for the test case, without bounding the physical uncertainty or error in an event time.

### 4.1 Si transport

In five dark tests over $V_d=-1.5$ to $+0.2$ V, the drift–diffusion (DD) and Mott–Schottky surface fields differ by 0.058–0.260%. The maximum deviation of edge currents from the computed total, scaled by $\max(\lvert J\rvert,J_L,1\,\mathrm{A/m^2})$, ranges from $3.71\times10^{-7}$ to $5.55\times10^{-6}$. In eight illuminated MOS tests at 1.23 V vs RHE over $L=1$–143 nm, the DD and reduced diode operating currents differ by 0.14–0.22% relative to DD.

The mesh test uses the illuminated surface field at $V_d=0$ and the coupled operating current at 1.23 V vs RHE with a 50 nm oxide.

| $N_{\mathrm{Si}}$ | $E_s$ (V m$^{-1}$) | $J_{\mathrm{op}}$ at 50 nm (mA cm$^{-2}$) | rel. err $E_s$ vs 640 | rel. err $J_{\mathrm{op}}$ vs 640 |
|---:|---:|---:|---:|---:|
| 80 | $4.3889\times 10^6$ | $34.3392$ | $5.58\times 10^{-4}$ | $1.49\times 10^{-5}$ |
| **160** | $4.3868\times 10^6$ | $34.3396$ | $9.47\times 10^{-5}$ | $1.99\times 10^{-6}$ |
| 320 | $4.3864\times 10^6$ | $34.3397$ | $7.88\times 10^{-6}$ | $5.40\times 10^{-8}$ |
| 640 | $4.3864\times 10^6$ | $34.3397$ | 0 | 0 |

Changing the Si domain length from 5 to 10, 20 and 40 μm at 200 nodes gives surface fields of 4.3868, 4.3866, 4.3862 and 4.3853 MV/m. The field changes by about 0.03%. The corresponding short-circuit current changes from 34.98 to 34.24 mA/cm².

### 4.2 Moving film and ion balance

With ion transport and reaction turned off, the prescribed recession of 0.2 nm/h from 100 nm gives 60 nm at 200 h. The maximum thickness error normalized by $L_0$ is $2.78\times10^{-15}$. In the fixed 100 nm film with no Si sink, the largest OH⁻ and defect balance residuals over 60 h are $4.93\times10^{-4}$ of $L_0c_{\max}$ and $3.40\times10^{-16}$ of $L_0N_{d,0}$, respectively.

For the dissolving film of §5.2, the left columns vary oxide nodes with 20 s initial step, growth factor 1.03 and 1.5 h cap. The right columns vary the cap at 121 nodes, with initial step 20 s and growth factor 1.04. Values are interpolated at 25 h.

| $N_{\mathrm{ox}}$ | $J(25\text{ h})$ (mA cm$^{-2}$) | $\mathrm{pass}(25\text{ h})$ | rel. err $J$ vs 481 | $\Delta t_{\max}$ (h, $N_{\mathrm{ox}}=121$) | $J(25\text{ h})$ | rel. err vs 0.5 h |
|---:|---:|---:|---:|---:|---:|---:|
| 31 | $3.5462$ | $0.5656$ | $1.01\times 10^{-2}$ | 10.0 | $3.5778$ | $1.24\times 10^{-3}$ |
| 61 | $3.5757$ | $0.5585$ | $1.91\times 10^{-3}$ | 5.0 | $3.5778$ | $1.24\times 10^{-3}$ |
| **121** | $3.5769$ | $0.5546$ | $1.55\times 10^{-3}$ | **2.5** | $3.5778$ | $1.24\times 10^{-3}$ |
| 241 | $3.5811$ | $0.5535$ | $3.92\times 10^{-4}$ | 1.0 | $3.5778$ | $1.24\times 10^{-3}$ |
| 481 | $3.5825$ | $0.5532$ | 0 | 0.5 | $3.5734$ | 0 |

The caps of 10, 5 and 2.5 h give the same 155 steps through 60 h. The 1 h cap begins to change the grid only after the time of interest. A further reduction to 0.25 h gives 313 steps and $J=3.57494$ mA/cm², a relative change of $4.32\times10^{-4}$ from the 0.5 h result ([extra run](data/regime_map_5regime.json)). At 25 h the current is less sensitive than the timing of a threshold crossing. Section 5.3 reports the effect of combined refinement on such an event.

### 4.3 Pore spreading resistance

For a flush disk ($L=0$, $a=50$ nm) the half-space reference $R_{\rm Holm}=1/(4\kappa_{\rm el}a)$ is 238,095 Ω. The finite calculation uses $R_{\rm cell}=H_{\rm el}=5$ μm and a mesh stretching parameter of 4 in both directions.

| $n_r = n_z$ | $R_{2D}$ ($\Omega$) | $(R_{2D} - R_{\mathrm{Holm}})/R_{\mathrm{Holm}}$ | flux cons. err |
|---:|---:|---:|---:|
| 24 | $248{,}023$ | $+4.17\times 10^{-2}$ | $9.47\times 10^{-14}$ |
| 48 | $240{,}774$ | $+1.13\times 10^{-2}$ | $1.70\times 10^{-12}$ |
| **72** | $239{,}262$ | $+4.90\times 10^{-3}$ | $2.74\times 10^{-12}$ |
| 96 | $238{,}718$ | $+2.62\times 10^{-3}$ | $6.81\times 10^{-12}$ |

With 60 cells in each direction and $R_{\rm cell}/a=H_{\rm el}/a=25,50,100,200$, the relative differences from the half-space result are −0.04%, +0.37%, +0.72% and +1.16%. Increasing the domain with a fixed number of cells also changes local resolution. The aspect-ratio runs in §5.4 use a different stretching parameter of 3.5.

## 5. Device responses and operating limits

### 5.1 Catalyst response and electronic transport (Fig. 1)

In the MOS calculation at $L=10$ nm and $J_{0,\rm OER}=10^{-7}$ A/m², changing $\chi$ from 0 to 0.5 to 1 shifts the potential required for 10 mA/cm² from 1.123 to 0.943 to 0.763 V vs RHE. The effective barriers at 1.20 V vs RHE are 0.839, 1.026 and 1.213 eV. Here $\chi=0$ describes a dense catalyst on MOS Si. The fixed buried junction is a separate device model.

For the buried junction at 1.23 V vs RHE, setting $\sigma_{e,0}=10^{-8}$ S/m gives 13.78 mA/cm² at 1 nm and 0.14 mA/cm² at 3 nm as tunneling decreases. With $3\times10^{-4}$ S/m the current is 34.98 and 34.87 mA/cm² at 100 and 143 nm. For comparison, limiting $J_L L/\sigma_{e,0}$ to 100 mV at 143 nm would require at least $5.005\times10^{-4}$ S/m. This design criterion differs from the half-current criterion in §5.3.

For the MOS device with $\chi=0$ and $\sigma_{e,0}=3\times10^{-4}$ S/m, dielectric voltage division reduces $V_{\rm oc}$ from 0.486 V at 1 nm to 0.408 V at 100 nm and 0.330 V at 200 nm. The ideal buried diode gives 0.582 V for all three thicknesses without pinholes. The difference illustrates why high electronic conductivity alone does not specify the photovoltage.

![Figure 1. Catalyst response, current versus thickness and the effect of junction type on open-circuit voltage.](figs/fig1_electronic_limits.png)

### 5.2 Joint evolution of photovoltage, current and degradation (Fig. 2)

Consider the buried junction at 1.53 V vs RHE with $L_0=100$ nm, $D_{\rm ion}=10^{-21}$ m²/s, $k_{\rm pass}=10^{-26}$ m³/s, $\sigma_p/\sigma_{e,0}=0.01$ and $v_{\rm diss}=0.05$ nm/h. The MIEC run uses 61 oxide nodes, a time-step cap of 8 h and no pinholes. The following are simultaneous samples in [data/transient_mechanisms.json](data/transient_mechanisms.json). The signed interfacial voltage follows §2.2.

| Time (h) | Film (nm) | $V_{\rm ph}$ (mV) | $J$ (mA/cm²) | $\Delta\psi_{\rm ox}$ (V) | Si recession rate (nm/h) | Cumulative Si loss (nm) |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 100.00 | −28.23 | 35.00 | 0.303 | 0 | 0 |
| 80.77 | 95.96 | −77.42 | 2.06 | 0.761 | $6.10\times10^{-5}$ | 0.00034 |
| 503.15 | 74.84 | −73.23 | 2.62 | 0.734 | $1.77\times10^{-4}$ | 0.0631 |
| 1200 | 40.00 | −62.68 | 4.81 | 0.684 | $3.11\times10^{-4}$ | 0.2241 |

As conducting paths are lost, the growing resistive region increases the potential drop across the oxide. Current reaches a minimum at 80.77 h when passivation is nearly complete. Subsequent thinning lowers the resistance. Current more than doubles from the minimum while the modeled Si recession rate increases. Si loss can start before $t_{\rm bt}$ because the chosen marker is a finite concentration.

**Space charge and interfaces.** At 500 h the MIEC result has mean passivated fraction 1.000 and current 2.615 mA/cm². The Poisson calculation with $\gamma_+=0$ and $\chi=0$ gives 0.755, 3.561 mA/cm² and $\Delta\psi_{\rm ox}=0.135$ V. With $\gamma_+=0.37$ and $\chi=1$ it gives 0.869, 3.020 mA/cm² and 0.222 V, with $\Delta\psi_H=1.42$ mV. The latter comparison changes both the partition condition and cation transport. Neither Poisson case reaches the breakthrough marker by 500 h. MIEC reaches it at 231.2 h.

The charged buried-junction branch now passes the same Helmholtz drop used in electrostatics to the ionic boundary. The zero-background-field test also applies $E_s=0$ to the Poisson boundary in the Newton solve, while retaining the electronic junction and partition law. In this test MIEC breakthrough moves to 431.2 h, with minimum current 2.065 mA/cm². The anion-only Poisson calculation at 500 h gives passivated fraction 0.729, current 3.567 mA/cm² and $\Delta\psi_{\rm ox}=0.0667$ V. The field assumption has a large effect on breakthrough even where the calculated current barely changes.

**Composition and reactivation.** In Fig. 2c we vary the assumed Cl fraction with $\beta_{\rm Cl}=80$, $v_0=0.10$ nm/h, $D_{\rm ion}=10^{-22}$ m²/s and $\sigma_p/\sigma_{e,0}=0.05$. At 0, 1.5 and 3 at% Cl, the film reaches the 0.5 nm stop at 995.0, 299.7 and 90.3 h. The corresponding charge integrals are 98,150, 37,760 and 11,373 C/cm². These values follow the imposed acceleration and are not a fit to Dong et al. At fixed thickness and zero Si sink in Fig. 2d, a constant $k_{\rm act}=10^{-4}$ s$^{-1}$ gives a passivated fraction of 0.315 and current 6.62 mA/cm² at 200 h. With no reactivation the values are 1.000 and 1.98 mA/cm². Both simulations use a steady applied bias.

![Figure 2. Fixed-thickness front estimates, field-model comparisons, Cl sensitivity and reactivation.](figs/fig2_transient_mechanisms.png)

### 5.3 Intact-film operating map, boundary sensitivity and delivered charge (Fig. 3)

**Scope and withdrawal of the buried-junction shunt boundary.** We classify the **uniform intact-film (1D)** failure modes for the buried $n$–$p^+$-Si / a-TiO₂ / NiFe photoanode over a horizon of $t_*=1000$ h at $E_{\rm RHE}=1.53$ V, $v_{\rm diss}=0.05$ nm/h, $\sigma_{e,0}=3\times10^{-4}$ S/m and $\sigma_p/\sigma_{e,0}=0.01$. As shown in §2.4 and [CHECKS.md](CHECKS.md), a pore through the oxide alone reaches the $p^+$ emitter and sits in parallel with the oxide/catalyst rather than the buried $n$–$p^+$ junction, so it does not lower $V_{\rm oc}$ as modeled by the earlier ohmic shunt circuit. Because we have no basis to assume initial ALD oxide pores that penetrate the entire $p^+$ Si emitter and make ohmic contact to the $n$-Si base, we withdraw the pinhole-shunt regime and thickness boundary (previously 28.20 nm / 29.0 nm) from Fig. 3 and all associated claims. Consequently, all four panels of Fig. 3 describe uniform intact-film (1D) behavior. Localized pitting, lateral undercutting and delamination at coating pores remain open 2D/3D failure mechanisms outside this map.

**Intact-film failure criteria.** Take the half-current target $J_*=J_L/2=175$ A m$^{-2}$ and available voltage budget $\Delta V_{\rm av}=V_0+V_{\rm app}-\eta(J_*)=0.62269$ V, approximating the loaded junction voltage by $V_0=0.58243$ V in the resistance budget $R_*=\Delta V_{\rm av}/J_*=3.5582\times10^{-3}\ \Omega\,\mathrm{m}^2$. Using the initial thickness $L_0$, define the initial ohmic limit, the minimum thickness for half-current self-passivation and the fixed skin-depth target:

$$
L_{\rm ohm}=\frac{\sigma_{e,0}\Delta V_{\rm av}}{J_*}=1067.5\ {\rm nm},\qquad
L_{\rm pass,min}=\frac{\sigma_p\Delta V_{\rm av}}{J_*}=\frac{\sigma_p}{\sigma_{e,0}}L_{\rm ohm}=10.67\ {\rm nm},
$$

$$
\ell_{p,50}=\frac{\Delta V_{\rm av}/J_*-L_0/\sigma_{e,0}}
                 {1/\sigma_p-1/\sigma_{e,0}}.
$$

For $L_0<L_{\rm pass,min}=10.675$ nm, $\ell_{p,50}>L_0$: even complete passivation of the entire film to conductivity $\sigma_p=3\times10^{-6}$ S/m yields resistance below $R_*$, so self-passivation cannot trigger the $J_L/2$ criterion and uniform dissolution always governs in the intact 1D model.

The reduced map estimates simultaneous passivation and dissolution stripping with
$\dot\ell_p=K/\ell_p-v_{\rm diss}$,
$K=D_{\rm ion}\lambda_{\rm vac}(1+\Delta V_{\rm av}/V_T)$.
The $1+\mathrm{Pe}$ interpolation, constant voltage budget and fixed initial-thickness target simplify a changing film; in particular, right above $L_{\rm pass,min}$ a thinning film shrinks below $L_{\rm pass,min}$ at $t_{\rm thin}=(L_0-L_{\rm pass,min})/v_{\rm diss}$ before $t_{\rm diss}$. Tracking the moving target $\ell_{p,50}(t)$ up to $\min(t_*,t_{\rm thin})$ (`critical_D_moving_target` in [regime_model.py](regime_model.py), [CHECKS.md](CHECKS.md)) shifts $D_{\rm crit}$ by only $+4.6$–$4.9\%$ for $L_0\ge50$ nm ($9.52\times10^{-24}\to9.97\times10^{-24}$ m²/s at 150 nm), while raising it by $1.24\times$, $1.72\times$ and $3.90\times$ at 20, 15 and 12 nm (matching $N_{\rm ox}=241$ 1D MIEC PDE thresholds within $11$–$16\%$). For $0<\ell_{p,50}\le L_0$ and $0<x=v_{\rm diss}\ell_{p,50}/K<1$, integration from zero gives

$$
t_{p50}=\frac{\ell_{p,50}}{v_{\rm diss}}
\left[-1-\frac{\ln(1-x)}{x}\right] .
$$

At zero stripping, $t_{p50}=\ell_{p,50}^2/(2K)$. For $x\ge1$ the steady depth $K/v_{\rm diss}$ is no larger than the target and the ODE gives $t_{p50}=\infty$. This does not imply indefinite protection: the film still disappears at $t_{\rm diss}=L_0/v_{\rm diss}$, giving the uniform dissolution cutoff $L_{\rm diss}=v_{\rm diss}t_*=50.0$ nm. The critical diffusivity for $t_{p50}=\min(t_*,t_{\rm diss})$ at 150 nm rises from $8.81\times10^{-25}$ m²/s without stripping to $9.52\times10^{-24}$ m²/s with stripping (a factor of 10.8). At 20 nm and 50 nm the coupled values are $1.16\times10^{-23}$ and $1.06\times10^{-23}$ m²/s. These numbers depend on the assumed vacancy-dependent mobility $\lambda_{\rm vac}(\nu=0.1)=0.5367$.

[regime_model.py](regime_model.py) applies the following intact-film tests from top to bottom, stopping at the first match. The counts are for the baseline 180×160 logarithmic grid over $L_0\in[1,2500]$ nm and $D_{\rm ion}\in[10^{-26},10^{-18}]$ m²/s.

| Code | Assigned intact-film mode | Condition after prior tests | Grid count ($\lambda_{\rm vac}$) | Grid count ($\lambda_{\rm const}$) |
|---:|---|---|---:|---:|
| 1 | Initial ohmic limitation | $L_0\ge L_{\rm ohm}\simeq1067.5$ nm | 3,200 | 3,200 |
| 2 | Self-passivation | $L_0\ge L_{\rm pass,min}$ and $t_{p50}\le\min(t_*,t_{\rm diss})$ | 10,692 | 11,171 |
| 3 | Uniform dissolution | $t_{\rm diss}\le t_*$, thus $L_0\le50.0$ nm | 10,951 | 10,788 |
| 0 | Stable within the horizon | None of those criteria met | 3,957 | 3,641 |

Below $L_{\rm pass,min}=10.675$ nm, uniform dissolution classifies every point in the intact-film model. Between 10.675 and 50.0 nm, self-passivation precedes uniform dissolution above $D_{\rm crit}(L_0)$ and uniform dissolution dominates below it. Between 50.0 and 1067.5 nm, the reduced tests distinguish self-passivation from survival to 1000 h. “Stable” applies to these intact-film 1D tests only; there is no Si loss cutoff, ion breakthrough cutoff or 2D pinhole pitting model in this classifier.

**Boundary sensitivity (Fig. 3d).** Replacing vacancy-dependent mobility with constant mobility ($\lambda_{\rm const}(\nu=0.1)=0.9091$) shifts $D_{\rm crit}(L_0)$ downward by the exact factor $\lambda_{\rm const}/\lambda_{\rm vac}=1.694$ at every thickness $L_0\in[L_{\rm pass,min},L_{\rm ohm})$ (for example, from $9.52\times10^{-24}$ to $5.62\times10^{-24}$ m²/s at 150 nm; the large-$\nu$ ratio tends to 4). Increasing $\nu$ from 0.1 to 1 at fixed $\sigma_{e,0}$ raises $D_{\rm crit}$ by $\lambda_{\rm vac}(0.1)/\lambda_{\rm vac}(1)=3.128\times$, while quadrupling dissolution stripping from 0.05 to 0.20 nm/h raises $D_{\rm crit}(150\,{\rm nm})$ to $3.80\times10^{-23}$ m²/s (and expands $L_{\rm diss}$ to 200 nm). [CHECKS.md](CHECKS.md) and [data/review_checks.json](data/review_checks.json) verify these boundary inversions.

**Comparison to 1D simulations.** The seven white circles in Fig. 3a correspond to intact-film 1D MIEC runs with 241 nodes and maximum time step 5 h. The simulation stops at $L=0.5$ nm and defines $t_{\rm pass,50}$ as the first sampled time with $J\le J(0)/2$; those conventions differ slightly from the map's zero-thickness stop and target $J_L/2$.

| $L_0$ (nm) | $D_{\rm ion}$ (m²/s) | $J(0)\to J_{\min}\to J_{\rm end}$ (mA/cm²) | $L_{\rm end}$ (nm) | Outcome |
|---:|---:|---:|---:|---|
| 5 | $10^{-21}$ | 35.00 → 32.69 → 35.00 | 0.5 | Below $L_{\rm pass,min}$; film stop at 90.0 h without half-current drop |
| 20 | $10^{-21}$ | 35.00 → 9.48 → 35.00 | 0.5 | Half-current event at 1.18 h before film stop at 390.0 h |
| 40 | $10^{-25}$ | 35.00 → 35.00 → 35.00 | 0.5 | Film stop at 790.0 h |
| 100 | $10^{-25}$ | 35.00 → 35.00 → 35.00 | 50.0 | Reaches 1000 h |
| 150 | $3\times10^{-24}$ | 35.00 → 26.75 → 27.93 | 100.0 | Reaches 1000 h with a partially resistive skin |
| 150 | $10^{-23}$ | 35.00 → 11.72 → 11.86 | 100.0 | Half-current event at 153.0 h |
| 1500 | $10^{-25}$ | 12.35 → 10.33 → 10.66 | 1450.0 | Below $J_L/2$ initially |

The two thin-film checks at 5 and 20 nm confirm the $L_{\rm pass,min}=10.675$ nm threshold in the full 1D PDE: at 5 nm even high diffusivity ($10^{-21}$ m²/s) keeps $J\ge32.69$ mA/cm² through dissolution, whereas at 20 nm the same diffusivity drops $J$ to 9.48 mA/cm² at 1.18 h before thinning subsequently lifts $J$ back to 35 mA/cm². Refining both thin-film cases to 481 nodes and a 2.5 h step cap leaves $J_{\min}$, $t_{\rm pass,50}$ and $t_{\rm diss}$ unchanged to the reported digits. For the 150 nm film at $3\times10^{-24}$ m²/s, a control with $v_{\rm diss}=0$ reaches half current at 308.0 h and ends at 10.10 mA/cm²; with thinning it stays above half current throughout the 1000 h run (and refining to 481 nodes, 2.5 h cap raises $J_{\rm end}$ further from 27.93 to 30.72 mA/cm² as upwind numerical diffusion of the ALE advection term $-\xi\dot L c_-$ decreases). For the 150 nm, $10^{-23}$ m²/s case, 481 nodes and a 2.5 h time-step cap move the event to 176.1 h and $J_{\rm end}$ to 12.09 mA/cm². The regime assignment is unchanged across all refinements, though event times and boundary currents at small $D_{\rm ion}$ remain sensitive to mesh resolution. [data/regime_map_5regime.json](data/regime_map_5regime.json) stores the grid, boundaries and all 1D comparison runs (keeping its historical file name while recording only the four active intact-film regimes).

**Delivered charge without pinholes.** Figure 3b integrates $Q=\int J\,dt$ to the earlier of film stop and 1000 h without stopping at half current. At $D_{\rm ion}=10^{-23}$ m²/s the highest sampled charge is $5.97\times10^4$ C/cm² at 39.69 nm. Figure 3c varies the initial defect density by a factor $h$, with $\sigma_{e,0}\propto h$, $\sigma_p/\sigma_{e,0}=0.01$ and $D_{\rm ion}=10^{-22}h^\alpha$ m²/s. It shows the largest charge over initial thicknesses of 10, 25, 50, 100 and 150 nm through 2000 h or film stop. At $h=4.047$ the maximum sampled charge is $1.702\times10^5$, $1.430\times10^5$ and $1.359\times10^5$ C/cm² for $\alpha=0,1,2$ respectively. Here an increase in diffusivity reduces the benefit of higher conductivity. The reduced labels saved on the coarser grid in [data/regime_map.json](data/regime_map.json) use the same four-regime intact-film rule as Fig. 3a.

![Figure 3. Intact-film reduced map, delivered charge, defect sweep and sensitivity of the self-passivation boundary.](figs/fig3_regime_map_pareto.png)

In panel a the dashed vertical lines show the three intact-film thickness cutoffs ($L_{\rm pass,min}=10.67$ nm, $L_{\rm diss}=50.0$ nm and $L_{\rm ohm}=1067.5$ nm). The solid curve uses the earlier of dissolution and the horizon for the passivation test; the dotted curve gives the zero-stripping comparison.

### 5.4 Pore electrolyte access, buried-junction topology and local OH⁻ supply (Fig. 4)

**Axisymmetric electrolyte resistance (Fig. 4a–b).** The finite-volume pore-plus-access resistance divided by the series estimate $R_{\rm pore}+R_{\rm Holm}=[L/(\pi a^2)+1/(4a)]/\kappa_{\rm el}$ is 1.0079, 1.0367, 1.0318, 1.0238, 1.0162, 1.0103 and 1.0062 for $L/a=0,0.25,0.5,1,2,4,8$ at $a=50$ nm (from $0.240$ to $2.680$ M$\Omega$). The calculation uses 72 cells in each direction in a reservoir of radius and height 5 μm. These checks quantify the geometric electrolyte resistance of a cylindrical pore through an insulating coating.

**Buried-junction topology check.** Numerically solving the three-node buried $n$–$p^+$ KCL circuit (`solve_buried_oxide_pore_jv` and `buried_oxide_pore_open_circuit` in [model2d_pinhole.py](model2d_pinhole.py)) across 28 pairs covering $L_0=1$–$2500$ nm and $\rho_{\rm pin}=0$–$10^8$ cm$^{-2}$ confirms $V_{\rm oc}=V_0=0.58243$ V ($\max|V_{\rm oc}-V_0|=7.7\times10^{-13}$ V; [data/review_checks.json](data/review_checks.json) and [data/pinhole_2d.json](data/pinhole_2d.json)), because an oxide-only pore terminates on the $p^+$ emitter in parallel with the oxide/catalyst rather than across the $n$–$p^+$ junction (§2.4). Under anodic load at the ohmic-limited thickness $L_0=1500$ nm and 1.53 V vs RHE, an idealized zero-overpotential ohmic oxide-only pore at $10^5$ cm$^{-2}$ bypasses $R_{\rm ox}$ (raising $J$ from 12.35 to 21.30 mA/cm²) rather than shunting the junction; in actual 1.0 M KOH, bare $p^+$-Si is a poor OER catalyst and instead corrodes or passivates. Even if exposed $p^+$-Si drives a nonzero local anodic corrosion current ($1$–$100$ mA/cm² at $L_0=50$ nm, $\rho_{\rm pin}=10^5$ cm$^{-2}$), `buried_oxide_pore_galvanic_check` confirms that KCL at node $B$ still fixes $V_d=V_0$ identically ($|V_d-V_0|<10^{-13}$ V) while the internal cathodic balance on NiFe shifts only the $p^+$/KOH mixed potential $\Delta\phi_{ES}$ negatively ($-25.5$ to $-254.4$ mV). We therefore withdrew the buried-junction $V_{\rm oc}$-shunt collapse and shunted $J$–$V$ curves previously shown in Fig. 4b–c. (A parallel-to-junction shunt would require either a defect penetrating through the $p^+$ emitter to the $n$-Si base or a non-buried Schottky/MOS junction where the oxide sits directly on $n$-Si, together with an explicit model of Si/electrolyte interfacial kinetics and 3D electrostatic pinch-off; none of those is modeled here.)

**Local aqueous OH⁻ supply at the exposed $p^+$-Si pore base (Fig. 4c).** For an oxide-only pore exposing $p^+$-Si to 1.0 M KOH, localized alkaline etching/oxidation rather than immediate $V_{\rm oc}$ shunting is the relevant hazard. For the illustrative anodic oxidation $\mathrm{Si}+4\mathrm{OH}^-\to\mathrm{SiO}_2+2\mathrm{H_2O}+4e^-$, the OH⁻ consumption per unit base area is $J_{\rm corr}/F_{\rm Far}$ in mol m$^{-2}$ s$^{-1}$, with $F_{\rm Far}=eN_A$. Pore and access diffusion give $\Delta c/c_b=J_{\rm corr}(L+\pi a/4)/(F_{\rm Far}D_{\rm OH,aq}c_b)$ until depletion. For 1.0 M KOH at $L=100$ nm, a prescribed local corrosion current of 100 mA/cm² gives series fractional OH⁻ depletion of only $2.11\times10^{-4}$, $2.72\times10^{-4}$, $3.49\times10^{-4}$ and $9.63\times10^{-4}$ at $a=10,50,100$ and $500$ nm (corresponding to aqueous diffusion limits $J_{\rm corr,lim}=4.74\times10^5$ down to $1.04\times10^5$ mA/cm²). Solving the 2D axisymmetric finite-volume diffusion PDE with uniform Neumann corrosion flux at the pore base (`solve_pinhole_oh_depletion_2d`, checked against the exact uniform-flux flush-disk limit $8a/(3\pi)$ within 0.24% in [CHECKS.md](CHECKS.md)) confirms base-averaged depletion of $2.12\times10^{-4}$, $2.77\times10^{-4}$, $3.57\times10^{-4}$ and $1.01\times10^{-3}$ (ratios 1.007–1.045 relative to the series estimate; center peak $1.09\times10^{-3}$ at $a=500$ nm; Fig. 4c). Figure 4c shows the same weak depletion across $L=25,100$ and $500$ nm and $a=5$–$500$ nm. Thus initial localized Si attack inside a shallow oxide pore in 1.0 M KOH is controlled by surface reaction kinetics and $\mathrm{SiO}_x$ passivation rather than bulk aqueous OH⁻ mass transport. Furthermore, for a $p^+$ emitter sheet resistance of $100\ \Omega/\square$ at $a=50$ nm, $\rho_{\rm pin}=10^5$ cm$^{-2}$ and $100$ mA/cm², the lateral emitter spreading drop is $7.4\times10^{-10}$ V ($<1$ nV), supporting the lumped node-$E$ circuit approximation. This steady-diffusion estimate assumes a large reservoir and fixed geometry; it does not determine pit-growth kinetics or undercutting rates.

![Figure 4. Axisymmetric pore potential, 2D versus series electrolyte resistance ratio, and steady local OH⁻ depletion at an exposed pore base.](figs/fig4_pinhole_2d.png)

### 5.5 Repeated oxide and metal layers (Fig. 5)

For total oxide thickness $L_{\rm tot}$ split into $n$ equal barriers, assume incoherent sequential tunneling separated by conducting interlayers. The tunneling resistance becomes $n\exp(\beta L_{\rm tot}/n)/A_{\rm tun}$, in parallel with $L_{\rm tot}/\sigma_{e,0}$. For $n>1$, the added series resistance budget per inserted metal is $(R_{\rm single}-R_{\rm multi})/(n-1)$.

With 4 nm total oxide and $\sigma_{e,0}=10^{-8}$ S/m, $R_{\rm single}/R_{\rm multi}$ is 43.9 for $n=4$ and 1135 for $n=8$ before contact losses. The budgets are 1303 and 571 Ω cm². At total thicknesses of 20, 40 and 100 nm, all sampled ratios are below 1.001. For the more conductive oxide at $3\times10^{-4}$ S/m the largest ratio in the whole table is 1.038. The large gains depend on applying a continuum tunneling model down to subnanometer thicknesses.

For the separate geometric overlap illustration (blocking continuous electrolyte access across stacked layers rather than shunting a buried junction), the prefactor is $10^4$ cm$^{-2}$ at $a=50$ nm, giving $f_0=\rho_0\pi a^2=7.85\times10^{-7}$. Independent layer coverage with fraction $f_0\exp[-L_{\rm tot}/(nd)]$ gives an aligned through-pore area fraction $f_0^{n-1}$ times the single-layer value. Correlated defects or lateral transport can invalidate this estimate. If layers recede strictly one after the other, metal adds $(n-1)d_m/v_m$ to the oxide loss time for metal thickness $d_m$ and speed $v_m>0$. This contribution becomes small for fast metal loss. Undercutting lies outside this estimate. These assumptions limit comparison to the multilayer photocathode of [Zhou et al.](https://www.nature.com/articles/s41467-026-68665-0).

![Figure 5. Resistance and geometric overlap in the idealized multilayer model.](figs/fig5_multilayer_zhou2026.png)

### 5.6 Sensitivity to uncertain material inputs

The cases in [data/literature_benchmarks.json](data/literature_benchmarks.json) illustrate sensitivity. The literature in §1 motivates the choices of variables. The input values are hypothetical.

- **Diffusivity inferred from a time.** At 100 nm, setting $v_{\rm diss}=0$ in the map estimate gives $D_{\rm ion}=\ell_{p,50}^2/[2\lambda_{\rm vac}(1+\mathrm{Pe})t_{p50}]$. Trying times of 50, 150 and 480 h and $c_{\max}/N_{d,0}=1,10,100$ gives $1.34\times10^{-24}$ to $6.13\times10^{-23}$ m²/s. [Ros et al.](https://doi.org/10.1021/acsami.9b05724) reported continuous current decay over 480 h of polarization of crystalline samples. Using 480 h as one hypothetical half-current time is a sensitivity check only.
- **Transport contrasts.** For a buried junction at 100 nm and 1.53 V vs RHE, the sensitivity runs use $k_{\rm pass}=10^{-27}$ m³/s and 51 nodes for 500 h. With $(\sigma_{e,0},D_{\rm ion},v_0)$ in S/m, m²/s and nm/h, respectively, $(3\times10^{-3},10^{-24},0.005)$ gives 4.4% mean passivation and no sampled breakthrough by 500 h. The choice $(3\times10^{-4},10^{-21},0.05)$ gives a half-current event at 1.30 h and breakthrough at 224.4 h. With $(3\times10^{-3},10^{-17},0.10)$ the first sampled breakthrough is already at 31 s, only a few steps into the simulation. The phase labels in the data file refer to these scenarios. [Palmolahti et al.](https://doi.org/10.1016/j.surfcoat.2024.131546) observed grain-boundary penetration in anatase, swelling in amorphous TiO₂ and improved stability in Ti³⁺-rich rutile in NaOH. The model uses hypothetical transport contrasts and omits swelling.
- **Interface sensitivity.** For 50 nm MOS Si at 1.53 V vs RHE, $D_{\rm ion}=10^{-21}$ m²/s, $v_0=0.05$ nm/h and $k_{\rm pass}=10^{-27}$ m³/s, the 200 h reference gives 2774 C/cm² and breakthrough at 38.3 h. Changing only $\Phi_{B,0}$ from 0.75 to 0.95 eV raises charge from 2297 to 3250 C/cm² and shortens the breakthrough time from 54.5 to 29.1 h. Changing only $\sigma_p/\sigma_{e,0}$ from 0.001 to 0.1 gives 308 to 21,554 C/cm². More charge can coexist with earlier ion entry.

## 6. Experimental tests and scaling

1. **Track the three responses together.** During a fixed-potential hold on the specified device, monitor current and catalyst potential alongside oxide thickness and dissolved Ti and Si. At roughly constant driving voltage a resistive skin growing as $\sqrt{t}$ gives $J\propto t^{-1/2}$. If the whole film becomes passivated, further thinning can increase current with continuing Si loss. Current recovery alone would not establish improved protection.
2. **Distinguish mobility laws.** Vary $N_{d,0}$, measuring $c_{\max}$, dilute $D_{\rm ion}$, surface occupancy and the voltage drop independently. Measure the time to a fixed penetration depth before breakthrough. At fixed $K_{\rm drift}$, increasing **large** $\nu$ by one decade lengthens that time by **about 10× in either model**. As an asymptotic illustration, for $\nu=100\to1000$, $\lambda(\nu)/\lambda(10\nu)$ is 9.9553 with vacancy-dependent mobility and 9.9109 with constant mobility. The factor of four is the limiting time ratio **between the two models at the same large $\nu$**. Measure the absolute coefficient $\ell_p^2/(2tK_{\rm drift})$ or the concentration profile to distinguish them. A measured slope alone cannot select a mobility.
3. **Separate oxide-pore corrosion from junction shunting.** Measure pinhole counts, sizes, localized Si etch-pit growth and open-circuit photovoltage in the same deposition series on buried $n$–$p^+$ vs non-buried MOS Si stacks. On buried $n$–$p^+$-Si, retained $V_{\rm oc}$ alongside localized pitting distinguishes oxide-only pores from defects that compromise the $p^+$ emitter and $n$-$p^+$ junction.
4. **Separate field and interface effects.** Compare otherwise matched catalysts and barriers while measuring ion profiles and loaded voltages. The examples in §§5.2 and 5.6 suggest checking whether increased useful charge accompanies earlier ion arrival. Testing the effect of redox cycling would require a specified waveform and time-dependent boundary conditions.

## 7. Scope and remaining uncertainty

The model connects ion uptake, resistance, interfacial voltage, useful current and two chemical losses for an intact coating on a specified stack. The main uncertainty is how to assign the transport and reaction parameters from the composition and microstructure of a real coating. In particular, vacancy-limited ion mobility, partitioning, site density, passivation, residual conductivity, dissolution and Si attack require independent calibration on the same operating films.

The estimated regime boundaries in §5.3 come from a reduced 1D intact-film moving-front model. The transient 1D calculations omit coating pores, and the static 2D pore calculations (§5.4) treat electrolyte access resistance and steady aqueous OH⁻ supply without modeling evolving 2D/3D pitting corrosion, lateral undercutting, emitter breach, delamination or interfacial Si/electrolyte kinetics. The treatment of defect positions during recession is approximate. The model omits swelling, cracking, gas coverage and competing Faradaic reactions. A useful test of predictive power would compare measured voltage, useful current and chemical loss against independent predictions over time for a new film series. That part of PC-012739 remains open.

## 8. Reproduction

Use the one-thread setup in the [README](README.md) from the folder containing this file. The following scripts write the results in `data/` and `figs/`.

| Command | Output and purpose |
|---|---|
| `python3 review_checks.py` | `review_checks.json` with the buried-junction oxide-only pore topology check, four-regime intact-film boundary inversions and sensitivity ratios, local OH⁻ supply check and both mobility factors. [CHECKS.md](CHECKS.md) supplies the derivations. |
| `python3 front_checks.py` | `front_checks.json` with drift-only finite-volume checks of both mobility laws and refined finite-field samples with vacancy-dependent mobility. |
| `python3 -u run_all.py` | Verification, electronic, transient, coarse charge, 2D pore access/supply, multilayer and material sensitivity tables. Figures 1, 2 and 4–6. This includes 480 intact-film 1D runs for the two charge sweeps. |
| `python3 -u generate_fig3_extended.py` | Figure 3 and `regime_map_5regime.json` (historical filename) including the four intact-film regimes, boundaries, seven 1D comparisons, refinement, zero-stripping control and field sensitivity. Run after `run_all.py` for a fresh charge table. |
| `python3 validate_results.py --charges` | Check both intact-film grids by independently inverting the time condition, compare stored outputs across files and replay four reported 1D charge samples. |

Both grids use the same four-regime intact-film classifier in [regime_model.py](regime_model.py). `regime_map_5regime.json` retains its historical file name while recording the four active intact-film regimes after withdrawing the buried-junction pinhole-shunt screen. An event time of `null` in a simulation means the event was not recorded before the run stopped. An undefined diffusivity boundary in the coarse table corresponds to a skin target outside the initial film ($L_0<L_{\rm pass,min}$ or $L_0\ge L_{\rm ohm}$).
