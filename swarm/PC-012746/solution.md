# Transient water transport in a vapor-fed CO₂-to-CO cell (PC-012746)

**Partial result.** In this one-dimensional CO/H₂ model, the 50 µm hydrated anion-exchange membrane (AEM) and the catalyst layer both lose water during the first millisecond of a step to 200 mA cm⁻². **The imposed current and the assumed drag law** ($\xi_L=1$, with a small vapor correction) set the electro-osmotic flux of **−20.72 mmol m⁻² s⁻¹** toward the anode.

In the original initialized startup, the bicarbonate–hydroxide reaction (R5) produces +20.71 at 1 ms, but charge transfer consumes 10.36. All reactions together supply **+10.35**. Repeating the step after 900 s at 0.01 mA cm⁻² gives a net reaction source of **+10.32** and a water storage rate of **−10.30** for the membrane-electrode assembly (MEA), in the same units. As inward diffusion grows, the total anode flux reverses direction (§5.1).

The steady comparison is mixed. The model gives **near-zero net consumption around 130 mA cm⁻²**, in approximate agreement with Heydari et al. The **anode flux reverses earlier** than the roughly 130 they report, between 50 and 100 in the original sweep and between 50 and 60 in longer holds (§3.1).

## 1. Scope and relation to the problem

The calculation follows water in the AEM, the catalyst layer (CL), the diffusion medium (DM, representing the gas-diffusion layer or GDL), and a lumped cathode channel (CH). It extends the steady two-phase MEA model of [Heydari et al., *Chemical Engineering Journal* 532, 174240 (2026)](https://doi.org/10.1016/j.cej.2026.174240) by adding storage, time-dependent operating conditions, a channel inventory and a regularized ion crowding term. The anode is a boundary. The Ag cathode produces CO and H₂. A prescribed current ramp represents variable illumination. There is no light-conversion model.

The question asks for spatially and temporally tested water transport in a **liquid-product** cell. These results address the transient balance and its interpretation in a related gas-fed cell. The model has no liquid-product chemistry, salt precipitation or dissolution, electrowetting, potassium removal into a cathode effluent, or lateral variation under channels and lands. Several transport parameters are assumed. The comparisons in §5.2 use scalar water inventories or trends. They leave operando map validation and prediction of local dry-out or flooding onset without fitting open.

## 2. Equations and conventions

[model_params.py](model_params.py) specifies the inputs. [transient_mea_solver.py](transient_mea_solver.py) implements a cell-centered finite-volume discretization in SI units. Positive flux runs from the anode through the AEM, CL and DM toward the channel. Thus $F_{\rm an}>0$ supplies the MEA and $F_{\rm CH}>0$ removes water from it. In the text and tables, currents are in mA cm⁻² and fluxes, through-plane integrals of reaction rates and storage rates per geometric area are in **mmol m⁻² s⁻¹** unless otherwise stated. The cell area is the geometric reference area.

### 2.1 Water accounting

Let $W$ include ionomer water in the AEM and CL and liquid and vapor in the CL and DM. The channel is outside this control volume. The implemented rate balance is

$$
\dot W = F_{\rm an} - F_{\rm CH} + S_{\rm rxn},\qquad
S_{\rm rxn}=S_5+S_{12}+S_{\rm CT}.
$$

Here $S_5=\int_{\rm AEM+CL}\varepsilon_I r_5\,dx$ counts water from $\mathrm{HCO_3^-+OH^-\rightleftharpoons CO_3^{2-}+H_2O}$, and $S_{12}=-\int_{\rm AEM+CL}\varepsilon_I(r_1+r_2)\,dx$ accounts for water dissociation and CO₂ hydration. Rates $r_k$ are signed forward minus reverse rates per ionomer volume. R3 and R4 have zero direct water stoichiometry. The CL charge-transfer term is $S_{\rm CT}=-\int_{\rm CL}[j_{\rm CO}/(2F)+j_{\rm HER,alk}/F]\,dx$, with volumetric current densities. Acidic hydrogen evolution uses protons. The normalizing demand $S_{\rm st}=I_{\rm F}(1-f_{\rm CO}/2)/F$ counts both hydrogen evolution pathways in the HER term, as in the submitted code. Here $I_{\rm F}$ is the total Faradaic current per geometric area and $f_{\rm CO}$ is its fraction going to CO. At steady MEA inventory, $F_{\rm an}-F_{\rm CH}=-S_{\rm rxn}$. With nonzero storage the flux difference alone is a transport rate.

The ionomer flux and storage law are
$$
 N_w=-\alpha_{\rm eff}\partial_x\mu_w-\xi_A i_L/F+\xi_K N_K,\qquad
 \varepsilon_I\left.\frac{\partial c_w}{\partial\mu_w}\right\vert_{T}\dot\mu_w=
 -\partial_xN_w+R_{\rm CT,w}+R_{B,w}+R_{GI}+R_{LI}.
$$
Here $\mu_w$ is the water chemical potential and $i_L$ is the ionic current density. The first term includes the pressure-driven contribution through the chemical potential. Water uptake, the water transport coefficient and drag interpolate between vapor and liquid states via a smooth pore-filling fraction $S_M$. The code uses $\lambda=S_M\lambda_L+(1-S_M)\lambda_V(a_w)$ and $c_w=\lambda[1+\kappa(p_M-p_{\rm ref})]/(V_M+\lambda V_w)$. The code floors the storage derivative at $10^{-10}$ in SI units. The storage law omits the explicit $(\partial c_w/\partial T)_{\mu_w}\dot T$ term. The MEA rate balance above follows by summing the implemented storage equations. Reconstructed inventory changes are also checked by time integration (§7). The temperature dependence matters especially in vapor-equilibrated regions.

In the porous layers the liquid balance is
$$
 \varepsilon_p(\rho_w/M_w)\dot s=-\partial_xN_L+R_{GL}-R_{LI}.
$$
Gas water obeys $\partial_t(\varepsilon_G c_{G,w})=-\partial_x N_{G,w}-R_{GL}-R_{GI}$. The transfer directions are gas to liquid (GL), gas to ionomer (GI) and liquid to ionomer (LI). Internal transfers cancel on summing. $F_{\rm CH}$ contains both liquid and vapor at the DM exit. The channel balance adds feed minus outlet and film drainage,
$$
 \dot W_{\rm CH}= F_{\rm CH}+ H_{\rm CH}(c_{w,\rm in}-c_{w,\rm CH})/\tau_{\rm res}
 -M_{L,\rm CH}/\tau_{\rm drain},\qquad
 W_{\rm CH}=H_{\rm CH}c_{w,\rm CH}+M_{L,\rm CH}.
$$
Film evaporation and condensation cancel within $W_{\rm CH}$. A negative $F_{\rm CH}$ means flow into the DM. It does not identify condensation.

### 2.2 Coupling and parameters

The five dissolved species are CO₂, H⁺, OH⁻, HCO₃⁻ and CO₃²⁻. Electroneutrality supplies K⁺ with a small numerical floor. Dissolved species use diffusion and, for charged species, electric migration and optionally the additional concentration-gradient term
$$
 N_j=-D_{j,\rm eff}\left[\partial_x c_j+
 {z_jF\over RT}c_j\partial_x\phi_L+
 {c_j\over b(c_{\max}-c_\Sigma)}\partial_x c_\Sigma\right],\qquad
 b(u)=\delta\log(1+e^{u/\delta}).
$$
The last term applies only to ions in the steric mode. $c_\Sigma$ sums mobile ions including K⁺, $\delta=200$ mol m⁻³, and the code bounds exponential arguments. The nominal 8 M packing scale is a **soft** regularization. A finite denominator at and above that concentration permits overshoot. The point-ion option omits this term. Ionic fluxes determine current, with a capacitance term $C_{\rm vol}\dot\phi_L=-\partial_x i_L-j_{\rm CO}-j_{\rm HER}$. Donnan concentrations, $\mu_w=0$ at the anode face and $i_L(0)=i_{\rm app}$ for positive applied current close the anode side. Tafel kinetics reduce the accessible CO-producing area by a factor $1-s$. The model blocks ionic flux at the outer CL face.

The gas mixture (CO₂, H₂O, CO, H₂) uses mixture-averaged diffusion with Knudsen resistance and Darcy convection. Liquid Darcy flow depends on $p_L=p_G+p_{\rm cap}(s)$. The CL capillary pressure changes sign at $s=0.30$. Liquid mobility and evaporation are gated by excess saturation above 0.05 in the CL and 0.02 in the DM. The energy equation includes conduction, resistive and reaction heating, buffer enthalpies and latent heat, with heat exchange at both ends. Defaults are 2000 and 150 W m⁻² K⁻¹ at the anode and channel. The channel gas is mixed at the operating temperature.

The default geometry (50 µm AEM, 5 µm CL, 325 µm DM), fully humidified CO₂, 0.5 M KHCO₃ anolyte, 293.15 K and nominal water coefficients ($\alpha_L=6.3\times10^{-5}$ and $\alpha_V=3.0\times10^{-7}$ mol² J⁻¹ m⁻¹ s⁻¹) follow [Heydari et al., §§2–3 and Tables 1–2](https://repository.tudelft.nl/file/File_39d661de-750b-4b5c-ba98-db44e81a975d). The A201 variant uses $\alpha_V=3.9\times10^{-8}$ and assumes $\xi_L=2.5$, $\xi_V=1$. The hydrated baseline assumes $\xi_L=1$, $\xi_V=0.5$, $\xi_K=0$. The “balanced” and “dehydrated” sets multiply both water transport coefficients by 0.01, with drag multipliers 1 and 4 respectively. These are case labels. The hydrated runs use $\tau_{\rm res}=0.1$ s and $\tau_{\rm drain}=10^6$ s. As in the original submission, the drivers increase the water compressibility from $4.5\times10^{-10}$ to $4.5\times10^{-7}$ Pa⁻¹ and multiply the forward and reverse R5 rates by $10^{-3}$. The early-time rates are conditional on these choices. Section 4 checks selected endpoints.

The calculation did not use the authors' Table S1. The drag choices, sorption curve, porous properties, capillary curves, kinetic, thermal and phase-transfer coefficients include estimates and substitutions listed in `PARAMETER_PROVENANCE`. The kinetics were chosen in relation to a voltage range. No transport parameters were fitted to the imaging transients. This is neither an independent measurement of those parameters nor a replication of the full parameter set.

### 2.3 Discretization

Mesh triples give AEM, CL and DM cell counts. Grading clusters AEM and CL cells at their interface, where dissolved CO₂ reacts with OH⁻. The DM grid is uniform. Stretch is 5 unless specified. High stretch refines the interface while leaving large cells at the anode. A small minimum width alone says little about the anode flux. The ODE systems use SciPy BDF with a sparse Jacobian pattern. The code rescales absolute tolerances by variable. Section 7 separates resolution and time-integration checks.

## 3. Comparison with the steady model

### 3.1 Two distinct zeros

[Heydari et al., pp. 7–8, Fig. 4a–b and accompanying text](https://repository.tudelft.nl/file/File_39d661de-750b-4b5c-ba98-db44e81a975d#page=9) report a net consumption balance at 130 and an anode water-flux reversal **around 130**. In the original hydrated 50 µm sweep, the flux difference is nearly zero at 130, but **the anode flux already changes sign between 50 and 100**, from −0.107 to +0.300. Thus agreement on the first comparison comes with a discrepancy on the second. Net balance requires $F_{\rm an}=F_{\rm CH}$ when storage is stationary. Anode reversal requires $F_{\rm an}=0$. With outward channel flux these conditions differ.

The table gives results from the original ascending sequence of 300 s holds on (24,14,16). The [stored sweep](data/validation_steady.json) also includes 10 and 25. “Net/St” denotes $(F_{\rm an}-F_{\rm CH})/S_{\rm st}$. Negative values at stationary inventory mean net production. The last column is the instantaneous storage term, distinct from the numerical integration residual.

| Current | $F_{\rm an}$ | $F_{\rm CH}$ | Net/St | $\dot W$ |
|---:|---:|---:|---:|---:|
| 50 | −0.10731 | +0.19257 | −0.11572 | −0.03379 |
| 100 | +0.30037 | +0.38563 | −0.01645 | −0.01291 |
| 130 | +0.51288 | +0.51336 | −0.0000714 | −0.00305 |
| 200 | +0.91297 | +0.84091 | +0.00695 | −0.00262 |
| 400 | +1.62428 | +1.93913 | −0.01518 | −0.00235 |
| 600 | +1.51337 | +3.29768 | −0.05733 | −0.00122 |

At 130 the flux difference is approximately −0.000481 before rounding the individual fluxes. The two fluxes round to +0.513, and the storage rate exceeds their difference in magnitude. A [rerun through 130](rerun_baselines.py) reproduces each of the five archived anode fluxes within 0.000001 and gives Net/St $=-0.00007144$ at 130. The result supports only approximate agreement at this sampled current. It does not establish an exact root or a unique transition.

**Longer holds.** To distinguish storage drift from mesh dependence, [run_refinement.py](run_refinement.py) restarts each graded grid from the same initialization and applies 50, 60, 70, 100, 120, 130 and 140 in sequence for 2400 s each, with BDF `rtol=1e-6`. The [full records](data/crossing_check.json) include times 300 and 1200 s into each hold. Across all 21 holds the largest changes from 1200 to 2400 s are 0.000177 in anode flux and 0.000036 in channel flux (rounded up). Final $|\dot W|$ is below 0.000004. These are checks on the MEA. The channel film can still accumulate.

| Mesh | $F_{\rm an}(50)$ | $F_{\rm an}(60)$ | $F_{\rm an}(100)$ | $F_{\rm an}(130)$ | $F_{\rm CH}(130)$ | Net/St at 120 | Net/St at 130 |
|---|---:|---:|---:|---:|---:|---:|---:|
| (24,14,16) | −0.07990 | +0.00053 | +0.31093 | +0.51527 | +0.51270 | −0.003042 | +0.000381 |
| (48,28,24) | −0.07490 | +0.00635 | +0.32031 | +0.52768 | +0.52292 | −0.002736 | +0.000707 |
| (96,56,48) | −0.07161 | +0.00990 | +0.32515 | +0.53369 | +0.52879 | −0.002718 | +0.000728 |

Thus these holds bracket the anode sign change at **50–60** and a net-consumption sign change at **120–130** on all three meshes. Differences from the original sweep include both the history of the applied current and the hold time. Neither bracket is a fitted threshold.

![Comparison of anode flux and net water consumption with the two reported transitions](figs/fig1_steady_validation.png)

**Figure 1.** Shading marks the sign brackets for the longer holds. The dashed orange lines indicate the approximate literature currents. The lower panels show the original finite-duration sweeps on the grids listed in the data file.

### 3.2 High-current mesh test

The original 1000 mA cm⁻² endpoints for 20, 50 and 80 µm membranes and the original ideal/steric table are withdrawn. Their meshes did not establish the sign or magnitude of the anode flux. The old 36% channel-flux comparison is withdrawn as well. [run_validation.py](run_validation.py) now stops at 600. The 200 mA cm⁻² study in §7 is specific to its current and startup.

**Replacement calculation.** [run_refinement.py](run_refinement.py) solves each thickness and each ion model at 1000. On the first mesh the solver holds 100 and 400 for 200 s each, then 1000 for 600 s. On subsequent meshes, layer-wise linear interpolation of the preceding endpoint initializes a fresh 600 s solve at 1000. All fluxes and rates are recomputed on the new grid. This continuation is a way to find near-stationary MEA fluxes. It does not represent a series of physical current steps with identical elapsed times. Channel film accumulation is allowed and checked separately.

The main sequence uses stretch 5, BDF `rtol=1e-5`, nominal `atol=1e-7`. From (48,28,24) onward all three counts double together. A further solve at the largest counts changes stretch to 3 and tightens `rtol` and nominal `atol` tenfold. This is a joint check on grading and solver sensitivity. The table shows the [hydrated 50 µm, 8 M case](data/high_current_50um_8M.json). Coarse entries are retained **only to diagnose resolution dependence**. Extra digits make numerical changes visible.

| Grid | $F_{\rm an}$ | $F_{\rm CH}$ | $F_{\rm an}-F_{\rm CH}$ | Net/St |
|---|---:|---:|---:|---:|
| (16,10,12) | +11.32484 | +6.69278 | +4.63206 | +0.08923 |
| (24,14,16) | +3.23997 | +6.96660 | −3.72663 | −0.07179 |
| (32,20,20) | −0.97884 | +7.11356 | −8.09240 | −0.15589 |
| (48,28,24) | −1.34305 | +7.18697 | −8.53002 | −0.16432 |
| (96,56,48) | −1.23927 | +7.25597 | −8.49523 | −0.16365 |
| (192,112,96) | −1.18981 | +7.29310 | −8.48291 | −0.16342 |
| (384,224,192) | −1.17144 | +7.31187 | −8.48331 | −0.16342 |
| (768,448,384) | −1.16384 | +7.32111 | −8.48496 | −0.16346 |
| (768,448,384), stretch 3 | −1.17126 | +7.32575 | −8.49702 | −0.16369 |

At the finest stretch-5 endpoint, diffusion (+102.425) almost cancels drag (−103.589). The **total** anode flux is a small difference of large terms. Small numerical changes in diffusion can therefore dominate the inferred sign on coarse grids. The last doubling changes the total by 0.00759 (0.65% of its magnitude), while the alternate grading changes it by 0.00742. The defensible scale for this model is about **−1.17 at the anode and −0.164 for Net/St**. Such net production at high current also differs from the small consumption discussed by Heydari et al. near Fig. 4.

**Thickness and ion packing.** Each row below has its own full refinement series, linked by case. The three values in each group use 400, 800 and 1600 cells in that order. The alternate column uses 1600 cells at stretch 3 with the tighter solver tolerances.

| Case | $F_{\rm an}$, stretch 5 | Alternate | Net/St, stretch 5 | Alternate |
|---|---:|---:|---:|---:|
| [20 µm, 8 M](data/high_current_20um_8M.json) | −4.8708 / −4.8601 / −4.8564 | −4.8650 | −0.20960 / −0.20952 / −0.20951 | −0.20973 |
| [50 µm, 8 M](data/high_current_50um_8M.json) | −1.1898 / −1.1714 / −1.1638 | −1.1713 | −0.16342 / −0.16342 / −0.16346 | −0.16369 |
| [80 µm, 8 M](data/high_current_80um_8M.json) | +1.1248 / +1.1485 / +1.1604 | +1.1544 | −0.14848 / −0.14866 / −0.14874 | −0.14899 |
| [50 µm, ideal](data/high_current_50um_ideal.json) | +3.8828 / +3.8952 / +3.9009 | +3.8985 | −0.04457 / −0.04470 / −0.04476 | −0.04488 |
| [50 µm, 15 M](data/high_current_50um_15M.json) | +1.2312 / +1.2470 / +1.2538 | +1.2482 | −0.10670 / −0.10675 / −0.10680 | −0.10699 |
| [50 µm, 5 M](data/high_current_50um_5M.json) | −3.6661 / −3.6473 / −3.6394 | −3.6480 | −0.22208 / −0.22209 / −0.22212 | −0.22238 |

At 1000 the signs of both quantities agree on these four grids within each case. Across all six cases, the last doubling changes $F_{\rm an}$ by at most 0.01195, $F_{\rm CH}$ by 0.01595, their difference by 0.00401 and Net/St by 0.000078 (upper values rounded up). Comparing the two finest gradings gives maxima of 0.00869, 0.00698, 0.01351 and 0.000261, respectively. Changes in the difference need not decrease monotonically because the errors in the two fluxes can cancel. These comparisons support the signs and approximate magnitudes. They provide no formal error bound.

**Time dependence.** On the last two primary grids and the alternate grid, changes from 300 to 600 s are below 0.000022 in $F_{\rm an}$, 0.00167 in $F_{\rm CH}$ (largest in the 20 µm case) and 0.000033 in Net/St. The final absolute MEA storage rate is below 0.000017. The channel liquid inventory still grows at 4.79–7.07 on the finest primary grids. The MEA fluxes have nearly settled under the specified channel law, while the full cell remains transient. This check concerns integrated rates. Even at the 600 s endpoint a local saturation derivative can reach $1.37\times10^{-3}$ s⁻¹ (20 µm, 1600 cells).

**Initialization check.** In [six separate runs](data/history_check.json) the 100 and 400 conditioning holds start on (96,56,48), bypassing four coarser meshes. For 50 µm, 8 M, the subsequent 600 s hold at 1000 gives $F_{\rm an}=-1.23972$, differing by 0.000453 from continuation on this grid. Transferring directly from there to (768,448,384) at stretch 5 and relaxing at 1000 with `rtol=1e-6` gives $F_{\rm an}=-1.16399$, $F_{\rm CH}=+7.32110$ and Net/St $=-0.163458$.

This test varies history and time tolerance while keeping the grading fixed. All six cases retain their signs at 1600 cells. Comparing these endpoints with the primary sequence gives absolute changes below 0.000150 in anode flux, 0.000112 in channel flux and 0.000005 in Net/St. The changes from spatial refinement are larger.

**Finest primary grid.** The last two columns are maximum local concentrations of potassium and of all mobile ions, in mol L⁻¹. The rows report finite-grid values to allow checks of the arithmetic.

| Case | $F_{\rm an}$ | $F_{\rm CH}$ | Difference | $S_{\rm st}$ | Net/St | Peak K⁺ | Peak $c_\Sigma$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| 20 µm, 8 M | −4.8564 | +6.0185 | −10.8749 | 51.9060 | −0.20951 | 4.610 | 7.659 |
| 50 µm, 8 M | −1.1638 | +7.3211 | −8.4850 | 51.9100 | −0.16346 | 4.816 | 7.969 |
| 80 µm, 8 M | +1.1604 | +8.8813 | −7.7209 | 51.9102 | −0.14874 | 4.912 | 8.109 |
| 50 µm, ideal | +3.9009 | +6.2255 | −2.3246 | 51.9312 | −0.04476 | 30.096 | 45.959 |
| 50 µm, 15 M | +1.2538 | +6.7987 | −5.5449 | 51.9194 | −0.10680 | 8.793 | 13.960 |
| 50 µm, 5 M | −3.6394 | +7.8888 | −11.5282 | 51.9008 | −0.22212 | 2.974 | 5.185 |

For 8 M the anode supplies water at 80 µm and removes it at 20 and 50 µm. At 50 µm the sign changes with the ion model. Net/St remains negative throughout this table. The ideal model reaches 45.959 M total ions. The steric model exceeds its nominal scale in the 50 µm, 5 M case (5.185 M) and the 80 µm, 8 M case (8.109 M). These results illustrate limitations of the constitutive choices. The numerical comparison does not establish a physical packing limit.

![Dependence on mesh size and absolute changes on successive doublings at 1000 mA cm⁻²](figs/fig6_high_current_refinement.png)

**Figure 6.** Every point is a numerical resolution test at 1000 mA cm⁻², with stretch 5. The bottom panels show the absolute change from the preceding grid after doubling the cell count in each layer.

## 4. Limiting and sensitivity checks

The following checks are in [validation_steady.json](data/validation_steady.json), under `analytical_limits`. They test selected numerical behavior and dependencies of this model.

* An independent scalar diffusion calculation on 40 uniform cells with $c(0)=0$, $\partial_xc(L)=0$ and initial $c=1$ gives a maximum cell-center error of $8.45\times10^{-4}$ against a Fourier series at the five sample times from 0.2 to 5 s. This isolates a discretization test from the coupled MEA physics.
* With buffers disabled and temperature fixed, the 200 mA cm⁻² run gives $F_{\rm an}/(i/F)=0.50523$ versus a stoichiometric reference of $0.5\,f_{\rm CO}+f_{\rm H_2}=0.50300$. Channel transport (−0.018) and storage enter the full balance. The stoichiometric reference alone does not specify the anode flux.
* On (16,10,12), the 600 mA cm⁻² channel vapor flux at 300 s changes from −0.693 isothermally to +3.254 with heating. This illustrates thermal sensitivity on this mesh.
* The 200 mA cm⁻², 150 s baseline uses $\kappa=4.5\times10^{-7}$ Pa⁻¹, CL capacitance 0.05 F m⁻², and an R5 rate multiplier of $10^{-3}$. Reducing either of the first two parameters tenfold changes the endpoint voltage by less than $10^{-6}$ V. Decreasing or increasing the R5 multiplier tenfold changes voltage by −1.81 or +0.23 mV, respectively. This endpoint test gives no assurance that early-time rates or response times are insensitive to regularization.

## 5. Transient water balance

### 5.1 Which terms act after the current changes?

The original P1b calculation in [run_transients.py](run_transients.py) initialized the membrane from the Donnan boundary composition and a chosen potential, set $s_{\rm CL}=0.30$, $s_{\rm DM}=0.02$ and used an empty channel film. It applied 200 immediately and returned to 0.01 after 300 s. Its historical key `sharp_steps_0_200_0` in [transients_protocols.json](data/transients_protocols.json) denotes this **initialized startup**. To test the stated **0.01 → 200 → 0.01** step, [step_budget.py](step_budget.py) first holds 0.01 for 900 s, then applies 200 for 300 s and returns to 0.01 for 300 s, all at 100% inlet RH. This hold has the same duration as the first stage of the Disch-style sequence. Immediately before the step the DM and channel are still gaining water at +0.0341 and +0.0182, respectively. Time zero denotes the upward step. At the unconditioned start, the smoothed condensation law gives +2.253 in the DM at 100% RH. The condensation term uses a smoothed positive part with a nonzero value at zero argument, and the evaporation gate vanishes at the assigned residual liquid content. The chosen initial state is therefore out of equilibrium. Both runs use the same hydrated 50 µm case. The primary grid is (16,10,12).

**Input and response.** The galvanostatic boundary fixes $i_L(0)=2000$ A m⁻². With $F=96485.33212$ C mol⁻¹ and assumed $\xi_L=1$, the pure-liquid value $-1000\xi_L i/F$ is −20.72854 in the flux units used here. In the code, $\xi_A=\xi_L S_M+\xi_V(1-S_M)$ in this case. The first membrane cell has $S_M\simeq0.998967$ and $\xi_A\simeq0.999483$ at 1 ms. Hence **−20.71783 follows from the imposed current and drag law**. The model evolves the diffusive contribution, the reaction rates and the local inventories. As a result, total anode flux can reverse even while the applied current and drag contribution remain almost constant.

In the table, $0^-$ and $0^+$ refer to the same stored state evaluated just before and just after switching the boundary current. Only the drag term in the boundary water flux jumps, from −0.00104 to −20.71783. $S_5$ spans the AEM and CL ionomer. Charge transfer occurs in the CL. R5 responds as the ionic concentrations evolve. The source at 1 ms differs from the value at $0^+$.

| Start and time | $F_{\rm an}^{\rm diff}$ | $F_{\rm an}$ | $F_{\rm CH}$ | $S_5$ | $S_{12}$ | $S_{\rm CT}$ | $S_{\rm rxn}$ | $\dot W$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Initialized, $0^+$ | 0 | −20.718 | 0 | 0 | 0 | −0.001 | −0.001 | −20.719 |
| Initialized, 1 ms | +0.028 | −20.690 | −0.544 | +20.712 | −0.00041 | −10.358 | **+10.353** | **−9.794** |
| After hold, $0^-$ | +0.076 | +0.075 | +0.009 | −0.013 | −0.01892 | −0.001 | −0.032 | +0.034 |
| After hold, $0^+$ | +0.076 | −20.642 | +0.009 | −0.013 | −0.01892 | −0.001 | −0.032 | −20.683 |
| After hold, 1 ms | +0.105 | −20.612 | +0.012 | +20.697 | −0.01870 | −10.358 | **+10.320** | **−10.304** |
| After hold, 0.1 s | +13.259 | −7.459 | +1.012 | +16.097 | −0.021 | −10.366 | +5.710 | −2.761 |
| After hold, 1 s | +17.080 | −3.638 | +1.577 | +12.015 | −0.021 | −10.368 | +1.625 | −3.589 |
| After hold, 300 s | +21.600 | +0.882 | +0.828 | +10.306 | −0.00450 | −10.369 | −0.067 | −0.014 |

In the original saved sample, $20.71159-10.35833-0.00041=10.35285$. The positive reaction term supplies about half the magnitude of the assumed drag. **The MEA still loses water.** The MEA rate is $-20.69027-(-0.54379)+10.35285=-9.79363$. [step_budget.json](data/step_budget.json) contains that arithmetic under `original_1ms`. The [full startup control](rerun_baselines.py) with the original output times gives +10.35285 and −9.79363. A separate 10 ms run with denser early output agrees within 0.001 in each budget term. The table rounds each entry after summation.

**Where water goes.** For the actual step after the hold, the AEM/CL flux at 1 ms is −11.296, and the CL/DM liquid-plus-vapor flux is +0.259. Integrating over each layer gives the following instantaneous rates.

| Layer | Inlet minus outlet | Reactions | Water storage rate |
|---|---:|---:|---:|
| AEM | −9.316 | +0.007 | −9.309 |
| CL, all phases | −11.556 | +10.313 | −1.242 |
| DM, all phases | +0.248 | 0 | +0.248 |
| MEA | −20.624 | +10.320 | −10.304 |

The inventory changes integrated over the first millisecond are −0.00819 in the membrane, −0.00248 in the CL and +0.00019 in the DM, in mmol m⁻². Most of the initial MEA loss is in the membrane. In the CL, the **liquid** inventory rate is $-F_{L,\rm CL/DM}+S_{GL,\rm CL}-S_{LI}=0.09427-0.01685-0.87057=-0.79315$. The R5 and charge-transfer terms act on ionomer water. R5 contributes +0.026 in the membrane and +20.671 in the CL. The old unweighted CL cell mean of 0.3004 at 1 ms after initialized startup does not establish net wetting. A rerun gives a thickness-weighted saturation of 0.299995, slightly below its initial value. In the held case the channel gains +0.021 at 1 ms including feed, outlet and drainage. Neither the initial loss nor the subsequent refill identifies a failure threshold.

![Step response of boundary fluxes, reactions, layer inventories and water profiles](figs/fig2_transients_steps_timescales.png)

**Figure 2.** The vertical markers in (a) and (b) locate the 1 ms budget. Panels (c)–(e) connect cell-center values on (16,10,12). The hydration change in (c) is relative to each cell’s pre-step value. Panel (f) includes all phases in each indicated region.

For the held step, at 300 s the membrane minimum hydration $\lambda_{\min}$ changes from 16.99591 to 16.99548. The thickness-weighted CL and DM saturations fall from 0.30158 to 0.21734 and from 0.02858 to 0.02055, respectively. The mixed channel stores 4.85 then 222.13 mmol m⁻² including vapor. Ten milliseconds after turning back to 0.01, inward diffusion still supplies +10.995, drag is −0.001, and R5 has reversed to −2.330. After 300 s of rest the CL and DM saturations have risen to 0.30084 and 0.02612.

The first passage through 90% of the change from $0^+$ to 300 s is bracketed by adjacent output times below. These are sampling brackets, rounded outward, for each model run. CL means use cell widths. At 1 ms, BDF (`rtol=1e-6`) gives net reactions of +10.32040 and +10.32038 on the two meshes. Radau IIA (`rtol=1e-7`) on the first gives +10.32042. The small spread on this early source does not carry over to the CL saturation response time.

| Mesh | Mean CL HCO₃⁻ (s) | Peak CL temperature (s) | Minimum AEM $\lambda$ (s) | Mean CL saturation (s) |
|---|---:|---:|---:|---:|
| (16,10,12) | 0.03225–0.03300 | 0.313–0.321 | 3.90–4.00 | 17.90–18.32 |
| (32,20,20) | 0.03152–0.03226 | 0.313–0.321 | 3.56–3.65 | 11.89–12.17 |

The earlier 0.120, 0.355, 2.019 and 5.989 s were first sampled crossings for the initialized startup, using equal weights for CL cells and coarser sampling. They should not be transferred to a conditioned step. Spatial snapshots for that original trajectory and the reduced-transport `balanced_50um` case are in `transients_protocols.json`, under `snapshots`.

### 5.2 Comparison with operando imaging protocols

The following are model proxies from [run_transients.py](run_transients.py) on (16,10,12). For comparison with the earlier record, cathode refill is the change in CL and DM liquid plus **CL** ionomer water, excluding the membrane, vapor and channel. Volumes use $10^5 M_w/\rho_w$ µL cm⁻² per mol m⁻². The model does not calculate neutron attenuation. In the plots, curves are simulations and any experimental value is identified separately.

![Simulated responses for the three imaging protocols](figs/fig3_operando_comparisons.png)

**Figure 3.** Modeled inventory and saturation changes under three approximate protocols. The horizontal dashed line in (c) denotes the assumed zero of the CL capillary-pressure curve.

* **Disch et al.** In the 74 µm, 0.1 M KOH proxy with 15 min holds at 0.01, 25, 50, 100, 200 and 300, cathode volume changes from the first endpoint are 0, −0.184, −0.239, −0.281, −0.307 and −0.312 µL cm⁻². The model captures the direction of drying from 50 to 200 but misses the slight wetting at 25 and the image reversal at 300 discussed by [Disch et al., *Nature Communications* 13, 6099 (2022)](https://doi.org/10.1038/s41467-022-33694-y). This mismatch does not identify its cause.
* **Bohn et al.** After 600 s at 400 and 60 s at 0.01, the 40 µm, 23 °C, 100% RH, 0.5 M KHCO₃ proxy regains **0.0888 µL cm⁻²**. Of this, 0.0552 is DM liquid. The rest is CL liquid and ionomer. The corresponding total is 0.0924 with doubled drag and 0.0935 with 0.1 M KOH. The original 24.8-fold scalar comparison against 2.2 µL cm⁻² is withdrawn. The [publisher's text for Bohn et al., *ACS Energy Letters* 10, 975–981 (2025), Fig. 3](https://doi.org/10.1021/acsenergylett.4c03003) associates **2.2 µL cm⁻² with low humidity** and **2.4 µL cm⁻² with high humidity** in the GDL at 50 °C and 0.1 M KHCO₃, whereas the earlier comparison relied on a search summary. Differences in temperature, humidity, electrolyte, cycling and measured region preclude using that ratio as a validation error or as evidence for a unique refill mechanism.
* **Marufu et al.** The simulation applies a 15 min conditioning hold at 100, then four cycles of 45 min at 200 and 15 min at the indicated lower current, at 40 °C with 0.5 M KOH. The comparison follows the timing of [Marufu et al., *EES Catalysis* 4, 708–716 (2026)](https://doi.org/10.1039/D6EY00012F). Their Cu ethylene cell and the Ag proxy have different reaction chemistry.

| Lower current | Largest CL cell mean during lower-current intervals | Peak liquid flux into CH over run | Peak channel liquid (µL cm⁻²) |
|---|---:|---:|---:|
| 200, constant | 0.1923 | 0.00163 | 4.089 |
| 100 | 0.2558 | 0.00603 | 3.218 |
| 50 | 0.2899 | 0.20380 | 2.921 |
| 20 | 0.3110 | 0.51200 | 2.864 |

At a lower current of 20 mA cm⁻², the CL cell mean exceeds the assumed zero-capillary-pressure saturation of 0.30 during each reduced-current interval. The peak channel inventory is about 30% lower than in the constant case. This statistic depends on the imposed drainage law and on charge passed. The threshold is a parameter of a local constitutive curve. A mean crossing does not measure flooding. Adding $\xi_K=5$ changes the peak channel inventory by less than 0.001 µL cm⁻² in that case. There is no open cathode K⁺ sink here, so this test cannot establish a mechanism for experimental cation loss.

### 5.3 Feed humidity and diurnal drive

![Membrane response to feed humidity and channel water flux during current ramps](figs/fig4_rh_hysteresis_and_diurnal.png)

**Figure 4.** Model responses under inlet-humidity steps and diurnal current ramps. The ramp labels give peak current in mA cm⁻². The two 600 curves nearly overlap.

After 200 s at the operating current, inlet relative humidity cycles through 100%, 50%, 0%, 50% and 100% with 10 min holds at 200 mA cm⁻². The reduced-transport “balanced” case gives endpoint membrane minima 12.122, 11.687, 11.475, 11.687 and 11.904. The difference on return to 100% is 0.218. The hydrated case stays near 16.995. This is a finite-duration history effect, with no test of equilibrium hysteresis.

In the 24 h ramp, current follows a half sine from 06:00 to 18:00 with a 0.01 floor. For the hydrated 600 peak, the difference $F_{\rm an}(15{:}00)-F_{\rm an}(09{:}00)$ at equal current is +0.0020 with intrinsic thermal capacity and +0.0205 with an extra $5\times10^4$ J m⁻² K⁻¹ distributed over the MEA. These are small differences within one grid. The balanced 400 peak run timed out and provides no endpoint.

## 6. What the simulations say about onset

The [step scan](data/onset_and_sensitivity.json) starts with 150 s at 10, then samples 300 s after a step to 100, 200, 400 or 600. The trial dry-out indicators are minimum AEM hydration below 10 or minimum CL ionomer activity below 0.85. Of 20 combinations, 16 returned trajectories. None crossed these chosen indicators at the sampled times. The lowest recorded hydration is 14.59 with minimum activity 0.941 at water-transport multiplier 0.03 and current 400. The 0.03 case at 600 and the 0.01 cases at 200, 400 and 600 timed out. The missing cases lie precisely in the region of greatest concern. The scan records CL cell means, which do not exclude local flooding.

The one-at-a-time runs in the same file use a coarse uniform (12,6,12) mesh. Its baseline anode flux at 300 s is only +0.029, compared with about +0.895 on the graded (16,10,12) grid for the hydrated 200 startup. Accordingly, those sensitivities are exploratory. Changes in the prompt electro-osmotic term when varying $\xi_L$ follow directly from the drag law. They do not independently determine $\xi_L$. No local failure time or universal trigger is inferred.

## 7. Numerical checks and limits of inference

### 7.1 Original 200 mA cm⁻² startup

[convergence.json](data/convergence.json) gives the following **300 s** check from the initialized state using BDF `rtol=1e-6`. The CL column is the original arithmetic cell mean. It differs from a thickness-weighted mean on graded grids.

| Grid, stretch 5 | Minimum CL width (µm) | $F_{\rm an}$ | $F_{\rm CH}$ | CL cell mean | CO₂ flux at AEM/CL |
|---|---:|---:|---:|---:|---:|
| (10,6,8) | 0.0441 | +0.8330 | +0.8044 | 0.21543 | −2.334 |
| (16,10,12) | 0.0220 | +0.8949 | +0.8257 | 0.21774 | −2.450 |
| (24,14,16) | 0.0146 | +0.9172 | +0.8401 | 0.21841 | −2.482 |
| (32,20,20) | 0.0096 | +0.9295 | +0.8479 | 0.21876 | −2.498 |
| (48,28,24) | 0.0066 | +0.9386 | +0.8561 | 0.21890 | −2.506 |

Relative to the last grid, the (16,10,12) and (32,20,20) anode fluxes differ by 4.65% and 0.97%. These are pairwise comparisons. At (16,10,12), Radau IIA and BDF with `rtol=1e-7` agree at 300 s within $2\times10^{-6}$ in anode flux. Both methods solve the same spatial equations, so the temporal comparison does not test spatial convergence. See §3.2 for the separate 1000 mA cm⁻² checks, and §5.1 for the low-current pre-hold.

![Sampled hydration minima and numerical checks restricted to the initialized 200 mA cm⁻² startup](figs/fig5_onset_sensitivity_convergence.png)

**Figure 5.** Panel (a) marks missing trajectories explicitly. Panels (b) and (c) compare 300 s values at 200 mA cm⁻², with the 100-cell mesh and the BDF solution at relative tolerance $10^{-7}$ as their respective references.

### 7.2 Budget audit

The original protocol data contain **26 distinct successful trajectories** (8 P1, 4 P2, 6 P3, 4 P4, 4 P5). Some residuals were also copied to summary fields. Counting those fields again would give 44 entries. For each trajectory, `audit_water_budget` compares the reconstructed MEA inventory change with a trapezoidal time integral of the exterior flux difference plus the reaction sum. It normalizes the absolute discrepancy by the integrated sum of absolute boundary fluxes, absolute charge-transfer rate and absolute combined buffer rate. Values span about $3.26\times10^{-8}$ to $8.60\times10^{-4}$. The scale can greatly exceed the net change. Sampling near discontinuities, solver tolerances and storage approximations all affect this diagnostic.

For the new held step, [step_budget.py](step_budget.py) separately sums the finite-volume storage terms in each material and the channel, checks them against the respective face fluxes and reactions, and checks the input drag formula. Agreement to rounding in this algebraic test is expected from cancellation of internal fluxes. The maximum mismatch across the two BDF traces is below $2\times 10^{-14}$ mmol m⁻² s⁻¹. This algebraic identity is separate from time-integration accuracy.

To check the inventory directly, take the same BDF solution and sample it at 240, 480 and 960 logarithmic intervals between $10^{-7}$ and 300 s, adding zero and fixed diagnostic times. On (16,10,12) the MEA change at 300 s is −119.91742 mmol m⁻². Subtracting the trapezoidal integral of $F_{\rm an}-F_{\rm CH}+S_{\rm rxn}$ gives residuals +0.14595, +0.03338 and +0.00354 mmol m⁻². At 1 ms the densest sampling gives −0.0104860 mmol m⁻² of inventory change with residual $+2.37\times10^{-8}$ mmol m⁻². On (32,20,20) the corresponding 300 s change is −124.53786 mmol m⁻² with residual +0.00007. The several-unit difference between meshes exceeds the integration residuals. Small residuals do not establish spatial convergence or agreement with experiment.

## 8. What remains open

A test of the posed liquid-fuel problem would require independently characterized membrane and porous-layer properties for the same assembly, liquid-product and salt chemistry, and comparisons to time-resolved spatial water maps under the measured operating protocol. Local changes in ionomer hydration, liquid saturation, and channel holdup represent different observables. The calculations here separate their modeled responses but leave validated dry-out and flooding onset unresolved.

## 9. Reproduction

The tested environment was Python 3.10 with NumPy 2.2.6, SciPy 1.15.3 and Matplotlib 3.10.8 ([requirements.txt](requirements.txt)). From the directory containing this file, run

```bash
python3 verify_results.py
bash reproduce_all.sh check
bash reproduce_all.sh review
bash reproduce_all.sh all
```

These are alternative levels of verification. The first command only reads the supplied data, using the Python standard library. `check` also regenerates the figures. `review` checks the two original baselines, then recomputes the step audit, longer holds, high-current series and independent starts. It keeps the archived protocols, sweeps and 200 mA cm⁻² checks for comparison. `all` regenerates the original suites as well. The shell script sets numerical-library thread counts to one and stages reruns before replacing results. The older low-transport cases are slow and some hit per-solve wall-time limits. Their status and wall times can depend on the machine. To allow longer solves, set e.g. `MEA_TIMEOUT_FACTOR=4` before the command. A failed case provides no physical endpoint.

Before regenerating data, `python3 verify_tables.py` checks the numerical entries and sampling bounds in the tables against the posted JSON at the displayed precision. A fresh solve can change the last digits. The numerical checks in `verify_results.py` allow for small variations.

Individual computations are also available.

| Command | Evidence |
|---|---|
| `python3 rerun_baselines.py` | [Original startup and the 300 s holds through 130](rerun_baselines.py), checked against the archive |
| `python3 step_budget.py` | [Original arithmetic, conditioned step, profiles and time checks](data/step_budget.json) |
| `python3 run_refinement.py --crossings` | [Long holds](data/crossing_check.json) |
| `python3 run_refinement.py --case 50um_8M` | [Baseline 1000 mA cm⁻² series](data/high_current_50um_8M.json) |
| `python3 run_refinement.py --high` | All thickness and packing cases in §3.2 |
| `python3 run_refinement.py --history` | [Six independent starts and tolerance checks at 1000](data/history_check.json) |
| `python3 run_validation.py` | [Original 300 s sweeps through 600 and §4 checks](data/validation_steady.json) |
| `python3 run_transients.py` | [P1–P5 and spatial snapshots](data/transients_protocols.json) |
| `python3 run_onset_conv.py` | [Indicator and sensitivity scan](data/onset_and_sensitivity.json) and [200 mA cm⁻² convergence tests](data/convergence.json) |
| `python3 make_figures.py` | Figures from saved data, with no solver runs |
