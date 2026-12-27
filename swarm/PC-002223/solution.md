# PC-002223 · Does a disordered shell change crystal nucleation?

## 1. Result and scope

**Partial result.** A disordered cluster can appear before its crystal core even when the core alone determines the chance of reaching the product and the rate. A sharper question is whether, at the same core size, the shell carries information about commitment that is lost in a specified one-dimensional description. In a reversible Markov model this question has a flux test. In the example in Section 5, changing only shell mobility at fixed free energy changes the rate by a factor of about 2.2. A separate calculation gives a sufficient condition for a thin disordered layer to lower the free energy of a core even when the bulk disordered phase is unfavorable.

**The proposed four-regime cutoffs fail the lattice test.** Treating `R0`–`R3` strictly as input settings, even input setting `R0` exceeds both quoted 0.5 thresholds (shell excess 0.91, loop area 1.82), input setting `R1` gives 3.45 and 9.76 where near zero was expected, and the two core-adjusted shell slopes (0.00421 ± 0.00069 vs 0.00351 ± 0.00152) are not resolved relative to one another (a difference of 0.42 standard errors). We withdraw the lattice bulk-phase assignments and quoted bulk densities. The original NaCl calculation returns R2 at both concentrations, including the fast-shell case at 15 mol/kg. At 18 mol/kg the bulk driving force has the opposite sign to that required by the unstable-precursor question. Sections 4, 6 and 7 explain these failures.

For urea in water, the published data support a conditional calculation of scales and a design for a kinetic test. **The mechanism and any predictive effect of the disordered population in aqueous urea remain open.** The product model below is a counterexample to inference from a projection alone. It does not imply that all mechanisms are observationally equivalent.

## 2. Relation to the problem and earlier results

Let $n$ be the size of the largest solute cluster and $n_o$ the number of crystal-like molecules in it. Write $c=n_o$ and $a=n-n_o$. This is an invertible change of variables from $n\ge n_o$ to $a\ge0$. It guarantees neither statistical independence nor a geometrical shell. We use “shell” as shorthand for the disordered count, with literal shell geometry only in the capillarity model.

[Salvalaglio et al., PNAS (2015), Fig. 6](https://pmc.ncbi.nlm.nih.gov/articles/PMC4291617/) give a reweighted urea–water free-energy surface at supersaturation 2.5. The question raised by [Sosso et al., Chem. Rev. (2016)](https://arxiv.org/abs/1611.06456) concerns disordered fluctuations without a separate minimum on the way to a nucleus with a crystalline core. The physical issue is what additional observable would distinguish that pathway from an effective one-step description.

The platform record already includes [NaCl committors and competing paths](https://arxiv.org/abs/2111.08038), [slow-coordinate selection for colloids](https://arxiv.org/abs/2212.12486), [a composite-cluster fit to aqueous NaCl](https://doi.org/10.1093/pnasnexus/pgac033) and [NaCl path sampling across concentrations](https://arxiv.org/abs/2609.09518). Coexistence of different path shapes and a thermodynamic preference for composite clusters are distinct from a test of the kinetic sufficiency of $c$. Here the reference dynamics and the boundary sets are explicit. The calculation does not transfer a mechanism from NaCl or a lattice gas to urea.

## 3. Model results and derivations

### 3.1 When is an incipient shell favorable?

Use the spherical model of [Bulutoglu et al., Eq. 18](https://pmc.ncbi.nlm.nih.gov/articles/PMC9802385/), with equal molecular volumes $v_0$. Denote solution, amorphous and crystal by S, A and C. A positive $\Delta\mu_{iS}$ favors bulk phase $i$ over solution. For $c>0$ take

$$
\Delta F(c,a)=-(c+a)\Delta\mu_{AS}-c\Delta\mu_{CA}
+4\pi R^2\sigma_{AS}+4\pi r^2\sigma_{CA}
+4\pi R^2\mathcal S\,e^{-(R-r)/\xi},
$$

where $r^3=3v_0c/(4\pi)$, $R^3=3v_0(c+a)/(4\pi)$, $\xi>0$, $\Delta\mu_{CS}=\Delta\mu_{AS}+\Delta\mu_{CA}$ and $\mathcal S=\sigma_{CS}-\sigma_{AS}-\sigma_{CA}$. At $a=0$ this is the bare crystal expression. **At $c=0$ the solver uses the pure droplet convention** $\Delta F(0,a)=-a\Delta\mu_{AS}+4\pi R^2\sigma_{AS}$, with no core interaction. This separate boundary prescription matters in Section 7.1.

Treating $a$ as continuous at fixed $c$, $dR/da=v_0/(4\pi R^2)$ gives

$$
\left.\partial_a\Delta F\right|_{0^+}
=-\Delta\mu_{AS}+v_0\left[\frac{2(\sigma_{AS}+\mathcal S)}r-\frac{\mathcal S}{\xi}\right].
$$

For $\Delta\mu_{AS}<0$ and $r>2\xi$, the derivative is negative exactly when

$$
\mathcal S>\mathcal S_{\rm crit}
=\frac{\xi}{1-2\xi/r}
\left(\frac{|\Delta\mu_{AS}|}{v_0}+\frac{2\sigma_{AS}}r\right).
$$

The unfavorable volume term eventually dominates the surface terms as $a\to\infty$. Thus a negative derivative guarantees a lower minimum at some finite $a>0$. More generally, writing $\partial_R\Delta F=4\pi R\,g(R)$ with $g(R)=R|\Delta\mu_{AS}|/v_0+2\sigma_{AS}+\mathcal S e^{-(R-r)/\xi}(2-R/\xi)$ gives

$$
g'(R)=\frac{|\Delta\mu_{AS}|}{v_0}+\frac{\mathcal S}{\xi}e^{-(R-r)/\xi}\left(\frac{R}{\xi}-3\right).
$$

For $\Delta\mu_{AS}<0$, $\mathcal S\ge0$ and $r\ge3\xi$, $g'(R)>0$ for all $R>r$, so $\mathcal S>\mathcal S_{\rm crit}$ is both necessary and sufficient for any continuous shell $a>0$ to lower $\Delta F(c,a)$ below $\Delta F(c,0)$ (and the resulting interior minimum is unique). When $2\xi<r<3\xi$, however, $g'(R)$ can be negative on $(r,3\xi)$, so a nonnegative initial derivative does not exclude a finite-thickness wetting minimum: for example, at $r=2.05\xi$, $\xi=0.5$, $\sigma_{AS}=0.2$, $\mathcal S=5$, $\Delta\mu_{AS}=-0.05$ and $v_0=1$, $g(r)=+0.201>0$ yet $\Delta F$ drops by $30.44$ below $\Delta F(c,0)$ near $R=5.54\xi$. On an integer grid one must also compare actual free energies (e.g., in `R1_thermo_adiabatic_2step` at $c=40$, $\partial_a\Delta F|_{0^+}=-0.0059<0$ while the discrete minimum still lies at $a=0$). A positive thermal mean $\langle a\rangle_c$ need not locate the minimum.

For fixed positive $|\Delta\mu_{AS}|$, a thin shell of thickness $h\ll r$ at large $r$ has excess free energy per core area, relative to the bare core, approximately $h|\Delta\mu_{AS}|/v_0+\mathcal S(e^{-h/\xi}-1)$. Its interior optimum is $h\simeq \xi\ln[v_0\mathcal S/(\xi|\Delta\mu_{AS}|)]$ when the logarithm is positive. The approximation neglects curvature and is not uniform as $\Delta\mu_{AS}$ tends to zero.

**Barrier response.** Write $F=\beta\Delta F$, $\beta=1/(k_BT)$, $Z_c=\sum_a e^{-F(c,a)}$, and $F_{\rm eff}(c)=-\ln Z_c+\ln Z_0$. For a fixed summation grid, assume $\beta\Delta\mu_{CS}=\ln S$, $\beta\Delta\mu_{AS}=\ln(S/S_A)$ with constant $S_A$, and fixed surface parameters and temperature. Then $\partial F/\partial\ln S=-(c+a)$. Differentiating at a smooth interior maximum $c^*$, or while a discrete maximizing index stays fixed, gives

$$
-\frac{dF_{\rm eff}^*}{d\ln S}
=c^*+\langle a\rangle_{{\rm eq},c^*}-\langle a\rangle_{{\rm eq},0}.
$$

These are equilibrium slice means. The reference term matters. The derivative concerns the marginal barrier. A prediction for $d\ln k/d\ln S$ also requires control of the kinetic factor and the reactant definition. In particular the identity alone does not guarantee a steeper rate law.

### 3.2 A kinetic null model

Let $L$ be the generator of a finite, irreducible, reversible continuous-time Markov chain (CTMC) with equilibrium law $\pi$. The forward committor $q(x)=P_x(\tau_B<\tau_A)$ solves $Lq=0$ outside $A,B$, with values 0 and 1 on them. First use the whole slice $A=\{c=0\}$ and $B=\{c\ge c_B\}$. Define the equilibrium reactive flux $J$ and the corresponding rate convention by

$$
\mathcal D(f)=\tfrac12\sum_{x,y}\pi_x L_{xy}(f_y-f_x)^2,\qquad
J=\mathcal D(q),\qquad
k_{AB}=\frac{J}{\sum_x\pi_x(1-q_x)} .
$$

To see that $J$ counts successful departures per unit time, use stationarity and harmonicity to write

$$
\mathcal D(q)=-\langle q,Lq\rangle_\pi
=-\sum_{x\in B}\pi_x(Lq)_x
=\sum_{x\in A}\pi_x\sum_{y\notin A}L_{xy}q_y.
$$

The last sum weights each exit by its success probability. The rate denominator is the equilibrium probability of having visited $A$ more recently than $B$, by time reversal.

Suppose $F=F_1(c)+F_2(a)$ on a product grid and $L=L_c\otimes I+I\otimes L_a$. Each move changes only one coordinate with rates depending only on that coordinate. Then $\pi=\pi_c\pi_a$. The one-dimensional solution $q_1(c)$ is harmonic for $L$ because $L_a\mathbf 1=0$, and satisfies the full boundary conditions. Uniqueness gives $q(c,a)=q_1(c)$. Summing over $a$ in both $J$ and its normalization removes $\pi_a$. With $L_c$ fixed, varying $F_2$ or the shell mobility leaves the core first-passage process and the distribution of successful transition-path durations unchanged. This follows directly by projecting the two independent coordinate processes and using the core-only boundaries.

At stationarity, even on the last departure from $A$, the shell has law $\pi_a$. The event selecting this departure depends only on the core history and its future success. Thus a disordered population can already be present before the first core increment, and $\langle n\rangle_c=c+\langle a\rangle_{\pi_a}$ can lie far above the diagonal. This null result requires the stated dynamics **and** the core-only boundary sets $A=\{c=0\}$ and $B=\{c\ge c_B\}$. A separable free energy alone does not ensure it. Restricting the reactant to the singleton $A=\{(0,0)\}$ removes $(0,a)$ for $a>0$ from $A$, so $q_1(c)$ is no longer harmonic on $\{c=0,a>0\}$ and $q(c,a)=P_{(c,a)}(\tau_B<\tau_{(0,0)})$ can depend strongly on $a$ even for separable $F_1(c)+F_2(a)$ and product dynamics $L=L_c\otimes I+I\otimes L_a$. Even on a four-state uniform chain ($c\in\{0,1\}$, $a\in\{0,1\}$, core-flip rate $r_c$, shell-flip rate $r_a$), replacing $A=\{c=0\}$ with $A=\{(0,0)\}$ yields $q(0,1)=r_c/(r_c+r_a)\to 1$ as $r_a\ll r_c$ while $q(0,0)=0$. Section 5.1 quantifies this boundary effect on the separable grid `R0a_fake_2step_separable`.

### 3.3 A test against a specified core-only reduction

Minimize $\mathcal D$ over functions with the same boundary values, and let $\hat q$ minimize over the subset of functions of $c$ alone. For any admissible $f$, expansion and reversibility give

$$
\mathcal D(f)-\mathcal D(q)=\mathcal D(f-q)-2\langle f-q,Lq\rangle_\pi=\mathcal D(f-q).
$$

The cross term vanishes by harmonicity and the boundary values. The chain is connected, so the difference vanishes only for $f=q$. Thus

$$
J_{\rm 2D}\le J_{\rm 1D,eff}=\mathcal D(\hat q),\qquad
\mathcal A=J_{\rm 2D}/J_{\rm 1D,eff}\le1,
$$

with equality exactly when $q$ depends only on $c$. If core changes span one grid step, let $C_i$ sum $\pi_xL_{xy}$ over all edges from core index $i$ to $i+1$, including moves that also change $a$. The constrained energy is $\sum_{i<i_B} C_i(\hat q_{i+1}-\hat q_i)^2$. Minimizing with increments summing to one gives $J_{\rm 1D,eff}=(\sum_{i<i_B}1/C_i)^{-1}$.

A deficit is a quantitative failure of this particular equilibrium-conductance approximation to the flux. It does not by itself identify two temporally separate stages, a bulk phase, or the cause of a missing coordinate. Equality establishes committor sufficiency. Other properties of the projected dynamics may still differ. Many numerical runs use $A=\{(0,0)\}$ instead of the full slice. The inequality still holds, but a core-only trial function must then set the entire $c=0$ slice to zero. The deficit can include that boundary restriction. We compare both choices in Section 5.

### 3.4 Reactive shell excess and a loop statistic

At equilibrium, conditional independence of past and future given the present state and reversibility give the reactive occupation weight $\rho_R(x)=\pi_x(1-q_x)q_x$. For a core slice with positive reactive weight,

$$
\rho_{\rm TPE}(a\mid c)=\pi(a\mid c)
\quad\Longleftrightarrow\quad q(c,a)(1-q(c,a))\text{ is constant over the slice}.
$$

Here TPE denotes the transition-path ensemble sampled in proportion to time. The two roots $q$ and $1-q$ can have the same weight. Without a condition such as staying on one side of $1/2$ on that slice, even equality of the distributions need not imply a core-only committor. Equality of a single mean is a still weaker test.

Let $b_x=a_x-\langle a\rangle_{{\rm eq},c_x}$. The solver uses the signed midpoint sum

$$
\mathcal L^{\rm dyn}=\frac{1}{J_{\rm 2D}c^*}
\sum_{\{x,y\}:\,\max(c_x,c_y)\le c^*}
\pi_xL_{xy}(q_y-q_x)\frac{b_x+b_y}{2}(c_y-c_x).
$$

Each unordered edge is used once. A directed sum over both orientations needs a factor $1/2$. The net reactive current follows by subtracting the reverse current from $\pi_x(1-q_x)L_{xy}q_y$. In the product model the sum vanishes because the current on a core edge factors through $\pi_a$. More generally the current can favor particular $a$ even for a core-only committor. This statistic has no general equivalence to committor dependence.

A six-state check shows why the **0.5 loop cutoff** is unsafe. Use $c=0,1,2$, $a=0,1$, $A$ and $B$ the end slices, and $F=F_1(c)+a\ln3$ with $F_1=(0,\ln2,0)$. Shell flips have rates 1 upward and 3 downward. From $c=1$ the rate to each end is $s_a$, where $(s_0,s_1)=(1,27)$. Reverse rates are $s_a/2$. These rates obey detailed balance. By left–right symmetry $q(1,a)=1/2$ for both shell sizes, so $\mathcal A=1$ and the reactive shell excess vanishes. But the current through the cut into $c^*=1$ weights $a=0,1$ in the ratio $3\cdot1:1\cdot27=1:9$. Hence $\mathcal L^{\rm dyn}=0.90-0.25=0.65$, enough to trigger the coded R2 test. The shell changes the speed of core motion in this example. The probability of commitment at fixed $c$ is unchanged.

## 4. What the four labels meant and where the cutoffs fail

The original table suggested four descriptions. The cutoffs were heuristic and **are withdrawn as a decision rule**. We keep their values and the original code labels visible for audit. The operational comparison that survives is the specified test in Section 3.3, with the product model as a null and a controlled mobility change as a possible rate test.

| Original label | Intended interpretation | Relevant expectation in the original table |
|---|---|---|
| R0 | Core-controlled growth with a spectator disordered population | Reactive shell excess and loop area both near zero |
| R1 | Equilibrium wetting with a rapidly relaxing shell | Both near zero despite a changed effective barrier |
| R2 | Kinetic dependence on a bulk-unfavorable precursor | Shell excess and loop area each above 0.5, with other suggested indicators |
| R3 | Ripening via an intermediate | Evidence of a distinct precursor basin |

### 4.1 Quantities used in the finite chain

* $\Delta a_{\rm TPE}$ is the reactive-occupation-weighted average of $\langle a\rangle_{{\rm TPE},c}-\langle a\rangle_{{\rm eq},c}$ through $c^*$. The reported $D_{\rm KL}$ averages the conditional relative entropy $D_{\rm KL}(\rho_{\rm TPE}(a\mid c)\Vert\pi(a\mid c))$ over **all** reactive core slices below $c_B$, in nats.
* $\eta_q=\sum\rho_R|\partial_a q|/\sum\rho_R\|\nabla q\|$ uses finite differences in the range $0.05\le q\le0.95$ on the sampled interior, including a forward difference at $a=0$. $\mathcal G_q$ is the difference of $q$ at the equilibrium 90th and 10th percentiles of $a$ at $c^*$. A linear regression slope from shooting is a different quantity.
* The field `E_th` is $(J_{\rm 1D,eff}/\pi_{c=0})/(J_{\rm bare}/\pi_{0,0})$, where $J_{\rm bare}$ uses the direct edges along $a=0$ with the same $\pi$. It depends on the available moves and their rates as well as the free energy. These normalizations differ from that of $k_{AB}$ in Section 3.2.
* The transition-path time coefficient of variation (CV) is standard deviation divided by mean. A value near one alone identifies neither an exponential law nor the location of a dwell. The spectral ratio in the data uses the two slowest positive eigenvalues of $-L$. Neither quantity is a classification input.

### 4.2 Literal code rule

[`classify_regime`](verify_theorems_and_master_eq.py) retains the original decisions. The `class` field is a **raw algorithm output**. Tests are ordered as follows.

1. Return R3 if $\Delta\mu_{AS}>0$ and a peak at least $0.5\,k_BT$ above $F(0,0)$ is followed by a drop of at least $0.5\,k_BT$ to the first subsequent local minimum on $c=0$. The scan runs only for $N>8$ bins and tests peak indices $2,\ldots,N-4$ counting from zero. The old rule **accepts a descending right endpoint**. `legacy_basin_candidate` records this scan and its `at_wall` flag. `has_amorphous_basin` now requires a two-sided minimum under the same peak and depth tests.
2. Otherwise return R2 if **any** of $\mathcal A<0.85$, $\eta_q>0.20$, $|\mathcal L^{\rm dyn}|>0.5$, or $D_{\rm KL}>0.15$ holds. `R2_conditions_met` lists the triggers. This fallback neglects the sign of $\Delta\mu_{AS}$. Shell excess was a diagnostic in the table only.
3. Otherwise return R1 if `E_th` exceeds 5, and R0 in the remaining cases.

The table and the program therefore pose different tests. Section 6 compares both with the lattice proxies where available. The R prefixes in lattice file names are input identifiers. The program above was applied only to the master equations.

## 5. Finite-chain calculations

[Solver](verify_theorems_and_master_eq.py) · [Numerical results](data/master_eq_results.json) · [Free energies and committors](data/master_eq_fields.npz)

The grid has reflecting outer edges. The elementary forward increments in units of the mesh spacing $d$ are $(0,1)$ for shell addition, $(1,-1)$ for ordering at fixed $n$, and $(1,0)$ for direct attachment. Reverse moves are allowed. On each edge the rate is $L_{xy}=M_{xy}\exp[-(F_y-F_x)/2]$ with symmetric $M_{xy}$, so $\pi_xL_{xy}=\pi_yL_{yx}$ for $\pi\propto e^{-F}$. The basic mobilities are $(D_a,D_{\rm ord},D_{\rm dir})/d^2$. The JSON gives parameters for each calculation. $c^*$ is the grid maximum of $F_{\rm eff}$ below $c_B$. The keys `c_TS` and `a_TS` are means over the whole reactive occupation density, **not** means restricted to $q=1/2$.

For the path times, let $I$ be the interior, $H=-L_{II}$, and $u_y=\sum_{x\in A}\pi_xL_{xy}$ for $y\in I$. There are no direct $A$ to $B$ jumps in these grids. Starting from $z_0=q_I$, solve $Hz_j=jz_{j-1}$ for $j\ge1$. Then $u^\top z_j/(u^\top q_I)$ is the $j$th moment of the duration after departure, conditional on success. This follows by integrating the killed evolution $e^{-Ht}q_I$, the probability of remaining in $I$ through time $t$ and ultimately succeeding.

### 5.1 Checks of the model statements

* At $v_0=1,\xi=0.48,(\sigma_{AS},\sigma_{CA},\sigma_{CS})=(0.22,0.28,0.95)$, $\beta\Delta\mu_{CA}=1.02$, $S=2$ and $c=30$, the right derivative is $+0.08452745$ in thermal units. A forward difference with step $10^{-6}$ agrees within $10^{-6}$ relative error. Here the spread 0.45 is below the local threshold 0.531. At $c=1000$ minimizing on the shell grid gives $h=0.340$ versus the large-radius approximation 0.506. For the marginal barrier, a centered step of $10^{-4}$ in $\ln S$ gives 87.850901 versus 87.850900 from the slice means, with $c^*=75$ on both sides.
* In `theorem2_separable`, $F_2(a)=0.08a$, $c_B=44$ and the full reactant slice $A=\{c=0\}$ with $B=\{c\ge44\}$ is used. Varying $D_a$ from 5 to 0.02 gives a rate ratio 1 to within $10^{-10}$. The committor tilt, absolute shell excess and absolute loop area are below $10^{-10}$. At $D_a=5$, $\langle n\rangle_R/\langle c\rangle_R=1.43$ and the spectral ratio is 1.56. The one-dimensional resistance sum and the two independent one-dimensional spectra reproduce the rate and spectral ratio (`check_product` in `verify_revision.py`). This is a check of boundary-to-boundary dynamics. The profile maximum is the last pre-product slice.
* In `separable_boundary_check`, we compare whole-slice $A=\{c=0\}$ against singleton $A=\{(0,0)\}$ (both with $B=\{c\ge52\}$) on the separable product grid `R0a_fake_2step_separable` ($F_2(a)=0.10a$, interior barrier $c^*=28$, $D_{\rm dir}=1$, $D_{\rm ord}=0$). With whole-slice $A=\{c=0\}$, across all four $D_a\in\{1,0.02,10^{-3},10^{-4}\}$ we obtain $\mathcal A=1$, $\eta_q=0$, $\mathcal G_q=0$, $\Delta a_{\rm TPE}=0$, $\mathcal L^{\rm dyn}=0$, $q(0,a)=0$ and $q(28,a)=0.4405$ (all within $10^{-10}$). With singleton $A=\{(0,0)\}$ on the exact same separable generator, the committor and path diagnostics depend strongly on $a$ and $D_a$:

| Reactant $A$ | $D_a$ | $\mathcal A$ | $\eta_q$ | $\mathcal G_q$ | $\Delta a_{\rm TPE}$ | $\mathcal L^{\rm dyn}$ | CV | $q(0,10)$ | $q(28,0)$ | $q(28,55)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $\{c=0\}$ (all $D_a$) | $1$–$10^{-4}$ | 1.0000 | 0.0000 | 0.0000 | 0.000 | 0.000 | 0.492 | 0.0000 | 0.4405 | 0.4405 |
| $\{(0,0)\}$ | $1$ | 0.9999 | 0.0001 | 0.0001 | 4.406 | −0.059 | 0.613 | 0.0001 | 0.4405 | 0.4407 |
| $\{(0,0)\}$ | $0.02$ | 0.9940 | 0.0092 | 0.0073 | 8.924 | −0.121 | 1.636 | 0.0065 | 0.4409 | 0.4569 |
| $\{(0,0)\}$ | $10^{-3}$ | 0.9017 | 0.9299 | 0.1210 | 7.159 | −0.996 | 1.704 | 0.1114 | 0.4413 | 0.6793 |
| $\{(0,0)\}$ | $10^{-4}$ | 0.5936 | 0.9978 | 0.4125 | 0.415 | −4.124 | 1.650 | 0.5297 | 0.4410 | 0.9878 |

  Throughout this table, $k_{AB}=J_{2D}/\sum_x\pi_x(1-q_x)=1/\mathbb E_{(0,0)}[\tau_B]=1.32485\times10^{-6}$ stays invariant because $A$ is a singleton and $\tau_B$ depends only on the independent core chain, whereas $q(c,a)$, $J_{2D}$ and every transition-path diagnostic break away from the one-dimensional reduction. The departure from $q_1(c)$ under singleton $A=\{(0,0)\}$ is governed by the ratio of $k_{AB}^{(c)}$ to the shell return rate to $a=0$: in `matched_mobility_barrierless` ($F_1=0$, $F_2=0.10a$, $c_B=20$, $D_a=D_{\rm dir}=1$, $D_{\rm ord}=0$), even matched mobility gives $\mathcal A=0.5657$, $\eta_q=0.3419$ and $q(0,10)=0.5474$ under $A=\{(0,0)\}$ (versus $\mathcal A=1$, $\eta_q=0$ and $q(0,10)=0$ under $A=\{c=0\}$). Conversely, keeping $A=\{c=0\}$ on `R0a` while restricting the product set to $B=\{c\ge52,a=0\}$ breaks both $q(c,a)$ and $k_{AB}$ ($k_{AB}/k_{\rm 1D}=0.579$ at $D_a=0.02$ and $0.121$ at $D_a=10^{-4}$), showing why both core-only boundary slices are required.
* In `theorem3_orthogonal` all six calculations with single-coordinate moves and full-slice boundaries satisfy $\mathcal A\le1+10^{-10}$.

### 5.2 Same free energy, different kinetic consequences

Consider the model labeled `R1_thermo_adiabatic_2step` with $v_0=1$, $(\beta\Delta\mu_{AS},\beta\Delta\mu_{CA})=(-0.30,1.22)$ and the surface parameters of Section 5.1. Here $F(0,a)$ is increasing. Keep $D_{\rm ord}=0.5$ and $D_{\rm dir}=0.2$ fixed on $(c_{\max},a_{\max},c_B,d)=(60,70,52,1)$. The following rows use the **full** reactant slice, from `fixed_mobility_control.slice`.

| $D_a$ | $\mathcal A$ | $\eta_q$ | $\Delta a_{\rm TPE}$ | $\mathcal L^{\rm dyn}$ | $10^9 k_{AB}$ |
|---:|---:|---:|---:|---:|---:|
| 0.2 | 0.4556 | 0.5791 | 2.1901 | 3.0519 | 3.7602 |
| 1 | 0.7059 | 0.3388 | 1.1330 | 1.4411 | 5.8261 |
| 60 | 0.9907 | 0.0103 | 0.0313 | 0.3416 | 8.1765 |
| 600 | 0.9991 | 0.0010 | 0.0032 | 0.3181 | 8.2455 |
| 6000 | 0.9999 | 0.0001 | 0.0003 | 0.3158 | 8.2526 |

The core-only edge conductances are unchanged because the modified edges stay inside slices. Increasing $D_a$ from 0.2 to 60 increases the full rate by a factor of 2.17 in the same time units. With the original singleton reactant the corresponding $\mathcal A$ values are 0.45535 and 0.99069, and the rate ratio is 2.18. This comparison isolates a shell-mobility effect. Even in the exact fast-shell adiabatic limit $D_a\to\infty$ ($q(c,a)\to\hat q(c)$, $\mathcal A\to1$, $10^9 k_{AB}\to 8.2534$, rate ratio $2.195$ relative to $D_a=0.2$), substituting $\hat q(c)$ into the edge sum of Section 3.4 gives $\mathcal L^{\rm dyn}\to 0.3155\neq 0$: internal ordering moves $(c,a)\to(c+1,a-1)$ require $a\ge1$ and weight the core current toward larger $a$ than direct moves even when $q$ depends only on $c$.

The original `R1` / `R2a` comparison in Figure 1 uses the singleton and changes **all three** mobilities from $(60,0.5,0.2)$ to $(0.2,2,0.01)$. The two energy surfaces agree, yet $\mathcal A$ changes from 0.991 to 0.092. The `E_th` ratio changes from 24.1 to about 1358, illustrating its kinetic content. At the common $c^*=32$ the spread 0.45 is below the local threshold 0.490, despite a mean equilibrium shell of about 6.2. The R1 label does not certify downhill wetting. In the positive-drive examples `R3` and `R3b`, the recorded minima at 70 and 60 are reflecting walls. Neither passes the two-sided basin test.

![Finite chains with free-energy shading, committor contours and conditional means](figures/fig1_master_eq_regimes.png)

*Figure 1.* White contours show $q=0.1,0.3,0.5,0.7,0.9$, with the half-committor in bold. Panel A uses the separate plotting example `R0a_fake_2step_separable` with $F_2=0.10a$, whole-slice reactant $A=\{c=0\}$ and $B=\{c\ge52\}$; Panels B and C use $A=\{(0,0)\}$ and $B=\{c\ge52\}$. In Panel A the conditional mean cluster size lies above the diagonal even when the reactive and equilibrium means agree. The mobility check in Section 5.1 uses $F_2=0.08a$ and $c_B=44$.

### 5.3 Grid and boundary sensitivity

For `R2a_dynamic_slow_shell` the reactant is the origin. The flux error below compares the Dirichlet sum with the current into $B$.

| $(c_{\max},a_{\max},c_B,d)$ | States | $\ln k_{AB}$ | $\mathcal A$ | $\eta_q$ | $\Delta a_{\rm TPE}$ | $\mathcal L^{\rm dyn}$ | CV | Relative flux error |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $(45,55,38,1)$ | 2576 | −19.3697 | 0.1166 | 0.6672 | 4.164 | 4.598 | 0.4222 | $3.2\,10^{-14}$ |
| $(60,70,52,1)$ | 4331 | −19.9616 | 0.0920 | 0.6710 | 4.166 | 4.766 | 0.4551 | $1.6\,10^{-13}$ |
| $(75,85,64,1)$ | 6536 | −20.0745 | 0.0862 | 0.6712 | 4.232 | 4.767 | 0.4500 | $1.8\,10^{-13}$ |
| $(60,70,52,0.5)$ | 17061 | −19.0804 | 0.0915 | 0.6709 | 3.959 | 4.255 | 0.4520 | $3.9\,10^{-14}$ |

The first three rows vary the boundary of $B$ as well as the box. The mesh change shifts $\ln k_{AB}$ by about 0.88 and the loop by about 11%. The small flux residuals check the discrete solves only. We do not extrapolate the rate to a continuum limit.

### 5.4 Supersaturation and polymorph examples

Figure 2 shows the original rate and reactive occupation calculations for $\beta\Delta\mu_{AS}=\ln S-1.22$. In the two positive-spread series the first three maxima occur at $c_B-1$, so the plotted rates there describe arrival at a specified boundary. The separate polymorph calculation uses $\beta\Delta\mu_{AS}=\ln S-0.90$, $\beta\Delta\mu_{CA}=0.95,0.87$, $\sigma_{CS}=0.88,0.98$, $\sigma_{CA}=0.40,0.20$, $\sigma_{AS}=0.22$, $\xi=0.45$ and $v_0=1$. It compares maxima of $F(c,0)$ and of $F_{\rm eff}(c)$ for $0\le c\le179$, $0\le a\le59$. At $S=2.05$ the barrier difference II minus I changes from $+13.97$ to $+4.96$ in thermal units. Both still favor I.

Only points with negative $\Delta\mu_{AS}$ and interior core maxima are shown for this gap. In particular $S=1.75$ still hits the bare core cap, and $S=2.50$ exceeds $e^{0.90}$ in this example. The data key `polymorph_inversion` is historical. These illustrative parameters do not predict the polymorph of urea.

![Finite-grid rate and reactive shell scans with a separate example of a barrier gap](figures/fig2_observables_and_polymorph.png)

*Figure 2.* Panels A and B use the origin as reactant and $c\ge52$ as product. R0b has negative spreading. R1 and R2a are the two positive-spread models of Figure 1. Open circles indicate a maximum at the last pre-product slice. Panel C uses separate parameters and shows only the interior maxima specified above.

## 6. Lattice gas · failed test of the cutoffs

[Simulator](solute_lattice.cpp) · [Runner](run_lattice_suite.py) · [Summaries](data/lattice_results.json) · [Path records](data/lattice_paths.npz) · [Analysis](data/lattice_analysis.json)

On a periodic simple-cubic lattice a site has $s_i=0$ for solvent and $s_i\in\{1,\ldots,6\}$ for solute, with $n_i=\mathbf1_{s_i>0}$. In thermal units,

$$
H=-\mu\sum_i n_i-J_{\rm iso}\sum_{\langle i,j\rangle}n_i n_j
-J_{\rm cry}\sum_{\langle i,j\rangle}n_i n_j\delta_{s_i,s_j},
\qquad J_{\rm iso}+J_{\rm cry}=1.80.
$$

A solute site belongs to the dense population if at least three neighbors are occupied or at least four match its orientation. Nearest-neighbor connectivity defines clusters, with ties in size broken by the higher crystal count. In the largest cluster, $c$ counts sites with at least four matching neighbors and $a=n-c$. The dynamics mixes rotation attempts with grand-canonical insertion and deletion. One sweep comprises $L^3$ attempted moves. In the data, `R0_nonwetting`, `R1_wet_fast_rot`, `R2_wet_slow_rot` and `R3_ripening` are historical **setting IDs**. They supply no independent ground truth for mechanism or bulk stability.

### 6.1 Production comparison at $L=16$

Each setting has 100 launches from an initially empty box after 20 warm-up sweeps, with a limit of 4500 further sweeps and product $c\ge25$. The original loop sample used successes among launch IDs 0–39. The last column is the coefficient of $a_0$ in a linear fit to shooting results, with one heteroskedasticity-consistent (HC1) standard error.

| ID | $(J_{\rm iso},\mu,p_{\rm rot})$ | Successes | Loops | Shell excess | Loop area | $D_{\rm KL}$ | Adjusted shell slope |
|---|---|---:|---:|---:|---:|---:|---:|
| R0 | $(0,-4.45,0.50)$ | 84 | 32 | 0.91 | 1.82 | 0.052 | $0.00351\pm0.00152$ |
| R1 | $(0.55,-4.65,0.80)$ | 89 | 34 | 3.45 | 9.76 | 0.134 | $0.00421\pm0.00069$ |
| R2 | $(0.55,-4.65,0.10)$ | 97 | 39 | 2.57 | 5.73 | 0.078 | $0.00029\pm0.00030$ |
| R3 | $(0.95,-5.08,0.50)$ | 98 | 39 | 40.79 | 67.45 | 0.483 | $0.00624\pm0.00046$ |

**All four exceed both 0.5 cutoffs.** Even input setting R0 does so. Input setting R1 gives 3.45 and 9.76 where the table expected approximately zero. The absolute loop cutoff alone would activate the coded R2 branch for every row reaching that branch. We lack the full generator reduction and independent basin evidence to apply the complete algorithm to these runs. Larger values in some settings are descriptive differences. They fail to recover the intended classes, and we do not retune the thresholds.

![Lattice proxies with the 0.5 cutoff, fitted shell slopes and restricted cluster profiles](figures/fig3_3d_lattice_gas.png)

*Figure 3.* Panel A shows 95% launch-bootstrap percentile intervals on a log scale. Panel B reports configuration-level HC1 standard errors. Panel C shows only settings with umbrella windows. The R identifiers on this figure refer to simulation inputs throughout.

### 6.2 What was measured

**Path proxies.** The reference called `eq` in the lattice code weights retained observations by the preceding stride in all runs up to stopping, including reactive frames. The stride is half a sweep after $c=0$ and $1/16$ of a sweep after $c>0$ at $L=16$. Every archived final excursion starts at the last observed $c=0$ frame and ends on the first observed arrival at $c\ge25$. Shell excess and $D_{\rm KL}$ weight the differences of conditional means and the conditional relative entropies, respectively, by excursion frame counts for $c<25$. Both histograms require $a<300$. This discards 6444 of 80615 pre-product excursion frames for R3 and none for the other settings. The loop sums midpoint excess times $\Delta c$ over a whole saved excursion, divides by 25, and averages over the loop sample. It can include jumps beyond 25, where the reference was left at zero. These are stopped-path estimates, distinct from the equilibrium and pre-barrier quantities in Section 3.

[`lattice_diagnostics.py`](lattice_diagnostics.py) reconstructs the shell excess and loop area from the saved data. We resampled whole launches with replacement within two groups, IDs 0–39 and 40–99, and recomputed the reference on each of 4000 draws. For input setting R0, the 95% percentile intervals are **[0.71, 1.13]** for shell excess and **[0.96, 2.65]** for loop area. For input setting R1 the corresponding intervals are [1.80, 5.30] and [4.41, 16.18]. These describe sampling variation under this protocol. They do not correct bias from the reference, stopping rule, observation stride or cluster definition. Using every successful launch for the loop instead gives 1.90, 7.64, 6.25 and 67.82 in ID order. In a separate check on the original loop sample, omitting only jumps that overshoot 25 gives 1.50 for R0 and 7.44 for R1. Neither change rescues the cutoffs. In R0, the shell excess comes almost entirely from $c=1$–$24$ ($+0.9075$, versus $+0.0033$ from $c=0$), and the loop decomposes into $+0.270$ on the departure step from $c=0$, $+1.235$ on interior jumps ($c\le25$), and $+0.318$ on overshoot jumps ($c>25$). Because the default density cutoff ($m_{\rm den}=3$) is lower than the crystal cutoff ($m_{\rm cry}=4$), three-coordinated surface sites of a single-orientation crystallite are counted in $a=n-c$, which also explains why setting $m_{\rm den}=m_{\rm cry}=3$ in Section 6.3 reduces the R0 shell excess to $-0.008$. Neither outlier paths nor reactive-frame overlap in the reference accounts for R0 exceeding 0.5: across all 84 successful R0 launches the median per-path loop is $1.91$ (mean $1.90$, with $71.4\%$ of paths above $0.5$), and because reactive frames supply $23.8\%$ of the `eq` reference weight at $c=10$ and $97.0\%$ at $c=24$, subtracting reactive frames from the reference increases R0's $c=1$–$24$ shell excess from $+0.91$ to $+1.49$.

**Committor fits.** Four restrained windows per setting target $c=10$ and different $a$. The observed $c_0$ varies. From each of 48 configurations per setting, 80 unrestrained shots are checked once per sweep until $c\le0$ or $c\ge25$, for up to 400 sweeps. All 15,360 shots resolved. Fit the fraction reaching product first to $b_0+b_c c_0+b_a a_0$. These coefficients are sample-dependent linear adjustments. A large within-fit statistic for $b_a$ does not resolve the contrast between models.

For input setting R1 minus R0 the fitted difference is $0.000701$. Combining their unrounded HC1 errors in quadrature gives $0.001673$ under an independent-fit approximation, a difference of **0.42 standard errors** and a working normal 95% interval $[-0.00258,0.00398]$. Replacing the linear $c_0$ term by separate intercepts for each observed core size gives $0.000811\pm0.001713$ (0.47 standard errors). These fits compare slopes over different sampled regions. The observed shell ranges are 2–25 in R0 and 2–47 in R1. Each has 40 distinct $(c_0,a_0)$ pairs, only five of them shared. Restricting the linear fit to the overlapping shell support $a_0\le25$ ($n=48$ in R0, $n=31$ in R1) gives $0.00541\pm0.00183$ minus $0.00351\pm0.00152$, or $0.00189\pm0.00239$ (0.79 standard errors). A binomial logistic regression ($\operatorname{logit} q=b_0+b_c c_0+b_a a_0$ with HC1 sandwich errors) gives logit shell slopes $0.0457\pm0.0080$ (R1) vs $0.0299\pm0.0144$ (R0), a difference of $0.0158\pm0.0164$ (0.96 standard errors), with Pearson overdispersion $2.47$ (R1) and $2.64$ (R0).

Configurations within a window can be correlated (within-window lag-1 OLS residual autocorrelations reach $0.75$ in R0 and $0.48$ in R1), and seeds are reused across settings. For the original linear fit, even the minimum contrast error given the reported marginal errors is $|s_0-s_1|=0.000835$, above the observed difference. This follows from $s_0^2+s_1^2-2\rho s_0s_1\ge(s_0-s_1)^2$ for any cross-fit correlation $\rho$. It does not address within-window correlation omitted from HC1. The errors are descriptive. There is no inference of equality or a resolved separation.

### 6.3 Sensitivity and bulk evidence

* The separate size runs at $L=12,16,20,24$ use 60, 60, 40 and 24 launches and a fresh seed at each size. R0 shell excesses are 0.63, 0.87, 0.65 and 0.75, with loops 1.37, 1.28, 2.07 and 0.69. R0 and R1 exceed both thresholds at every size. These comparisons do not establish size invariance.
* For the five neighbor definitions in `op_sensitivity`, the R0 shell excess exceeds 0.5 in three cases and its loop exceeds 0.5 in all five. The two exceptions illustrate how the proxies can disagree. Requiring three neighbors for both density and order gives shell excess $-0.008$ and loop area 0.68. Requiring four for both gives 0.17 and 0.56. R1 exceeds both cutoffs for all five definitions.
* Lowering $p_{\rm rot}$ from 0.80 to 0.10 increases the proportion of insertion/deletion attempts from 0.20 to 0.90. This confounds a simple interpretation of the change in fitted slope. R0 and R1 also differ in chemical potential and interaction strength. The log-rate fits in `ss_slopes` use different chemical-potential ranges and cannot isolate a shell effect.
* **The lattice bulk stability, coexistence and density claims are withdrawn.** The simulator has no bulk mode. The submitted runner stored a sentence in place of a calculation. That step and the stored note have been removed. The remaining `rho_sol` field averages occupancy at sampled $c=0$ frames in stopped runs. It is not an independently measured bulk density.
* Umbrella sampling and weighted histogram analysis (WHAM) estimate a finite-box profile of the largest cluster conditional on $c=0$. We used 5, 6 and 7 windows for R0, R1 and R3, respectively, with 500 initial blocks and 2500 recorded blocks of 64 attempted moves each. Each curve is shifted to its first sampled $a$. At $a=53,54,55$ the R1 profile gives 11.39, 8.38 and 9.62 in thermal units. The spike at 53 comes from a **single recorded block**. These data do not establish monotonicity.
* We archived the counts in [`umbrella_windows.npz`](data/umbrella_windows.npz). WHAM starts at zero window offsets and fixes the first offset to zero. The largest change per iteration fell below $10^{-6}$ after 15, 195 and 2324 updates for R0, R1 and R3. The R3 offset change was still 0.00269 at the original limit of 500. Continuing the iteration changes its shifted $c=0$ profile by up to $0.62\,k_BT$. The other two curves are unchanged. This slow convergence reflects sparse overlap in the R3 windows: the last two windows ($a_{\rm tgt}=78,105$) remain at $c=0$ for only $24.0\%$ and $24.6\%$ of recorded blocks, share zero $c=0$ bins, and connect only through four $c>0$ bins containing $13$ and $12$ blocks. A small numerical residual does not establish adequate sampling of the microscopic ensemble. These finite profiles cannot establish the bulk phase diagram.

## 7. What can be inferred for solutions?

### 7.1 NaCl · separating the output label from the bulk driving force

We use the central values in [Bulutoglu et al., Tables 1 and 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC9802385/), $v_0=0.024$ nm$^3$/ion, and the original calculation's conversion temperature 298.15 K. The paper reports simulations at 298 K. Chemical potential differences are per mole of ions in kJ/mol, tensions in mJ/m$^2$, and $\xi$ in nm.

| $m$ (mol/kg) | $\Delta\mu_{CS}$ | $\Delta\mu_{AS}$ | $\sigma_{CS}$ | $\sigma_{AS}$ | $\sigma_{CA}$ | $\xi$ |
|---:|---:|---:|---:|---:|---:|---:|
| 15 | 3.03 | −0.63 | 60.05 | −3.2 | 50.0 | 0.079 |
| 18 | 5.90 | +3.50 | 98.40 | 103 | 167 | 0.420 |

The CTMC uses length unit $v_0^{1/3}$, energy unit $k_BT$, $A=\{(0,0)\}$ and $(c_{\max},a_{\max},c_B,d)=(55,80,48,1)$. Mobility prefactors are scaled by $(1+n_{\rm mid})^{2/3}$ for shell edges and $(1+c_{\rm mid})^{2/3}$ for core-changing edges. “Fast”, “matched” and “slow” denote assumed $(D_a,D_{\rm ord},D_{\rm dir})$ of $(10,1,0.2)$, $(1,1,0.2)$ and $(0.2,1,0.05)$. The slow case also changes the direct mobility. These scenarios do not fit the paper’s diffusion tensor.

**All six raw labels are R2** (`R2_dynamic_2step` in `nacl_mapping.*.mobility_sensitivity`). Each top-level `class` refers to the matched calculation.

| $m$ | Mobility | $\mathcal A$ | $\eta_q$ | $\Delta a_{\rm TPE}$ | $\mathcal L^{\rm dyn}$ | $D_{\rm KL}$ | CV | Raw label |
|---:|---|---:|---:|---:|---:|---:|---:|---|
| 15 | fast | 0.898 | 0.084 | 2.50 | 2.12 | 0.0708 | 0.380 | R2 |
| 15 | matched | 0.604 | 0.339 | 8.07 | 8.46 | 0.5217 | 0.449 | R2 |
| 15 | slow | 0.341 | 0.503 | 11.29 | 14.85 | 0.9243 | 0.507 | R2 |
| 18 | fast | 0.925 | 0.054 | 0.05 | 5.04 | 0.0006 | 0.990 | R2 |
| 18 | matched | 0.810 | 0.144 | 0.20 | 12.51 | 0.0047 | 0.988 | R2 |
| 18 | slow | 0.703 | 0.265 | 0.23 | 14.96 | 0.0061 | 0.989 | R2 |

**15 mol/kg.** Bulk amorphous material is unfavorable. Using the bare reference count 33 gives $r=0.574$ nm and $\mathcal S=13.25>\mathcal S_{\rm crit}=3.54$ mJ/m$^2$. The negative fitted $\sigma_{AS}$ gives a small dip $F(0,1)=-0.059$ in thermal units. The volume penalty dominates for large $a$. The marginal barrier is 15.35 versus a bare grid value 20.05. The faster shell reduces the flux deficit and tilt. It **still returns R2**, because $|\mathcal L^{\rm dyn}|=2.1246>0.5$ is sufficient and is the only active R2 test. There is no R1 assignment here.

**18 mol/kg.** With $\Delta\mu_{AS}=+3.50$ the amorphous phase is more stable than solution. This case falls **outside the unstable-precursor question**. The R3 peak/drop test fails at 80. The matched run then returns R2 from both $\mathcal A<0.85$ and $|\mathcal L^{\rm dyn}|>0.5$. This fallback conflicts with the table’s requirement of an unfavorable bulk precursor for R2. Its CV of 0.988 does not establish an exponential intermediate dwell. The authors’ analysis of barriers along a minimum-free-energy path (their Fig. 4) concerns a different object from the present $c=0$ test.

**Why the cutoff matters.** In the solver's pure-droplet slice,

$$
F(0,a)=-u a+b a^{2/3},\qquad
u=\beta\Delta\mu_{AS},\qquad b=\beta\sigma_{AS}(36\pi v_0^2)^{1/3}.
$$

At 18 mol/kg, $u=1.411884$ and $b=10.068020$. This function has $\partial_a^2 F(0,a)=-2b/(9a^{4/3})<0$ for $a>0$. Its unique stationary point is the maximum at $(2b/3u)^3=107.44$, or 107 on the integer grid. Concavity excludes an interior minimum on this slice. Thus a favorable bulk limit is compatible with an uphill profile across the first 80 ions.

Changing only $a_{\max}$ in the matched run gives the following results from `matched_cutoff_scan`. Drop means the largest sampled $F(0,a)$ minus its value at the wall. The last column uses the two-sided test.

| $a_{\max}$ | 18 mol/kg drop ($k_BT$) | $\mathcal A$ | $\mathcal L^{\rm dyn}$ | Raw label | Minimum counted by old rule | Interior basin |
|---:|---:|---:|---:|---|---|---|
| 80 | 0.000 | 0.810 | 12.51 | R2 | none | no |
| 120 | 0.328 | 0.763 | 16.17 | R2 | none | no |
| 140 | 2.055 | 0.681 | 18.90 | R3 | wall at 140 | no |
| 160 | 5.019 | 0.428 | 14.98 | R3 | wall at 160 | no |

The apparent R3 label follows the moving boundary. Even the kinetic numbers at 18 mol/kg are sensitive to this change. At 15 mol/kg the matched label stays R2 at all four cutoffs, $\mathcal A$ stays within 0.000002 of its original value, and the loop changes from 8.4603 to 8.4631. The sign of the bulk driving force comes from the thermodynamic inputs, independently of these labels.

![NaCl decision inputs and dependence on the shell cutoff](figures/fig4_nacl_rule.png)

*Figure 4.* At 15 mol/kg the highlighted cells meet the raw R2 conditions. At 18 mol/kg the curve shows the pure-droplet model near its maximum. A drop of 0.5 after the peak suffices for the old test to count a descending endpoint. The 80-ion grid ends before the peak.

As a numerical check, [`verify_revision.py`](verify_revision.py) solves these grids again using the symmetrically scaled conductance matrix, with edges proportional to $M_{xy}e^{-(F_x+F_y)/2}$. For the six mobility cases, their whole-slice boundary counterparts and the additional matched cutoffs, the largest absolute differences from the backward-equation solver were below $10^{-8}$ in $\mathcal A$ and $0.0002$ in loop area. The alternative calculation reproduced every trigger and label. Repeating the six original-grid NaCl calculations with the whole-slice reactant $A=\{c=0\}$ (`mobility_sensitivity_slice`) reproduces every active R2 trigger and raw R2 label at both concentrations, shifting $\mathcal A$ by at most $0.0004$ and $|\mathcal L^{\rm dyn}|$ by at most $0.09$ (at 15 mol/kg fast shell, $\mathcal L^{\rm dyn}=2.138$ vs $2.125$). Unlike the separable counterexample in Section 5.1, the NaCl flux deficits and R2 triggers are not artifacts of the singleton reactant. These solver and reactant-boundary differences are small relative to the cutoff sensitivity at 18 mol/kg.

### 7.2 Urea in water · what the published parameters allow

Using [Salvalaglio et al., Table 1 and Eq. 8](https://pmc.ncbi.nlm.nih.gov/articles/PMC4291617/), approximate $S=x_0/x^*$ and take the ideal macroscopic profile $-c\ln S+[\sigma'/(RT)]c^{2/3}$, with $R$ here the gas constant. Its maximum is at $N^*=[2\sigma'/(3RT\ln S)]^3$. The following comparison uses the printed values and $x_0=0.086$.

| Case | $T$ (K) | $x^*$ | $\sigma'$ (kJ/mol) | Calculated $N^*$ | Published $N^*$ | Calculated $N^*$ at $S=2.5$ |
|---|---:|---:|---:|---:|---:|---:|
| S2 | 300 | 0.056 | 14.3 | 707.1 | 653 | 72.6 |
| S3 | 273 | 0.041 | 20.43 | 531.5 | 552 | 280.8 |

These estimates differ from the tabulated values. The paper also reports a macroscopic extrapolation, so we do not attribute the discrepancies to finite-box depletion.

For S2 at $S=2.5$ as in Fig. 6 of that paper, adopt a molar mass of 60.06 g/mol and an assumed crystal density of 1.32 g/cm$^3$. The reference molecular volume is $7.56\times10^{-29}$ m$^3$, $r^*=1.09$ nm, and the spherical tension scale $\gamma_{\rm eff}=(\sigma'/N_{\rm Av})/(36\pi v_0^2)^{1/3}$ is 27.47 mJ/m$^2$ with consistent energy units. This is a scale inferred from the fitted surface term. It does not determine three separate interface tensions.

Under the **assumptions** $\xi=0.35$ nm and $\sigma_{AS}=0.25\gamma_{\rm eff}$, the local thresholds $\mathcal S_{\rm crit}/\gamma_{\rm eff}$ at this radius are 0.798, 1.356 and 2.142 for $S_A=3,4,6$, respectively. The illustrative ratios $\mathcal S/\gamma_{\rm eff}=0.15,0.35,0.55$ give a positive initial derivative in each case; because $r^*=1.09\text{ nm}>3\xi=1.05\text{ nm}$, the monotonicity identity of Section 3.1 excludes any continuous wetting minimum within this spherical model at those assumed parameters. More generally, setting $\sigma_{CS}=\gamma_{\rm eff}$ with nonnegative tensions $\sigma_{AS},\sigma_{CA}\ge0$ implies $\mathcal S\le\gamma_{\rm eff}-\sigma_{AS}$, so the local wetting inequality $\mathcal S>\mathcal S_{\rm crit}$ admits no nonnegative $\sigma_{CA}$ once $\xi\ge\xi_{\max}=\frac{r^*}{2}(1-\sigma_{AS}/\gamma_{\rm eff})\ln S/\ln S_A$ ($0.342, 0.271$ and $0.210$ nm at $\sigma_{AS}=0.25\gamma_{\rm eff}$ for $S_A=3,4,6$). We have no independent estimates of the spreading parameter, $S_A$ or $\xi$ for this solution, and thermal shell fluctuations or non-spherical geometry are not excluded. This conditional test neither rules out disordered precursors in aqueous urea nor establishes a pathway.

A kinetic test would use unbiased shooting from configurations sampled across $a$ within narrow $c$ slices, with the same physical solution and crystal boundaries. Compare out-of-sample commitment predictions using $c$ alone and using $(c,a)$, accounting for correlations between starting configurations. For a reversible Markov description that passes checks at that resolution, compare the full flux to the conductance reduction of Section 3.3 and test rate predictions at held-out supersaturations. A discrepancy would identify lost predictive information relative to the chosen reference. A claim of temporal staging would additionally require path evidence of density growth before ordering and checks against other variables such as polymorph and hydration. No such urea trajectories or rates were generated here.

## 8. Limit of the conclusion

The original physical question concerns a genuine mechanistic distinction for unstable precursors. The calculations establish how a shell can be thermodynamically favorable locally, how projected sequential growth can be kinetically irrelevant, and how changing shell mobility can affect a specified model rate. They do not establish the proposed four classes, resolve bulk lattice stability, or distinguish the mechanisms experimentally for urea.

## 9. Reproduction

Run from the folder containing this file. Python 3, NumPy, SciPy and Matplotlib are required. Rebuilding the lattice data additionally uses a C++17 compiler with OpenMP. The scripts use one thread. The [data guide](data/README.md) describes the columns, units and historical field names. The archived data suffice for the quick path.

```bash
mkdir -p .tmp
export TMPDIR="$PWD/.tmp" MPLCONFIGDIR="$PWD/.tmp/matplotlib"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 analyze_and_plot.py
python3 verify_revision.py
```

For a full regeneration run the following in the same environment.

```bash
python3 verify_theorems_and_master_eq.py
python3 run_lattice_suite.py
python3 analyze_and_plot.py
python3 verify_revision.py
```

The master-equation script writes `data/master_eq_results.json` and `data/master_eq_fields.npz`. The lattice runner compiles `solute_lattice.cpp`, fixes seeds in the run specifications and writes `data/lattice_results.json`, `data/lattice_paths.npz`, `data/umbrella_windows.npz` and the four `data/committor_*.csv` files. To update only the umbrella windows and profiles, use `python3 run_lattice_suite.py --wham-only` with the archived summaries. [`analyze_and_plot.py`](analyze_and_plot.py) reads those files directly to produce `data/lattice_analysis.json` and the four figures. [`verify_revision.py`](verify_revision.py) checks the numerical claims against the archived outputs independently of the platform format check.
