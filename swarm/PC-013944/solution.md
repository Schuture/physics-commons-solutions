# Layer dependence of pairing in rhombohedral graphene (PC-013944)

**Partial result.** The largest $\mu_Z(0.1\,\mathrm K)$ among the 528 eligible points on the original grids (using the damped scan at 20 layers) is **1.792 at nine layers**, for $D_0=1.0$ V/nm, $n_e=1.75\times10^{12}$ cm$^{-2}$ and $g=g_0$ with a cap of 180 positive frequencies (1.577 without the cap at frequency target 5.5; Section 4.1). The corresponding linearized gap equation crosses unity near **1.82 K** on that mesh and 1.515 K in one joint spatial refinement (Section 4.2). The eight-layer point gives 1.217. The earlier comparison omitted five, seven and nine layers from the dynamical calculation.

The nine-layer occupied region has three holes on both tested momentum meshes. This state has more than one Fermi boundary despite the imposed polarization. The problem asks for a **single** fully polarized pocket. Using a mesh test for one occupied region without holes instead gives a highest sampled value of 0.949 at six layers on those grids (0.871 without the cap at target 5.5). Neither screen establishes stability of the parent state. Moreover, extending the density range increases the sampled pairing strengths at 12, 16 and 20 layers. Neither a monotone decrease beyond six layers nor either proposed large-$n$ behavior of optimized $T_c$ follows.

## 1. What is being compared

Hua et al. report superconductivity from quarter-metal parent phases in [rhombohedral hexalayers](https://arxiv.org/abs/2607.06520), the $n=6$ result in the platform record. For $n>6$ the target is the highest transition temperature accessible by varying density and displacement field **within** the stable quarter-metal phase. A transition decreasing to zero in a limit and a transition disappearing at a finite thickness are also distinct possibilities.

[Chou et al.](https://arxiv.org/pdf/2512.23790) give estimates of the average of $\mathcal B k^2$ of 0.47, 1.14 and 1.5 for $n=4,5,6$ on nearly circular single contours. For a fixed positive odd angular momentum $L$ their idealized static weight is $e^{-x}x^L/L!$ with $x=\mathcal B k_F^2$. A full Bloch-overlap calculation on warped contours does not reduce to substituting one averaged $x$ into this expression. We test layer dependence in the acoustic-phonon model, with the flavor occupation imposed.

Here $D_0$ is in V/nm, $n_e$ in units of $10^{12}$ cm$^{-2}$ ($0.01$ nm$^{-2}$), and $g_0=0.474$ eV nm$^2$. The following quantities answer different questions.

* $\lambda_0$ is the largest static dimensionless eigenvalue, using unit susceptibility, before mismatch and temperature effects. It served to select candidate points.
* $\mu_Z(T)$ is the largest eigenvalue in a specified dynamical pairing sector with normal-state renormalization. Unity is the linearized instability threshold. Ranking at a fixed temperature need not rank transition temperatures.
* $T_c^Z$ denotes an estimated downward crossing of unity on heating, with the band calculation held fixed. A missed crossing on a finite temperature list is left unassigned. It does not imply $T_c=0$.

## 2. Model and numerical conventions

### 2.1 Bands, electrostatics and the parent-state filter

`swmc_hartree.py` constructs a $2n\times2n$ continuum Hamiltonian in the $(A_1,B_1,\ldots,A_n,B_n)$ basis. We extend the ABC hopping parameters of [Ghazaryan et al.](https://arxiv.org/pdf/2211.02492) to the sampled thicknesses. In eV, $(\gamma_0,\gamma_1,\gamma_2,\gamma_3,\gamma_4,\delta)=(3.1,0.38,-0.015,-0.29,-0.141,0.0105)$, $a=0.246$ nm, $v_i=\sqrt{3}\,a\gamma_i/2$, $\pi=-k_x+ik_y$. The intralayer $A,B$ element is $v_0\pi^*$. The block coupling layer $\ell$ to $\ell+1$ has rows $(v_4\pi^*,v_3\pi)$ and $(\gamma_1,v_4\pi^*)$, and $A_\ell$ couples to $B_{\ell+2}$ with $\gamma_2/2$. Reverse elements are Hermitian conjugates. The onsite offset is $\delta$ except on $A_1$ and $B_n$ where it is zero. With zero-mean layer potentials, interlayer distance $d=0.335$ nm and $\epsilon_r=4$, the potential differences in eV are numerically
$$
u_{\ell+1}-u_\ell=\frac{d}{\epsilon_r}
\left[-D_0+\frac{e}{2\epsilon_0}
\left(\sum_{j>\ell}\Delta n_j-\sum_{j\le\ell}\Delta n_j\right)\right].
$$
One flavor receives the excess density and three are held at neutrality. The zero-field, undoped reference is subtracted. The occupations use a fixed 1 meV Fermi–Dirac smoothing energy, distinct from $k_BT$ in the gap equation. The chemical potential from the last Hartree iteration is used with the returned potentials, as in the submitted solver.

We require a converged Hartree iteration and sampled $\min E_c-\max E_v>2$ meV and $\mu-\max E_v>2$ meV. The first quantity is an **indirect** gap even though the original files call it `direct_gap_meV`. This screen alone establishes neither polarization nor pocket count. The additional `sp_topo == "single"` filter requires one crossing of $E_c(\mathbf k)=\mu$ along every sampled ray. This test uses 36 rays per $120^\circ$ and 220 radial samples from 0.002 to 0.68 nm$^{-1}$ (240 to 0.78 for $n=20$). It is a finite-mesh proxy and may miss disconnected sheets or exclude a non-star-shaped pocket. It is distinct from the topology of the symmetrized pairing contour.

### 2.2 Full-Bloch gap equation

At zero pair momentum write $\xi_{\mathbf k}=E_c(\mathbf k)-\mu$. On $\bar\xi_{\mathbf k}=(\xi_{\mathbf k}+\xi_{-\mathbf k})/2=0$, the mismatch is $\delta_{\mathbf k}=(\xi_{\mathbf k}-\xi_{-\mathbf k})/2$. For each radial root $i$, $w_i=r_i\Delta\theta/[(2\pi)^2|\partial_r\bar\xi_i|]$. The solver uses linear interpolation and a secant slope. Small slopes can make this quadrature very sensitive to the mesh. The pair density of states is $\rho_{\rm pair}=\sum_iw_i$, in eV$^{-1}$ nm$^{-2}$.

With $F_{ij}=\langle u_{\mathbf k_i}|u_{\mathbf k_j}\rangle$, $P_{ij}=F_{ij}F_{-i,-j}$, $\hbar v_s=13.16423913$ meV nm and $\omega_q=\hbar v_s|\mathbf k_i-\mathbf k_j|$, define
$$
A_{ij}(\nu)=\frac{\omega_q^2}{\omega_q^2+\nu^2},\qquad
V_{ij}(\nu)=\frac{g}{2}\left[A_{ij}(\nu)P_{ij}-A_{i,-j}(\nu)P_{i,-j}\right].
$$
Here $-j$ labels the inverse momentum and $A_{ij}(0)=1$ including the diagonal. $\lambda_0$ is obtained from $\sqrt{w_i}V_{ij}(0)\sqrt{w_j}$. For positive Matsubara energies $\omega_a=(2a+1)\pi t$, $t=k_BT$, write $A^\pm=A_{ij}(\omega_a\pm\omega_b)$ and similarly for $V^\pm$. The even-frequency projection in `pairing_solver.py` uses
$$
Z_{ai}=1+\frac{\pi t}{\omega_a}\sum_{bj}g\,w_j |F_{ij}|^2(A^- - A^+),
\quad
\chi_{ai}=\frac{\pi t\,w_i Z_{ai}\omega_a}{(Z_{ai}\omega_a)^2+\delta_i^2},
\qquad K_{ai,bj}=\sqrt{\chi_{ai}}(V^-+V^+)\sqrt{\chi_{bj}} .
$$
We diagonalize in $C_3$ sectors $m=0,+1,-1$. Sector labels specify the phase under a $120^\circ$ rotation and do not identify a unique circular harmonic.

The frequency scale here is $\Omega_0=\sqrt2\hbar v_s\sqrt{\mathrm{mean}_i(r_i^2)}$. The number of **positive** frequencies is
$$
N_h=\min\left(N_{\rm cap},\ \max\left[20,\left\lceil\frac{5.5\Omega_0}{2\pi t}\right\rceil\right]\right).
$$
Thus the requested and realized cutoffs can differ substantially. Section 4 separates this effect from the field and contour meshes.

## 3. Results

### 3.1 Selection and single-particle contours

The original static scan for $n=4,5,6,7,8,9,10,12,16$ used
$D_0\in\{0.2,0.4,0.6,0.8,1.0,1.2,1.5\}$ and
$n_e\in\{0.15,0.25,0.40,0.55,0.70,0.85,1.00,1.20,1.45,1.75,2.10\}$.
At $n=20$ we use the damped calculation in `results_n20_surface_clean.json` throughout, since the earlier Anderson run had convergence problems. It used $D_0\in\{0.8,1.0,1.2,1.5\}$ and $n_e\in\{0.15,0.40,0.70,0.85,1.20,1.45,1.75,2.10\}$. All comparisons are conditional on the meshes, nonempty pairing contours and gap filter. The field and density domains are finite. All ten static selections below have `sp_topo == "multi/pocket"`. Even the annular **pair** contour at five layers has this **single-particle** label.

### 3.2 Dynamical calculation at the static selections

Table 3.2 follows one point per thickness, selected by the largest $\lambda_0(g_0)$ after the gap screen. The static digamma $T_c$ ranking used by the old dynamical loop gives the same coordinates through $n=16$. That loop skipped $5,7,9$. `review_points.py` reruns all ten with the submitted dynamical solver. The common comparison uses $T=0.1$ K, $N_{\rm cap}=180$ and $m=+1$. Temperatures in the last column use $g_0$ and the follow-up cap of 280 on **the same Hartree state** as the 0.1 K calculation. The $n=8,9$ estimates include extra temperatures near the crossing. A dash means no sampled downward crossing between 0.05 and 2 K.

| $n$ | $(D_0,n_e)$ | Static selection $\lambda_0$ | $\mu_Z(g_0)$ | $\mu_Z(4g_0/n)$ | $T_c^Z(g_0)$ estimate, K |
|---:|:---|---:|---:|---:|---:|
| 4 | (1.2, 0.25) | 0.474 | 0.677 | 0.677 | — |
| 5 | (1.2, 0.40) | 0.475 | 0.591 | 0.495 | — |
| 6 | (1.0, 0.70) | 1.275 | 0.949 | 0.776 | 0.056† |
| 7 | (1.0, 1.00) | 1.049 | 0.838 | 0.597 | — |
| 8 | (1.0, 1.45) | 2.377 | 1.217 | 0.850 | 0.707 |
| **9** | **(1.0, 1.75)** | **7.441** | **1.792** | **1.289** | **1.824** |
| 10 | (1.0, 1.75) | 0.712 | 0.678 | 0.336 | — |
| 12 | (1.0, 2.10) | 0.659 | 0.666 | 0.272 | — |
| 16 | (1.0, 2.10) | 0.319 | 0.458 | 0.133 | — |
| 20 | (1.0, 2.10) | 0.239 | 0.441 | 0.101 | — |

† The apparent crossing at six layers depends on the frequency cap (Section 4.1).

The static column is from the selection mesh. Dynamical rows use Hartree radial counts 28 and 10 (split at $0.65$ nm$^{-1}$, cutoff $1.6$ nm$^{-1}$), eight midpoint angles over $120^\circ$ and an iteration tolerance of $2\times10^{-5}$ eV. The $n=16$ static screen used 24, 8 and 6, giving $\lambda_0=0.318968$ compared with $0.318815$ in the direct rerun. The pair grid has 72 full-circle rays, with 260 radial samples from 0.002 to 0.68 nm$^{-1}$, or 280 to 0.78 for the damped $n=20$ calculation. The earlier $n=20$ value 0.437 used a cap of 220. In all 14 direct calculations (this table, three density probes and the lower-field control), $m=+1$ leads the three sectors at 0.1 K with $g_0$.

The six temperature samples are $0.05,0.1,0.2,0.5,1,2$ K. For adjacent samples $T_a,T_b$ with $\mu_a\ge1>\mu_b$, the reported interpolation is $T_a(T_b/T_a)^{(\mu_a-1)/(\mu_a-\mu_b)}$. For $n=5$ and $7$ the largest values on this list are 0.612 and 0.883, both at 0.05 K. At $n=9$, $\mu_Z(1\,\mathrm K)=1.22004$ and $\mu_Z(2\,\mathrm K)=0.96761$ give $1.8298$ K. Bisection on the same contour gives $1.000048$ at $1.82421875$ K and $0.999225$ at $1.828125$ K, or **about 1.82 K** by local interpolation. The interpolated value is 1824 mK to the nearest mK. This narrow interval describes the temperature search only.

The follow-up that originally gave 0.702 K at eight layers used the default Anderson mixing parameter 0.25. Table 3.2 uses 0.30 for $n\le16$, as in the static scan, and damped iteration with 0.10 for $n=20$. With finite stopping tolerance the two Anderson settings leave slightly different fields and chemical potentials. On the same six temperatures, mixing 0.25 gives 0.702 and 1.827 K for $n=8,9$, versus 0.668 and 1.830 K at 0.30. Adding the temperatures near unity at 0.30 gives the 0.707 and 1.824 K in the table. See `followup_mix` in `results_sensitivity.json`.

#### Direct ranking on the original grids

A static selection could miss a stronger dynamical candidate. To check this, `coarse_grid.py` evaluates all three dynamical sectors at each of the 528 eligible saved grid points, with $g_0$, 0.1 K and cap 180. We use the **static scan's** field and pair meshes here, including the coarser Hartree grid at $n=16$. For each thickness the table reports the highest $\mu_Z$ on this set and separately among the 281 points with one single-particle crossing per ray. The two counts in each row refer to that layer's contributions to the two sets.

| $n$ | Eligible | $(D_0,n_e)$ | $\mu_Z$ | One crossing per ray | $(D_0,n_e)$ | $\mu_Z$ |
|---:|---:|:---|---:|---:|:---|---:|
| 4 | 73 | (1.2, 0.25) | 0.677 | 60 | (1.0, 0.40) | 0.310 |
| 5 | 66 | (1.2, 0.40) | 0.591 | 48 | (1.0, 0.70) | 0.378 |
| 6 | 61 | (1.0, 0.70) | 0.949 | 39 | (0.8, 0.85) | 0.563 |
| 7 | 58 | (1.0, 1.00) | 0.838 | 33 | (0.8, 1.00) | 0.429 |
| 8 | 51 | (1.0, 1.45) | 1.217 | 23 | (0.8, 0.85) | 0.431 |
| 9 | 51 | (1.0, 1.75) | 1.792 | 22 | (0.8, 1.00) | 0.431 |
| 10 | 50 | (1.0, 1.75) | 0.678 | 21 | (0.8, 1.00) | 0.414 |
| 12 | 45 | (1.0, 2.10) | 0.666 | 15 | (0.8, 0.70) | 0.540 |
| 16 | 43 | (0.8, 1.20) | 0.524 | 13 | (0.8, 1.20) | 0.524 |
| 20 | 30 | (1.0, 1.75) | 0.456 | 7 | (0.8, 1.45) | 0.229 |

All entries in both maxima columns occur in sector $m=+1$. The nine-layer value leads on the original grids, but the 16- and 20-layer dynamical selections differ from the static ones. At 16 layers the 0.524 at $(0.8,1.20)$ exceeds the 0.458 at $(1.0,2.10)$ on the same field grid. Moving the 16-layer dynamical choice to the finer Table 3.2 Hartree grid gives 0.496 (`results_16_check.json`), still above 0.458. At 20 layers even the original density range contains a higher dynamical value than the endpoint. Without the frequency cap at target 5.5, the largest $m=+1$ values are 1.577 on the full set and 0.546 on the restricted set, at the same respective coordinates as with cap 180. These rankings apply only to the stated points at 0.1 K.

#### Does the nine-layer point have one Fermi pocket?

`pocket_check.py` samples the occupied set $E_c(\mathbf k)<\mu$ of the actual conduction band, before symmetrization, on a disk of radius 0.9 nm$^{-1}$. It counts connected components and enclosed empty regions on nested meshes with 361 radial positions and 216 rays, then 721 positions and 432 rays. Angles are periodic. We use both four and eight neighbors for occupied sites and the complementary choice for empty sites, excluding the exterior. The occupied set stays inside the disk in these tests.

The nine-layer selection has **one filled region with three holes** on both meshes, as does the eight-layer selection. At nine layers, 219 of 432 rays have three crossings and the remaining 213 have one. The six-layer selection has a single filled region **without holes** even though 210 of 432 rays have three crossings. It is an example where requiring one crossing per ray misses a simply connected region. These are numerical tests on the imposed Hartree state.

For a second ranking, require one occupied region without holes under all four tests and positive sampled separations from the valence band and the second conduction band at the chemical potential. `pocket_check.py --rank` tests the grid states at each thickness in descending order of $\mu_Z$ until the first pass. The tested prefixes and their band separations are in `results_ranked_pockets.json`. The largest passing value is **0.949 at $(6,1.0,0.70)$**, compared with **0.563 at $(6,0.8,0.85)$** for the original radial filter. The two filters also differ at five layers, where the connectivity test gives 0.491 at $(1.0,0.55)$ and the one-crossing filter gives 0.378 at $(1.0,0.70)$. They select the same points at the other eight thicknesses. Finer structure between mesh points could change these classifications.

![Occupied conduction band for the six- and nine-layer selections and the twelve-layer control](pockets_PC013944.png)

**Figure 1.** Shading shows occupied momenta in the lowest conduction band for the six- and nine-layer static selections and the twelve-layer control of Section 3.4. The line is $E_c(\mathbf k)=\mu$ on the finer polar mesh. Axes are relative to the valley center. The gate labels use the units of Section 1.

### 3.3 Extending the density range

At $D_0=1.0$, the $n_e=2.10$ rows in Table 3.2 were at the old upper endpoint. At the same cap of 180, the following direct calculations exceed those values. All entries use $g_0$.

| $n$ | $\mu_Z$ at 2.10 | Higher $n_e$ | $\mu_Z$ on Table 3.2 mesh | $\mu_Z$ on 280-point wide radial mesh |
|---:|---:|---:|---:|---:|
| 12 | 0.666 | 2.25 | 1.056 | 1.066 |
| 16 | 0.458 | 2.60 | 0.829 | 0.833 |
| 20 | 0.441 | 2.75 | 0.625 | 0.625 |

The $n=20$ pairing mesh is already the wide one. At the former cap of 220, its value increases from 0.437 to 0.618. The differences in the last two columns isolate the radial sampling at fixed Hartree state. None of these point evaluations optimizes $T_c$ over density or field.

For a common density comparison, `density_scan.py` uses 72 rays and 280 radial points out to 0.78 nm$^{-1}$ at all three thicknesses. At $D_0=1.0$ it samples $n_e=2.10,2.15,\ldots,3.10$. The following results use $g_0$ and $m=+1$ throughout. We select the highest cap-180 value on each 21-point cut and evaluate the other columns at the **same** density. The target column removes the cap with the nominal frequency multiplier 5.5.

| $n$ | $\mu_Z$ at 2.10, cap 180 | Selected $n_e$ | Cap 180 | Cap 280 | Target 5.5 |
|---:|---:|---:|---:|---:|---:|
| 12 | 0.662 | 2.30 | 1.410 | 1.331 | 1.262 |
| 16 | 0.461 | 2.60 | 0.833 | 0.805 | 0.777 |
| 20 | 0.441 | 2.85 | 0.634 | 0.621 | 0.607 |

The structure can change rapidly. At twelve layers the symmetrized contour has 216, 108 and 72 quadrature points at densities 2.25, 2.30 and 2.35. At 2.35 the cap-180 eigenvalue in this sector is only 0.002. This comparison keeps the angular sector fixed even where another sector leads. To check the density spacing, `local_checks.py` adds eight points per cut, at offsets $\pm0.01,\pm0.02,\pm0.03,\pm0.04$ from the selected density. Among the resulting 29 points per layer, the 12- and 20-layer choices remain 2.30 and 2.85. At **16 layers**, the cap-180 values at 2.62, 2.63 and 2.64 are **0.768, 1.775 and 0.749**. This sharp increase is sensitive to quadrature (Section 4.2). The six distinct layer-density pairs tested for pocket geometry in this extension (the three reviewer probes and three combined highs) all have three holes on the two meshes (`results_pockets.json`). We do not interpret the highest samples as density optima.

### 3.4 Direct check at twelve layers and lower field

At $(n,D_0,n_e)=(12,0.8,1.30)$ we obtain $u_1-u_{12}=120.575$ meV (array indices 0 and 11), $\rho_{\rm pair}=2.007$, $\lambda_0=0.2400$ and $\mu_Z(0.1\,\mathrm K)=0.36135$ with $g_0$ and cap 180. The symmetrized contour has one radial crossing on each of the 72 rays. The `audit` object in `results_review.json` records the potentials, chemical potential, mesh, sector eigenvalues and temperature samples. The cap-280 values range from 0.334 to 0.371 over the six tested temperatures. The earlier external claim of an enhanced transition at these coordinates is withdrawn. The present calculation supplies no reason to assign the discrepancy to an unresolved van Hove feature.

![Model comparison of layer dependence, temperature brackets, density cuts and the two coupling choices](summary_PC013944.png)

**Figure 2.** Panel a compares Table 3.2 with the best samples passing the single-particle radial filter. Panel b uses the same band states as Table 3.2 for eight and nine layers and the lower-field control from Section 3.4 for twelve. Open circles mark the interpolated unit crossings. Panel c includes the intermediate density samples. Panel d shows the fixed-density static comparison of Section 5. Connecting lines guide the eye.

## 4. Sensitivity of the comparison

### 4.1 Matsubara cutoff

`results_sensitivity.json` varies the number of positive frequencies **at the stated 0.1 K with $Z$**, keeping the Hartree state and pair contour of `results_review.json` fixed. In the last three columns the cap is removed and the target multiplier of $\Omega_0$ in Section 2.2 is changed. The actual highest frequency is $(2N_h-1)\pi t$. The earlier cutoff test in `results_convergence.json` used $k_BT=0.2$ meV without $Z$ at another point.

| $(n,D_0,n_e)$ | Cap 180 | Cap 280 | Target 5.5 | Target 8 | Target 11 |
|:---|---:|---:|---:|---:|---:|
| (6, 1.0, 0.70) | 0.949 | 0.900 | 0.871 | 0.865 | 0.862 |
| (8, 1.0, 1.45) | 1.217 | 1.151 | 1.105 | 1.100 | 1.098 |
| (9, 1.0, 1.75) | 1.792 | 1.667 | 1.577 | 1.569 | 1.565 |
| (12, 1.0, 2.10) | 0.666 | 0.644 | 0.626 | 0.625 | 0.624 |
| (12, 1.0, 2.25) | 1.056 | 1.007 | 0.966 | 0.963 | 0.962 |
| (16, 1.0, 2.60) | 0.829 | 0.801 | 0.773 | 0.771 | 0.771 |
| (20, 1.0, 2.75) | 0.625 | 0.611 | 0.594 | 0.593 | 0.593 |
| (12, 0.8, 1.30) | 0.361 | 0.357 | 0.353 | 0.352 | 0.352 |

At nine layers the caps of 180 and 280 realize only $1.335\Omega_0$ and $2.078\Omega_0$ at 0.1 K. Neither cap binds near the 1.82 K crossing. With the same spatial grids, increasing the target from $5.5$ to $8$ and $11$ changes the nine-layer crossing estimate from 1.824 to 1.788 and 1.773 K, and the eight-layer estimate from 0.707 to 0.686 and 0.677 K.

At six layers, lifting the cap of 280 at 0.05 K changes $\mu_Z$ from 1.019 to 0.893 at target 5.5. The temperature bracket in Table 3.2 is therefore sensitive to truncation. At twelve layers and density 2.25, the same cap gives a crossing estimate of 0.112 K on the standard mesh. Without the cap, $\mu_Z$ is 0.982, 0.966 and 0.955 at 0.05, 0.1 and 0.2 K. **At $(12,1.0,2.25)$ the improvement over density 2.10 survives, but the inference of an instability at 0.1 K does not survive the cutoff check.** Thus we do not use the capped crossing there as evidence for a superconducting phase.

### 4.2 Spatial meshes and density

At $(9,1.0,1.75)$ one six-point symmetry orbit carries 23.4% of the pair density-of-states weight on the original mesh. The following checks use $m=+1$, $g_0$ and cap 180. Hartree triples give the inner and outer radial counts and the angular count per $120^\circ$. Pair grids give the full-circle angular count and radial count. The radial interval is unchanged. The first four rows hold the Hartree solution fixed. The last three vary the Hartree calculation with a fixed contour discretization.

| Hartree grid | Tolerance (eV) | Pair grid | $\rho_{\rm pair}$ | $\lambda_0$ | $\mu_Z$ |
|:---|---:|---:|---:|---:|---:|
| 28, 10, 8 | $2\times10^{-5}$ | 72 × 260 | 54.81 | 7.441 | 1.792 |
| 28, 10, 8 | $2\times10^{-5}$ | 72 × 519 | 48.21 | 6.534 | 1.755 |
| 28, 10, 8 | $2\times10^{-5}$ | 144 × 260 | 52.85 | 7.169 | 1.788 |
| 28, 10, 8 | $2\times10^{-5}$ | 144 × 519 | 47.79 | 6.476 | 1.753 |
| 28, 10, 8 | $10^{-7}$ | 72 × 260 | 56.20 | 7.630 | 1.808 |
| 44, 16, 12 | $10^{-7}$ | 72 × 260 | 22.64 | 3.041 | 1.515 |
| 56, 20, 16 | $10^{-7}$ | 72 × 260 | 38.24 | 5.170 | 1.719 |

The Hartree sequence is nonmonotone. At the original settings, moving the density from 1.75 to 1.74 or 1.76 gives 1.365 or 1.767. These tests show how local the comparison is. They do not locate a saddle point or give a controlled error bar on $T_c$. The twelve-layer lower-field check at density 1.30 gives 0.353 with the $144\times519$ pair grid at fixed field and 0.362 with the finest listed Hartree grid and the original pair grid.

#### Comparing the local density samples on different meshes

The next table compares $\mu_Z(0.1\,\mathrm K)$ for $g_0$, $m=+1$, cap 180 and $D_0=1.0$ at the same gates in each row. “Shift” rotates all 72 rays by half a step ($2.5^\circ$) without changing the radial grid. “Radial” halves the radial spacing alone. “Contour” also doubles the angular count without shifting the rays. Those three tests keep the original Hartree state. “Both” uses that denser contour with a new $(44,16,12)$ Hartree solution at $10^{-7}$ eV tolerance. See `results_quadrature.json` and `results_local_mesh.json`.

| $n$ | $n_e$ | Original | Shift | Radial | Contour | Both |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 1.45 | 1.217 | 1.206 | 1.216 | 1.212 | 1.205 |
| 9 | 1.75 | 1.792 | 1.780 | 1.755 | 1.753 | 1.547 |
| 12 | 2.30 | 1.410 | 0.946 | 1.387 | 1.174 | 1.409 |
| 16 | 2.63 | 1.775 | 0.701 | 1.356 | 1.089 | 0.725 |
| 20 | 2.85 | 0.634 | 0.262 | 0.592 | 0.443 | 0.407 |

At $(16,1.0,2.63)$ a single symmetry orbit carries 37.5% of the weight. The half-step shift reduces this share to 10.5%. Removing the frequency cap at target 5.5 gives $\mu_Z=1.543$ at 0.1 K and even 1.143 at 4 K on the original wide mesh. On the jointly refined mesh the 0.1 K value is only 0.685 without the cap. At the neighboring tested density 2.60 the joint refinement moves the uncapped value in the other direction, from 0.777 to 0.968. This sensitivity precludes assigning a reliable transition to the high 2.63 sample.

With target 5.5 and no cap, joint refinement changes the estimated crossings from 0.707 to 0.690 K at eight layers and **1.824 to 1.515 K** at nine. At both ends of these temperature brackets the other two sectors have eigenvalues below 0.19. At twelve layers and density 2.30 the analogous estimates are 1.366 and 1.355 K, but the angular shift alone takes the 0.1 K eigenvalue below unity. These changes exceed the numerical tolerance of the eigensolver. Ranking the sampled eigenvalues leaves the ordering of optimized transition temperatures unsettled.

### 4.3 Solver checks

`review_points.py` uses the submitted FFT eigensolver. To scan more points, `reduced_kernel.py` evaluates the same zero-momentum operator in a smaller basis. At fixed $m$ there is one odd basis vector per six-point orbit. If $U$ embeds those vectors, the nonzero eigenvalues of $\sqrt{\chi}UV_{\rm odd}U^\dagger\sqrt{\chi}$ are those of the reduced interaction weighted by $U^\dagger\chi U$. The latter weight averages the two susceptibilities at $\mathbf k$ and $-\mathbf k$ **after** evaluating their separate $Z$ factors. A cosine transform applies the even-frequency sum. The maximum absolute difference over 159 direct comparisons was $4.0\times10^{-15}$ (`test_reduction.py`, `results_reduction.json`). This tests implementation at fixed quadrature only.

For repeated Hartree runs we can also halve the angular work. The reflected midpoint directions have identical energy and layer weights by complex conjugation and $C_3$ symmetry. Table 3.2 uses all angular nodes. Across the 528 grid reruns the largest absolute difference in $\lambda_0$ from the stored static values is $7.25\times10^{-7}$, and the largest reduced dynamical eigenpair residual is $4.90\times10^{-11}$. For the pairing contour, the updated extraction skips diagonalizations on rays whose values were discarded by the original symmetry reconstruction.

## 5. Fixed-density thickness comparison

At fixed $(D_0,n_e)=(1.0,0.85)$ the original damped runs in `results_n20_surface_clean.json` give the following finite sequence. The single-particle Berry average is weighted by the density of states. The last column is the dynamical value at 0.1 K with $m=+1$ and cap 180.

| $n$ | Indirect gap, meV | $\langle\mathcal B k^2\rangle_{\rm sp}$ | $\lambda_0(g_0)$ | $\lambda_0(4g_0/n)$ | $\mu_Z(g_0)$ |
|---:|---:|---:|---:|---:|---:|
| 8 | 90.5 | 3.08 | 0.577 | 0.289 | 0.593 |
| 12 | 73.6 | 11.14 | 0.229 | 0.076 | 0.333 |
| 16 | 59.8 | 22.72 | 0.163 | 0.041 | 0.322 |
| 20 | 48.4 | 39.14 | 0.141 | 0.028 | 0.377 |
| 26 | 36.2 | 49.62 | 0.140 | 0.022 | 0.455 |
| 32 | 25.9 | 64.20 | 0.141 | 0.018 | 0.445 |
| 40 | 17.2 | 96.84 | 0.141 | 0.014 | 0.414 |

Despite much larger Berry averages, $\lambda_0(g_0)$ changes little from 20 to 40 layers on this cut. At $n_e=2.10$ the corresponding static sequence is $0.239,0.186,0.158,0.144$. Since the static operator is linear in $g$, the factor $4/n$ in the other column is imposed. This calculation does not predict how the microscopic coupling scales with thickness. The gap values give no basis for identifying a specific termination layer. These fixed cuts neither bound optimally tuned $T_c$ away from zero nor establish its decay.

A useful geometric check is the normalized one-surface trial state with amplitudes proportional to $(r e^{-i\phi})^\ell$ for $\ell=0,\ldots,n-1$ and $r=v_0 k/\gamma_1$. With $p_\ell\propto r^{2\ell}$ the angular Berry connection is $\langle\ell\rangle$. Consequently $k^2\mathcal B=k\,\partial_k\langle\ell\rangle=2\,\mathrm{Var}(\ell)$. At fixed $r<1$ the geometric distribution gives a limiting $2r^2/(1-r^2)^2$. Exactly at $r=1$ uniform weights give $(n^2-1)/6$. This explains the importance of where the contour lies relative to the ring in that ansatz (`chiral_analytic_Bk2`). The truncated state need not be a finite-stack eigenstate, and this calculation does not give an asymptotic formula for the screened bands or their pairing.

## 6. Scope and limitations

The linearized equation projects onto a symmetrized Fermi contour in one conduction band, restricts the gap to even frequency and odd momentum, and neglects vertex corrections. In particular, the weighted velocity ratio on the nine-layer pair contour is about 0.97, so there is no large separation from the sound velocity there. Changes of the energy dependence of the density of states, normal-state reconstruction, competing phases, dynamical Coulomb screening and the layer dependence of the phonon coupling could change the result. The calculation does not determine the region of stable complete spin and valley polarization.

The circular model, finite pair momentum and static RPA calculations in the accompanying files are auxiliary checks. For the circular model without $Z$, `benchmarks_2512.py` gives a critical dimensionless coupling of 3.243067 for $L=1$, $\mathcal B=0$, $k_BT/\Omega_0=10^{-3}$ and $N=4000$ versus 3.24306 in [Chou et al., supplemental Table I](https://arxiv.org/pdf/2512.23790#page=10) (historical key `table_S1` in `benchmarks_2512.json`). This checks the circular implementation only. For example the circular-model value 7.653 K at $n=9$ uses $n_e=1.45$ and a different kernel. It is separate from Table 3.2. The finite-momentum and RPA samples do not cover every thickness or all gated states. We draw no conclusion about a universal peak, asymptotic limit or experimental transition for $n>6$.

## 7. Reproduction

The numerical work uses Python 3, NumPy, SciPy and Matplotlib. Run from the directory containing this document. The quick audit needs only Python's standard library. It checks selections against the supplied checkpoints, frequency counts, temperature brackets, grid coverage, derived records, printed tables and summary files. The next two commands solve the model again at nine layers, first on a stored field and then from the gates.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 verify.py
python3 test_reduction.py --live
python3 review_points.py --point 9 1.0 1.75
```

For another point, replace the last three arguments by $n,D_0,n_e$ in the units of Section 1. For example, `--point 12 0.8 1.30` runs the lower-field control. The single-point mode prints JSON and leaves the tables intact. To regenerate all revised data from the included static records, run the following in order.

```bash
python3 run_scan_fast.py --static-only
python3 review_points.py
python3 test_reduction.py
python3 sensitivity.py
python3 table_records.py
python3 coarse_grid.py
python3 density_scan.py
python3 local_checks.py
python3 quadrature.py
python3 pocket_check.py
python3 pocket_check.py --rank
python3 analyze_and_plot.py
python3 verify.py
```

* `run_scan_fast.py --static-only` assembles `results_scan.json` from `checkpoints/`. Add `--force` for a fresh, expensive static scan. For the separate damped data that supersede the original Anderson results at 20 layers and supply Section 5, run `python3 fix_n20_and_surface.py` before `review_points.py`.
* `results_review.json` contains the direct runs, including the sector and temperature data. `table_records.py` updates `dynamical_realistic` in `results_dynamical.json` and `dyn_Tc_brackets` in `results_followup.json`. The remaining fields are auxiliary data retained from the original studies. The corresponding drivers are `run_scan_fast.py` without `--static-only` and `followup_13944.py`. The alternative `run_scan.py` is outside this workflow. Run `python3 benchmarks_2512.py` separately for the circular-model benchmarks.
* The reduction and sensitivity drivers write `results_reduction.json` and `results_sensitivity.json`. Layer files in `grid/`, `density_*.json`, `local_*.json`, `results_local_mesh.json`, `results_16_check.json`, `results_quadrature.json`, `results_pockets.json` and `results_ranked_pockets.json` provide the wider scans and their checks. Use `--layers` with the grid and density drivers to regenerate selected thicknesses.
