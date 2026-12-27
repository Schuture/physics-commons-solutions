# PC-013945 · Higher odd-angular-momentum pairing in thick rhombohedral graphene quarter metals

## 1. Result and scope

**Partial result.** In the $n>6$ static acoustic-phonon map at 50 mK, every point where the $f$-wave-like channel leads lies below the linearized instability threshold. The Coulomb calculation gives an **$f$-wave-like candidate** at $n=12$. Its eigenvalue is sensitive enough to contour resolution that the threshold question remains open.

**Static phonons.** In a single-flavor $2n$-band SWMc model with trigonal warping, Hartree layer potentials and Bloch form factors, we used $g_0=0.474$ eV nm$^2$ at 50 mK. Among 401 accepted points at $n=7$–$12,16,20$, $m=+1$ leads at **65/65** with $\lambda_{\max}\ge1$ and **117/117** with $\lambda_{\max}\ge0.5$. The $m=0$ channel leads at **69/401**, with largest *winning* eigenvalue **0.2258**. The 0.2258 maximum excludes subleading $m=0$ eigenvalues, which can be larger. These counts use the channel labels and cuts in sections 2 and 3.1.

**Frequency-dependent phonons.** We selected **the point with the largest static eigenvalue at each tested $n=4$–$12,16,20$**. At $T=5\times10^{-3}\Omega_0$, $m=+1$ leads at all 11 points both with and without normal-state renormalization $Z(\omega)$. Without $Z$, the calculation found **no $T_c$ down to $5\times10^{-4}\Omega_0$** at $n=11$ and $20$ (47.49 and 49.75 mK, respectively). With $Z$, **only $n=12$** has a leading eigenvalue above one at $5\times10^{-3}\Omega_0$ (1.15, versus 0.41–0.83 at the other ten). The $n=12$ static maximum occurs at $(D,n_e)=(0.8,1.3)$ in the units below. Section 3.2 separates a ranking at a given temperature from a search for a transition.

**Dynamical Coulomb interaction.** At a **different** $n=12$ point, $(D,n_e)=(0.8,1.7)$, a separate random phase approximation (RPA) calculation at 0.10 K without Coulomb $Z$ or vertex corrections favors $m=0$. At gate distance 30 nm and **one contour resolution, `n_wedge=24`**, the damped-Hartree eigenvalues are $\lambda_0=0.503,0.840,1.114$ for cutoffs of 15, 25, 35 meV. At a *fixed* 25 meV they are about 0.71, 0.84, 0.96, 1.05 and 1.17 on grids of 16, 24, 32, 48 and 80 points per $C_3$ sector. The same channel leads on these five grids. **Neither its converged magnitude nor whether it exceeds one is established** (sections 3.5 and 4).

![Only n=12 exceeds one with phonon Z at the comparison temperature. In the separate Coulomb test m=0 leads on five grids and moves from below one to above one as the grid is refined.](review.png)

*The dashed lines mark the linearized threshold. Panel a compares the same point with and without $Z$ at each sampled layer count. Panel b varies the numerical grid at one fixed physical point. The two $n=12$ points have different densities.*

**What this says about thickness.** The problem asks whether growth of Berry curvature selects a distinct superconducting symmetry in a quarter metal. Large curvature and small $m=0$ eigenvalues coexist in the sample. Changing the pair form factor on a fixed contour can change the leading channel, and trigonal warping changes the energy cost of pairing opposite momenta. Thus a single averaged curvature and the crossover values from the circular model do not predict a transition here. The sample does not establish a monotone suppression of $T_c$ either.

We assume one active spin and valley. Several sampled **pair** contours have multiple loops. We give a one-contour subset separately. Even one loop of the symmetrized dispersion does not certify a single normal-state pocket or a thermodynamically stable quarter metal. No experimental identification or phase boundary is inferred.

## 2. Model, conventions and checks

We report the external field $D/\epsilon_0$ as $D$ in V/nm and $n_e$ in $10^{12}\,\mathrm{cm}^{-2}$, so $(n,D,n_e)$ specifies a point. Temperatures in energy units mean $k_BT$. A channel **leads** if it has the largest eigenvalue at the stated point and temperature. For the linearized gap equation the crossing criterion is one. We denote the static phonon eigenvalues by $\lambda_m$, the frequency-dependent phonon eigenvalues by $\mu_m$, and the separate Coulomb eigenvalues by $\lambda_m$ in their own tables. The coupling parameter of the ideal model in the problem is a different quantity.

### 2.1 Bands and Hartree model

The basis is $(A_1,B_1,\ldots,A_n,B_n)$. Define $\pi=\tau k_x+i k_y$, $\tau=-1$, $a=0.246$ nm and $v_j=\sqrt{3}a\gamma_j/2$. The parameters in `swmc_model.py`, following Ghazaryan et al., are $(\gamma_0,\gamma_1,\gamma_2,\gamma_3,\gamma_4,\delta)=(3.1,0.38,-0.015,-0.29,-0.141,0.0105)$ eV. For layer index $l=0,\ldots,n-1$ the diagonal and upper blocks are

$$
H_{ll}=\begin{pmatrix}u_l+\delta_l^A&v_0\pi^*\\ v_0\pi&u_l+\delta_l^B\end{pmatrix},\quad
H_{l,l+1}=\begin{pmatrix}v_4\pi^*&v_3\pi\\\gamma_1&v_4\pi^*\end{pmatrix},\quad
H_{l,l+2}=\begin{pmatrix}0&\gamma_2/2\\0&0\end{pmatrix}.
$$

The shifts $\delta_l^{A,B}$ equal $\delta$ except on $A_1,B_n$, where they vanish. Lower blocks are Hermitian adjoints. The main map uses `hartree_qm_sc` in `direct_2d_lge.py`. One active flavor has excess density $n_e$, and three neutral flavors contribute screening. For $\delta n_l$ the layer density change relative to neutral, zero-field bands, the update uses

$$
F_{l,l+1}=D+\frac{e}{\epsilon_0}\left(\sum_{j\le l}\delta n_j-\frac{n_e}{2}\right),\qquad
u_{l+1}-u_l=-\frac{e\,d_{\rm il}}{\epsilon_r}F_{l,l+1},
$$

with densities converted to physical units, $e>0$, $d_{\rm il}=0.335$ nm and $\epsilon_r=4$. A common energy shift sets $\sum_l u_l=0$. The calculation projects pairing to the lowest conduction band. The hole check instead uses the top valence band.

### 2.2 Pair contour and symmetry

We restrict to even frequency and odd relative momentum, $\Delta(-\mathbf k)=-\Delta(\mathbf k)$. Write $E_\pm=E(\pm\mathbf k)$, $\xi_s=(E_++E_-)/2-\mu_{\rm chem}$ and $\eta=(E_+-E_-)/2$. The contour $\xi_s=0$ has sixfold symmetry because it combines the lattice $C_3$ rotation with inversion of the relative momentum. In general $E_+\ne E_-$, so $\eta$ enters the pair susceptibility. The weight at a contour node is $d_i=\Delta s_i/[(2\pi)^2|\nabla\xi_s|_i]$.

For $R$ a $2\pi/3$ rotation, $H(R\mathbf k)=U_R H(\mathbf k)U_R^\dagger$ with layer phases $(e^{2\pi i\tau l/3},e^{2\pi i\tau(l+1)/3})$. In the smooth $A_1$ gauge, $U_R[A_1,A_1]=1$. The scalar gap transforms with phase $e^{2\pi i m/3}$. Odd harmonics split into

| $m$ | Examples of allowed $L$ | Interpretation |
|---:|---|---|
| $0$ | $\pm3,\pm9,\ldots$ | $f$-wave-like |
| $+1$ | $+1,-5,+7,\ldots$ | $p_+$-like |
| $-1$ | $-1,+5,-7,\ldots$ | $p_-$-like, includes $L=+5$ |

The sign refers to the chosen valley and field. The code fixes the phase on the stronger of the outer sublattices. The map reports its scalar-gap labels as stored. All 117 points with $\lambda_{\max}\ge0.5$ in the thick-stack map use $A_1$. Of the 401 points, 36 use $B_n$ instead, with $\lambda_{\max}\le0.1445$. In those rows the phase of $B_n$ under $C_3$ can shift the scalar label relative to a common $A_1$ convention. Absolute winding and individual harmonics also depend on the band gauge. The reported dominant $L$ maximizes the arc-weighted projection over odd $|L|\le9$. For a centered contour, winding is estimated by summing the wrapped phase increments on the outer loop, using the lowest positive frequency for a dynamic gap. Neither diagnostic by itself identifies an ordered phase.

**Single-pocket check for the two $n=12$ examples.** At $D=0.8$, we traced both $E(\mathbf k)=\mu_{\rm chem}$ and $\xi_s=0$ in the active band on $161^2$ and $321^2$ grids with $|k_x|,|k_y|\le0.72$ nm$^{-1}$, without discarding short loops. In the frequency-dependent phonon calculation ($n_e=1.3$) both meshes give one normal-state loop but seven pair loops. In the Coulomb calculation ($n_e=1.7$) both meshes give one loop of each kind for both Hartree backgrounds. All loops close inside the box (`pocket_check.json`). This finite-grid check concerns the geometry at the two selected densities. It does not test whether spin and valley polarization are stable.

### 2.3 Gap equations

For Bloch spinors $u_{\mathbf k}$ the pair factor is
$\mathcal F_{\mathbf k\mathbf k'}=\langle u_{\mathbf k}|u_{\mathbf k'}\rangle\langle u_{-\mathbf k}|u_{-\mathbf k'}\rangle$.
The phonon kernel uses $V(\nu,q)=g_0\omega_q^2/(\omega_q^2+\nu^2)$, $\omega_q=\hbar v_s q$, $\hbar v_s=13.1642$ meV nm and $\Omega_0=\sqrt2\hbar v_s k_{\rm eq}$, where $k_{\rm eq}$ is the root mean square radius of the sampled pair-contour nodes. Thus a fixed $T/\Omega_0$ need not correspond to the same temperature in kelvin at different points.

The solver antisymmetrizes $K=V\mathcal F$ in $\mathbf k'$ by taking $[K(\mathbf k,\mathbf k')-K(\mathbf k,-\mathbf k')]/2$, then sums over the three rotated sectors with factors $e^{2\pi i m s/3}$ for $s=0,1,2$. It diagonalizes the matrix with square roots of the integration weights on each side. At 50 mK the static weights are $d_i\max(0,\chi_i)$, with $\Lambda_c=\Omega_0$ and

$$
\chi_i=\operatorname{Re}\left[\psi\left(\tfrac12+\frac{\Lambda_c+i\eta_i}{2\pi T}\right)-
\psi\left(\tfrac12+\frac{i\eta_i}{2\pi T}\right)\right].
$$

For positive Matsubara frequencies the even-frequency kernel uses $V(\omega_a-\omega_b,q)+V(\omega_a+\omega_b,q)$. The weight is
$d_i w_b\pi Z_{ib}\omega_b/[(Z_{ib}\omega_b)^2+\eta_i^2]$,
where $w_b$ is $T$ on the uniform part and a quadrature weight in the tail. The no-$Z$ calculation sets $Z=1$. The other calculation estimates the normal-state Migdal factor from the difference of the same two phonon interactions, weighted by $|\langle u_{\mathbf k}|u_{\mathbf k'}\rangle|^2$, as in `solve_dynamic_c3_phonon_lge`. It keeps the real even-frequency pair weight and omits possible coupling to odd-frequency even-parity components when $\eta\ne0$.

### 2.4 Circular-model check

`validate_2512_23790.py` and `validation_2512_23790.json` give the ideal circular-model benchmarks. The $L=1$, zero-curvature critical couplings in `table_s1` differ from the eight tabulated reference values by less than $8\times10^{-6}$. At $T/\Omega_0=10^{-3}$ and 4000 Matsubara frequencies the $L=1,3,5$ critical couplings at zero curvature are 3.2431, 11.0439 and 20.3124. At coupling one, the `fig4` data bracket the expected changes of leading harmonic.

| $\mathcal B k_F^2$ | $T_{c,1}/\Omega_0$ | $T_{c,3}/\Omega_0$ | $T_{c,5}/\Omega_0$ | Leading $L$ |
|---:|---:|---:|---:|---:|
| 2.4 | 0.001373 | 0.000994 | — | 1 |
| 2.5 | 0.000962 | 0.001141 | — | 3 |
| 4.4 | — | 0.000329 | 0.000250 | 3 |
| 4.5 | — | 0.000262 | 0.000274 | 5 |

A dash denotes no crossing found down to $8\times10^{-5}\Omega_0$ in that ideal-model search. These benchmarks check the ideal solver. They cannot establish convergence on a warped contour. The auxiliary `fig_s1` and `chiral_check` records use the opposite valley, $\tau=+1$. The former contains only the $n=4$ single-loop case. We do not use those records as a quantitative validation of the thick-stack bands.

## 3. Numerical results

### 3.1 Static Hartree map at 50 mK

`exp1_hartree_map.json` contains 77 points per layer count, 847 total. The field values are $0.2,0.4,0.6,0.8,1.0,1.2,1.5$, and the densities are $0.3,0.5,0.7,0.9,1.1,1.3,1.5,1.7,1.9,2.2,2.5$. For the Hartree iteration `nk=37`, $k_{\max}=0.88$ nm$^{-1}$. The contour extraction uses `nk_cart=161`, $k_{\max}=0.72$ nm$^{-1}$, `n_wedge=24`. Each centered loop has $3\,\texttt{n\_wedge}$ nodes. Accepted rows have a nonempty pair contour (`status=ok`), no semimetal flag and a converged Hartree residual $\max_l|\Delta u_l|<2\times10^{-6}$ eV. None of these rows has the second-conduction-band flag.

The two rightmost columns count points by $\lambda_{\max}=\max_m\lambda_m$ in `pb_50mK`. **Every entry in both columns has $m=+1$ leading.** The peak in the preceding column is restricted to points where $m=0$ leads.

| $n$ | Accepted | Semimetal | Other exclusions | $m=0$ leads | Peak winning $\lambda_0$ | $\ge0.5$ | $\ge1$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 77 | 0 | 0 | 9 | 0.0074 | 7 | 3 |
| 5 | 77 | 0 | 0 | 0 | — | 13 | 4 |
| 6 | 66 | 11 | 0 | 8 | 0.0159 | 16 | 7 |
| 7 | 66 | 11 | 0 | 4 | 0.1123 | 17 | 10 |
| 8 | 57 | 20 | 0 | 8 | 0.2258 | 18 | 10 |
| 9 | 55 | 22 | 0 | 17 | 0.2214 | 17 | 7 |
| 10 | 55 | 22 | 0 | 2 | 0.0869 | 15 | 8 |
| 11 | 55 | 22 | 0 | 9 | 0.1317 | 14 | 9 |
| 12 | 54 | 23 | 0 | 21 | 0.1927 | 14 | 8 |
| 16 | 48 | 29 | 0 | 7 | 0.0893 | 13 | 8 |
| 20 | 11 | 33 | 33 | 1 | 0.0459 | 9 | 5 |

For $n=20$ the other exclusions are 31 rows with a contour but failed Hartree convergence and two failed rows with empty contours. The damped runs in section 3.3 are a separate sample. Hartree convergence here refers to the iteration residual on a specified grid. It does not bound the discretization error in a pairing eigenvalue.

The largest $m=0$ win is at $(8,1.2,0.5)$, with six pair pockets and $\lambda_0=0.22584$ versus $\lambda_{+1}=0.22224$. Among points with $\lambda_0\ge0.5$ the largest ratio $\lambda_0/\max(\lambda_{+1},\lambda_{-1})$ is 0.6223 at $(10,0.8,1.3)$. Restricting the 401 points to `topo=single` leaves 171. Here $m=+1$ leads at 56/56 with $\lambda_{\max}\ge0.5$ and 20/20 with $\lambda_{\max}\ge1$. The largest of the 31 $m=0$ wins in that subset is 0.1668 at $(12,0.8,1.7)$.

The linear-potential check (`exp1_linear_map.json`) uses $n=7,8,9,10,12,16$ for the thick sample, with adjacent-layer drops of 10, 20, 30 and 45 meV. Of 159 accepted rows, $m=+1$ leads at 41/41 with $\lambda_{\max}\ge0.5$ and 11/11 with $\lambda_{\max}\ge1$. The largest of the 30 $m=0$ wins is 0.2095.

### 3.2 Frequency-dependent phonons

**Selection.** For each layer count we maximized the 50 mK static eigenvalue over the accepted $(D,n_e)$ points and the three channels. `audit.py` recalculates these 11 maxima from the map, then joins to `exp2_dynamic_results.json` by $(n,D,n_e)$. The labels `static_max_n*` describe this selection. No dynamic eigenvalue or $T_c$ entered it.

**Fixed temperature.** The two triples are $(\mu_0,\mu_{+1},\mu_{-1})$ at $T_{\rm ref}=5\times10^{-3}\Omega_0$ and $g_0$, with the full Bloch pair factor and mismatch $\eta$. The dynamic calculation recomputes the Hartree background with `nk=49`, tolerance $10^{-6}$ eV, and uses `n_wedge=24`, reduced to 16 if the sector size exceeds 48. The positive-frequency grid contains 12 exact Matsubara frequencies and 32 or 20 quadrature nodes in the tail up to $6\Omega_0$. The static column gives $\lambda_{\max}$ at 50 mK first on the selection grid, then repeated on the dynamic Hartree and contour grids. The last two columns describe separate temperature searches for $m=+1$.

| $n$ | $(D,n_e)$ | Static map / repeat | No $Z$ at $T_{\rm ref}$ | With $Z$ at $T_{\rm ref}$ | No-$Z$ search (K) | With-$Z$ search (K) |
|---:|---:|---:|---|---|---:|---:|
| 4 | (1.0, 0.3) | 2.491 / 2.530 | (0.151, 1.122, 0.528) | (0.045, 0.407, 0.174) | 1.524 | skipped |
| 5 | (1.0, 0.7) | 6.473 / 5.378 | (0.270, 2.623, 1.258) | (0.042, 0.469, 0.191) | cap | skipped |
| 6 | (1.0, 1.1) | 3.313 / 3.320 | (0.138, 1.410, 0.569) | (0.040, 0.501, 0.152) | 4.301 | none |
| 7 | (1.0, 1.5) | 3.272 / 3.716 | (0.148, 1.543, 0.518) | (0.050, 0.576, 0.164) | 6.759 | none |
| 8 | (1.0, 1.9) | 4.347 / 4.786 | (0.193, 1.963, 0.525) | (0.071, 0.731, 0.182) | cap | none |
| 9 | (0.8, 1.1) | 2.517 / 2.582 | (0.169, 1.237, 0.128) | (0.140, 0.829, 0.094) | 16.778 | none |
| 10 | (1.0, 2.2) | 2.767 / 2.782 | (0.100, 1.188, 0.250) | (0.057, 0.642, 0.127) | 4.026 | none |
| 11 | (0.8, 1.3) | 11.122 / 1.328 | (0.237, 0.539, 0.072) | (0.202, 0.446, 0.064) | none | skipped |
| 12 | (0.8, 1.3) | 7.145 / 4.283 | (0.574, 2.053, 0.262) | (0.379, 1.146, 0.159) | cap | 2.445 |
| 16 | (0.8, 1.7) | 2.839 / 2.568 | (0.296, 1.161, 0.116) | (0.241, 0.792, 0.087) | cap | none |
| 20 | (0.8, 1.9) | 1.662 / 1.992 | (0.256, 0.895, 0.090) | (0.216, 0.658, 0.074) | none | none |

The largest entry in each dynamic triple is $\mu_{+1}$. The corresponding outer-loop harmonic diagnostic gives $L=+1$ and winding $+1$. Without $Z$, nine of the eleven exceed one at $T_{\rm ref}$. With $Z$, $\mu_{+1}=1.14593$ at $n=12$ and the other ten range from 0.40746 to 0.82941. This last statement concerns a single reduced temperature.

**Static control.** The input coordinates are shared, but the grids differ. At $(11,0.8,1.3)$, the selection value 11.122 was obtained on a pair contour with a central loop and six pockets. On the dynamic Hartree grid the extracted pair contour has one loop. Repeating the *static* 50 mK calculation there gives 1.328. The no-$Z$ frequency calculation at $T_{\rm ref}$ gives 0.539. The difference from 11.122 thus cannot be ascribed to frequency dependence alone. All 11 fixed-temperature reruns use the $A_1$ gauge.

**Temperature searches.** In the last two columns a number is a bisection estimate in kelvin. The searches use a $5.5\Omega_0$ cutoff and at most 40 positive frequency nodes. They are model diagnostics and the displayed digits do not imply physical precision.

- **none** means the solver found no $T_c$ down to $T_{\rm lo}=5\times10^{-4}\Omega_0$. The solver stores zero when the eigenvalue is below one at that endpoint. This endpoint test alone can miss a reentrant interval or a transition below the search range.
- **cap** means the eigenvalue is still at least one at $T_{\rm hi}=0.25\Omega_0$. At $n=5,8,12,16$ the no-$Z$ values of $\mu_{+1}(T_{\rm hi})$ are 1.126, 1.341, 1.704 and 1.062, respectively (`verify_searches.py`). The solver returns the search limit in these cases and skips bisection.
- **skipped** means no search was run (`null`). The driver requires a fixed-temperature maximum of at least 0.4 without $Z$ or 0.5 with $Z$ to run the respective search.

For $n=11,20$, all three no-$Z$ channels were subcritical at the lower endpoint. The two $\Omega_0/k_B$ values are 94.982 and 99.507 K, giving search floors of 47.49 and 49.75 mK. Thus the floors are both about 50 mK. The fixed-temperature comparison is at ten times the corresponding floor.

**Direct temperature check.** Since the search stops if the lower endpoint is subcritical, we evaluated all three channels without $Z$ at 18 temperatures per point spanning $0.0005\le T/\Omega_0\le0.25$, using the search settings. The leading eigenvalues at the lower endpoint were 0.5361 ($n=11$) and 0.8823 ($n=20$). Their largest sampled values were 0.6650 at $T/\Omega_0=0.15$ and 0.9382 at $0.03$, respectively. No sampled value reached one. This finite check does not exclude a crossing between samples. The grid and all eigenvalues are in `phonon_checks.json`, together with fresh evaluations of all 66 fixed-temperature eigenvalues in the table (11 points, three channels, two treatments of $Z$).

**Additional five points.** We also ranked the thick-sample *static* $m=0$ wins by $\lambda_0$ and took the five largest. The triples below use the same $T_{\rm ref}$ and channel order as above.

| $(n,D,n_e)$ | Static $\lambda_0$ | No $Z$ | With $Z$ | Leading $m$ in both |
|---|---:|---|---|---:|
| (8, 1.2, 0.5) | 0.2258 | (0.063, 0.074, 0.044) | (0.062, 0.072, 0.043) | +1 |
| (9, 1.2, 0.3) | 0.2214 | (0.047, 0.046, 0.032) | (0.046, 0.045, 0.031) | 0 |
| (9, 1.2, 0.7) | 0.2089 | (0.046, 0.040, 0.031) | (0.045, 0.039, 0.030) | 0 |
| (12, 1.0, 0.5) | 0.1927 | (0.045, 0.055, 0.029) | (0.045, 0.053, 0.028) | +1 |
| (12, 0.8, 1.7) | 0.1668 | (0.057, 0.062, 0.036) | (0.056, 0.060, 0.036) | +1 |

The dynamic calculation favors $m=+1$ at three of these points. Both $n=9$ cases still favor $m=0$, with $\mu_0=0.04637,0.04463$ including $Z$. No temperature search ran for any of these five points. The `diag_n20_negbk2` diagnostic came from a row that failed the static Hartree convergence cut. It is excluded from both samples.

### 3.3 Finite sequence with damped Hartree mixing

`exp2_inf_clean.json` gives 15 separate static calculations at $D=0.8$, $g=g_0$, $T=50$ mK and `n_wedge=24`. They use `hartree_damped` with 18 radial nodes, 12 angles in the $C_3$ sector, $k_{\max}=0.85$ nm$^{-1}$, mixing 0.10 and residual below $2\times10^{-6}$ eV. The three energy differences in meV are $u_{\rm out}=u_0-u_{n-1}$, $u_{\rm surf}=u_0-u_1$ and $u_{\rm mid}=u_{n/2-1}-u_{n/2}$. The curvature column $b$ is defined in section 3.4.

| $n$ | $n_e$ | $u_{\rm out}$ | $u_{\rm surf}$ | $u_{\rm mid}$ | $b$ | $\lambda_0$ | $\lambda_{+1}$ | $\lambda_{-1}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 12 | 0.9 | 112.5 | 24.5 | 3.5 | 1.23 | 0.212 | 1.178 | 0.029 |
| 12 | 1.3 | 122.7 | 24.1 | 4.4 | 5.50 | 1.495 | 3.176 | 0.668 |
| 12 | 1.7 | 132.3 | 23.4 | 5.3 | 15.77 | 0.166 | 0.160 | 0.133 |
| 16 | 0.9 | 108.9 | 24.0 | 1.3 | 1.16 | 0.180 | 1.055 | 0.023 |
| 16 | 1.3 | 120.2 | 23.3 | 2.0 | 9.37 | 0.648 | 1.583 | 0.349 |
| 16 | 1.7 | 131.1 | 22.5 | 2.8 | 6.22 | 1.445 | 3.047 | 0.583 |
| 20 | 0.9 | 105.0 | 23.7 | 0.4 | 1.12 | 0.166 | 1.011 | 0.021 |
| 20 | 1.3 | 117.9 | 23.1 | 1.0 | 16.02 | 0.606 | 1.492 | 0.330 |
| 20 | 1.7 | 130.0 | 22.1 | 1.6 | 10.28 | 0.705 | 1.645 | 0.301 |
| 26 | 0.9 | 98.9 | 23.4 | -0.2 | 1.09 | 0.154 | 0.974 | 0.019 |
| 26 | 1.3 | 114.2 | 22.8 | 0.3 | 1.53 | 0.236 | 1.047 | 0.040 |
| 26 | 1.7 | 127.1 | 21.7 | 0.8 | 14.67 | 0.570 | 1.387 | 0.240 |
| 32 | 0.9 | 92.4 | 23.2 | -0.4 | 1.13 | 0.161 | 0.969 | 0.020 |
| 32 | 1.3 | 107.8 | 22.4 | 0.0 | 25.22 | 0.388 | 1.200 | 0.174 |
| 32 | 1.7 | 122.0 | 21.5 | 0.3 | 19.65 | 0.544 | 1.301 | 0.233 |

Here $m=+1$ leads at 14/15, including $n=32,n_e=1.3$ despite $b=25.22$. The exception is the small $m=0$ lead at $n=12,n_e=1.7$. The $n=26,n_e=1.3$ row carries the contour flag `mixed_c1_p4`. The solver omits incomplete off-center groups that do not contain six symmetry partners, so this row warrants particular caution. The finite sequence does not justify extrapolation to an infinite stack.

### 3.4 Curvature, form factors and pair breaking

For the active band, $\mathcal B=-2\,\mathrm{Im}\,\mathcal Q_{xy}$ with $\mathcal Q$ the quantum geometric tensor computed from the velocity matrix elements. The diagnostic in the map is

$$
b=\overline{\mathcal B k^2}_{\rm DOS}
 =\frac{\sum_i d_i\,\mathcal B(\mathbf k_i)|\mathbf k_i|^2}{\sum_i d_i}.
$$

The circular lowest-Landau-level (LLL) model has constant curvature. On a warped contour, equal $b$ need not give equal pair overlaps, velocity weights or mismatch $\eta_i$. The LLL control on the actual contour uses $\mathcal F=\exp[-B|\mathbf k-\mathbf k'|^2/2-iB(\mathbf k\times\mathbf k')_z]$ with $B=b/k_{\rm eq}^2$. For the static controls without pair breaking, the solver uses the bare weights $d_i$. These controls compare rankings only.

| Static kernel | Leading counts $(+1,0,-1)$ for $b\ge2.5$ | Of these, one pair contour |
|---|---:|---:|
| Ideal LLL, bare | (113, 99, 92) | (34, 35, 37) |
| Bloch, bare | (208, 65, 31) | (71, 28, 7) |
| Bloch, 50 mK with mismatch | (216, 67, 21) | (72, 31, 3) |

Each row compares the same 304 accepted $n>6$ points, including 106 with one pair contour. Separating the bare Bloch row avoids attributing the entire difference between the first and last rows to pair breaking.

For frequency-dependent phonons, `exp2_ablations.json` compares kernels at $T=5\times10^{-3}\Omega_0$ without $Z$, using 36 frequency nodes. The entries are the leading $m$ followed by $R=\mu_0/\max(\mu_{+1},\mu_{-1})$ in parentheses. **Only the first kernel column includes $\eta$.** For the last two columns the code sets $\gamma_3=0$, holds the layer potentials fixed and recomputes the chemical potential at the target density.

| $(n,D,n_e)$ | $b$ full / $\gamma_3=0$ | Bloch with $\eta$ | Bloch | LLL | $\gamma_3=0$, Bloch | $\gamma_3=0$, LLL |
|---|---:|---:|---:|---:|---:|---:|
| (4, 0.8, 0.52) | 1.16 / 0.99 | +1 (0.11) | +1 (0.11) | +1 (0.14) | +1 (0.11) | +1 (0.11) |
| (6, 0.8, 0.8) | 1.74 / 1.51 | +1 (0.11) | +1 (0.14) | +1 (0.40) | +1 (0.13) | +1 (0.27) |
| (8, 1.2, 0.5) | 8.59 / 8.89 | +1 (0.85) | +1 (0.94) | +1 (0.97) | +1 (0.94) | 0 (1.03) |
| (9, 1.2, 0.7) | 10.45 / 10.81 | 0 (1.15) | 0 (1.08) | 0 (1.07) | 0 (1.03) | 0 (1.05) |
| (11, 0.8, 1.3) | 6.94 / 5.05 | +1 (0.44) | +1 (0.52) | +1 (0.61) | +1 (0.40) | -1 (0.80) |
| (12, 0.8, 1.7) | 15.74 / 4.16 | +1 (0.92) | +1 (0.98) | 0 (1.14) | +1 (0.34) | 0 (1.82) |

At $(12,0.8,1.7)$ with $\gamma_3=0$ the same contour and $b=4.16$ give $R=1.82$ with the ideal overlap and $R=0.34$ with Bloch overlaps. With $\gamma_3$ restored, the two $\eta=0$ ratios are 1.14 and 0.98. The full Bloch calculation with mismatch gives 0.92. At $(9,1.2,0.7)$ the Bloch calculation retains $m=0$, but its eigenvalue falls from 0.263 without mismatch to 0.046 with mismatch. Even the separate $4g_0$ test there with $Z$ at $2\times10^{-3}\Omega_0$ gives $\mu_0=0.160$. These comparisons illustrate why a leading harmonic and a transition temperature must be evaluated separately.

For context, in the ideal chiral surface-state ansatz with amplitudes proportional to $r^l e^{-i l\theta}$, $l=0,\ldots,n-1$, $r=v_0 k/\gamma_1$, the layer weights are $p_l=x^l/\sum_{j=0}^{n-1}x^j$ with $x=r^2$. The azimuthal Berry connection $i\langle u|\partial_\theta u\rangle$ is $\langle l\rangle$. Consequently $\mathcal B_n k^2=2x\partial_x\langle l\rangle=2\,\mathrm{Var}(l)$. For fixed $r<1$ the geometric distribution gives $2r^2/(1-r^2)^2$ as $n\to\infty$. At $r=1$ the uniform distribution gives $(n^2-1)/6$. This distinction concerns the ansatz (`chiral_analytic_bk2` in `swmc_model.py`). It supplies no transition criterion for the SWMc bands.

### 3.5 Cross-checks and separate RPA Coulomb calculation

**Phonon checks.** The direct 2D calculation (`exp3_checks.json`, `bz_crosscheck`) uses a Cartesian Cooper bubble at 50 mK and retains at most 650 opposite-momentum pairs. Its channel labels are harmonic diagnostics. At $(8,1.2,0.5)$ and $(12,0.8,1.7)$ the leader changes from $m=0$ on the static pair contour to $m=+1$ on the 2D grid, with 2D eigenvalues 0.092 and 0.180. At $(9,1.2,0.7)$, $m=0$ leads with 0.039. In a separate coarser finite-momentum scan up to $|\mathbf Q|=0.12$ nm$^{-1}$, the largest enhancement at the four tested points is at $(9,1.2,0.7)$, from 0.054 to 0.119. These truncated calculations test sensitivity to the contour approximation.

The Hartree and hopping variations at $(8,0.8,1.5)$ and $(10,0.8,1.7)$ favor $m=+1$ in 19/20 trials. The exception is $\delta=0$ at $n=10$, with $\lambda_0=0.08221$ and $\lambda_{+1}=0.08186$. The linear-potential hole checks at $n=7,8,10$ favor $m=-1$ at 11/12 points. The sole $m=0$ lead has $\lambda_0=0.158$ at $n=8,n_h=0.6$ (`exp2_sensitivity_and_holes.json`).

**Coulomb setup.** This is a separate pairing kernel, with no simultaneous phonon attraction. For gate distance $d_M$ and dielectric constant 5 the bare interaction is $V_q=2\pi[e^2/(4\pi\epsilon_0)]\tanh(qd_M)/(5q)$. In the positive-static-polarization convention the code uses

$$
W(\nu,\mathbf q)=\frac{V_q}{1+V_q\,\mathrm{Re}\,\Pi(\nu,\mathbf q)},\qquad K=-W\mathcal F .
$$

The active-band polarization uses `nk_pol=41`, a temperature floor of 1 K for the Fermi functions, and interpolation on 18 radii and six angles per $60^\circ$. In the dynamic calculation $W$ is tabulated at zero and 14 positive frequency transfers and interpolated linearly between nodes. The pairing sum uses 20 positive frequencies (six Matsubara plus 14 quadrature nodes). The Coulomb calculation omits normal-state $Z$ and vertex corrections. A positive leading eigenvalue of this kernel alone is insufficient evidence for a transition.

**Experiment 3.** These single-grid comparisons use `hartree_qm_sc` with `nk=49` and $d_M=30$ nm. Static RPA uses 50 mK and 15 meV, dynamical RPA 0.10 K and 25 meV. Each triple is $(\lambda_0,\lambda_{+1},\lambda_{-1})$. The static leader is $m=-1$ in all seven cases. Small differences in the dynamic columns, particularly at $n=8,9$, are unresolved with respect to discretization.

| $(n,D,n_e)$ | `n_wedge` | Static | Dynamical | Dynamic leader |
|---|---:|---|---|---:|
| (4, 0.8, 0.52) | 24 | (0.031, 0.000, 0.500) | (1.753, 2.740, 2.253) | +1 |
| (6, 0.8, 0.8) | 24 | (0.123, 0.006, 1.290) | (4.120, 5.885, 4.482) | +1 |
| (7, 1.0, 1.5) | 16 | (0.134, 1.119, 3.806) | (7.017, 19.753, 12.312) | +1 |
| (8, 1.2, 0.5) | 24 | (0.263, 0.052, 0.481) | (1.016, 1.015, 1.014) | 0 |
| (9, 1.2, 0.7) | 16 | (0.155, 0.024, 0.248) | (0.505, 0.500, 0.501) | 0 |
| (11, 0.8, 1.3) | 24 | (0.093, 0.003, 1.653) | (7.377, 7.979, 6.416) | +1 |
| (12, 0.8, 1.7) | 24 | (0.028, 0.001, 0.203) | (0.843, 0.764, 0.791) | 0 |

**Cutoff comparison at one fixed contour grid.** For $(12,0.8,1.7)$, `run_coulomb_grid.py` also repeats the `run_inf_clean.py` calculation with the damped Hartree solution in section 3.3. All rows in the next table use **`n_wedge=24`, $N_k=72$, $T=0.10$ K**. The first three vary the cutoff and the associated frequency grids at fixed gate distance. The last changes gate distance. At the reference cutoff and gate distance, 0.840 here and 0.843 in experiment 3 use different Hartree backgrounds.

| $d_M$ (nm) | $\Lambda_c$ (meV) | $\lambda_0$ | $\lambda_{+1}$ | $\lambda_{-1}$ |
|---:|---:|---:|---:|---:|
| 30 | 15 | 0.503 | 0.457 | 0.468 |
| 30 | 25 | 0.840 | 0.762 | 0.789 |
| 30 | 35 | 1.114 | 1.015 | 1.055 |
| 15 | 25 | 0.720 | 0.635 | 0.666 |

These are values on one numerical grid. The spread measures sensitivity to the cutoff at fixed contour resolution. At 25 meV and 30 nm the leading $m=0$ mode has dominant $L=+3$ and winding $+3$ in the outer-sublattice gauge on each of the five contour grids in section 4.1. This motivates an $f$-wave-like candidate for further testing.

## 4. Numerical sensitivity and limits

### 4.1 Coulomb contour resolution at $(12,0.8,1.7)$

We reused the **same damped Hartree solution** throughout, with $d_M=30$ nm, $\epsilon_r=5$ in the interaction, $T=0.10$ K, $\Lambda_c=25$ meV, `nk_cart=161`, `nk_pol=41` and `n_omega=20`. We varied the number of points per $120^\circ$ sector of the single pair contour. The code regenerates the polarization interpolation domain from the maximum momentum transfer on each contour, using the same interpolation rule. The last column compares $m=0$ with its closest competitor. Data for both this test and the previous table are in `coulomb_grid.json`.

| `n_wedge` | $N_k$ | $\lambda_0$ | $\lambda_{+1}$ | $\lambda_{-1}$ | $\lambda_0/\max(\lambda_{+1},\lambda_{-1})$ |
|---:|---:|---:|---:|---:|---:|
| 16 | 48 | 0.708064 | 0.638865 | 0.659497 | 1.07364 |
| 24 | 72 | 0.839825 | 0.762149 | 0.788960 | 1.06447 |
| 32 | 96 | 0.957679 | 0.874680 | 0.904448 | 1.05885 |
| 48 | 144 | 1.054310 | 0.971492 | 1.003165 | 1.05098 |
| 80 | 240 | 1.165158 | 1.081738 | 1.114532 | 1.04542 |

The order $\lambda_0>\lambda_{-1}>\lambda_{+1}$ holds at all five resolutions. The relative lead decreases from 7.4% to 4.5%. **At fixed physical inputs, $\lambda_0$ is below one on the first three grids and above one on the last two.** Increasing `n_wedge` from 48 to 80 still changes it by 0.111. There is no extrapolation here. Convergence of a Hartree iteration, refinement of the polarization grid or a close channel ratio cannot settle this contour error. Neither the continuum ordering nor the sign of $\lambda_0-1$ in that limit follows from these data.

**Holding the screening table fixed.** To isolate contour sampling, we set the polarization ranges once from the 80-point sector ($q_{\max}=1.028216$ nm$^{-1}$, $k_{\max}^{\rm pol}=0.68$ nm$^{-1}$). Each row below uses a common table across the two contour sizes. Starting from the first row, we change one setting at a time. The first three columns give the number of positive pairing frequencies, the linear size of the polarization integration grid and the number of transfer radii.

| `n_omega` | `nk_pol` | `nq_r` | $\lambda_0$ at `n_wedge=24` | $\lambda_0$ at `n_wedge=80` |
|---:|---:|---:|---:|---:|
| 20 | 41 | 18 | 0.839821 | 1.165158 |
| 28 | 41 | 18 | 0.799350 | 1.151506 |
| 20 | 61 | 18 | 0.834551 | 1.156070 |
| 20 | 41 | 35 | 0.874981 | 1.290436 |

With the first row's settings, further contour refinement to 160 and 320 points per sector gives 1.266470 and 1.311534. The $m=0$ channel leads in all ten tests. The change from 24 to 80 persists with screening held fixed. Changing just the transfer radii from 18 to 35 at 80 changes $\lambda_0$ by 0.125. These sensitivities preclude interpreting the finer contour alone as evidence of joint convergence.

For this control `run_screening_control.py` uses one representative of each six-point orbit on a $60^\circ$ arc and sums $K(\mathbf k,R^s\mathbf k')-K(\mathbf k,-R^s\mathbf k')$ with the $C_3$ phases. The two opposite points have opposite gap signs, canceling the factor of $1/2$ in the redundant representation. An iterative solver applies the frequency interpolation and momentum blocks separately. At the common 80-point setting in the first row all three eigenvalues agree with the original dense calculation within $10^{-10}$. The largest eigenpair residual in `screening_control.json` is below $10^{-9}$. These are checks of the discrete operator only.

### 4.2 Phonon discretizations at $(8,0.8,1.3)$

For comparison, `exp3_checks.json` records separate phonon checks at **another point** using `hartree_qm_sc` with `nk=61`. The first two rows use the static calculation at 50 mK. The last two are dynamic without $Z$ at $T=5\times10^{-3}\Omega_0$. This table tests neither the Coulomb kernel nor the other thicknesses.

| Parameter | Values | $m=0$ | $m=+1$ |
|---|---|---|---|
| `n_wedge` | 12 / 16 / 24 / 36 / 48 | 0.3930 / 0.3836 / 0.4079 / 0.3981 / 0.4001 | 0.7420 / 0.7253 / 0.7696 / 0.7515 / 0.7552 |
| `nk_cart` | 101 / 161 / 221 | 0.407921 / 0.407944 / 0.407950 | 0.769602 / 0.769643 / 0.769654 |
| Frequency nodes | 28 / 40 / 56 / 76 | 0.147512 / 0.147511 / 0.147510 / 0.147510 | 0.390412 / 0.390373 / 0.390360 / 0.390354 |
| $\Lambda/\Omega_0$ | 5 / 8 / 12 / 18 | 0.147510 / 0.147510 / 0.147510 / 0.147511 | 0.390358 / 0.390362 / 0.390364 / 0.390366 |

### 4.3 What remains open

The phonon map is a finite, static survey. Dynamic calculations cover selected points only. The Coulomb estimate depends on contour resolution and cutoff. Neither calculation includes exchange-induced band reshaping, competition with half-metallic, dual-surface or density-ordered phases, a combined Coulomb–phonon pairing equation, or vertex corrections. The calculations give no bound on the size of the omitted corrections. Whether a stable $n>6$ quarter metal actually develops an $m=0$ superconducting state, and whether Berry-curvature growth drives such a transition, remain open.

## 5. References

The ideal-model comparison and band parameters come from the sources identified in the problem and original submission.

- Chou, Zhu, Sau and Das Sarma, [arXiv:2512.23790](https://arxiv.org/abs/2512.23790), circular phonon model and numerical benchmarks.
- Ghazaryan, Holder, Berg and Serbyn, [arXiv:2211.02492](https://arxiv.org/abs/2211.02492), continuum Hamiltonian and SWMc parameters.

The original submission also cites [Chou and Das Sarma](https://arxiv.org/abs/2612.15749) for dynamical screening, [Primeau, Zhang and Lin](https://arxiv.org/abs/2610.14480) for geometry and pair breaking, and [Sourounis and Oppeneer](https://arxiv.org/abs/2610.18286) for phonon pairing near phase boundaries. All numerical comparisons reported here use the code and data included with this submission.

## 6. Reproduction

Run from the folder containing `solution.md`. The quick audit uses only the Python standard library. It recomputes the static winners and point selection without relying on the labels in the dynamic file.

```sh
python3 audit.py --maps-only
python3 audit.py
```

For a fresh numerical calculation use Python 3.10, NumPy, SciPy, Matplotlib and ContourPy. See `requirements.txt` for the tested versions. The first two scripts write `phonon_checks.json` and `coulomb_grid.json`. The next two use the saved Hartree backgrounds in `coulomb_grid.json` to generate `screening_control.json` and `pocket_check.json`. The pocket check also recomputes the phonon background.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 run_phonon_checks.py
python3 run_coulomb_grid.py
python3 run_screening_control.py
python3 run_pocket_check.py
python3 audit.py
python3 plot_review.py
```

An optional `python3 verify_searches.py` checks the original point-selection routine and reruns all 19 temperature searches at the 11 static maxima, comparing all three channels. The plot command reads the two sets of measured values and regenerates `review.png`. To rebuild the original experiments as well, run the following sequence **before** the focused scripts. The full scans are much more costly than the audit. Scripts replace the corresponding JSON files.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 validate_2512_23790.py
python3 run_exp1_map.py
python3 run_exp2_dynamic_and_ablation.py
python3 run_exp3_checks.py
python3 run_inf_clean.py
```

The map and ablation files use `null` for a ratio when the larger of the two $p$-channel eigenvalues is at most $10^{-15}$. The earlier exploratory `exp2_inf_limit.json` includes unstable iterates. Section 3.3 uses the separate damped sequence in `exp2_inf_clean.json`. The independent contour scan saves the additional cutoff results that `run_inf_clean.py` prints.

