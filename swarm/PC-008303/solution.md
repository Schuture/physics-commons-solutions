# PC-008303 — Quantitative elongation of tin whiskers during aging and thermal cycling

**Partial result.** For an already nucleated β-Sn whisker, this model converts a stress history, temperature and effective root geometry into $dL/dt$ and the length added in each cycle. It represents the surrounding grain structure by an effective boundary diffusivity, a feeding height and a collection radius. A blocked arc models partial loss of contact. The calculations below use prescribed root histories and either prescribed or modeled film stress.

In the linear cycling example, the radius falls from 2 to 0.30 µm ($0.15a_0$), the crack half-angle grows from zero to $0.98\pi$, the sliding friction stress is 1 MPa and the oxide thickness times fracture stress is 2 Pa·m. The largest increment is 220.1 nm at cycle 206 for a 100 µm collection radius, giving 34.33 µm added in 250 cycles. At 12 µm the peak is 131.3 nm at cycle 211 and the total is 19.44 µm. **Changing just the final radius to $0.50a_0$ lowers the 100 µm result to 124.4 nm at cycle 214 and 26.14 µm total.** Section 5 separates endpoint choices from the timing of narrowing and cracking.

## 1. Relation to earlier work and the open question

- [Boettinger et al. (2005), Acta Materialia 53, 5033–5050](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=853388), Eqs. [7]–[8] and Appendix [A2]–[A10], supply the intact-root reference and the beam relations used for room-temperature aging. The model here uses a linear diffusional creep law and explicitly evolves the intermetallic compound (IMC) thickness.
- [Sarobol et al. (2016), *Mitigating Tin Whisker Risks*, Ch. 1](https://catalogimages.wiley.com/images/db/pdf/9780470907238.excerpt.pdf), especially pp. 4–7 and 10–13, describe sliding, oxide fracture and the rise and fall of growth during narrowing and detachment. The [earlier Wang, Blendell & Handwerker study](https://doi.org/10.1007/s10853-013-7788-5) is listed in the problem for its cycling trend fit using early striations to estimate diffusivity. Here the contribution is a two-dimensional calculation of flux for a given cracked arc and its use in conditional length histories.
- [Chason et al. (2008), Applied Physics Letters 92, 171901](https://nepp.nasa.gov/whisker/reference/tech_papers/2008-Chason-whisker-Sn-and-SnPb.pdf), Fig. 1, provide a reference stress scale. Stress measurements and population-level hillock volumes give context for the examples. They do not validate the length history of an individual whisker.

No striation spacings are used to calibrate or test these calculations. Predicting the evolution of radius and contact from microstructure, identifying local transport and sliding parameters, and testing both the aging and cycling rates against independent measurements remain open. The model omits crystallographic anisotropy, individual three-dimensional grain boundaries, explicit attachment kinetics and nonlinear creep at high stress.

## 2. Transport to a partly blocked root

### 2.1 Annulus, conductance and incorporation

A root of radius $a$ is fed laterally through height $\ell$ from a circular cell of radius $b>a$. Scale the radius by $b$, so $r\in[\rho,1]$ and $\rho=a/b$. The symmetric blocked arc has **half-angle** $\phi$ with $0\le\phi<\pi$. The root conditions on the dimensionless field $u$ are

$$
 u_r(\rho,\theta)=0\quad (|\theta|<\phi),\qquad
 u(\rho,\theta)=0\quad (\phi<|\theta|\le\pi).
$$

We consider two choices of how the film feeds the root.

1. **Outer-Dirichlet Laplace.** Set $\nabla^2u=0$ and $u(1,\theta)=1$. The driving stress drop is measured from the outer boundary to the conducting root. The conductance is $G_L=(2\pi)^{-1}\int_{-\pi}^{\pi}\rho u_r(\rho,\theta)\,d\theta$.
2. **Uniform-supply Poisson.** Set $\nabla^2u=-s$ and $u_r(1,\theta)=0$. Integration fixes the flux per $2\pi$ to $s(1-\rho^2)/2$. To use the cell-mean stress drop, divide this flux by the area mean $\bar u$ to get $G_P^{\rm avg}$. Dividing instead by the azimuthal mean at $r=1$ gives $G_P^{\rm edge}$, included in the grid. All Poisson rates below use the area mean.

Assume quasi-steady, isotropic diffusion and incorporation of all arriving tin. With a positive net stress drop $\Delta\sigma$, molar volume $\Omega=1.7\times10^{-5}$ m³/mol and $R=8.314462618$ J/(mol K), the molar flow and elongation rate are

$$
 \dot n_{\rm Sn}=\frac{2\pi\ell D_{\rm eff}}{RT}G(\rho,\phi)\,\Delta\sigma,
 \qquad
 v=\frac{dL}{dt}=\frac{\Omega\dot n_{\rm Sn}}{\pi a^2}
     =\frac{2\ell\Omega D_{\rm eff}}{RTa^2}G(\rho,\phi)\,\Delta\sigma .
$$

Thus $v$ has units of length per time. $G$ already accounts for the blocked fraction when integrating the flux. Multiplying the transport rate by that fraction's complement again would count the blockage twice. We take compression as negative and use $\Delta\sigma=[-\sigma_f-\sigma_{\rm crit}]_+$, where $[z]_+=\max(z,0)$.

### 2.2 Computing the conductance

Put $L_0=\ln(1/\rho)$, $c=\cos(\phi/2)$, $\xi=\ln r$ and $q(\theta)=u_\xi(-L_0,\theta)$. The change of variable $\cos(\theta/2)=c\cos\gamma$ on $\phi<\theta\le\pi$ absorbs the inverse-square-root flux singularity at a mixed boundary junction. Expand the flux **measure** and its cosine moments as

$$
 q(\theta)\,d\theta=2\sum_{j=0}^{N-1} d_j\cos(2j\gamma)\,d\gamma,\qquad
 F_{mj}=\frac{4}{\pi}\int_0^{\pi/2}
           \cos(2j\gamma)\cos(m\theta(\gamma))\,d\gamma .
$$

The full-circle mean flux is $d_0$ and the nonconstant Fourier coefficients are $F d$. In log radius the nonzero Fourier modes give root trace coefficients $-\tanh(mL_0)(F d)_m/m$ for Laplace, or $-\coth(mL_0)(F d)_m/m$ for Poisson. Project zero trace on the intact arc. The part with multiplier $1/m$ is diagonal after projection. Indeed,

$$
 \sum_{m\ge1}\frac{\cos(m\theta)\cos(m\theta')}{m}
 =-\tfrac12\ln(2|\cos\theta-\cos\theta'|)
 =-\ln c + \sum_{j\ge1}\frac{\cos(2j\gamma)\cos(2j\gamma')}{j}.
$$

The second equality uses $\cos\theta=c^2\cos(2\gamma)+c^2-1$. Define $e_0=(1,0,\dots)^T$, $D=\operatorname{diag}(-2\ln c,1/2,1/4,\ldots)$ and

$$
 A(H)=D+\tfrac12 F^T\operatorname{diag}_{m=1}^M
                  \left(\frac{H(mL_0)-1}{m}\right)F.
$$

- Laplace solves $[A(\tanh)+L_0e_0e_0^T]d=e_0$ and returns $G_L=d_0$.
- Poisson uses $s=1$ and the radial particular solution $u_0=\tfrac12\ln(r/\rho)-(r^2-\rho^2)/4$. Fix $d_0=(1-\rho^2)/2$ by conservation and solve $A(\coth)d=W_0 e_0$ for the remaining coefficients and the additive mean $W_0$. Then $G_P^{\rm avg}=d_0/(\bar u_0+W_0)$ with $\bar u_0=L_0/[2(1-\rho^2)]-(3-\rho^2)/8$.

The remainder weights decay exponentially in $mL_0$. The moments use midpoint quadrature on a finite cosine polynomial, since $\cos(m\theta)=T_{2m}(c\cos\gamma)$ with $T_j$ the Chebyshev polynomial. For the cycling runs $N=24$ and $M=40$ before dropping tail weights below numerical precision.

### 2.3 Limiting cases and numerical verification

For an **intact root** the radial solutions give

$$
 G_L(\rho,0)=\frac1{L_0},\qquad
 G_P^{\rm avg}(\rho,0)=\frac{(1-\rho^2)^2}{L_0-3/4+\rho^2-\rho^4/4}.
$$

The solver uses radial formulas directly for $\phi=0$. On nine intact test radii from 0.001 to 0.95 the separate graded finite-element solution at $n_{\rm base}=80$ has maximum relative differences below $2.8\times10^{-13}$ for Laplace and $2.0\times10^{-4}$ for Poisson.

For **small $\rho$** the diagonal term adds $-2\ln c$ to either intact resistance $1/G$ to leading order. The Laplace correction follows from $F_{10}=-2\sin^2(\phi/2)$ and $\tanh L_0-1=-2\rho^2+O(\rho^4)$,

$$
 G_L^{-1}=L_0-2\ln c-4\rho^2\sin^4(\phi/2)+O(\rho^4)\qquad (\phi\text{ fixed}).
$$

For a **narrow conducting arc** with $\epsilon=\pi-\phi\ll1$, $c\simeq\epsilon/2$ gives $G_L\sim1/\ln[4/(\rho\epsilon^2)]$ in the large-domain approximation. At $\rho=0.02$ and $\phi=0.99\pi$, the numerical value 0.08185 is still 32.0% of the intact 0.25562. At $\epsilon=10^{-4}$ radians, $G_L=0.04216314$. The leading resistance $L_0-2\ln c$ gives a relative conductance difference of $6.74\times10^{-5}$ there, reduced to $1.35\times10^{-8}$ with the dipole correction.

For a **thin annulus**, the Laplace strip approximation at fixed $0<\phi<\pi$ is $(1-\phi/\pi)/L_0+2\ln(2)/\pi^2$. The constant is the excess flux from the two ends of the intact interval. For one isolated junction in a strip of height $L_0$, the inward derivative at distance $x>0$ along the conducting side is $[L_0\sqrt{1-e^{-\pi x/L_0}}]^{-1}$. Integrating its excess over $1/L_0$ gives $2\ln(2)/\pi$ per junction before division by $2\pi$. At $\rho=0.95,\phi=\pi/2$, the numerical $G_L=9.888324$ differs from the strip expression by less than $10^{-10}$.

**Spectral refinement** at $\rho=0.5$, $\phi=0.75\pi$ gives $G_L=0.501109577726$ and $G_P^{\rm avg}=0.310528736862$. The entries are absolute relative differences from $(N,M)=(64,160)$ for the first pair of columns and $(32,160)$ for the second pair.

| $N$ at $M=160$ | Laplace | Poisson | $M$ at $N=32$ | Laplace | Poisson |
|---:|---:|---:|---:|---:|---:|
| 1 | 4.19e−3 | 5.81e−3 | 1 | 1.52e−2 | 8.11e−3 |
| 2 | 5.77e−7 | 6.89e−8 | 4 | 4.99e−5 | 5.71e−5 |
| 4 | 3.51e−12 | 3.89e−12 | 8 | 6.13e−8 | 7.01e−8 |
| 8 | <1e−14 | <1e−14 | 16 | 2.65e−13 | 3.04e−13 |
| 32 | <1e−14 | <1e−14 | 32 | <1e−14 | <1e−14 |

**Independent discretization.** Piecewise-linear triangular finite elements in $(\xi,\theta)$ on the half-annulus use a mesh graded toward the inner wall and the junction. The discrete Laplace energy divided by $\pi$ gives $G_L$. The Poisson mean uses quadrature with weight $e^{2\xi}$. Relative differences from the spectral solution decrease by approximately a factor of four on the last refinement in these tests.

| $\rho$ | $\phi/\pi$ | $n_{\rm base}$ | Triangles | Laplace | Poisson |
|---:|---:|---:|---:|---:|---:|
| 0.02 | 0.50 | 80 | 25,600 | 1.50e−4 | 2.35e−4 |
| 0.02 | 0.50 | 160 | 102,400 | 3.79e−5 | 5.94e−5 |
| 0.02 | 0.50 | 320 | 409,600 | 9.56e−6 | 1.50e−5 |
| 0.02 | 0.90 | 160 | 102,400 | 3.05e−4 | 3.46e−4 |
| 0.02 | 0.90 | 320 | 409,600 | 7.83e−5 | 8.87e−5 |
| 0.20 | 0.75 | 160 | 82,560 | 1.27e−4 | 1.73e−4 |
| 0.20 | 0.75 | 320 | 329,600 | 3.21e−5 | 4.37e−5 |

See [the verification data](data/bvp_verification.json) and Figure 2a–b for the other cutoffs and mesh sizes.

**Finite-volume check at the cycling geometries.** [polar_fvm.py](polar_fvm.py) balances fluxes across sectors of a half-annulus. Each radial face couples adjacent centers with weight $\Delta\theta/\ln(r_2/r_1)$. An angular face has weight $\ln(r_{\rm out}/r_{\rm in})/\Delta\theta_{\rm centers}$. The sector areas set the Poisson source. The mesh clusters at the root and at the junction, where a face separates the two boundary conditions. At the four peak geometries in Section 5.2 with $r_f=0.15$ or 0.50, $p_f=0.98$ and either $b$, the largest relative Laplace difference from Galerkin falls from $3.59\times10^{-4}$ on $80\times160$ cells to $9.22\times10^{-5}$ on $160\times320$. For the small, heavily blocked endpoint $(\rho,\phi/\pi)=(0.002,0.995)$ it falls from $6.01\times10^{-4}$ on $160\times320$ to $1.56\times10^{-4}$ on $320\times640$. [The table](data/polar_fvm.csv) also gives the Poisson results and the relative imbalance between integrated supply and root flux.

### 2.4 Dependence on the supply condition

At $\rho=0.02$ with no crack, $G_P^{\rm avg}=0.31596$ versus $G_L=0.25562$. At $\rho=0.7$ and $\phi=0.8\pi$, $G_P^{\rm avg}/G_L=0.2455$. With uniform supply and an insulated outer wall, material behind the blocked arc must diffuse around the root. A prescribed outer potential allows direct radial feeding near the remaining contact. The normalizations refer to different stress drops, so a comparison at equal numerical drive is conditional on the choice of film model.

![Figure 1. Relative Laplace conductance, ratio of supply models, and flux and potential on the root.](figures/fig1_mixed_bvp_conductance.png)

[Conductance grid](data/bvp_conductance_grid.csv)

## 3. Comparison with the growth laws in the literature

### 3.1 Feeding area and radius dependence

With an intact root and a given positive stress drop $\Delta\sigma$, the radial flux magnitude at $a$ is $J=D_{\rm eff}\Delta\sigma/[RTa\ln(b/a)]$. Multiplying by the cylindrical feeding area $2\pi a\ell$ and dividing the volume flow by $\pi a^2$ gives

$$
 v_{\rm wall}=\frac{2\ell}{a}\,\Omega J.
$$

For $\ell=d_f$ this recovers [Boettinger et al., Eq. [7], pp. 21–22](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=853388#page=21) with $D_{\rm eff}=2\lambda D_{\rm gb}/g$. In [Sarobol et al., Eqs. (1.1)–(1.6), pp. 4–7](https://catalogimages.wiley.com/images/db/pdf/9780470907238.excerpt.pdf#page=4), the stepped-cone accumulation area $A_{\rm accum}=\pi a^2$ gives $v_{1.6}=\Omega J$. Their ratio at the **same net drive** is $2\ell/a$. The radius powers thus depend on the area through which a given flux is taken to enter. For fixed $\ell$, $v_{\rm wall}$ scales as $a^{-2}/\ln(b/a)$, while $v_{1.6}$ scales as $a^{-1}/\ln(b/a)$.

In our sign convention, the positive part of their stress drop [Eq. (1.5)] for an intact stepped cone is
$$
 \Delta\sigma=\left[-\sigma_f-\sigma_{\rm fric}\frac{A_{\rm slide}}{A_{\rm accum}}-\frac{2\Gamma}{a}\right]_+,
 \qquad \frac{A_{\rm slide}}{A_{\rm accum}}=\frac{1}{\tan\theta},
 \qquad \Gamma=t_{\rm ox}\tau_{\rm ox}.
$$
Here $\theta$ is the cone angle, distinct from the polar coordinate in Section 2. Section 5 changes the sliding area to account for partial contact while retaining the full oxide term.

For a separate sensitivity case we assign the wall an area equal to the stepped cone's **sliding** area $\pi a^2/\tan\theta$. This choice gives $\ell=a/(2\tan\theta)$ and $v_{\rm wall}/v_{1.6}=1/\tan\theta$ at equal drive. Equating a feeding area to a sliding area is an extra assumption. This factor describes the two choices of geometry.

### 3.2 Early narrowing and partial detachment in Sarobol et al.

[Sarobol et al., Section 1.2.2, pp. 12–13](https://catalogimages.wiley.com/images/db/pdf/9780470907238.excerpt.pdf#page=12) describe an **initial rise followed by a fall in growth rate**. During early narrowing their Eqs. (1.2) and (1.4) give an increasing flux for a shrinking radius in the relevant range ($b/a>e$ at fixed drop). They discuss possible limitations from root diffusion or attachment. When asymmetric cracking has detached the root from some neighbors, contact is lost and the chapter introduces a one-dimensional approximation to the **later** gradient,

$$
 (\nabla\sigma)_{\rm 1D}=\frac{\Delta\sigma}{3a_0-a}\qquad\text{[Eq. (1.7)]}.
$$

They also allow arrest if the drive fails to overcome sliding friction and the oxide [Eq. (1.8), p. 13]. The qualitative sequence is prior work. Applying Eq. (1.7) alone to every cycle would skip the early regime.

A limited comparison is possible at the **same positive stress drop**. Here the mean radial gradient over the entire circumference, including the blocked arc, is $\Delta\sigma\,G/a$. Its ratio to the one-dimensional gradient is

$$
 \mathcal{R}=\frac{3a_0-a}{a}G(a/b,\phi).
$$

This compares a perimeter average in an annulus with a one-dimensional estimate in another geometry. The two models also use different feeding areas. The gradient ratio alone therefore gives no measure of velocity or prediction error. We assign the blocked angles for this comparison. For illustration, the [gradient table](data/sarobol_eq17_error.csv) retains its original filename and now contains only narrowed, partially blocked examples. At $b/a_0=20$ the Laplace results include

| $a/a_0$ | $\phi/\pi$ | $(3a_0-a)/a_0$ | $(a/G_L)/a_0$ | $\mathcal R_L$ |
|---:|---:|---:|---:|---:|
| 0.40 | 0.80 | 2.60 | 2.504 | 1.038 |
| 0.40 | 0.95 | 2.60 | 3.600 | 0.722 |
| 0.20 | 0.80 | 2.80 | 1.391 | 2.013 |
| 0.20 | 0.95 | 2.80 | 1.939 | 1.444 |

The ratios vary with both radius and conducting arc. Equation (1.7) enters only this comparison. We do not assign a transition cycle to the chapter’s model.

![Figure 2. Spectral and finite-element convergence, followed by ratios of annular mean to one-dimensional gradients in narrowed, partially blocked geometries.](figures/fig2_convergence_and_sarobol_error.png)

## 4. Room-temperature aging driven by intermetallic growth

### 4.1 From the stress history to the growth rate

For a known stress history, use the velocity in Section 2.1 with $\Delta\sigma=[-\sigma_f]_+$ in this benchmark. We neglect sliding and oxide thresholds for the aging example to recover the intact-root reference. To illustrate how the stress can evolve, use the thin-beam equations and the material and geometry scales in [Boettinger et al., pp. 4, 13, 17, 21–22 and 27](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=853388).

| Input | Aging calculation |
|---|---|
| Temperature and transport | $T=298$ K, $\lambda D_{\rm gb}=6\times10^{-22}$ m³/s, grain size $g=3$ µm, $D_{\rm eff}=2\lambda D_{\rm gb}/g=4\times10^{-16}$ m²/s |
| Root and cell | $a=2$ µm, $b=100$ µm, $\ell=d_f(t)$, $\phi=0$ unless specified |
| Initial film and substrate | $d_{f0}=16$ µm, $d_{s0}=152$ µm, beam length 20 mm |
| Biaxial moduli | $E'_f=78$ GPa, $E'_s=216$ GPa, $E'_i=122$ GPa for IMC |
| Reference stresses $\sigma_0$ | −15.5 MPa for Sn, −36.5 MPa for Sn–3%Cu, −4.0 MPa for Sn–2%Pb |
| Parabolic coefficients | $B_O=4.7\times10^{-20}$ and $B_S=1.76\times10^{-19}$ m²/s (Onishi and Stafford values as reported on p. 4) |

Let $h(t)=\sqrt{Bt}$ denote IMC thickness. Set $d_f=d_{f0}-(5/11)h$, $d_s=d_{s0}-(6/11)h$ and $C=4/(E'_s d_s)$. The linear-then-parabolic variant instead starts with $h=B't$, $B'=4\times10^{-14}$ m/s. At $h_*=300$ nm it switches continuously to $h^2=h_*^2+B_S(t-h_*/B')$. No-IMC controls use $h=0$.

With $\varepsilon_i^0$ the IMC stress-free strain and $\varepsilon_p$ the film's in-plane plastic strain, the common beam strain and film stress in the calculation are

$$
 \varepsilon_T=\frac{C[h E'_i\varepsilon_i^0+d_f E'_f(\varepsilon_f^0+\varepsilon_p)]}
                         {1+C(hE'_i+d_fE'_f)},\qquad
 \sigma_f=E'_f(\varepsilon_T-\varepsilon_f^0-\varepsilon_p).
$$

Set $\alpha_c=1+4E'_fd_{f0}/(E'_s d_{s0})$ and $\varepsilon_f^0=-\alpha_c\sigma_0/E'_f$. This sets the reference stress before including any IMC. At $t_0=900$ s start with $L=\varepsilon_p=0$ and evaluate the beam relation with the small $h(t_0)$ already present. Evolution for a cell of area $\pi b^2$ then follows

$$
 \dot\varepsilon_p=-\frac{\Omega D_{\rm eff}G}{RT b^2}[-\sigma_f]_+,
 \qquad
 \dot L=-\frac{2 b^2 d_f(t)}{a^2}\dot\varepsilon_p.
$$

The factor 2 converts equal in-plane incompressible creep strains to out-of-plane volume change. The calculation assigns this expelled volume to one root. A negative IMC eigenstrain acts through the beam stress. The 5.6% volume **decrease** for forming planar IMC from separate Sn and Cu on p. 16 is not treated as a positive supply of extruded tin.

### 4.2 Rates, lengths and checks

The table uses $G_L$ unless indicated. $B_O$ and $B_S$ refer to the two coefficients above. The [aging summary](data/rt_aging_summary.csv) gives the rest of the scenarios and beam deflections. Lengths are increments from $t_0$. We integrate with Radau (relative tolerance $10^{-10}$, absolute tolerance $10^{-14}$ in SI units). Intermediate tabulated values use linear interpolation in time between 300 logarithmically spaced output times from $t_0$ to $3\times10^7$ s.

| Case | $v(10^3\,\mathrm s)$ (nm/s) | $v(10^6\,\mathrm s)$ (nm/s) | $L(10^6\,\mathrm s)$ (µm) | $L(3\times10^7\,\mathrm s)$ (µm) |
|---|---:|---:|---:|---:|
| Sn, imposed −15.5 MPa | 0.0870 | 0.0870 | 86.91 | 2609.68 |
| Sn, no IMC | 0.0870 | 0.000758 | 18.15 | 18.31 |
| Sn, no IMC, $G_P^{\rm avg}$ | 0.1075 | 0.000306 | 18.26 | 18.31 |
| Sn, $\varepsilon_i^0=-5.1\times10^{-4}$, $B_O$ | 0.0870 | 0.000828 | 18.23 | 18.96 |
| Sn, $\varepsilon_i^0=-0.002$, $B_O$ | 0.0870 | 0.00105 | 18.56 | 21.00 |
| Sn, $\varepsilon_i^0=-0.002$, $B_S$ | 0.0871 | 0.00132 | 18.93 | 23.36 |
| Same, linear then parabolic | 0.0870 | 0.000851 | 18.23 | 22.84 |
| Same $B_S$ parabolic law, $\phi=0.95\pi$ | 0.0379 | 0.00538 | 16.57 | 23.29 |
| Sn, $\varepsilon_i^0=-0.02$, $B_S$ | 0.0884 | 0.00646 | 26.72 | 69.56 |
| Sn–3%Cu, $\varepsilon_i^0=-0.002$, $B_S$ | 0.2048 | 0.00233 | 43.41 | 48.05 |
| Sn–2%Pb, no IMC | 0.0224 | 0.000196 | 4.69 | 4.73 |

Two [numerical checks](data/rt_aging_results.json) help distinguish integration accuracy from the implications of the assumed creep law.

1. For $h=0$, $\sigma_f=\sigma_0\exp[-(t-t_0)/\tau_c]$ and $L=\dot L(t_0)\tau_c(1-\exp[-(t-t_0)/\tau_c])$, with $\tau_c=\alpha_c RT b^2/(E'_f\Omega D_{\rm eff}G)$. Here $\alpha_c=1.1520$. In the Sn Laplace case the maximum absolute discrepancies divided by the initial stress magnitude and final length respectively are both below $2.3\times10^{-11}$.
2. For small parabolic $h$, freezing $d_f,d_s$ and neglecting the IMC contribution in the compliance denominator yields $\dot\sigma_f+\sigma_f/\tau_c=-\kappa\dot h$, with $\kappa=4E'_f E'_i |\varepsilon_i^0|/(E'_s d_{s0}\alpha_c)$ for a negative eigenstrain. Let $z=\sqrt{t/\tau_c}$, $z_0=\sqrt{t_0/\tau_c}$, $u=e^{-(t-t_0)/\tau_c}$ and $F_D$ denote Dawson's integral. The approximate stress is
   $$
    \sigma_f(t)=u\sigma_f(t_0)-\kappa\sqrt{B\tau_c}[F_D(z)-u F_D(z_0)].
   $$
   For Sn with $B_O$ and $\varepsilon_i^0=-0.002$ the largest difference from the full thickness-dependent calculation divided by $|\sigma_0|$ is $1.42\times10^{-4}$. The difference includes the thin-IMC approximation. In this limit, once the initial stress decays, $v$ follows $\dot h\propto t^{-1/2}$.

**Comparison with observations.** At $7.86\times10^6$ s the Sn example with $B_S$ and $\varepsilon_i^0=-0.002$ gives $a^2L/(b^2d_{f0})=5.23\times10^{-4}$. Boettinger et al. estimated $8\times10^{-4}$ from a population of conical hillocks (p. 12). Hillocks can widen as they grow, while the calculation sends the volume to one fixed-radius shaft. Likewise, the Sn–Pb row describes a hypothetical active root even though that experiment showed uniform creep. These comparisons do not test the predicted length of a specific whisker.

For the same input scales, the magnitude of the in-plane rate from Eq. [8] at −10 MPa is $7.02\times10^{-10}$ s$^{-1}$. Interpolating the dashed segment at 10 MPa in [Fig. 17, p. 44](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=853388#page=44) gives about $2.23\times10^{-10}$ s$^{-1}$, a ratio of about 3.15. [fig17.py](fig17.py) records the tick and segment coordinates and can check them against the source PDF. The cause is unresolved. The rates here use the equation with the stated parameters and no graphical rescaling.

![Figure 3. Model aging length, rate and beam deflection for the illustrated stress and intermetallic scenarios.](figures/fig3_rt_aging_boettinger.png)

## 5. Thermal cycling with a changing root

### 5.1 Inputs, loading and rate law

In the two headline examples the **final radius is $a_{250}=0.15a_0=0.30$ µm, the final crack half-angle is $\phi_{250}=0.98\pi$, the friction stress is $\sigma_{\rm fric}=1$ MPa and the oxide product is $\Gamma=t_{\rm ox}\tau_{\rm ox}=2$ Pa·m**. The product uses the oxide thickness and its fracture stress. These are assumed inputs. The remaining assumptions are listed here.

| Quantity | Headline input |
|---|---|
| Geometry | $a_0=d_f=\ell=2$ µm, $b=100$ or $12$ µm, outer-Dirichlet Laplace $G_L$ |
| Cell and length | One root per area $\pi b^2$, added material extruded over $\pi a_n^2$, no change to previously grown segments |
| Temperature | 250 cycles, each with a 900 s ramp from −40 to +85 °C, 900 s hot hold, 900 s return ramp and 900 s cold hold |
| Stress | Initially stress-free at −40 °C, $E'_f=78$ GPa, symmetric yield cap $\sigma_Y=12$ MPa, stress carried between cycles |
| Expansion coefficients | Sn and Si at $23.4$ and $2.6$ in units of $10^{-6}$ K$^{-1}$, so $\Delta\alpha=20.8\times10^{-6}$ K$^{-1}$ |
| Transport | $D_{\rm eff}(298\,\mathrm{K})=4.0\times10^{-16}$ m²/s, $Q_{\rm gb}=40$ kJ/mol, $\Omega=1.7\times10^{-5}$ m³/mol |
| Sliding and oxide | Friction on the intact arc only, oxide around the full perimeter, full accumulation area $\pi a_n^2$ |
| Integration | 80 substeps per ramp with midpoint mobility, each constant-temperature hold integrated in one step |

Figure 1.9 of [Sarobol et al.](https://catalogimages.wiley.com/images/db/pdf/9780470907238.excerpt.pdf#page=11) reports population densities. Both $b$ values and the ramp and hold durations here are choices. The temperature extrema follow their cycling discussion. The assumed yield cap takes its scale from the approximately −12 MPa saturation stress reported in a different, isothermal experiment by [Chason et al.](https://nepp.nasa.gov/whisker/reference/tech_papers/2008-Chason-whisker-Sn-and-SnPb.pdf). The constant expansion coefficients, yield cap and Arrhenius extrapolation are modeling assumptions.

Use one geometry per cycle. Write $r_f=a_{250}/a_0$ and $p_f=\phi_{250}/\pi$. For $n=1,\ldots,250$ let

$$
x_n=\frac{n-1}{249},\qquad f_n=x_n^q,\qquad
a_n=a_0[1-(1-r_f) f_n],\qquad \phi_n=\pi p_f f_n.
$$

Thus $a_1=a_0$ and $\phi_1=0$. The headline path is **linear**, $(r_f,p_f,q)=(0.15,0.98,1)$. The zero-flux arc has total angle $2\phi_n$. Its complement occupies fraction $c_n=1-\phi_n/\pi$ of the circumference. We use the sliding and oxide terms of Section 3 with a cylindrical sliding area $2\pi a_n\ell c_n$ and assume that the entire new cross-section must break through the oxide at its rim. This gives

$$
\sigma_{{\rm crit},n}=\sigma_{\rm fric}\frac{2\ell c_n}{a_n}
                      +\frac{2\Gamma}{a_n},\qquad
s_n(t)=[-\sigma_f(t)-\sigma_{{\rm crit},n}]_+ .
$$

With $T$ in kelvin, use

$$
 D_{\rm eff}(T)=D_{\rm eff}(298\,\mathrm K)
   \exp\!\left[-\frac{Q_{\rm gb}}R\left(\frac{1}{T}-\frac{1}{298\,\mathrm K}\right)\right],
\qquad
 K_n(T)=\frac{2\ell D_{\rm eff}(T)\Omega}{RT a_n^2}G_L(a_n/b,\phi_n).
$$

For a prescribed film stress, directly integrate $v=K_n(T)s_n(t)$. To **generate** a stress history for these examples, couple the same rate to elastic mismatch loading and in-plane relaxation as in Section 4,

$$
 \dot L=K_n(T)s_n,\qquad
 \dot\sigma_f=-E'_f\Delta\alpha\,\dot T+
          \frac{E'_f a_n^2}{2b^2 d_f}\dot L,\qquad
 \Delta L_n=\int_{\text{cycle }n}\dot L\,dt,\qquad
 L_{250}=\sum_{n=1}^{250}\Delta L_n .
$$

At $\sigma_f=\pm\sigma_Y$ suppress outward stress changes, allowing further extrusion when the drive is positive. The positive part enforces zero retraction under tension. Over each substep, $\dot T$ is constant and $D_{\rm eff}/T$ is frozen. The solver integrates the resulting linear equation on each side of activation and yield, splitting a step at a crossing. The peak is the largest of the 250 increments, with the earliest cycle used for ties. All totals are added lengths.

### 5.2 Cycle increments, endpoint sensitivity and path timing

[Sarobol et al., pp. 12–13](https://catalogimages.wiley.com/images/db/pdf/9780470907238.excerpt.pdf#page=12) already describe an initial increase and later decrease in growth rate. Section 3.2 distinguishes their early narrowing argument from the post-detachment gradient in Eq. (1.7). Here a changing two-dimensional conductance, the current extrusion area and the sliding and oxide thresholds determine the increments given the prescribed geometry. The computed peaks are conditional on those choices.

**Headline linear histories**

| $b$ (µm) | $\Delta L_1$ (nm) | Peak (nm) | Peak cycle | $L_{250}$ (µm) | First zero increment |
|---:|---:|---:|---:|---:|---:|
| 100 | 75.0 | 220.1 | 206 | 34.33 | 243 |
| 12 | 42.3 | 131.3 | 211 | 19.44 | 243 |

**Moving the endpoints.** Keep $q=1$ and every other input at its headline value for each $b$. Changing either endpoint changes the whole linear history after cycle 1. The table gives a subset of the [48 runs](data/endpoint_sensitivity.csv). Each pair of result columns shows the largest increment and its cycle, followed by the total added length.

| $a_{250}/a_0$ | $\phi_{250}/\pi$ | Peak nm (cycle), $b=100$ µm | Total µm | Peak nm (cycle), $b=12$ µm | Total µm |
|---:|---:|---:|---:|---:|---:|
| **0.15** | **0.98** | **220.1 (206)** | **34.33** | **131.3 (211)** | **19.44** |
| 0.10 | 0.98 | 215.5 (192) | 31.62 | 125.4 (195) | 17.72 |
| 0.25 | 0.98 | 214.5 (232) | 35.20 | 136.8 (240) | 20.14 |
| 0.50 | 0.98 | 124.4 (214) | 26.14 | 74.5 (234) | 14.71 |
| 0.15 | 0.995 | 220.9 (207) | 34.52 | 132.8 (212) | 19.62 |
| 0.15 | 0.80 | 201.1 (194) | 31.22 | 112.8 (197) | 17.25 |
| 0.15 | 0.50 | 167.7 (173) | 26.13 | 91.2 (174) | 14.31 |
| 0.50 | 0.50 | 166.7 (250) | 28.38 | 90.7 (250) | 15.53 |

At $b=100$ µm, changing only the final radius to $0.50a_0$ reduces the peak by 43.5% and the total by 23.9%. Changing only the final angle to $0.50\pi$ reduces the peak by 23.8% and the total by 23.9%. Similar totals therefore conceal different histories. The larger-radius case still adds 102.5 nm in cycle 250, whereas the smaller-angle case stops at cycle 218.

Two effects of cracking compete. At fixed radius a longer blocked arc lowers conductance, but also lowers the assumed sliding resistance. For example, moving $p_f$ from 0.50 to 0.98 at $b=100$ µm increases the total at $r_f=0.15$ and decreases it at $r_f=0.50$. The threshold provides a check. Substitution of the headline stress and length scales gives

$$
 \frac{\sigma_{{\rm crit},n}}{\mathrm{MPa}}=
 \frac{4-2p_f f_n}{1-(1-r_f)f_n}.
$$

It starts at 4 MPa. With the 12 MPa cap, extrusion must vanish when $[12(1-r_f)-2p_f]f_n\ge8$. In the linear headline case this first happens at cycle 243, even though a conducting arc remains. The final threshold is 13.6 MPa, compared with 4.08 MPa for $r_f=0.50$, $p_f=0.98$. The [cycle records](data/endpoint_cycles.csv) include the threshold and conductance. A maximum in cycle 250 only marks the largest increment within the time window.

**Changing the timing alone.** Hold $(r_f,p_f)=(0.15,0.98)$ fixed and change the common exponent $q$ in both geometry functions. The path in $(a,\phi)$ is then the same line, traversed at a different rate. The percentages in [the timing comparison](data/path_sensitivity.csv) use the linear total at the same $b$ as denominator.

| $q$ | Peak nm (cycle), $b=100$ µm | Total µm (change) | Peak nm (cycle), $b=12$ µm | Total µm (change) |
|---:|---:|---:|---:|---:|
| 0.5 | 220.1 (170) | 38.34 (+11.7%) | 131.3 (178) | 22.06 (+13.5%) |
| 1 | 220.1 (206) | 34.33 (reference) | 131.3 (211) | 19.44 (reference) |
| 2 | 220.1 (227) | 29.25 (−14.8%) | 131.2 (230) | 16.44 (−15.5%) |

The earlier figure of about 15% described this limited timing comparison. It provides no bound on uncertainty in the two endpoints, the relation between angle and radius, or material parameters. The grid is illustrative and carries no probability weights.

### 5.3 Other model choices and figures

At fixed linear headline geometry, taking sliding resistance on the full perimeter replaces $c_n$ by 1 in the friction term only. At $b=100$ µm this gives 109.2 nm at cycle 127 and 17.69 µm total. Switching only the conductance to $G_P^{\rm avg}$ gives 244.1 nm at cycle 205 and 39.59 µm total. The [scenario table](data/thermal_cycling_summary.csv) also records changes in diffusivity, activation energy, oxide product, yield stress and substrate. These are comparisons between specified inputs. A variance decomposition would require a distribution over the inputs.

Figure 4a uses intact roots. Except for the constant-radius control, $a_n$ decreases linearly to $0.12a_0$. The Eq. (1.6) curve applies that steady rate factor quasi-statically with the stress update here at $\theta=70^\circ$. The separate variable-height wall uses $\ell=a/(2\tan\theta)$ (Section 3.1). The crack-only control in panel b holds $a=a_0$ and takes $\phi_{250}=0.995\pi$. The other changing-root cases in panels b–d use the headline endpoints. In panel d, $D$ multiplies the diffusivity at 298 K, while $Q$ changes its temperature dependence. Zero increments fall outside the logarithmic axis.

![Figure 4. Model increments during intact narrowing, prescribed narrowing with cracking at two collection radii, and variations of kinetic and oxide inputs.](figures/fig4_thermal_cycling_striations.png)

Figure 5 gives the joint endpoint grid. The orange outline marks the headline case. Columns represent discrete choices of final half-angle, with a common color scale for each quantity across the two collection radii. Numbers in the left panels give peak increments and their cycle numbers.

![Figure 5. Peak increment and total length for four final radii and six final crack half-angles at each of the two collection radii.](figures/fig5_endpoint_sensitivity.png)

### 5.4 Numerical checks for cycling

- **Time steps.** The [refinement table](data/endpoint_refinement.csv) uses $r_f\in\{0.15,0.50\}$ crossed with $p_f\in\{0.50,0.98\}$ at both $b$ values. With 80 versus 320 substeps per ramp, the largest absolute relative differences across these eight runs were $7.07\times10^{-5}$ for the peak and $7.83\times10^{-5}$ for $L_{250}$, taking 320 as reference. Peak cycles and the presence and timing of arrest agreed across the three step sizes. At $b=100$ µm with the headline geometry, the peak and total were 220.079 nm and 34.3308 µm at 80, 220.091 nm and 34.3326 µm at 160, and 220.094 nm and 34.3330 µm at 320. These compare discretizations of the same model. For example, at $b=100$ µm and $(r_f,p_f)=(0.50,0.50)$ the total changes from 28.3846 to 28.3865 µm between 80 and 320 steps. Section 5.2 reports the 80-step values throughout.
- **Continuous ramps.** [verify_results.py](verify_results.py) uses the same recorded $G_L$ but integrates the stress independently. It uses the Arrhenius integrating factor on each ramp, locates yield and the end of active cooling by scalar root finding, and sums the relaxed volume. Across the 48 linear histories the same peak cycles were obtained. The largest absolute difference in any increment was 0.01563 nm. The largest relative differences for peak and total were $8.25\times10^{-5}$ and $8.73\times10^{-5}$, respectively. This tests the time integration only.
- **Fast transport.** At fixed $a_0$, $b=12$ µm, intact root, 100 times the nominal diffusivity, zero threshold and no yield cap, full relaxation of the first compressive swing gives $2b^2d_f\Delta\alpha\Delta T/a_0^2=374.4$ nm. The first increment agrees to within $10^{-9}$ nm. After cooling stores the elastic swing as tension, reheating only just returns to zero stress. The fifth increment is below $10^{-9}$ nm.
- **Slow transport.** At fixed $a_0$, $b=100$ µm, intact root, $10^{-4}$ times nominal diffusivity, 12 MPa yield cap and 2 MPa threshold, a separate quadrature uses the cycle-2 elastic–plastic stress history with diffusional relaxation neglected. The [cycling checks](data/thermal_cycling_results.json) give 0.00966171 nm with 800 substeps per ramp and 0.00966174 nm by this limiting quadrature. The time step evaluates small exponential increments with `expm1` and a series for their time integral to avoid cancellation.
- **Radius dependence.** For fixed compressive magnitude $\sigma_m$, zero friction and a radius-independent conductance, the oxide term gives $v\propto a^{-k}[1-a_{\rm arr}/a]_+$ with $a_{\rm arr}=2\Gamma/\sigma_m$. Differentiating the active branch gives a maximum at $(1+1/k)a_{\rm arr}$ for $k>0$. For $\sigma_m=12$ MPa and $\Gamma=2$ Pa·m, $a_{\rm arr}=0.333$ µm. With the intact $G_L$ restored at $b=100$ µm, a radius scan up to 2 µm places the maxima near 0.518 µm ($k=2$) and 0.752 µm ($k=1$). The full cycling runs also change contact and stress.

## 6. Reproduction and limits

Run the following from the folder containing this file with Python 3.10 or later, NumPy 2, SciPy and Matplotlib. All input constants and the coordinates used for the Figure 17 reading are included. No network access is needed.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 mixed_bvp_solver.py
python3 aging_and_cycling.py
python3 endpoint_sensitivity.py
python3 polar_fvm.py
python3 generate_figures.py
python3 verify_results.py
```

[endpoint_sensitivity.py](endpoint_sensitivity.py) can also run independently. It generates the endpoint, per-cycle, timing and time-step CSV files in `data/`. To reproduce the radius change alone, use the following from the same folder as the scripts.

```python
from endpoint_sensitivity import run_case, summarize
print(summarize(run_case(b_um=100, r=0.50, p=0.98)))
```

[mixed_bvp_solver.py](mixed_bvp_solver.py) generates the conductance grid, verification JSON and gradient comparison. [aging_and_cycling.py](aging_and_cycling.py) generates aging and cycling summary CSVs and JSON files, including scenario inputs and curves. [polar_fvm.py](polar_fvm.py) reads the endpoint table to select peak geometries. [generate_figures.py](generate_figures.py) plots the results. [verify_results.py](verify_results.py) checks the 12,000 linear-history increments against continuous ramps, tests the summaries and compares the rounded results in [result.json](result.json) with the numerical data.

A test on a particular whisker would require independent transport and resistance parameters, stress and temperature histories, and measurements of radius, attached arc and elongation on the same cycles. The callable `geometry_fn(n)` in `simulate_thermal_cycling` accepts radius in metres and crack half-angle in radians once per cycle. Such a comparison should separate error in the assumed geometry from error in transport and incorporation. The numerical checks establish neither that the chosen trajectories occur in a given film nor that a two-dimensional isotropic description suffices for its grain structure.

