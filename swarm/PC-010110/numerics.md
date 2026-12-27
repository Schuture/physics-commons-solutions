# Numerical record for PC-010110

The geometry and matched-launch checks are in [§§1 and 3 of the solution](solution.md), with the limiting argument in [certificate.md](certificate.md). The tables below document the original examples, rerun with explicit comparison labels and an added initial-velocity control in Table 1C. The reproduction commands are in §6.

* [results_data.json](results_data.json) comes from [run_experiments.py](run_experiments.py). The four sections below correspond to its four experiment groups.
* [refinements_data.json](refinements_data.json) comes from [run_refinements.py](run_refinements.py) and contains the shorter-box radial slopes, additional lensing runs and longer-separation mass-barrier ratios.
* [diagnostics_data.json](diagnostics_data.json) comes from [run_diagnostics.py](run_diagnostics.py) and contains lensing checks and an unclipped modular calculation.

**Product** means that the lapse is set to one with zero shift at fixed labels. In the well and lensing calculations the spatial metric is supplied directly. In the ring calculation the local MI graph gives uniform spacing. **Full** denotes a reference ray with the supplied lapse. These data contain no area inversion or entanglement measurements on a refoliated sequence.

For each positive observable $F$ sampled at two separations, define the dimensionless slope ratio

$$
R_F=\frac{\log[F(r_2)/F(r_1)]}{\log[F_{\rm flat}(r_2)/F_{\rm flat}(r_1)]}.
$$

The fields labelled `hMI_ratio` or `Om_MI_ratio` report $R_I$ with $I$ the two-site mutual information. This finite-distance estimate targets a **length** factor. A metric component would involve its square. The computation uses no shortest-path reconstruction. Entropies use natural logarithms. Scalar MI uses symplectic eigenvalues, with a quadratic expansion for normalized cross covariances below $10^{-3}$ to reduce subtraction error. Fermion half-chain modular matrices use eigenvalues clipped to $[10^{-13},1-10^{-13}]$ unless stated otherwise. Roundoff diagnostics may vary with linear algebra libraries.

## 1. Massive fields in one space dimension

### Table 1A. Widening a Gaussian lapse well at fixed cutoff

The background has $h_{xx}=1$, $N=1-\tfrac12\exp[-(x-x_c)^2/(2L_c^2)]$, $a=1$, $x_c=L/2$, $L_c=L/12$ and $ma=0.5$. The optical length factor at the center is 2. Differences compare the well with $N=1$ at the same regulator. $C$ denotes the staggered fermion projector and $Q$ the scalar field covariance. Maxima are entrywise over the central half of the chain. $R_I$ uses separations 4 and 6 from site $L/2-4$ for the fermion and $L/2-3$ for the scalar. $S$ is the fermion left-half entropy. $K/K_0$ uses the last bond inside that half.

| $L$ | $mL_c$ | Max change in $C$ | Fermion $R_I$ | Absolute change in $S$ | $K/K_0$ | Max change in $Q$ | Scalar $R_I$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 120 | 5 | 2.940e-4 | 1.010373 | 6.061e-4 | 1.001306 | 1.172e-3 | 1.017329 |
| 240 | 10 | 7.521e-5 | 1.002646 | 1.565e-4 | 1.000310 | 3.006e-4 | 1.004630 |
| 480 | 20 | 1.892e-5 | 1.000665 | 3.945e-5 | 1.000076 | 7.567e-5 | 1.001178 |
| 960 | 40 | 4.736e-6 | 1.000166 | 9.885e-6 | 1.000019 | 1.895e-5 | 1.000296 |

The changes decrease by about a factor of four in the last doubling. These are specific finite-distance observables near a stationary point of $N$ or within a specified window. They do not bound the whole reduced state or the modular operator in a continuum limit.

### Table 1B. Reducing the spacing at fixed physical well

Now $m=1$, $L_c=6$ and the physical length is $12L_c$. $R_I$ uses physical separations 1 and 2. The relative scalar difference uses separation 1.5 near the well center. The change in $S$ is signed.

| Sites | $ma$ | Fermion $R_I$ | $\Delta S$ | Relative change in $Q$ | Scalar $R_I$ |
|---:|---:|---:|---:|---:|---:|
| 144 | 0.500 | 1.003130 | −4.274e-4 | 0.01313 | 1.007505 |
| 288 | 0.250 | 1.003425 | −4.488e-4 | 0.01354 | 1.008209 |
| 576 | 0.125 | 1.003503 | −4.515e-4 | 0.01361 | 1.008364 |

Refining this grid does not drive the measured differences to zero over the range tested. The continuum large-mass result in §2.1 takes a different limit.

### Table 1C. Staggered Dirac packets and a matched launch

With $a=1$ the hopping on bond $j$ is $-\sqrt{N_jN_{j+1}}/2$ and the onsite energy is $(-1)^j mN_j$. The initial Gaussian has the positive two-site spinor at $k=\pi/2+q_0$ and is projected into the empty band. Spectral evolution gives the probability centroid. Bound runs use $(m,q_0)=(0.5,0.45)$, start at the center with amplitude width $L/64$ and run to $14L_c$. Traveling runs use $(0.1,0.40)$, start at $L/4$ with width $L/48$ and run to $8L_c$.

The lattice ray uses $N\sqrt{m^2+\sin^2 q}$, the continuum ray $N\sqrt{m^2+q^2}$. Both start at the measured centroid with $q=q_0$. The **matched product** line instead starts at the centroid with its actual derivative $v_{\rm in}=2\operatorname{Re}\langle (x-\bar x)\psi,-iH\psi\rangle$ at launch. This removes an initial-speed difference in the original comparison. Positions are $(x-x_c)/L_c$. Errors are maximum absolute differences over the stored evolution grid, divided by $L_c$.

| Case | $L$ | $v_{\rm in}$ | Packet final | Lattice ray final | Matched product final | Error vs lattice | Error vs continuum | Error vs matched product |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Bound | 480 | 0.29042 | −0.5456 | −0.4703 | 4.0659 | 0.1034 | 0.2197 | 4.6115 |
| Bound | 960 | 0.29614 | −0.5211 | −0.4703 | 4.1459 | 0.0508 | 0.1729 | 4.6670 |
| Traveling | 480 | 0.88134 | 1.0934 | 1.1685 | 4.0507 | 0.0751 | 1.7493 | 2.9573 |
| Traveling | 960 | 0.88530 | 1.1547 | 1.1685 | 4.0824 | 0.0138 | 1.6880 | 2.9277 |

The two bound packet ranges are $[-0.8118,0.8807]$ and $[-0.8657,0.8851]$, compared with about $[-0.8873,0.8873]$ for the lattice ray. The continuum ray reaches 0.9204. The equal-momentum product extrapolation, $q_0/\sqrt{q_0^2+m^2}$ times the elapsed time from the launch point, is retained in `final_x_product_minus_xc_over_Lc`. Its bound-case endpoint at 9.37 is outside the simulated chain. The matched lines stay inside. Neither test varies $q_0a$ toward zero, and the fractional width is fixed.

### Table 1D. Finite-mass sensitivity of the scalar

For $L=128$, $m=0.5$, $a=1$ and a periodic perturbation $\epsilon\cos(4\pi x/L)$, compare $(Q_\epsilon-Q_0)/\epsilon$ on the two Fourier sidebands with §2.2. The lattice formula uses $\omega_k^2=4\sin^2(k/2)+m^2$ and replaces $pk$ by $4\sin(p/2)\sin(k/2)\cos((p-k)/2)$ because the bond lapse is the mean of its endpoints. The continuum relative error uses only momenta of magnitude less than 0.5.

| $\epsilon$ | Max absolute error, lattice formula | Max relative error, continuum formula |
|---:|---:|---:|
| 0.01 | 3.369e-7 | 0.05464 |
| 0.001 | 3.368e-9 | 0.05456 |
| 0.0001 | 5.588e-11 | 0.05456 |

The sideband check separates the first-order response from differences between the fixed lattice and continuum dispersions.

## 2. Möbius ring

### Table 2A. Vacuum checks with both boundary twists

APBC and PBC denote antiperiodic and periodic fermions. The commutator column is the Frobenius norm of $[h_\beta,P_-(h_0)]$. Changes are absolute differences from the uniform ring at the same $L$. For the covariance $C$ we report the maximum over all entries, for MI the maximum over three origins and four offsets, for $S$ the half-ring value, and for $K$ the maximum over a $5\times5$ block near the cut.

| $L$ | Twist | $\beta$ | Max/min bond | Commutator | $\Delta C$ | $\Delta I$ | $\Delta S$ | $\Delta K$ (clipped) |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 64 | APBC | 0.5 | 7.36 | 7.96e-15 | 8.33e-16 | 2.22e-15 | 3.38e-14 | 6.95e-05 |
| 128 | APBC | 0.5 | 7.38 | 1.26e-14 | 1.51e-15 | 3.11e-15 | 9.81e-14 | 9.55e-05 |
| 256 | APBC | 0.5 | 7.39 | 2.02e-14 | 1.78e-15 | 4.11e-15 | 2.09e-13 | 8.67e-05 |
| 512 | APBC | 0.5 | 7.39 | 3.61e-14 | 3.81e-15 | 2.44e-15 | 2.11e-13 | 3.66e-05 |
| 66 | PBC | 0.5 | 7.36 | 7.85e-15 | 9.44e-16 | 7.77e-16 | 6.44e-15 | 7.73e-05 |
| 130 | PBC | 0.5 | 7.38 | 1.48e-14 | 1.22e-15 | 1.11e-15 | 1.65e-13 | 1.85e-05 |
| 258 | PBC | 0.5 | 7.39 | 2.39e-14 | 1.41e-15 | 2.66e-15 | 5.68e-14 | 3.70e-05 |
| 128 | APBC | 1.0 | 54.15 | 3.31e-14 | 1.39e-15 | 2.00e-15 | 9.19e-14 | 9.07e-05 |
| 256 | APBC | 1.0 | 54.49 | 5.30e-14 | 2.33e-15 | 1.78e-15 | 1.84e-13 | 5.33e-05 |
| 512 | APBC | 1.0 | 54.57 | 9.50e-14 | 2.39e-15 | 2.89e-15 | 2.28e-13 | 2.23e-04 |

The function $\lambda\mapsto\log[(1-\lambda)/\lambda]$ is ill-conditioned near 0 and 1. The clipped logarithms here serve as a numerical warning. The analytical projector identity in §3.2 establishes exact equality in a common basis. Section 3.4 checks **all** pair MI values on smaller rings for the matched-launch deformation.

### Table 2B. Earlier fixed-width packets

These packets start near $\theta=\pi/2$, with carrier $k=\pi/2$ projected to the empty band. The amplitude widths are $L/24$ at $\beta=0.5$ and $L/16$ at $\beta=1$. The observable is the unwrapped phase of the first angular moment of the excess probability. The two errors are maxima in radians over 97 samples through $t_{\rm lattice}=0.6L$. The entropy column is the absolute change on the opposite half of the ring at launch. The last column compares the ray ODE with its closed form.

| $\beta$ | $L$ | Error vs Möbius ray | Error vs product ray | Change in $S$ | ODE error |
|---:|---:|---:|---:|---:|---:|
| 0.5 | 128 | 0.0829 | 1.8027 | 7.72e-03 | 3.97e-10 |
| 0.5 | 256 | 0.0228 | 1.8134 | 7.72e-03 | 5.67e-10 |
| 0.5 | 512 | 0.0106 | 1.8161 | 7.71e-03 | 4.38e-10 |
| 1.0 | 256 | 0.1301 | 3.0228 | 1.88e-02 | 5.89e-10 |
| 1.0 | 512 | 0.0819 | 3.0256 | 1.88e-02 | 3.12e-10 |
| 1.0 | 1024 | 0.0822 | 3.0263 | 1.88e-02 | 5.08e-10 |

At $\beta=1$ the error against the Möbius characteristic plateaus near 0.082 rad. Neither the angular width nor the change in entropy of the opposite half tends to zero in these rows. The two candidate rays here also start at different velocities. The matched, shrinking packets of §3.4 address these limitations for the trajectory test.

### Table 2C. Matched packets

For the new $\beta=\tfrac12\log3$ run in §3.4, let $\theta_{\rm lat}$ be the lattice center at $T=\pi/3$ and $\theta_{\rm ray}=\pi$ the point ray. Transport the *same initial continuum density* as in the certificate and compute

$$
\theta_{\rm pkt}=\arg\int_0^{2\pi}e^{iF_T(\theta)}|f_0(\theta)|^2\,d\theta .
$$

Use the branch near $\pi$. This gives a signed decomposition in radians. The first difference includes sampling and lattice evolution errors, the second measures the finite angular width under continuum transport. The two differences sum to the full endpoint error up to displayed rounding.

| $L$ | $\theta_{\rm pkt}$ | $\theta_{\rm lat}-\theta_{\rm pkt}$ | $\theta_{\rm pkt}-\theta_{\rm ray}$ | $\theta_{\rm lat}-\theta_{\rm ray}$ |
|---:|---:|---:|---:|---:|
| 384 | 3.099059 | −0.056893 | −0.042534 | −0.099427 |
| 768 | 3.109599 | −0.028352 | −0.031994 | −0.060346 |
| 1536 | 3.117170 | −0.014631 | −0.024423 | −0.039054 |
| 3072 | 3.124560 | −0.007240 | −0.017033 | −0.024273 |
| 6144 | 3.130237 | −0.003628 | −0.011356 | −0.014984 |

[run_matched.py](run_matched.py) evaluates the integral using 4096 and 8192 equally spaced angles. [verify.py](verify.py) uses the fact that $|f_0|^2$ has Fourier degree $2W$ and the circle map is rational in $e^{i\theta}$, analytic on the closed disk. Only its first $2W+1$ Taylor coefficients contribute to the integral. This independent evaluation agrees to within $10^{-12}$ rad. The verification also checks the lattice centers using the tridiagonal empty block in momentum space. See [matched_data.json](matched_data.json) for both profiles.

## 3. Static scalar examples in two space dimensions

For $g_N=-N^2dt^2+\Omega^2(dx^2+dy^2)$ use the following radial profiles with $r^2=x^2+y^2$.

* **Lapse only** has $N=1-0.25e^{-r^2/2}$ and $\Omega=1$.
* **Spatial only** has $N=1$ and $\Omega=1/(1-0.25e^{-r^2/2})$.
* **Smoothed** uses the equatorial isotropic Schwarzschild form with a regularized core. Set $z=r_s/(4\sqrt{r^2+0.16^2})$, $r_s=0.16$, $N=(1-z)/(1+z)$ and $\Omega=(1+z)^2$.

The grid has $n$ sites per axis and Dirichlet boundary terms. The spatial quadratic form uses the arithmetic bond average of $N$ in the five-point kinetic stencil and the on-site term $N\Omega^2m^2$. The inverse momentum coefficient is $\Omega^2/N$ in the rescaled lattice variables. For static covariances, Gauss–Legendre quadrature after a tangent substitution evaluates the resolvent integrals. On a $13\times13$ test against dense diagonalization, the maximum absolute column errors are $2.22\times10^{-16}$ for the field and $1.11\times10^{-15}$ for the momentum. On the larger-box $n=61$ runs of `results_data.json`, changing from 24 to 36 nodes changes the columns by at most $1.47\times10^{-13}$ in maximum norm relative to their peak magnitudes.

### Table 3A. Radial slope ratios

These rows are from `mi_2d` in `refinements_data.json`. For both Gaussian profiles the radial source is at 0 in a box of side 6. The smoothed case uses the site nearest radius 1 along an axis in a box of side 7. Distances 0.4 and 0.8 along the outward radius are rounded to lattice sites. The last three columns average over the segment between those endpoints. The lattice column uses a local constant-coefficient estimate $\operatorname{asinh}(ma\Omega/2)/\operatorname{asinh}(ma/2)$, while the next two use the supplied spatial and optical factors. Dashes mean that MI was not evaluated.

| Profile | $n$ | $m$ | $ma$ | $R_I$ | $R_Q$ | Lattice estimate | $\Omega$ | $\Omega/N$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Lapse only | 61 | 4 | 0.400 | 1.00649 | 1.00633 | 1.00000 | 1.00000 | 1.26292 |
| Lapse only | 91 | 6 | 0.400 | 1.00421 | 1.00416 | 1.00000 | 1.00000 | 1.26292 |
| Lapse only | 121 | 8 | 0.400 | 1.00309 | 1.00307 | 1.00000 | 1.00000 | 1.26292 |
| Lapse only | 121 | 12 | 0.600 | — | 1.00199 | 1.00000 | 1.00000 | 1.26292 |
| Spatial only | 61 | 4 | 0.400 | 1.17825 | 1.16006 | 1.25809 | 1.26292 | 1.26292 |
| Spatial only | 91 | 6 | 0.400 | 1.19953 | 1.18562 | 1.25809 | 1.26292 | 1.26292 |
| Spatial only | 121 | 8 | 0.400 | 1.21172 | 1.20059 | 1.25809 | 1.26292 | 1.26292 |
| Spatial only | 121 | 12 | 0.600 | — | 1.21255 | 1.25254 | 1.26292 | 1.26292 |
| Smoothed | 71 | 4 | 0.400 | 1.03435 | 1.03100 | 1.04993 | 1.05064 | 1.10455 |
| Smoothed | 107 | 6 | 0.396 | 1.03870 | 1.03609 | 1.05042 | 1.05112 | 1.10558 |
| Smoothed | 141 | 8 | 0.400 | 1.04078 | 1.03871 | 1.04993 | 1.05064 | 1.10455 |
| Smoothed | 121 | 12 | 0.700 | — | 1.04084 | 1.04849 | 1.05052 | 1.10429 |

At $n=91$, $m=6$, the diagonal $R_Q$ values are 1.00415 and 1.18960 for the lapse-only and spatial-only profiles. These are finite-grid checks, with different rounded separations along the two directions. In the spatial-only example the MI estimate at $m=8$ is still about 0.05 below the spatial factor.

### Table 3B. Packet angles and prescribed reference rays

Leapfrog evolution acts on the real field initialized from a right-moving Gaussian, with local launch frequency and step about $0.22a$. The launch position is $(x_0,b)$ and initial central momentum is $(k_0,0)$. For $b=1,1.2,2$, the triples (box side, $x_0$, final time) are $(6.4,-2,4.2)$, $(8,-2.4,5.2)$ and $(10,-3,6.5)$ respectively. The first nine rows are the fixed-$m$ series from `results_data.json`. The remaining rows from `refinements_data.json` use different masses and packet parameters.

**Momentum** is the change in the angle of $-\sum\pi\,\nabla_{\rm central}\phi$. **Tangent** estimates a late direction using the last three sampled positions, each from a clipped local energy proxy. This proxy is not a covariant stress-tensor centroid. **Lattice** uses the Hamilton ray with $p_i^2$ replaced by $4\sin^2(p_i a/2)/a^2$. **Full** and **product** are continuum momentum directions at the stated final time for the same initial momentum, with the input $\Omega$ and with lapse $N$ or 1 respectively. All angles are in radians.

| Profile | $b$ | $n$ | $m$ | $k_0$ | $\sigma$ | $k_0a$ | Momentum | Tangent | Lattice | Full | Product |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Lapse only | 1.0 | 161 | 1.25 | 15 | 0.26 | 0.60 | -0.38630 | -0.35117 | -0.43367 | -0.43570 | 0.00000 |
| Lapse only | 1.0 | 201 | 1.25 | 15 | 0.26 | 0.48 | -0.38144 | -0.35009 | -0.43491 | -0.43570 | 0.00000 |
| Lapse only | 1.0 | 241 | 1.25 | 15 | 0.26 | 0.40 | -0.37876 | -0.35010 | -0.43534 | -0.43570 | 0.00000 |
| Spatial only | 1.0 | 161 | 1.25 | 15 | 0.26 | 0.60 | -0.38474 | -0.34971 | -0.43105 | -0.43309 | -0.43309 |
| Spatial only | 1.0 | 201 | 1.25 | 15 | 0.26 | 0.48 | -0.37989 | -0.34865 | -0.43229 | -0.43309 | -0.43309 |
| Spatial only | 1.0 | 241 | 1.25 | 15 | 0.26 | 0.40 | -0.37722 | -0.34867 | -0.43273 | -0.43309 | -0.43309 |
| Smoothed | 1.2 | 161 | 1.25 | 15 | 0.30 | 0.75 | -0.38520 | -0.34214 | -0.28694 | -0.27162 | -0.12343 |
| Smoothed | 1.2 | 201 | 1.25 | 15 | 0.30 | 0.60 | -0.36838 | -0.33648 | -0.28129 | -0.27162 | -0.12343 |
| Smoothed | 1.2 | 241 | 1.25 | 15 | 0.30 | 0.50 | -0.35893 | -0.33198 | -0.27828 | -0.27162 | -0.12343 |
| Lapse only | 1.0 | 201 | 1.0 | 15 | 0.26 | 0.48 | -0.38094 | -0.34970 | -0.43438 | -0.43511 | 0.00000 |
| Lapse only | 1.0 | 241 | 1.0 | 20 | 0.20 | 0.53 | -0.39003 | -0.35991 | -0.43354 | -0.43465 | 0.00000 |
| Lapse only | 1.0 | 281 | 1.0 | 25 | 0.16 | 0.57 | -0.39439 | -0.36492 | -0.43296 | -0.43443 | 0.00000 |
| Smoothed | 1.2 | 201 | 0.5 | 15 | 0.30 | 0.60 | -0.36729 | -0.33592 | -0.28055 | -0.27089 | -0.12351 |
| Smoothed | 1.2 | 241 | 0.5 | 20 | 0.24 | 0.67 | -0.36998 | -0.34006 | -0.28283 | -0.27083 | -0.12351 |
| Smoothed | 1.2 | 281 | 0.5 | 25 | 0.19 | 0.71 | -0.37496 | -0.34371 | -0.28464 | -0.27080 | -0.12351 |
| Smoothed | 2.0 | 201 | 0.5 | 12 | 0.35 | 0.60 | -0.18984 | -0.17541 | -0.14661 | -0.14339 | -0.06860 |
| Smoothed | 2.0 | 261 | 0.5 | 18 | 0.25 | 0.69 | -0.18917 | -0.17624 | -0.14760 | -0.14334 | -0.06860 |

**Numerical limitations.** Relative endpoint energy changes are below $1.2\times10^{-5}$. At $n=161$, halving the step changes the three momentum angles by about 0.00043, 0.00043 and 0.00021 rad in profile order. Packet and ray differences are much larger. A central derivative multiplies a plane-wave momentum component by $\sin(ka)/(ka)$. For a 0.10000 rad flat-space tilt at $k_0a=0.60$, the estimate is 0.10656 rad (plane-wave prediction 0.10609). At $b=2$, $n=201$, retaining only the smoothed lapse, only its spatial factor, or both gives momentum angles $-0.09228,-0.08962,-0.18984$ respectively. At $r_s=0.04$, $b=2$ and fixed $\sigma=0.35$, an approximate axial correction to the momentum angle gives fractional errors against the lattice ray of 0.240, 0.093 and 0.063 for $k_0=12,18,24$ with $n=201,241,281$. These runs vary both beam and discretization scales. They do not isolate a unique source for the remaining discrepancy.

**Ray-only comparison.** In `weak_field_null_b10` of `diagnostics_data.json` the launch is $(-200,10)$, $r_s=0.16$, $m=0$, $k_0=1$ and final time 400. The product angle is $-0.016122$ rad, the full angle $-0.032701$ rad and their ratio 0.4930. To first order far outside the core, $\Omega\simeq 1+r_s/(2r)$ and $\Omega/N\simeq 1+r_s/r$. Integrating the transverse derivative of the optical index along the unperturbed line gives $-r_s/b$ and $-2r_s/b$ for an infinite path at this order. The ratio concerns the imposed lapse change in these coordinates. It supplies no free-fall verdict for P2.

## 4. Other one-dimensional profiles

### Table 4A. Nonuniform XX chains

For the open hopping chain with bond amplitude $-v_j/2$ set $v_j=1+1.5\exp[-((j-L/2)/(L/8))^2]$. Compare $w_j=I(j:j+1)^{-1/2}$ in the middle and at $\lfloor L/6\rfloor$. For sites $i=L/5$ and $k=4L/5-1$ compare the raw edge $I(i:k)^{-1/2}$ with the sum of nearest-neighbor weights. The last two columns compare the magnitude of $C_{ik}$ with an open-chain optical-coordinate estimate (accumulating $1/v_j$) and a uniform-chain estimate, as implemented in `exp4_2602_and_mass`.

| $L$ | Middle/outer weight | Raw edge / sum along chain | $C$ ratio, optical | $C$ ratio, uniform |
|---:|---:|---:|---:|---:|
| 100 | 1.02464 | 0.3930 | 0.98693 | 1.2767 |
| 200 | 0.97886 | 0.3901 | 0.99339 | 1.2755 |
| 400 | 1.00655 | 0.3888 | 0.99667 | 1.2747 |

The shorter raw edge shows why a local graph and a graph retaining all edges can give different distances. The shortest-path distance still satisfies the triangle inequality.

For the $L=100$ bump, `unclipped_K_A` uses sites 20 through 30 inclusive. The minimum spectral distance to 0 or 1 for the two restricted covariances is $6.21\times10^{-8}$. The matrix $K=\log[(1-C_A)/C_A]$ can be compared directly with that of the uniform chain. The absolute nearest-neighbor entries divided by their uniform counterparts range from 0.99043 to 0.99856. The ratio of the last to the first bond magnitude is 0.99544, compared with 0.99885 in the uniform chain. This illustrates sensitivity of modular data to this deformation. The trial profile in [run_diagnostics.py](run_diagnostics.py) uses $v_j$ as input, so it is only a forward comparison. We do not infer $v_j$ from it. For context on inhomogeneous critical systems and modular weights see [Dubail et al.](https://arxiv.org/abs/1606.04401), [Tonni et al.](https://arxiv.org/abs/1712.03557) and [Bonsignori and Eisler](https://arxiv.org/abs/2403.14766).

The second profile uses [Rhyno et al., Eq. (4)](https://arxiv.org/pdf/2602.15524#page=3) at $\Delta=0$, $j_*=L/7$. The near-horizon bond is chosen a few sites inside the positive-velocity region as specified in `xx_rindler_2602`. The last three columns give final positions divided by $L$ after a launch near $L/2$ and evolution for $0.35L$. The ray uses the prescribed speed profile. The straight line has speed calibrated from this same profile at launch.

| $L$ | Middle/near speed | Near/middle weight | Packet | Ray | Constant speed |
|---:|---:|---:|---:|---:|---:|
| 80 | 6.742 | 1.0051 | — | — | — |
| 160 | 12.038 | 1.0402 | 0.7431 | 0.7582 | 0.8636 |
| 320 | 23.903 | 1.0157 | 0.7438 | 0.7571 | 0.8635 |

These are sampled local weights and reference curves. The straight line is imposed. The simulation does not infer a null metric from all the finite-chain MI data.

### Table 4B. Variable mass

Here $N=1$, $h_{xx}=1$, $L_c=L/12$, and $m(x)=0.25+0.30\exp[-(x-L/2)^2/(2L_c^2)]$. The columns give the ratio of log-MI slopes from near the top and in an outer region starting at $L/6$. Their two separation values are indicated in the headers. The last two columns give the turning and final positions of the packet in units of $L_c$ about the center. No packet was run at $L=960$.

| $L$ | 6, 8 | 8, 10 | 10, 12 | Max position | Final position |
|---:|---:|---:|---:|---:|---:|
| 240 | 1.8955 | 1.9212 | 1.9264 | −1.095 | −2.405 |
| 480 | 1.8987 | 1.9331 | 1.9542 | −1.063 | −2.646 |
| 960 | 1.8996 | 1.9362 | 1.9613 | — | — |

The uniform constant-mass lattice reference $\operatorname{asinh}(0.55)/\operatorname{asinh}(0.25)=2.1234$ and the continuum mass ratio 2.2 both exceed these estimates. Increasing $L$ at fixed pair separations is not a long-distance limit. A packet launched at $L/4$ with $q_0=0.35$ reflects, as does the lattice Hamilton ray with energy $\sqrt{\sin^2 q+m(x)^2}$. The ray turns near $-1.031$ and ends near $-2.724$. A product comparison with prescribed spatial factor $m(x)/0.25$ gives a final position near $+0.559$. The mass variation itself supplies a force, so these numbers do not test a freely falling constant-mass particle in P2.
