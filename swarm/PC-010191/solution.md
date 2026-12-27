# PC-010191 · Rapidity structure in a trapped Lieb–Liniger gas

**Collisionless peak centres can be trapped for $V_0>\lambda_B^2/2$. This orbit criterion does not establish a spectral threshold.**

## 1. Scope of the result

**Partial result.** The calculation distinguishes three questions. Which initial orbits are trapped? How much fine structure reaches the *spatially integrated* rapidity spectrum? Does diffusion-corrected generalized hydrodynamics (GHD) predict the dynamics of the interacting quantum gas?

* For **collisionless Euler evolution** in a cosine potential, the minimum-to-maximum energy difference is $2V_0$. With spatially uniform launches, a positive fraction of launch positions gives trapped orbits at $|\lambda|=\lambda_B$ for $2V_0>\lambda_B^2$. The equality is marginal. A Gaussian of nonzero width smooths this onset. At $\lambda_B=1,\ \sigma_\lambda=0.1$, the trapped fractions at $V_0=0.4,0.5,0.6$ are $2.86\%,11.81\%,24.16\%$.
* For the **finite-$c$ GHD equation with diffusion**, the high-frequency extent can be greater at smaller trap amplitude. For example, at $c=0.2,\ \ell=20,\ \tau=2$ the last $10^{-4}$ amplitude crossing is $70.8$ at $V_0=0.3$ and $36.8$ at $V_0=1$. Broadening the filling peaks at nearly fixed density reduces an early maximum of this diagnostic (§5). The spectra give no stable evidence for an exponent of $-2$. Neither a last crossing nor the presence of trapped orbits establishes a power law.
* **The finite-$c$ rapidity spectra, including the length fit, describe numerical solutions of GHD.** The six periods in the fit contain just $0.126$ to $5.026$ particles on average. They do not establish the long length scale required by the question. Separate short GHD runs at $c=0.2,\ \ell=1600$ contain $113.87$ particles per period (§5.3). A microscopic finite-repulsion test, including the size of any deviation from diffusive GHD, remains open.

## 2. Preparation and diagnostic

Use $\hbar=2m=1$, bare energy $\lambda^2$, bare velocity $2\lambda$ and interaction parameter $\gamma=c/\bar\rho$. Model the trap by one periodic cell

$$
 y=x/\ell\in[-1/2,1/2),\qquad U(y)=V_0\cos(2\pi y),\qquad
 \tau=2\lambda_Bt/\ell .
$$

The peak-to-trough depth is $2V_0$ and the largest force is $2\pi V_0/\ell$. Increasing $\ell$ at fixed $V_0$ makes the force weaker without changing the collisionless energy barrier. Some depths in the sweep are comparable to or greater than the launch kinetic energy.

The initial Bethe **filling** is uniform in $y$,

$$
 n_0(\lambda)= A\sum_{s=\pm1}\exp[-(\lambda-s\lambda_B)^2/(2\sigma_\lambda^2)].
$$

Unless varied, $\lambda_B=1,\ \sigma_\lambda=0.1,\ A=0.7$. This models two populations after a pulse. It specifies no coherent interference between them. The root density $\rho$ follows from dressing (§6). It is proportional to $n$ at $c=\infty$ and generally differs in shape at finite $c$.

Write $h(\lambda)=\int dy\,\rho(y,\lambda)=\hat\rho(\lambda)/\ell$ and use the normalized **amplitude**

$$
 R(k)=\frac{\left|\int d\lambda\,h(\lambda)e^{ik\lambda}\right|}
 {\int d\lambda\,h(\lambda)},\qquad k=k_\lambda .
$$

The GHD files store `rhat` $=h$ and `F` $=|\int h e^{ik\lambda}d\lambda|/(2\pi)$. Thus $R=F/F(0)$ and $\bar\rho=2\pi F(0)$. For sampled $k_j$, set $M_j=\max_{i\ge j}R(k_i)$. The diagnostic $k_{-p}$ linearly interpolates $\log M$ between the last sample at or above $10^{-p}$ and the next sample. A crossing that reaches the grid boundary is censored. This definition differs from the uninterpolated grid indices in the snapshot metadata. A single separated peak can set $k_{-p}$. We therefore also give the root mean square $B_{a:b}=(\operatorname{mean}_{a\le k_j\le b} R(k_j)^2)^{1/2}$ or counts of modes in a fixed band. These bands are descriptive. In the collisionless calculation $80\le k\le160$ probes well beyond the initial Gaussian envelope. For GHD we use $40\le k\le80$ to keep the diagnostic inside the common frequency range of the $128\times256$ trap runs. We compare like bands at fixed preparation and time.

## 3. Collisionless orbits and the new trap sweep

### 3.1 What the threshold measures

At $c=\infty$ the Liouville characteristics satisfy
$\dot y=\lambda/\lambda_B$, $\dot\lambda=-U'(y)/(2\lambda_B)$.
They conserve $E=\lambda^2+U(y)$. The saddle at $y=0,\lambda=0$ has $E_s=V_0$ for every $V_0>0$. The trapped, oscillating trajectories satisfy

$$
 E<E_s\quad\Longleftrightarrow\quad
 |\lambda_0|<a(y_0),\qquad a(y)=\sqrt{2V_0}\,|\sin(\pi y)|.
$$

At the minimum $y_0=\pm 1/2$ the initial energy at a peak centre is $\lambda_B^2-V_0$. Equating it to $+V_0$ gives $V_*=\lambda_B^2/2$. At equality only peak-centre launches at the minimum lie on the separatrix, a set of zero spatial measure. At larger $V_0$ some peak-centre launches are trapped and some are rotating. A given collisionless trajectory stays on its own energy contour.

For a delta peak and uniform $y_0$ the trapped fraction is zero up to $V_*$ and $(2/\pi)\arccos(\lambda_B/\sqrt{2V_0})$ above it. For the two Gaussians let $\Phi$ be the standard normal CDF. Symmetry gives the common trapped fraction

$$
 P_{\rm tr}=\int_{-1/2}^{1/2}\!\!
 \left[\Phi\left(\frac{a(y)-\lambda_B}{\sigma_\lambda}\right)
 -\Phi\left(\frac{-a(y)-\lambda_B}{\sigma_\lambda}\right)\right]dy .
$$

The width of the crossover in $V_0$ is of order $\lambda_B\sigma_\lambda$ from expanding $\lambda^2/2$ at the peak. The low-rapidity tails give $P_{\rm tr}>0$ for every positive amplitude. The $V_*$ criterion concerns the peak centres only. For example, at $V_0=0.4$ the integral gives $0.20\%$, $2.86\%$ and $9.39\%$ trapped as $\sigma_\lambda$ increases from $0.05$ to $0.1$ to $0.2$. At $V_0=0.5$ the corresponding fractions are $8.31\%$, $11.81\%$ and $16.86\%$. `verify_orbits.py` checks both orders of integration.

### 3.2 Evolution check

We evolved the normalized Gaussian pair on rotating and oscillating pendulum orbits. $P_{\rm turn}(1)$ counts the fraction of **all** particles that have reached their first velocity reversal by $\tau=1$. It is smaller than $P_{\rm tr}$ because trajectories near the saddle can take a long time to turn. The two right columns use the evolving total rapidity profile, including both orbit classes. All fractions below are on a scale of 0 to 1.

| $V_0$ | Cold trapped | $P_{\rm tr}$ | $P_{\rm turn}(1)$ | $B_{80:160}(1)$ | $B_{80:160}(2)$ |
|---:|---:|---:|---:|---:|---:|
| 0.10 | 0 | $2.55\times10^{-9}$ | $1.37\times10^{-13}$ | 4.72e−9 | 7.66e−6 |
| 0.30 | 0 | 0.00208 | 0.00044 | 6.44e−5 | 8.59e−4 |
| 0.40 | 0 | 0.02864 | 0.01611 | 3.53e−4 | 3.61e−3 |
| 0.45 | 0 | 0.06519 | 0.04594 | 6.37e−4 | 4.00e−3 |
| 0.50 | 0 | 0.11809 | 0.09534 | 9.55e−4 | 3.30e−3 |
| 0.55 | 0.19498 | 0.17998 | 0.15762 | 1.31e−3 | 2.58e−3 |
| 0.60 | 0.26772 | 0.24162 | 0.22208 | 1.73e−3 | 2.88e−3 |
| 0.70 | 0.35902 | 0.34254 | 0.32953 | 2.26e−3 | 3.52e−3 |
| 0.80 | 0.41957 | 0.41115 | 0.40242 | 2.58e−3 | 3.15e−3 |
| 0.90 | 0.46456 | 0.45957 | 0.45342 | 3.15e−3 | 3.73e−3 |
| 1.00 | 0.50000 | 0.49658 | 0.49212 | 2.87e−3 | 3.76e−3 |

![Collisionless trapped fractions and band amplitudes for the two-peak preparation](figures/orbits.png)

*Figure 1.* The dashed vertical line marks the cold peak-centre condition. In A the teal line comes from the CDF, circles from the trapped orbit integral and triangles from time evolution at width 0.1. In B the filled markers give the collisionless Euler spectrum and the open squares show the periodic free-fermion control of §7.1, with colors denoting the same times. Lines between sampled amplitudes guide the eye.

Trapping and first turns increase across the sweep. The spectrum has a different dependence. At $\tau=2$ the band amplitude at $0.45$ exceeds that at $0.55$. At $0.55$ the trapped and rotating contributions separately have band RMS values $0.00251$ and $0.00334$, each normalized to the mass of the **whole** cloud. Their signed transforms partly cancel, leaving $0.00258$ in total. At $0.45$ the corresponding values are $0.00206$ and $0.00349$, with less cancellation. The cross term in the squared RMS, $2\langle C_{\rm tr}C_{\rm rot}\rangle_{80:160}$, changes from $-4.59\times10^{-7}$ at $0.45$ to $-1.08\times10^{-5}$ at $0.55$.

Away from the saddle, variation of the orbital frequency can produce separated peaks by phase mixing. Near the saddle the linearized motion has growth rate $\pi\sqrt{2V_0}/\lambda_B$ in $\tau$, which can stretch a phase-space distribution. Neither effect fixes the amount of structure surviving spatial projection. Even in this collisionless limit we infer no sharp spectral transition.

**Numerical check.** `collisionless.py` evaluates the Liouville solution by orbit quadrature at $\tau=0,1,2,5,10$ and $k_j=j\pi/2.8\le200$. It sums the signed contributions before taking the modulus. Increasing the quadrature orders by a nominal factor of $1.35$ changed the signed spectrum by less than $6\times10^{-14}$ in absolute units at $\tau=1,2$ and by at most $4.5\times10^{-9}$ over all times, with the largest change at $\tau=10$. Across both resolutions the trapped zero mode agrees with the separate CDF integral within $2\times10^{-13}$. The mass and the initial spectrum $\cos(k\lambda_B)\exp[-k^2\sigma_\lambda^2/2]$ agree within $4\times10^{-13}$. An independent backward RK4 calculation (256 × 512 grid, 100 steps to $\tau=1$) at $V_0=0.4,0.5,0.6$ differs by at most $1.3\times10^{-7}$ over these modes. Launching a peak centre at the minimum gives its first turn at $\tau=0.7961$ at $V_0=0.55$ and $0.6801$ at $0.60$. These are numerical comparisons. See `DERIVATIONS.md` and `data/review/liouville.csv`.

### 3.3 Cusps and finite spectral windows

A slope near $-2$ over a short interval would be consistent with a derivative jump but would not identify one. For the smooth Gaussian Liouville problem the finite-time projection is smooth by differentiation of the transported density under the spatial integral (`DERIVATIONS.md`). Very sharp finite-time structure is compatible with this regularity.

To retain the original diagnostic, keep samples with $20\le k\le200$ and $R>10^{-13}$, split their log-wavenumber span into nine equal bins, then regress the maximum $\log R$ in each bin on its mean $\log k$. Empty bins are omitted. At $V_0=1$ the **negative** of the fitted slope is

| $\tau$ | Original mesh | Orbit quadrature | $R^2$ of orbit fit |
|---:|---:|---:|---:|
| 1 | 1.474 | 1.474 | 0.920 |
| 2 | 1.379 | 1.398 | 0.889 |
| 5 | 0.587 | 0.589 | 0.603 |
| 10 | 0.405 | 0.423 | 0.356 |

The old values come from `data/nls_paired_liouv.npz`. The new calculation resolves the orbit integrals directly. At $\tau=10$ using eight or ten bins gives $0.405$ or $0.305$, respectively. The weak late fits do not support an asymptotic exponent.

## 4. Trap dependence in diffusion-corrected GHD

The collisionless criterion has no direct finite-$c$ analogue in this calculation. Even on an Euler characteristic, $dE/d\tau=U'(y)(v^{\rm eff}-2\lambda)/(2\lambda_B)$, generally nonzero. Diffusion also redistributes the density. We withdraw the restriction of broadband structure to one side of a separatrix.

Here $c=0.2,\ \sigma_\lambda=0.1,\ A=0.7,\ \tau=2$. The count is the number of modes in $40\le k\le80$ with $R\ge10^{-4}$ divided by the number sampled in the band. The $V_0=2$ run used a wider rapidity interval, approximately $[-3.1664,3.1664)$, hence the different mode count. All other rows use $[-2.8,2.8)$.

| $\ell$ | $V_0$ | $N_y\times N_\lambda$ | $k_{-3}$ | $k_{-4}$ | Modes | $B_{40:80}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 20 | 0.1 | 128 × 256 | 48.13 | 71.89 | 23/36 | 1.33e−3 |
| 20 | 0.3 | 128 × 256 | 50.12 | 70.79 | 22/36 | 9.71e−4 |
| 20 | 0.4 | 128 × 256 | 42.20 | 61.04 | 15/36 | 3.47e−4 |
| 20 | 0.5 | 128 × 256 | 38.29 | 53.11 | 7/36 | 1.01e−4 |
| 20 | 0.6 | 128 × 256 | 38.73 | 47.39 | 5/36 | 1.56e−4 |
| 20 | 0.9 | 128 × 256 | 29.52 | 40.55 | 1/36 | 2.32e−5 |
| 20 | 1.0 | 128 × 256 | 28.50 | 36.85 | 0/36 | 1.81e−5 |
| 20 | 2.0 | 128 × 256 | 27.82 | 37.69 | 0/40 | 1.69e−5 |
| 80 | 0.3 | 128 × 256 | 73.19 | 119.35 | 35/36 | 5.34e−3 |
| 80 | 1.0 | 128 × 256 | 52.76 | 66.43 | 22/36 | 6.70e−4 |
| 80 | 0.3 | 192 × 384 | 73.17 | 119.14 | 35/36 | 5.33e−3 |
| 80 | 1.0 | 192 × 384 | 50.16 | 64.87 | 21/36 | 6.46e−4 |

![GHD rapidity spectra at two trap strengths and two periods](figures/trap_spectra.png)

*Figure 2.* Thin lines connect the sampled amplitudes at $\tau=2$. Heavy lines show the maximum over all modes at or above each wavenumber. Dots on the dashed line mark $k_{-4}$. The grey strip is the band used for the count and RMS. Panel A uses $128\times256$ and B uses $192\times384$.

The $\ell=20$ values for $V_0=0.1,0.3,1,2$ come from the submitted `data/final_suite` profiles. The intermediate strengths and both $\ell=80$ comparisons use fresh integrations. The new $128\times256$ result for $V_0=1,\ell=80$ also checks the archived trajectory at the common times.

At $V_0=0.3,\ell=80$ the coarse $k_{-4}$ lies close to the rapidity Nyquist frequency $143.62$. Refining to $192\times384$ raises that frequency to $215.42$ and reduces the largest normalized amplitude among the last $N_\lambda/32$ modes from $6.24\times10^{-5}$ to $1.71\times10^{-6}$. The relative $L^2$ difference of the interpolated profiles at $\tau=2$ is $0.00339$ (§6.2). The last crossing changes little, but the more stringent $k_{-5}$ moves from $143.23$ to $159.81$. At $V_0=1$ the profile difference is $0.00171$ and $k_{-4}$ changes from $66.43$ to $64.87$.

At $\tau=2$ the weaker trap in the $0.3$ versus $1$ comparison also has the higher $k_{-3}$ and fixed-band RMS. The ordering of $k_{-4}$ changes with time. On the $128\times256$ grid at $\ell=80,\tau=0.5$, the values are $45.95$ and $72.94$, respectively. Diagnostic choice matters too. At $\ell=20,\tau=2$ the change $V_0=0.5\to0.6$ reduces the last crossing from $53.11$ to $47.39$ and the count from seven to five, while the band RMS rises from $1.01\times10^{-4}$ to $1.56\times10^{-4}$. These comparisons give no general monotonic relation or criterion for a broadband range.

## 5. Particles per period, length and peak width

### 5.1 The length fit is a property of the equation

The stored `N0` integrates over **rescaled** position. In a cosine cell,
$$
 N_{\rm period}=\int_0^\ell dx\int d\lambda\,\rho
 = \ell \int_{-1/2}^{1/2}dy\int d\lambda\,\rho=\ell\bar\rho .
$$
It is the expected population of a period, so fractional values are meaningful as a density diagnostic. Equivalently it is the period divided by the mean spacing $1/\bar\rho$. The requirement that the trap change slowly over many spacings needs $N_{\rm period}\gg1$, with the variation length $1/(2\pi/\ell)$ smaller than a full period by $2\pi$.

For $c=0.5,\ V_0=1,\ \sigma_\lambda=0.1$, $\bar\rho=0.0628270$ and the mean spacing is about $15.9$. The grid is $128\times256$ through $\ell=40$ and $192\times384$ at 80.

| $\ell$ | $N_{\rm period}$ | $k_{-4}(0.5)$ | $k_{-4}(1)$ | $k_{-4}(2)$ | $k_{-4}(3)$ |
|---:|---:|---:|---:|---:|---:|
| 2 | 0.126 | 30.29 | 20.25 | 19.08 | 19.27 |
| 5 | 0.314 | 45.65 | 28.62 | 24.36 | 26.06 |
| 10 | 0.628 | 65.32 | 38.46 | 32.36 | 35.04 |
| 20 | 1.257 | 79.91 | 52.19 | 39.88 | 45.48 |
| 40 | 2.513 | 88.05 | 70.72 | 67.33 | 65.48 |
| 80 | 5.026 | 88.46 | 108.28 | 87.26 | 89.49 |

![GHD density in position and rapidity, integrated profiles and normalized spectra at four times](figures/phase_space.png)

*Figure 3.* The $c=0.5,\ell=80$ GHD solution on the finer grid. Top to bottom are the root density, its spatial average and the Fourier amplitude. Orange points mark $k_{-4}$. The common color scale displays negative numerical residuals as zero. The profiles and spectra use the signed numerical data. The thin bands at $\tau=0.5,1$ are less distinct by $\tau=3$.

The original two-dimensional snapshots also show a transient in **both** coordinates. At $\tau=0,0.5,3$ the grid RMS of $\partial_y\rho$ is $0,0.998,0.397$ and that of $\partial_\lambda\rho$ is $0.224,0.284,0.153$. The projected $B_{40:80}$ is $5.50\times10^{-5}$ initially, $3.02\times10^{-3}$ at $\tau=1$ and $5.61\times10^{-4}$ at $\tau=3$. These are finite-time increases and decreases. They do not establish a distinct turbulent stage or isolate the effect of diffusion from phase mixing.

All six lengths start at $k_{-4}=42.19$. An unweighted fit of $\log k_{-4}$ against $\log\ell$ at $\tau=1$ gives $0.448\pm0.018$ ($R^2=0.9936$). The uncertainty is the regression standard error for six deterministic points. It excludes numerical and model errors. The exponents at $\tau=0.5,2,3$ are $0.300,0.425,0.420$. At $\tau=1$ changing the threshold to $10^{-3}$ or $10^{-5}$ gives $0.410$ or $0.462$. This is a finite-range trend of the PDE.

At $c=0.2,\ \sigma_\lambda=0.1$ the trap sweep has $\bar\rho=0.0711693$ and $N_{\rm period}=1.423$ at $\ell=20$, $5.694$ at $\ell=80$. The fixed-$A$ interaction sweep at $\ell=10$ has counts $0.810,0.712,0.628,0.598,0.583$ for $c=0.1,0.2,0.5,1,2$ respectively. The convergence runs at $c=0.5,\ell=10$ have $0.628$. The smooth Fermi-edge example has $1.382$. The harmonic control has no period and integrates to $0.581$ particles over its simulated interval. `data/review/ghd.csv` gives the individual values, using the initial profile even for runs without a stored `N0`.

### 5.2 Initial widths

For $c=0.5,\ell=10,V_0=1$ we vary the **filling** width. The last three rows hold the mean density approximately fixed by adjusting $A$. The first is a separate, more dilute comparison.

| $\sigma_\lambda$ | $A$ | $\bar\rho$ | $N_{\rm period}$ | $k_{-4}(0)$ | $k_{-4}(0.5)$ | $k_{-4}(1)$ | $k_{-4}(2)$ | $k_{-4}(3)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.05 | 0.700 | 0.02965 | 0.296 | 85.34 | 118.81 | 58.41 | 46.42 | 44.28 |
| 0.10 | 0.700 | 0.06283 | 0.628 | 42.19 | 65.32 | 38.46 | 32.36 | 35.04 |
| 0.20 | 0.355 | 0.06291 | 0.629 | 21.65 | 37.87 | 33.71 | 32.08 | 34.59 |
| 0.40 | 0.178 | 0.06168 | 0.617 | 10.49 | 21.00 | 29.73 | 30.90 | 31.59 |

The dilute $0.05$ run has $R$ as large as $9.09\times10^{-5}$ among the last eight rapidity modes at $\tau=0.5$, so its early $118.81$ is sensitive to resolution. At width $0.1$ the cutoff at $\tau=0.5$ exceeds the initial value and all later sampled values. At width $0.4$ it still rises from its initial value but increases throughout the sampled times. Thus the **early overshoot relative to later samples** is absent at the broadest width. The time spacing leaves room for unsampled extrema. The data at $\tau=3$ neither establish a width-independent limit nor reach a demonstrated thermal state.

At $c=0.5,\ell=80,\tau=1$ the finite-$c$ slopes also depend on the window. With eight log bins the fitted decay exponents on $[10,60]$, $[15,80]$, $[30,100]$ are $1.14,2.26,3.31$ respectively ($R^2=0.633,0.891,0.847$). Selecting the middle window alone would overstate the evidence for cusps.

### 5.3 A longer period

To separate the particle-count issue from the short-period fit, we also evolved the same $c=0.2$ initial filling at $\ell=1600$ for two strengths straddling the **collisionless** peak-centre condition. The initial mean population is $113.87$ per period. The potential varies on a length $\ell/(2\pi)$ of about $18.12$ mean spacings. The initial $k_{-4}$ is $44.65$ in both runs.

| $V_0$ | $N_y\times N_\lambda$ | $k_{-4}(0.5)$ | $B_{40:80}(0.5)$ | $k_{-4}(1)$ | $B_{40:80}(1)$ |
|---:|---:|---:|---:|---:|---:|
| 0.3 | 128 × 256 | 46.49 | 1.818e−4 | 77.26 | 2.362e−3 |
| 0.3 | 192 × 384 | 46.49 | 1.818e−4 | 77.25 | 2.362e−3 |
| 0.6 | 128 × 256 | 57.17 | 8.189e−4 | 141.84* | 6.991e−3 |
| 0.6 | 192 × 384 | 57.17 | 8.187e−4 | 149.76 | 6.989e−3 |
| 0.6 | 256 × 512 | 57.17 | 8.187e−4 | 149.63 | 6.989e−3 |

The asterisk marks an **unresolved tail** on the coarse grid. At $V_0=0.6,\tau=1$ the coarse last crossing lies almost at the grid boundary. The largest amplitudes near the rapidity and spatial Nyquist limits are $2.24\times10^{-4}$ and $8.57\times10^{-3}$ in the respective normalizations of `data/README.md`. The minimum numerical density is $-0.00386$. At $192\times384$ the same diagnostics give $1.67\times10^{-6}$, $8.64\times10^{-4}$ and $-0.000354$. The fixed-band RMS changes by less than $0.02\%$ between these two grids.

A further refinement at $V_0=0.6$ from $192\times384$ to $256\times512$ changes the $\tau=1$ last crossing by $0.13$, with a relative profile difference of $0.00249$. The minimum density on the finest grid is $-1.35\times10^{-5}$.

On the $192\times384$ grid we separately halved $\Delta\tau$ from $0.01$ to $0.005$, holding the diffusion-kernel update interval at $0.04$ (four versus eight steps). At $\tau=1$ the crossing changes from $149.76$ to $149.75$, the relative $L^2$ profile difference is $0.000400$, and the relative energy drift decreases from $1.49\times10^{-5}$ to $9.88\times10^{-7}$. These checks leave sensitivity to the kernel update interval itself.

Holding $\tau=1$ fixed illustrates why the short-period ordering need not persist. For $V_0=0.3,0.6$ the $\ell=20$ values of $k_{-4}$ are $65.58,56.12$, whereas at $\ell=1600$ the $192\times384$ values are $77.25,149.76$. The RMS on $40\le k\le80$ also changes ordering, from $3.03\times10^{-4},2.69\times10^{-4}$ to $2.36\times10^{-3},6.99\times10^{-3}$. At fixed rescaled time the spatial diffusion term in the model carries a factor $1/\ell$ (§6.1).

These short runs end at $\tau=1$ and are excluded from the length fit. A longer period improves the **initial** scale separation. It does not establish that fine spatial gradients stay within the regime of hydrodynamics or that the quantum gas follows the predicted spectrum.

## 6. GHD model and numerical sensitivity

### 6.1 Equation and algorithm

For the repulsive Lieb–Liniger interaction $c>0$ put $T_{\lambda\mu}=c/[\pi((\lambda-\mu)^2+c^2)]$. Products with $T$ integrate over the repeated rapidity, and $n$ acts by multiplication. Define
$$
 k'=1+2\pi T\rho,\qquad n=2\pi\rho/k',\qquad
 (1-Tn)\varepsilon'=2\lambda,\qquad
 v^{\rm eff}=\varepsilon'/k',\qquad T^{\rm dr}=(1-Tn)^{-1}T .
$$
Here $k'$ denotes dressed momentum derivative, distinct from the Fourier variable $k$. We use the forced diffusion model of [Bastianello et al., Eq. (3)](https://arxiv.org/pdf/2007.04861), written with a rescaled spatial current $J$,

$$
 \partial_\tau\rho+
 \partial_y\!\left(\frac{v^{\rm eff}\rho}{2\lambda_B}
        +\frac{J}{2\lambda_B\ell}\right)
 -\frac{U'(y)}{2\lambda_B}\partial_\lambda\rho=0 .
$$

With $P_\lambda=\rho_\lambda(1-n_\lambda)$ the implemented flux is
$$
 [(1-nT)J]_\lambda=-\frac{\pi}{k'_\lambda}\int d\mu\,
 (T^{\rm dr}_{\lambda\mu})^2 |v^{\rm eff}_\lambda-v^{\rm eff}_\mu|
 (P_\mu\partial_y n_\lambda-P_\lambda\partial_y n_\mu).
$$

Diffusion acts in space. Advection in the potential couples spatial and rapidity gradients. In particular the diffusive current integrates out of the equation for $h$ over a period, but changes the $y$ dependence entering the force term. At $c=\infty$ the kernel vanishes and this model reduces to the collisionless equation in §3.

`ll_ghd_spectral.py` splits force, spatial advection and diffusion. It translates along rapidity and by the spatial mean velocity using FFTs, advances the remaining velocity by RK4, and evaluates a conservative face flux with explicit midpoint substeps for diffusion. The inverse identity $(1-nT)^{-1}=1+nT^{\rm dr}$ follows by multiplication. Dressing uses the nonnegative part of the numerical density, with filling clipped into the physical range. The evolved density can have small negative excursions. The solver exploits inversion symmetry, subject to the unpaired endpoint on an even rapidity grid. In the $c=0.5,\ell=80$ example in §5.1 the minimum signed density is $-1.71\times10^{-5}$ at $\tau=0.5$ and $-6.86\times10^{-6}$ at $\tau=1$. The default $\Delta\tau=0.01$ and dressed diffusion kernels refreshed every fourth step are numerical approximations. Small mass drift or small Nyquist components alone do not certify convergence.

### 6.2 Checks on the numerical scale

The table compares the integrated profile at $c=0.5,\ell=10,V_0=1,\sigma_\lambda=0.1$ with the $192\times384$ result at the same nominal step. Relative $L^2$ uses linear interpolation to the reference grid. The two columns for $k_{-4}$ test the observable directly.

| Grid or variation | Relative $L^2$ at 1 | Relative $L^2$ at 3 | $k_{-4}(1)$ | $k_{-4}(3)$ |
|---|---:|---:|---:|---:|
| $64\times128$ | 2.14e−3 | 8.64e−4 | 38.910 | 35.138 |
| $128\times256$ | 5.12e−4 | 2.37e−4 | 38.459 | 35.044 |
| Same, $\Delta\tau=0.005$ | 9.30e−4 | 3.00e−4 | 38.449 | 35.034 |
| Same base grid, refresh every step | 1.47e−3 | 4.36e−4 | 38.440 | 35.020 |
| Same base grid, spectral diffusion | 5.17e−4 | 3.44e−4 | 38.343 | 35.006 |
| $192\times384$ reference | — | — | 38.393 | 35.023 |

Halving the step at $128\times256$ reduces the relative energy drift at $\tau=1$ from $2.05\times10^{-4}$ to $6.92\times10^{-5}$, although it also changes the physical interval between kernel refreshes. The reference itself has finite time and grid errors. This check does not give a uniform error bound on the trap sweep. `reproduce_checks.py` separately tests the dressing, vanishing thermal diffusive current, particle conservation and entropy-production identity.

### 6.3 Interpretation of the length fit

An illustrative estimate uses the **bare** saddle of §3, plus a constant scalar spatial diffusivity $D$ in place of the dressed operator. For a growing wavevector there, $k_y=-\pi\sqrt{2V_0}\,k_\lambda$ and $k_\lambda$ grows at rate $g=\pi\sqrt{2V_0}/\lambda_B$. During a sufficiently long exponential stretch, integrating $D k_y^2/(2\lambda_B\ell)$ gives a damping exponent $D\pi\sqrt{2V_0}\,k_\lambda^2/(4\ell)$. Setting this to $\log(1/\epsilon)$ gives the heuristic scale

$$
 k_{\rm damp}=\sqrt{\frac{4\ell\log(1/\epsilon)}{\pi D\sqrt{2V_0}}}.
$$

A local damping factor and the last crossing of a projected, initially structured spectrum measure different quantities. At finite $c$ the velocity and diffusion kernel vary with the state. At $c=\infty$ the actual diffusivity is zero. The estimate motivates comparison to a square root of $\ell$. These runs do not calibrate its prefactor, derive a $V_0$ exponent for $k_{-4}$ or establish a universal sink scale.

## 7. Controls and relation to the quantum question

### 7.1 Free-fermion limit

A separate finite-ring quantum control uses periodic free fermions with initial occupations $n_0(p_j)$ at $p_j=2\pi j/\ell$. The observable is the dual fermion momentum distribution. It is distinct from the physical boson momentum distribution. The periodic fermion calculation specifies the boundary conditions directly and does not enforce a fixed boson number sector.

The cosine potential gives a one-body matrix with diagonal $p_j^2$ and nearest off-diagonals $V_0/2$. `tg_control.py` diagonalizes this truncated matrix, then computes the normalized discrete probabilities
$$
 Q_j=\frac{\sum_i n_0(p_i)|[\exp(-itH)]_{ji}|^2}{\sum_i n_0(p_i)}.
$$
This replaces the earlier transcribed error arrays. As a check on the new $c=\infty$ sweep, use $R_Q(k)=|\sum_j Q_j e^{ikp_j}|$ on the same $k$ values as §3.2. With $\ell=640$ (mean fermion count $35.75$), the band amplitudes are

| $V_0$ | $B^Q_{80:160}(1)$ | $B^{\rm Euler}_{80:160}(1)$ | $B^Q_{80:160}(2)$ | $B^{\rm Euler}_{80:160}(2)$ |
|---:|---:|---:|---:|---:|
| 0.4 | 3.53e−4 | 3.53e−4 | 3.59e−3 | 3.61e−3 |
| 0.5 | 9.28e−4 | 9.55e−4 | 3.67e−3 | 3.30e−3 |
| 0.6 | 1.75e−3 | 1.73e−3 | 3.10e−3 | 2.88e−3 |
| 0.9 | 3.06e−3 | 3.15e−3 | 3.73e−3 | 3.73e−3 |
| 1.0 | 3.01e−3 | 2.87e−3 | 3.93e−3 | 3.76e−3 |

For the original size comparison at $V_0=1$, sample the continuum Liouville projection at $p_j$ by backward characteristics and normalize these samples to unit sum, $H_j=h(p_j)/\sum_i h(p_i)$. Report $\|Q-H\|_2/\|H\|_2$ before and after Gaussian smoothing of both arrays with width $0.08$ in rapidity. Sampling the continuum on a sparse grid matters, especially at $\ell=40$, where the unsmoothed continuum density of unit integral gives a quadrature mass of $0.926$ at $\tau=2$ before normalization.

| $\ell$ | Raw at 1 | Smoothed at 1 | Raw at 2 | Smoothed at 2 |
|---:|---:|---:|---:|---:|
| 40 | 0.3251 | 0.2260 | 0.4608 | 0.3123 |
| 80 | 0.1537 | 0.05836 | 0.2914 | 0.1173 |
| 160 | 0.1292 | 0.01446 | 0.2094 | 0.03559 |
| 320 | 0.05894 | 0.003432 | 0.1173 | 0.007836 |
| 640 | 0.03995 | 0.0008548 | 0.06234 | 0.001639 |

Raising the momentum cutoff from $2.8$ to $3.4$ (rounded up to the next mode) changes $Q$ by less than $6\times10^{-10}$ in $L^1$. Doubling the angular integration order from 256 to 512 changes the reported errors by less than $2\times10^{-11}$. The independent FFT split-step check at $\ell=80,\tau=2$ gives an $L^1$ difference from diagonalization of $2.78\times10^{-4}$ at $\Delta\tau=0.005$ and $6.95\times10^{-5}$ at $0.0025$. The finite-size differences depend strongly on smoothing. These are comparisons to collisionless Euler evolution and cannot measure finite-repulsion deviations from diffusive GHD.

### 7.2 Other controls

Classical hard rods provide a comparison with the setting of [Biagetti, Cecile and De Nardis](https://arxiv.org/pdf/2307.05379), who studied an intermediate spectral regime in that model. The archived rod calculations use $\bar\rho=0.2,\ell=40$, or eight rods per period on average. For rod lengths $0.25,0.5,1$ the nominal $k_{-4}(1)$ values are $140.77,80.92,40.94$. The first lies very close to the grid limit $143.62$. We do not use these three points to infer a rod-length law or to revise the interpretation of the hard-rod work.

For a separate classical-field check, `nls_control.py` pairs the same random initial fields across couplings in $i\partial_t\psi=(-\partial_x^2+U+2c|\psi|^2)\psi$. We used 256 realizations (seed 42), 1024 spatial points, $\Delta\tau=0.002$, $V_0=1$, $\ell=80$ and mean density one, so the norm per period is 80. The two Gaussian widths here describe initial **bare momentum** weights before normalizing each realization. At $\tau=2$ the relative $L^2$ differences of the ensemble mean momentum profiles from their paired $c=0$ controls are $0.302$ and $0.354$ for $c=0.05,0.1$ at width $0.1$, and $0.086$ and $0.130$ at width $0.3$. These are descriptive comparisons from one seeded ensemble, with no sampling uncertainty estimate. They do not measure deviations of the Bethe rapidity distribution from GHD.

## 8. What remains open

The solver addresses a continuum model of a two-peak state. The problem asks about a single quantum gas with **finite repulsion**, scale separation, and an intermediate stage distinct from early advection and late diffusion. The extent to which that system follows these spectra as the width and trap strength change remains undetermined. This includes resolving the microscopic evolution of the projected rapidity density, separating any discrepancy from preparation and finite-size effects, and following the system to the diffusive time scale. The smooth-data argument in §3 gives no conclusion for a discontinuous zero-temperature filling. Earlier [GHD benchmarks for one-dimensional Bose gases](https://arxiv.org/abs/2208.06614) motivate distinguishing preparations, observables and resolution in making such a comparison.

## 9. Reproduction

Use Python 3.10 or later, NumPy and SciPy. Matplotlib is needed only to redraw the figures. Run from the directory containing this file. The first command limits numerical library threading. The numerical checks validate the saved arrays, their normalization, spectral transforms and input states, then compare both CSV tables with recomputed values.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 reproduce_checks.py --rerun-sample
python3 compute_summary.py --write
```

`--rerun-sample` adds the small GHD replay, a checkpoint restart test, an independent backward RK4 projection in the original coordinates, and the quantum split-step comparison. To regenerate the primary data, run

```bash
python3 collisionless.py
python3 tg_control.py --run
python3 run_ghd.py
python3 nls_control.py --run
python3 compute_summary.py --write
python3 make_figures.py
```

See [the numerical record guide](data/README.md) for array conventions, optional checkpoints and archive contents. The full GHD replays take considerably longer than reading the saved profiles. `python3 run_ghd.py --list` shows the new cases. Names can be passed individually, for example `python3 run_ghd.py V0.3_ell80_n128`. Use `--original --list` for the older input parameters and `--original NAME` to replay an archived case into a separate directory. `python3 reproduce_checks.py --rerun-orbits` recomputes both Liouville quadratures and checks them against the saved data without overwriting them.
