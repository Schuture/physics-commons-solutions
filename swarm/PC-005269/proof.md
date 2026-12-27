# Checks on the scope of phase matching

These derivations concern real carrier wave vectors in the stated model. They impose no bound on what a different medium, wavefront, driven response, or detection scheme could do. Quantities with dimensions of wave number use radians per metre. The numerical substitutions are checked separately in `verify.py`.

## 1. A common outgoing plane wave

Let $n_{j,+},n_{j,-}$ be signed phase Fourier indices of the driving waves, $N_j$ their sum, $d_j$ their difference, and $q=N_1+2N_2$. Integrality gives $m=d_1+2d_2\equiv q\bmod 2$. The expansion can include negative indices and need not be a power series in field strength.

Under inversion, enantiomers interchange, both drivers change sign, and the induced electric dipole changes sign. Comparing terms with their factors $(-1)^{N_1+N_2}$, the enantiomer-even dipole has odd $N_1+N_2$ and the enantiomer-odd dipole has even $N_1+N_2$. Hence for an interfering pair at fixed $q$, $\delta N_2=N_2^a-N_2^c$ is odd. Under reflection $y\to-y$ the fundamental is unchanged and the second harmonic changes sign. Comparing $(-1)^{N_2}$ with the reflected vector and including the enantiomer swap restricts both responses to $y$ for even $q$, and to the $xz$ plane for odd $q$. This is a polarization selection rule. It does not guarantee nonzero coefficients or a nonzero inner product.

Let the common output have real longitudinal component $k_z^{\rm out}$ and let both frequencies use the same symmetric half-angle $\alpha<\pi/2$. The phase mismatch of a source is $K_z-k_z^{\rm out}$. Subtracting the two mismatches eliminates the common output, giving
$$
\delta K_z=\delta N_2 (k_2-2k_1)\cos\alpha,\qquad
k_2-2k_1=\frac{2\omega}{c}(1-\eta)(n_{2,0}-n_{1,0})
+\frac{3\omega_p^2}{4c\omega}.
$$
Here $n_{j,0}$ are neutral indices at the initial gas density. At positive density, normal neutral dispersion, $0\leq\eta<1$ and $\omega_p^2\geq0$, this is a nonzero difference. The two real mismatches therefore cannot both vanish. The same sign argument applies to the **focal estimate** if it adds $\delta N_2(2/z_{R1}-1/z_{R2})$ with $z_{R2}\ge z_{R1}/2$ and neglects additional channel phase gradients. It does not apply to the entire spatially varying Gaussian solution.

At unequal angles, interchange the two indices of a pair if necessary so that $\delta N_2=1$. For the minimal case $|\delta n_{1,+}|+|\delta n_{1,-}|=2$, the magnitude of the fundamental vector difference is at most $2k_1$. The second-harmonic vector difference has magnitude
$$
k_2\sqrt{\cos^2\alpha_2+(\delta d_2)^2\sin^2\alpha_2}\ \geq k_2
$$
because $\delta d_2$ is odd. The reverse triangle inequality gives separation at least $k_2-2k_1>0$. This excludes *vector* equality in the plane-wave model. It does not exclude equal longitudinal projections at different transverse momenta, or interference inside a finite angular width.

## 2. Checks on the exceptions

* **Unequal angles, higher Fourier order.** For $\delta n=(-3,1,1,0)$ the vector difference is zero if $k_2\sin\alpha_2=4k_1\sin\alpha_1$ and $k_2\cos\alpha_2=2k_1\cos\alpha_1$. Squaring and adding gives $\sin^2\alpha_1=(k_2^2-4k_1^2)/(12k_1^2)$, with forward solutions for $2k_1<k_2<4k_1$. For H22 choose $n^c=(11+m/2,11-m/2,0,0)$ and $n^a=n^c+\delta n$, where $m=0,2$ labels the fundamental imbalance. The common output condition is
  $$
  (22k_1\cos\alpha_1)^2+(m k_1\sin\alpha_1)^2=k_{22}^2 .
  $$
  Dropping the second term would make the $m=2$ test an on-axis test. This calculation concerns carrier vectors only.
* **Capillary.** With $\beta_j=k_j-u_j^2/(2j k_0 a^2)$, $k_0=\omega/c$, one has
  $$
  \beta_2-2\beta_1=k_2-2k_1+(2u_1^2-u_2^2/2)/(2k_0 a^2).
  $$
  For the first and second positive $J_1$ zeros, $u_1=3.831706$ and $u_2=7.015587<2u_1$, so this slip is positive for every finite real radius. The third zero $10.173468$ changes the waveguide sign. Cancellation still requires a compatible solution of $22\beta_1=\beta_{22}$ at a physical $\eta$. These two equations are affine in $\eta$ and $a^{-2}$ at fixed density. Since both gas contributions scale with $p/T$, their common zero fixes $pa^2/T$ in the leading model. The mismatch magnitudes themselves vary along a density scan. For the cylindrically symmetric modes, take local $(x,y,z)=(r,\phi,z)$. The even-order polarization is azimuthal by Section 1, so a radial/longitudinal TM output has zero local overlap in this approximation. TE$_{01}$ uses the same leading root.
* **Three colours.** A collinear exchange of $4\omega$ against two $2\omega$ photons has positive residual $k_4-2k_2$ under normal $2\omega$ to $4\omega$ dispersion, by the same calculation as for $k_2-2k_1$. For the alternative H21 pair, the symmetric $3\omega$ wave vectors sum to $2k_3\cos\alpha_3\,\hat z$. The two axial sums are $15k_1+2k_3\cos\alpha_3$ and $17k_1+k_4$. Both equal $k_{21}$ when $17k_1+k_4=k_{21}$ and $\cos\alpha_3=(2k_1+k_4)/(2k_3)$ lies in $[0,1]$. For $\mathbf e_\pm=(1,\pm i\cos\alpha_3,-i\sin\alpha_3)/\sqrt{2}$ transverse to $(0,\pm\sin\alpha_3,\cos\alpha_3)$, direct multiplication gives $\mathbf e_+\cdot\mathbf e_-=\cos^2\alpha_3$ and $[i\mathbf e_\pm\times\mathbf e_\pm^*]_y=\sin\alpha_3$. Thus the chosen spin contribution contains $\sin\alpha_3$ times the **sum** of the two intensities. It vanishes for collinear beams.

## 3. Absorption bound and the axial node

For a fixed angular component let $\gamma=\operatorname{Im}\tilde k_{qz}>0$. If a projected source, including its constant propagation prefactor, is bounded in norm by $M_j$, the triangle inequality gives
$$
 \|E_j\|\le M_j\int_0^L e^{-\gamma u}\,du
 =M_j(1-e^{-\gamma L})/\gamma,\qquad
 |\Delta I|\le 4\|E_a\|\|E_c\|.
$$
At any fixed nonzero attenuation this excludes indefinite $L^2$ growth for bounded sources, even with zero real mismatch. It does not imply a flat trace when the exit moves. For a fixed exit, the neglected field from depths greater than $L$ is bounded by $M_j e^{-\gamma L}/\gamma$.

With the balanced two-colour beams and phases used here, $x\to-x$ leaves $E_{1x}$ invariant and reverses both $E_{1z}$ and $E_{2y}$ at each fixed $y,z$. This is the proper field rotation $R_x(\pi)$, which preserves the enantiomer. The isotropic local dipole rotates in the same way. At even $q$ its only component is $y$ and is odd in $x$. Its integral over symmetric $x$ vanishes at $k_x=0$. The angular window and its displaced ray avoid interpreting a ratio of two vanishing on-axis intensities.

## 4. Checks on the length and density comparisons

The scalar matched result in Section 3 follows by integrating the field attenuation $e^{-\mu u/2}$ from 0 to $L$. Write this integral as $F(0;L)$, where the first argument is the real mismatch. Dividing its square by the transparent matched value gives
$$
\frac{\lvert F(0;L)\rvert^2}{L^2}=
\left[\frac{1-e^{-\mu L/2}}{\mu L/2}\right]^2 \leq
\min\left(1,\frac{4}{\mu^2L^2}\right).
$$
The inequality uses $1-e^{-x}\leq\min(1,x)$ for $x\geq0$. This comparison holds for matched, constant sources. In particular it does not bound a ratio with a nearly cancelling *mismatched* signal in its denominator. For the integrated angular window of Section 3, the field bound above applies to each angular sample. A sum with positive weights is bounded by the sum of those bounds. In the continuum the same argument requires integrability of the bounds over the aperture.

For an intensity length $d$ in metres, a neutral fraction $1-\eta$ and an ideal gas at pressure $p_{\rm bar}$ in bar,
$$
\sigma_{\rm Mb}(d)=\frac{k_BT}{10^5p_{\rm bar}(1-\eta)d\,10^{-22}}.
$$
At $p_{\rm bar}=0.5$, $T=404$ K, $\eta=0$ and $d=0.353\times10^{-3}$ m this is about 3.16 Mb. Inverting the Antoine fit of Section 2.1 of the solution gives the saturation temperature in kelvin
$$
T_{\rm sat}(p_{\rm bar})=\frac{2348.261}{5.02972-\log_{10}p_{\rm bar}}+33.473 .
$$
The fit is strictly increasing in $T$ throughout its validity range, since $d\log_{10}p_{\rm sat}/dT=2348.261/(T-33.473)^2>0$. Thus the 0.5 bar point at 404 K exceeds equilibrium saturation and the same pressure at 490 K is below saturation in this correlation. This test does not address chemical stability or transient supersaturation.
