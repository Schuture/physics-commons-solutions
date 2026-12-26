# Independent checks

These checks concern the particular filter and template in the submission and two coordinate examples. They place no restriction on other observer experiments.

## Why the B1 target has two shells and scales as $\epsilon^4$

Write the initial scalar wavevectors as $p_0=(1,0,0)$ and $q_0=(1,1,0)$. The scalars evolve linearly, so their Fourier support stays at $\pm p_0,\pm q_0$. The quadratic tensor source has support only at
$$
 0,\quad \pm 2p_0,\quad \pm 2q_0,\quad \pm(p_0-q_0),\quad\pm(p_0+q_0).
$$
The benchmark projector explicitly removes the zero mode. Each self-pair gives a tensor parallel to its own wavevector in both indices, so its transverse projection vanishes. Only $|p_0-q_0|=1$ and $|p_0+q_0|=\sqrt{5}$ remain. Zero homogeneous initial tensor data and the mode-diagonal linear tensor evolution preclude additional excited tensor modes at this order. Higher powers of the tensor in the ray metric, interpolation and the nonlinear ray calculation are outside this support argument.

Take $\Phi=p\cos x+q\cos(x+y)$, $V=\eta\Phi'+\Phi$. The evolution code uses $2\Sigma^{TT}$, with
$$
 \Sigma_{ij}^{TT}=
 \left[2\,\partial_i\Phi\,\partial_j\Phi+\partial_i V\,\partial_j V\right]^{TT}.
$$
This follows by discarding $-4\partial_i(\Phi\,\partial_j\Phi)$ from the implemented source before projection. Contracting $2\Sigma^{TT}$ with $e_+^{ij}/2$ cancels the overall factor 2. Since $2\sin x\sin(x+y)=\cos y-\cos(2x+y)$, the cross term for an in-plane transverse unit vector $e$ has coefficients $+(e\cdot p_0)(e\cdot q_0)F$ for the difference and $-(e\cdot p_0)(e\cdot q_0)F$ for the sum, where
$$
 F=2pq+(p+\eta p')(q+\eta q').
$$
The transverse products are $1$ and $-1/5$, respectively. There is no cross polarization since the other transverse axis is the invariant direction. The result is the two driven equations in Section 5.2. Both scalar amplitudes scale as $\epsilon$, so the tensor and its derivative scale as $\epsilon^2$ and the reference power as $\epsilon^4$.

`python3 code/b1_response.py` integrates only those amplitudes. It independently computes the angular projection of the known time history. In particular, it checks the endpoint term by evaluating the nested integral for $\delta L$ and the single integral with weight $W$ separately. `python3 code/benchB_dpw.py 0.05` tests the Fourier-grid derivative and integrates actual rays. The direct derivative is taken from source snapshot 18 at $\eta=4$, while metric snapshot 15 has $t=\eta-1=3$. They are on different time grids.

### Retarded integral and angular normalization

There is a second route to the derivatives with no time stepping. For a scalar mode of frequency $\omega=|\mathbf p|/\sqrt{3}$, put $x=\omega\eta$. Two independent solutions are $j_1(x)/x$ and $y_1(x)/x$, where $j_\ell,y_\ell$ are spherical Bessel functions. Their coefficients are fixed by the prescribed value and zero derivative **at $\eta=1$**. Write $U_k=u$ or $v$, with source $S_1=F$ or $S_{\sqrt{5}}=F/5$. Then $(\eta U_k)''+k^2(\eta U_k)=\eta S_k$. Zero initial tensor data give
$$
 U_k'(\eta_r)=\frac{1}{\eta_r}\int_1^{\eta_r} t S_k(t)
 \left[\cos k(\eta_r-t)-\frac{\sin k(\eta_r-t)}{k\eta_r}\right]dt.
$$
At $\epsilon=0.05$ these derivatives are $-1.33062285\times10^{-3}$ and $5.71099591\times10^{-5}$. The routine `green_derivative` in `code/b1_response.py` checks both derivatives against the independent ODE evolution to relative tolerance $10^{-10}$.

For the projection in Section 5.2 use $x=k\chi$, $D_\ell=(\ell+2)!/(\ell-2)!$. The angular integral is
$$
 \frac12\int d\Omega\,Y_{\ell 2}^*(1-\mu^2)\cos(2\varphi)e^{ix\mu}
 =\pi\sqrt{\frac{(2\ell+1)D_\ell}{4\pi}}\,
 i^{\ell-2}\frac{j_\ell(x)}{x^2}.
$$
This follows by using $P_\ell^2=(1-\mu^2)P_\ell''$ in the $\mu$ integral and the plane-wave expansion. The script compares this expression with the spherical-harmonic quadrature at every radial node in both modes. For a single real plus cosine, the two signs of the wavevector and two signs of $m$ cancel the factor $1/4$ in power from Fourier amplitudes $U_k/2$. This explains the normalization of `m2_linear`.

## A finite-baseline quadrupole can pass the filter

Take a local, direction-independent tensor coefficient multiplying $n_x^2-n_y^2$ in a frame with $\hat k=\hat z$. Its angular factor is $Q=(1-\mu^2)\cos 2\varphi$. It has only $\ell=2$. At an emitter displaced by $\chi n$, its Fourier phase gives $Qe^{ix\mu}$ with $x=k\chi$. Since $Y_{32}=C\mu(1-\mu^2)e^{2i\varphi}$ with a nonzero real normalization $C$, the projection onto $(3,2)$ is
$$
 C\pi\int_{-1}^1\mu(1-\mu^2)^2 e^{ix\mu}\,d\mu
 = i C\pi x\,\frac{16}{105}+O(x^3).
$$
The coefficient follows by integrating $\mu^2-2\mu^4+\mu^6$. This term survives for sufficiently small nonzero $x$ even with zero tensor wave input. It is an angular counterexample, without an assertion about its share of the nonlinear data. `python3 code/test_m2_filter.py` evaluates a finite example at $x=5$ and checks a matched wave via independent radial quadrature.

## A scalar alias on the eight-azimuth sky

Consider $Z(X,n)=\cos X_x\,P_2^{\rm Legendre}(n_x)$ on a box of side $2\pi$, sampled on $4^3$ tags. There is no wave input. The nonzero Fourier modes are $\pm\hat x$ and the true angular signal has $\ell=2,m=0$ about $\hat k$. The ray grid uses polar axis $\hat z$. For $\mathbf k=+\hat x$ its integrand for $a_{6,2}$ is
$$
 \tfrac12 P_2^{\rm Legendre}(n_x)\,N_{62}(n_y-i n_z)^2
 \frac{d^2 P_6^{\rm Legendre}}{dn_x^2},\qquad
 N_{62}=\sqrt{\frac{13}{4\pi\cdot1680}}.
$$
Use $\mu_z=n_z$ and $\varphi_z=2\pi p/q$ for $p=0,\ldots,q-1$. The integrand has azimuthal order at most eight. Its only term of order eight comes from $(3/4)(6930/16)N_{62}\,n_x^6 n_y^2$. The coefficient of $\cos(8\varphi_z)$ in $\cos^6\varphi_z\,\sin^2\varphi_z$ is $-1/128$. Sampling at $q=8$ gives $\cos(8\varphi_z)=1$ everywhere, whereas the exact azimuthal average is zero. Gauss–Legendre quadrature integrates the surviving polynomial $(1-\mu_z^2)^4$ exactly, giving $256/315$. The resulting coefficient is $-(33\pi/8)N_{62}$. Counting both signs of $\mathbf k$ and $m$ gives the spurious power
$$
 P_1=4(33\pi/8)^2 N_{62}^2=\frac{4719\pi}{35840}=0.41364887646\ldots
$$
For $q>8$ the discrete azimuthal average is exact for this particular input and filter. `python3 code/test_m2_filter.py` runs the production angular projection on these arrays at $q=8,9,12$. This calculation identifies a possible artifact in coarse skies. It supplies no subtraction or estimate of the scalar fraction in a simulation.

## What the fit residual measures

For a full-rank matrix $M$, write $b=Mc_{\rm wave}+d$. The least-squares answer is $c_{\rm wave}+M^+d$ and the residual is $(I-MM^+)d$, where $M^+$ is the Moore–Penrose inverse. Taking $d=Mv$ changes the fitted coefficients by $v$ while giving zero residual. Thus even a zero residual alone gives no bound on the coefficient bias for unrestricted contaminants. This algebra does not assert that the actual contaminants have that form.

The archived `shell_fit_res` gives equal weight to every active $(\mathbf k,A)$. A separate pooled comparison in `sky_audit.py` uses all polarizations and wavevectors with
$$
 r_{\rm pooled}^2=\frac{\sum_{\mathbf k,A}\|Mc_A-b_A\|_2^2}
                         {\sum_{\mathbf k,A}\|b_A\|_2^2}.
$$
For example, the B1 chart N, $\epsilon=0.05$, shell-2 arithmetic mean is 0.368 but the pooled ratio is 0.00687. Neither tests the bias against the specified tensor. `python3 code/sky_audit.py --check` repeats the fits from the posted redshifts and compares both statistics.

### Independent finite-grid reproduction

`python3 code/direct_fit_check.py` uses the stored redshifts and the same normalization and length inputs. It reconstructs sky nodes and weights, sums the spatial Fourier coefficients directly and evaluates the angular filter using real polynomials. In the frame about $\hat k$, put $u=n\cdot e_1$, $v=n\cdot e_2$ and $\mu=n\cdot\hat k$. The weights for $b_+,b_\times$ are
$$
 \sqrt{\frac{2\ell+1}{4\pi D_\ell}}\,P_\ell''(\mu)
 (u^2-v^2,\,2uv).
$$
For the template the script integrates azimuth analytically (only orders zero and four occur in the integrand) and the radial phase by 24-point Gauss–Legendre integration. A reduced QR decomposition and triangular solve give the coefficients. For each shell the script computes $P_j$ as twice the summed polarization norm squared, $T_j$ from the fitted coefficients, the active pair count and both residual statistics. It checks these against the summaries of all saved maps. For shells with no active pairs the mean is undefined.

For the finer B1 chart N rays the same routine also tests the two alternative response matrices in Section 5.2. At each radial integration point it multiplies the unweighted phase by $W$ and, for the free radiation solution, additionally by
$$
 \frac{\eta_r}{\eta}\frac{1/\eta+isk}{1/\eta_r+isk},\qquad \eta=\eta_r-\chi .
$$
This is the ratio of the derivative prefactors for $e^{-isk\eta}/\eta$, with the phase already in the original columns. It checks each resulting shell-1 power against the corresponding linear forward calculation to relative tolerance $10^{-4}$. This tests the implementation of the diagnostic at finite angular order. The response and scalar tests above separately examine physical bias and angular aliasing.

### Same-observer correlation in A

The original flat-wave calculation integrates the Legendre polynomial of the angle between each pair of rays. For a check using `sky_audit.py`, the addition theorem instead gives
$$
 C_\ell(0)=\frac{1}{4\pi(2\ell+1)}
 \left\langle \sum_m \left|\int z(X,n)Y_{\ell m}^*(n)\,d\Omega\right|^2\right\rangle_{dA_i}.
$$
This uses the raw redshift. In the initial $xy$ plane the plus tensor has one in-plane transverse axis and the cross tensor has one index along $z$. The area factor in N is $\sqrt{1+0.004\cos(2x_N+y_N)}$. For S2, evaluate this factor at the warped positions and multiply it by the spatial Jacobian $(1+0.14\cos x)(1+0.14\cos y)$. This checks the finite sums with a separate expression for both the angular integrals and the initial area weights.

## Conventions in the symbolic examples

`python3 code/symbolic_audit.py` runs the two original symbolic files and asserts the identities used in Section 4. Those files print some exploratory expressions as well. In the flat example write $T=\cos X+\cos(X+Y)$ and $H=\operatorname{Hess} T$. The quadratic curvature term is $-\tau H^2$. Its real cosine coefficient at $(2,1,0)$ comes from the two cross terms. With $p_0,q_0$ as above and plus axis $(1,-2,0)/\sqrt5$, the plus projection of $-\tau(p_0p_0^Tq_0q_0^T+q_0q_0^Tp_0p_0^T)/2$ is $\tau/10$. To cancel the remaining second-order symmetrized-derivative terms in this example, the vector in the exploratory last step of `check_tidal_and_clock.py` needs the **positive** sign, $V^{(2)}=(\tau/2)H\nabla T$. The wrapper checks each component using that sign. No general assertion about York TT on arbitrary slices is used.
