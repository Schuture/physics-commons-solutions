# PC-008732 · A finite-radius clock, exterior wedge entropy and model island thresholds

**Partial result.** The location of a clock and the location of an entangling surface play different roles. On an eternal static background the construction below dresses the **entire right exterior** to a clock on $\Gamma$. It includes the atmosphere between the horizon and the clock. For this choice the Hartle–Hawking modular flow is known and the linearized energy constraint gives a horizon generalized entropy difference, subject to the assumptions of §2.2. We withdraw the earlier formula and the assignment of a horizon area term for radiation restricted to $r>r_c$. The entropy of that radiation remains undetermined.

For the finite-distance question there are two separate results.

* §§1–2 give the spherical constraint, a perturbative prescription for dressing field observables and a test of the proposed cut. Even at large $r_c$, a perturbation close to the cut can have a modular energy very different from its thermal Killing estimate. Matter inside the cut also enters the energy balance. Neither effect is a correction controlled just by $r_s/r_c$.
* §4 asks how close a collection surface can be **if one assumes** specific semiclassical island functionals. In the near-horizon 2D interval model the leading merger of two radial stationary points occurs at $\Phi_c-\Phi_h=2c/3$. In a different, short-distance 4D approximation the corresponding proper distance is $2(128\kappa/(27\pi))^{1/4}(c S_{\rm BH})^{1/4}\ell_P$. These tests of stationarity do not establish saddle dominance, a Page curve, or a sufficient radius for the central dogma. The evaporating calculation in §4.3 is separate from the equilibrium algebra.

[Antonini, Chen, Maxfield and Penington](https://arxiv.org/abs/2506.04311), §§3.3–3.4 and 4, discuss finite-distance radiation via boundary reconstruction for small unstable AdS black holes and perturbative state-dependent dressings. Here the reference system is a local clock in a reduced constraint model. The checks concern the choice of region and the radius dependence of candidate extrema. They supply no nonperturbative reconstruction of a finite-radius subsystem. [Geng et al.](https://arxiv.org/abs/2602.06543), §§4.4 and 8, discuss the difficulty of excluding the Hamiltonian from a boundary algebra. See §2.3 for the scope of this comparison.

### Conventions and reproduction

Use $\hbar=c_{\rm light}=k_B=1$ and natural logarithms. Write $\ell_P^2=G_4$, $r_s=2G_4 M$, $S_{\rm BH}=\pi r_s^2/G_4$, $f(r)=1-r_s/r$, $f_c=f(r_c)$, $N_c=\sqrt{f_c}$, $x_c=r_c/r_s>1$, $\beta_H=4\pi r_s$ and $\beta_c=\beta_{\rm loc}=N_c\beta_H$. The sphere of areal radius $r_c$ is a timelike worldtube in spacetime. On a static slice its proper distance from the bifurcation sphere is
$$
d_c=r_s\left[\sqrt{x_c(x_c-1)}+\operatorname{arsinh}\sqrt{x_c-1}\right].
$$
The central charge or effective species parameter is denoted by $c$. [README.md](README.md) gives the single-thread commands, data files and scopes of the checks.

## 1. Energy accounting at a finite radius

### 1.1 Spherical reduction and the JT limit

Write $ds_4^2=g_{ab}dx^a dx^b+r^2d\Omega_2^2$ and $\Phi=\pi r^2/G_4$. The warped-product identity
$$
R_4=R_2-\frac4r\nabla^2r-\frac2{r^2}(\nabla r)^2+\frac2{r^2}
$$
gives the bulk gravitational action $(4\pi)^{-1}\int\sqrt{-g}[\Phi R_2+(\nabla\Phi)^2/(2\Phi)+2\pi/G_4]$ after an integration by parts. For a reference $r_0$, set $\Phi_0=\pi r_0^2/G_4$ and $g_{ab}=(r_0/r)\bar g_{ab}$. The kinetic coefficient cancels since $\partial_\Phi\log(r_0/r)=-1/(2\Phi)$. Splitting along the timelike surface $\Gamma=\{\Phi=\Phi_c\}$ gives, up to outer boundary terms,
$$
\begin{aligned}
 I={}&\frac1{4\pi}\int_{\mathcal M_-\cup\mathcal M_+}
       d^2x\sqrt{-\bar g}\,[\Phi\bar R+W(\Phi)]\\
 &+\frac1{2\pi}\int_\Gamma d\lambda\,\sqrt{-\bar h}\,\Phi(\bar K_-+\bar K_+)
    + I_\Gamma+I_{\rm matter}[g,\Phi,\chi] .
\end{aligned}
\tag{1.1}
$$
Both metrics on the two sides are varied, with the induced metric and dilaton matched. Here $\mathcal M_-$ is the smaller-radius side and $\bar K_\pm$ use outward normals of their respective regions. In the absence of a shell $\Gamma$ is a marker. A supported shell will be used as an energy probe.

For uncharged spherical Einstein gravity, $W=(2\pi/G_4)\sqrt{\Phi_0/\Phi}$. The Schwarzschild vacuum has $\bar g=(r/r_0)\operatorname{diag}(-f,f^{-1})$. At fixed charge in the near-extremal Reissner–Nordström example use $G_4=1$ and $\Phi_0=\pi Q^2$. Its potential $2\pi\sqrt{\Phi_0/\Phi}(1-\Phi_0/\Phi)$ starts at $(2\pi/\Phi_0)\phi$ for $\Phi=\Phi_0+\phi$. This gives the JT curvature $\bar R=-2/Q^2$ to leading order. [dilaton_reduction_check.py](dilaton_reduction_check.py) evaluates the curvature identity for general static spherical metric functions and checks the rescaling and the vacuum equations.

The classical gravitational reduction keeps the spherical sector. Even a minimally coupled four-dimensional scalar independent of the angles leaves a factor $r^2$ multiplying its two-dimensional kinetic term. Treating the radiating modes as a 2D conformal field theory (CFT) in §§2.1 and 4 is a separate matter approximation.

### 1.2 Bulk constraint and shell matching

Let $J'=W$, $C=J-(\bar\nabla\Phi)^2$. For the uncharged potential choose $J=(4\pi/G_4)\sqrt{\Phi_0\Phi}$. Then
$$
M_{\rm MS}=\frac{G_4}{8\pi^2r_0}C
=\frac{r}{2G_4}\big[1-(\nabla r)^2\big].
\tag{1.2}
$$
This is the Misner–Sharp mass. It equals $M$ in Schwarzschild vacuum. In conformal coordinates $d\bar s^2=-e^{2\omega}dx^+dx^-$ use $T^{(2)}_{ab}=-(2/\sqrt{-\bar g})\delta I_{\rm matter}/\delta\bar g^{ab}$. The metric equations give
$$
-\partial_\pm^2\Phi+2\partial_\pm\omega\,\partial_\pm\Phi=2\pi T^{(2)}_{\pm\pm},\qquad
 \partial_+\partial_-\Phi+\tfrac14 e^{2\omega} W=2\pi T^{(2)}_{+-}.
$$
Differentiating $C=J+4e^{-2\omega}\partial_+\Phi\,\partial_-\Phi$ then gives the mass flux on either side,
$$
\partial_\pm C=8\pi e^{-2\omega}
\left(T^{(2)}_{+-}\partial_\pm\Phi-T^{(2)}_{\pm\pm}\partial_\mp\Phi\right).
\tag{1.3}
$$
In particular a change of the mass at $\Gamma^-$ can come from matter at radii below $r_c$.

For a spherical shell instantaneously at rest at $r_c$, let $m_s$ be its proper mass, $M_\pm=M_{\rm MS}(\Gamma^\pm)$ and $f_\pm=1-2G_4M_\pm/r_c$. A static shell generally needs stresses or support. We use its energy constraint with no displacement of the shell. The normal-derivative junction equation from (1.1) is
$$
(\bar n_-\cdot\bar\nabla\Phi)+(\bar n_+\cdot\bar\nabla\Phi)
=2\pi\sqrt{r_0/r_c}\,m_s.
$$
The factor on the right converts the proper time of the shell to the barred metric. On the ordinary branch with areal radius increasing across the shell, the left side is $(2\pi/G_4)\sqrt{r_0r_c}(\sqrt{f_-}-\sqrt{f_+})$. Thus in terms of the flat-subtracted Brown–York energy $E_{\rm BY}(r,m)=r(1-\sqrt{1-2G_4m/r})/G_4$,
$$
\begin{aligned}
 E_{\rm BY}(r_c,M_+)-E_{\rm BY}(r_c,M_-)&=m_s,\\
 M_+ &= M_-+m_s\sqrt{f_-}-\frac{G_4m_s^2}{2r_c}.
\end{aligned}
\tag{1.4}
$$
The unsquared equation requires $\sqrt{f_+}=\sqrt{f_-}-G_4m_s/r_c>0$ for a static timelike shell, or
$$
m_s<\frac{r_c}{G_4}\sqrt{f_-}.
\tag{1.5}
$$
For asymptotically flat spherical data with finite ADM mass, the integrated constraint is
$$
M_{\rm ADM}=M_-+m_s\sqrt{f_-}-\frac{G_4m_s^2}{2r_c}+E_{\rm K}(\Sigma_+).
\tag{1.6}
$$
Here $E_{\rm K}$ is the Kodama energy integral from $\Gamma^+$ to the outer end of the slice, i.e. the integrated mass increment in (1.3). It includes all matter there. Section 2.2 uses variations and resolves $M_-$ into the horizon contribution and the intervening matter contribution.

### 1.3 Range of the vacuum first law

Along the **vacuum Schwarzschild family** at fixed $r_c$, one has
$$
\partial_M E_{\rm BY}=\frac1{N_c},\qquad
\frac{\partial S_{\rm BH}}{\partial E_{\rm BY}}=\beta_c,\qquad
C_{r_c}=\frac{\partial_M E_{\rm BY}}{\partial_M T_{\rm loc}}
 =2 S_{\rm BH}\frac{x_c-1}{3/2-x_c}.
$$
The last quantity changes sign through a pole at $x_c=3/2$ in the cavity ensemble. The middle relation uses the same mass parameter in $S_{\rm BH}$ and $E_{\rm BY}$. With matter between the horizon and the shell this identification fails.

For comparison, in JT with unit curvature radius and $\phi_b=\phi_h\cosh\rho_c$,
$$
 E_{\rm prop}=\frac{\phi_b}{2\pi}\left(1-\sqrt{1-\phi_h^2/\phi_b^2}\right),\quad
 T_{\rm prop}=\frac1{2\pi\sinh\rho_c},\quad C_{\phi_b}=\phi_h\tanh^2\rho_c .
$$
The square roots have the form $(1-\sqrt{1-2\lambda E})/\lambda$ familiar from $T\bar T$ energy formulas. In Schwarzschild use $E=M$, $\lambda=G_4/r_c$. For the rescaled JT energy $(\phi_b/\phi_r)E_{\rm prop}$ use $E=\phi_h^2/(4\pi\phi_r)$, $\lambda=2\pi\phi_r/\phi_b^2$ for time normalization $\phi_r$. This is a relation between energy functions. In a Gaussian canonical fluctuation estimate $\sigma(\phi_h)=T_{\rm prop}\sqrt{C_{\phi_b}}/(\partial_{\phi_h}E_{\rm prop})=\sqrt{\phi_h}\tanh\rho_c$. Requiring $\sigma(\phi_h)\ll\phi_b-\phi_h$ for $\rho_c\ll1$ gives
$$
\rho_c\gg 2/\sqrt{\phi_h}.
\tag{1.7}
$$

A separate clock estimate compares an ideal time resolution $\delta\tau_c\le\beta_c$ with the available proper mass (1.5). If the spread must fit below that scale and $\delta E_c\,\delta\tau_c\ge1/2$, then $(2\beta_c)^{-1}<r_c N_c/G_4$ on the background, or
$$
f_c>\frac{G_4}{2r_c\beta_H}=\frac1{8 S_{\rm BH}x_c},\qquad
d_c\gtrsim\frac{\ell_P}{\sqrt{2\pi}}\quad(x_c\to1^+).
\tag{1.8}
$$
This dimensional estimate ignores the mass of supports, the mean energy and the energy tails of a clock state. It is insufficient to guarantee small backreaction or a functioning detector.

## 2. What the clock on $\Gamma$ dresses

### 2.1 The spatial cut and a test of Killing flow

Let $B$ be the bifurcation sphere of an eternal Schwarzschild background. On a right-hand static slice write
$$
\Sigma_W=\{r>r_s\},\qquad A=\{r_s<r<r_c\},\qquad R=\{r>r_c\}.
$$
$W=D(\Sigma_W)$ is the full right wedge. The letters $A,R$ denote the two parts of the slice meeting at $\Gamma$ and, for field algebras, their domains of dependence. The fields continue through $\Gamma$. The clock is a separate probe there. There is no reflecting wall or change of the gravitational coupling at $r_c$. This split of an energy integral presupposes no tensor factorization.

In the spherical model a radial smearing on a specified slice can use the dilaton as ruler,
$$
O_g=\int dx\,\chi(x)g(\Phi(x))\partial_x\Phi(x).
$$
For a scalar $\chi$, the integrand varies by $\partial_x(\lambda\chi g(\Phi)\partial_x\Phi)$ under a radial reparametrization generated by $\lambda$. Take compact support in a monotone patch. The support may be entirely in $R$, or it may sample $A$. This check fixes only the spatial transformation. In particular, the adjoint of the linearized Hamiltonian constraint on the time-symmetric background annihilates the Killing lapse $N=\sqrt f$,
$$
\nabla_i\nabla_j N-g_{ij}\nabla^2N-G^{(3)}_{ij}N=0.
$$
Pairing with a metric perturbation compactly supported in $R$ and integrating by parts therefore forces $\int_R N\,\delta\rho\,dV=0$ for the corresponding source. A nonzero net Killing energy needs compensating energy or boundary data. [dilaton_reduction_check.py](dilaton_reduction_check.py) checks both identities. The clock construction below deals with one residual time symmetry.

**Why the restriction to $R$ matters.** A translated partial slice has a different domain of dependence. In particular the algebra on $D(R)$ is distinct from the algebra generated by observations on a worldtube for all Killing times. A quantitative test is available for a thermal 2D CFT on the infinite line, in conformal coordinates $(t,r_*)$ with $dr_*/dr=1/f$. Set $y=r_*-r_*(r_c)$ and $\beta=\beta_H$ in these coordinates. Write $\Delta\varepsilon(y)$ for the change of Killing energy per unit $y$. In state differences on a common background the conformal anomaly contributes no state-dependent term. For $K=-\log\rho$ the weight on $0<y<L$ is
$$
2\beta\,\frac{\sinh(\pi y/\beta)\sinh(\pi(L-y)/\beta)}{\sinh(\pi L/\beta)}
$$
([Cardy and Tonni](https://arxiv.org/abs/1608.01283), Eq. (32), multiplying their generator by $2\pi$). Taking $L\to\infty$ gives
$$
\begin{aligned}
\Delta\langle K_R\rangle
 &=\beta\int_0^\infty(1-e^{-2\pi y/\beta})\,\Delta\varepsilon(y)\,dy,\\
D_{\rm cut}
 &\equiv\beta\Delta E_R-\Delta\langle K_R\rangle
 =\beta\int_0^\infty e^{-2\pi y/\beta}\,\Delta\varepsilon(y)\,dy .
\end{aligned}
$$
This is also the signed error in replacing $S_{\rm rel}^R=\Delta\langle K_R\rangle-\Delta S_R$ by $\beta\Delta E_R-\Delta S_R$. For support at $y\ge y_0$ it obeys $|D_{\rm cut}|\le\beta e^{-2\pi y_0/\beta}\int|\Delta\varepsilon|dy$. This controls one expectation value in this CFT. It gives no bound on the difference of the flows on the whole algebra.

For a uniform test profile with $\beta\Delta E_R=1$ on $a<2\pi y/\beta<a+1$ and zero elsewhere, $D_{\rm cut}=e^{-a}(1-e^{-1})$. [wedge_checks.py](wedge_checks.py) integrates the weight and also takes the limit from finite intervals.

| $a$ | $\Delta\langle K_R\rangle$ | $D_{\rm cut}$ (nats) |
|---:|---:|---:|
| 0 | 0.367879 | 0.632121 |
| 1 | 0.767456 | 0.232544 |
| 5 | 0.995741 | 0.004259 |

At $y=0.1\beta$ the local weight divided by $\beta$ is $0.466512$. For $x=r/r_s$ the fractional deficit is
$$
e^{-2\pi y/\beta_H}
 =\sqrt{\frac{x_c-1}{x-1}}\,e^{-(x-x_c)/2}.
$$
Moving $\Gamma$ outward still leaves a layer with an order-one discrepancy.

The effect also occurs for excitations supported strictly inside $R$. For a free 2D scalar use the derivative fields, avoiding the constant zero mode. Smear the conjugate momentum to displace the field on the slice by a classical profile proportional to $\sin^2(\pi(u-a))$ for $a<u<a+1$, zero elsewhere, with zero initial velocity and $u=2\pi y/\beta$. Smooth compact smearings approximate this profile in energy norm. In a centered thermal state the cross term averages to zero, so the excess energy density is proportional to the squared spatial derivative. Normalize it to $\beta\Delta E_R=1$, giving $2\sin^2(2\pi(u-a))\,du$ in these units. Then
$$
D_{\rm cut}=e^{-a}(1-e^{-1})\frac{16\pi^2}{1+16\pi^2}=0.568367
\quad (a=0.1).
$$
Such a displacement is a local unitary in the regulated field theory, so $\Delta S_R=0$. This test isolates the error in modular energy even with $\Delta E_A=0$. It rules out uniform replacement by Killing flow in this example.

### 2.2 Theorem 1 (conditional construction for the full equilibrium wedge)

**Statement and assumptions.** Let $\mathfrak M_W$ be the perturbative field algebra of $W$ in standard form, assumed to be a type $\mathrm{III}_1$ factor. Let $\Omega$ be its cyclic separating Hartle–Hawking reference vector. Use a static, nonrotating bifurcate background and a stationary clock at fixed $r_c/r_s>1$ with proper time $d\tau_c=N_c\,dt$. The clock couples through its energy to the constraint. We neglect direct interactions with the fields and changes to the background modular flow caused by its backreaction. Use the field theory on the background for the algebra and keep the linear response of the geometry in the area. Work at fixed other charges and with no work term at the support of the clock.

Assume the local constraints have been dealt with perturbatively and model the remaining joint Killing translation by its action on the fields and the clock. Restrict the generators to those specified below, without adjoining independent asymptotic observables. Then the clock-dressed **wedge** algebra is the modular crossed product (2.1). Its trace entropy in product states has the form (2.2). For spherical perturbations satisfying the linearized gravitational constraint at fixed mean total right energy this gives (2.3), with the matter entropy of **all** of $\Sigma_W$. Only the algebraic part follows from the modular and clock assumptions alone.

**Reference and infrared convention.** The reference field state is KMS for right Killing time with inverse temperature $\beta_H$. In particular, for $h=-\log\Delta_\Omega$ the action $\alpha_s(a)=e^{ish}a e^{-ish}$ translates by Killing time $\beta_H s$. The choice of sign amounts to reversing the usual modular parameter. In a regulated thermofield double, $h=\beta_H(H_W-H_L)$, whereas the one-sided generator used in relative entropy is $K_W=\beta_H H_W+\mathrm{const}$. In particular $h\Omega=0$. No microcanonical KMS assumption is made.

An infinite asymptotically flat Hartle–Hawking bath has an infinite total thermal energy. Use differences of finite Killing energy relative to the same background, with a common infrared regulator if needed. A large static outer wall can regulate the equilibrium problem, with its induced geometry fixed and the full region up to that wall included. Use the outer Hamiltonian charge for $\partial_t$ with the corresponding lapse. Denote its variation by $\Delta M_\infty$ (the ADM variation when that limit exists). We require finite limits of the differences used below, without assuming a self-gravitating thermal gas of finite ADM mass extending to infinity.

**Generators.** First use an ideal clock on the line. Write $\tau_c$ for the increasing proper-time reading, $H_c=-i\partial_{\tau_c}$, $[\tau_c,H_c]=i$. Put
$$
p=-\tau_c/\beta_c,\qquad q=\beta_c H_c,\qquad [q,p]=i,\qquad X=-q.
$$
This keeps the sign of the dressing explicit. Equivalently a clock coordinate with commutator $-i$ with $H_c$ is the negative of the increasing reading. In dimensionless units the generator acting on the chosen observables is $C=h+q$. Indeed the Killing energy of the clock is $N_c H_c$, so $\beta_H N_c H_c=q$. The field energy in units of the clock's proper time is $H_W/N_c$. Thus $\beta_c(H_W/N_c)=\beta_H H_W$ for the full wedge, independently of $r_c$. In a two-sided constraint the outer charges would contribute $-\beta_H(M_{\rm right}-M_{\rm left})$, taken to commute with the kinematic generators in this model. We impose invariance under the joint translation. We do not project the thermal field algebra onto an eigenspace of its energy.

Set $\widehat a=e^{iph}a e^{-iph}$ for $a\in\mathfrak M_W$. Under $e^{isC}$ the field transforms by $\alpha_s$ and $p$ shifts to $p-s$, so the two shifts cancel. Equivalently $[q,\widehat a]=-[h,\widehat a]$ on differentiable elements. Let $\mathcal B_\Gamma(W)=\{\widehat a,e^{-isq}:a\in\mathfrak M_W,\ s\in\mathbb R\}^{\prime\prime}$. Conjugation by $U=e^{-iph}$ sends $\widehat a\mapsto a$, $q\mapsto q-h$ and $C\mapsto q$. Thus
$$
U\mathcal B_\Gamma(W)U^\dagger
 =\{a\otimes 1,e^{is(X+h)}:a\in\mathfrak M_W,\ s\in\mathbb R\}^{\prime\prime}
 \simeq\mathfrak M_W\rtimes_\alpha\mathbb R .
\tag{2.1}
$$

One can dress an individual observable initially supported in $R$ the same way. Adjoining clock translations also generates its Killing translates, which need not stay in $D(R)$. Equation (2.1) takes $\mathfrak M_W$ as input from the outset. No type or entropy is inferred for a detector restricted to $R$.

For the stated type $\mathrm{III}_1$ input the continuous core is a type $\mathrm{II}_\infty$ factor. In the representation (2.1) normalize its semifinite trace by
$$
\operatorname{Tr}_{\mathcal B}(F)=\int_{\mathbb R}dX\,e^X\langle\Omega,F(X)\Omega\rangle
$$
for positive decomposable elements. If one additionally compresses by the independent clock's positive-energy projection $P=1_{q\ge0}$, its image is $\Pi=1_{X+h\le0}$, with trace $\int_{-\infty}^0e^X dX=1$. The resulting corner is type $\mathrm{II}_1$. The compression is done after constructing the algebra. A canonical self-adjoint time operator on a semibounded energy space is not assumed. This mathematical corner concerns the specified clock subalgebra only. In [Jensen, Sorce and Speranza](https://arxiv.org/abs/2306.01837) (JSS), §§3.1, 5.1 and 5.4–5.5, the asymptotic Hamiltonian of an unbounded region enters with the opposite sign from a local observer. Its positivity does not give this finite projection. Neither algebra implies a finite Hilbert-space dimension.

**Clock error and entropy.** Take the product state $\widehat\psi_f=\psi\otimes f$ restricted to $\mathcal B_\Gamma(W)$ **before** conjugation by $U$. Write $g(q)=|f(q)|^2$ with $\int g\,dq=1$, and $H[g]=-\int g\log g\,dq$. Assume finite relative entropy to $\Omega$, finite clock mean and differential entropy, and finite subtracted energies. For a positive-energy corner take $f$ supported there. Following the relative entropy construction of [Chandrasekaran, Penington and Witten](https://arxiv.org/abs/2209.10454), §3, and JSS §5.3, one obtains in this normalization
$$
S_{\rm tr}(\widehat\psi_f)
 =-S_{\rm rel}^{W}(\psi\Vert\Omega)-\langle q\rangle_f+H[g]+\epsilon_{\psi,f}.
\tag{2.2}
$$
Here $S_{\rm tr}=-\operatorname{Tr}_{\mathcal B}\rho\log\rho$. The entropy can be negative. A common trace rescaling adds a state-independent constant.

To see precisely what is being approximated, the reference $\widehat\Omega_f$ has density $g(q)e^q$ in the dressed representation. This follows by inserting its conjugate $g(-X-h)e^{-X-h}$ in the trace against $aF(X+h)$ and using $h\Omega=0$. Taking the expectation of $\log\rho_{\widehat\Omega_f}$ gives (2.2) with
$$
\epsilon_{\psi,f}=S_{\rm rel}^{W}(\psi\Vert\Omega)
 -S_{\rm rel}^{\mathcal B}(\widehat\psi_f\Vert\widehat\Omega_f).
$$
The dressed field subalgebra sees the modular average
$\bar\psi_f(a)=\int dp\,|\widetilde f(p)|^2\psi(\alpha_p(a))$, where $\widetilde f$ is the unitary Fourier transform of $f$. The reference is invariant. By restricting first from fields times clock to $\mathcal B$, then to these dressed fields, data processing gives
$$
S_{\rm rel}^{W}(\bar\psi_f\Vert\Omega)
\le S_{\rm rel}^{\mathcal B}(\widehat\psi_f\Vert\widehat\Omega_f)
\le S_{\rm rel}^{W}(\psi\Vert\Omega).
$$
The right inequality uses the same clock on both sides. In particular $\epsilon_{\psi,f}\ge0$. For $f_\sigma(q)=\sigma^{-1/2} f_1((q-q_0)/\sigma)$ with fixed normalized shape, $|\widetilde f_\sigma(p)|^2$ concentrates at $p=0$. For each bounded $a$, $\psi(\alpha_p(a))$ is continuous at zero, so the modular average tends weakly to $\psi$. By lower semicontinuity of relative entropy the bounds converge to the same value for fixed $\psi$ as $\sigma\to\infty$. For states supported on $P$, apply the argument in the parent algebra. Passing to the common corner preserves relative entropy.

For example, on the full line with Gaussian $g$ of variance $\sigma^2$, the bound in [Faulkner and Speranza](https://arxiv.org/abs/2405.00847), Eqs. (5.21)–(5.24) (see also [Kudler-Flam et al.](https://arxiv.org/abs/2312.07646), Lemma II.2), gives under their regularity assumptions
$$
0\le\epsilon_{\psi,f}\le
\frac{\langle\psi|h_{\Omega|\psi}^2|\psi\rangle}{2\sigma^2},
\qquad h_{\Omega|\psi}=-\log\Delta_{\Omega|\psi}.
$$
Indeed $\int g(z)\log[g(z)/g(z+h')]\,dz=(h')^2/(2\sigma^2)$. This estimate requires a finite second moment and does not presume the same rate for a sharp clock projection. It is independent of the spatial error $D_{\rm cut}$. For gravitational use take the weak-gravity limit first at fixed clock profile and fixed $x_c>1$. A broad clock must still be perturbative. For instance $1\ll\sigma\ll\sqrt{S_{\rm BH}}$ with $|q_0|=O(\sigma)$ keeps a Schwarzschild quadratic area correction of order $\langle q^2\rangle/S_{\rm BH}$ small. The full-line clock is an idealization. Appendix A tests (2.2) by computing matrix entropies directly.

**Area and field entropy on the same slice.** Compare $(\psi,f)$ with $(\Omega,f_0)$ using one renormalization prescription and a common dimensionless clock energy $q$. Denote differences by $\Delta$. Use Einstein gravity and a matter prescription in which the one-sided Killing energy is the stress-tensor integral entering the constraint, with no additional state-dependent surface charge. For example, for a regulated thermal reference $\rho_\Omega\propto e^{-\beta_H H_W}$, subtracting its entropy in the definition of relative entropy gives
$$
\begin{aligned}
S_{\rm rel}^{W}(\psi\Vert\Omega)
  &=\beta_H\Delta E_W-\Delta S_W,\qquad
\Delta E_W=\Delta E_A+\Delta E_R,\\
\Delta E_D&=\int_D \xi^\mu n^\nu\Delta\langle T_{\mu\nu}\rangle\,dV ,
\end{aligned}
$$
where $\xi=\partial_t$, $n$ is the future unit normal, and the clock is excluded from $T$. In the continuum use only finite differences, equivalently defining $\Delta S_W$ by the first line when the subtracted energy and relative entropy are finite. No individual von Neumann entropy for a type III factor is assumed.

$S_W$ refers to the joint field state across $B$, including the annulus. The energy integral is additive. The entropy generally is not. In a regulator allowing a matter split, $\Delta S_W=\Delta S_A+\Delta S_R-\Delta I(A:R)$. Individual entropies and the adjacent-region mutual information need not be ultraviolet finite separately.

The following equations keep the first metric response to the change in energy, allowing finite state differences at that order. They are not exact finite changes along the family of black holes. Denote $\Delta S_B=\Delta\langle A(B)\rangle/(4G_4)$ and $M_-=M_{\rm MS}(\Gamma^-)$. To see the energy normalization explicitly, use $x^\pm=t\pm r_*$, $e^{2\omega}=rf/r_0$ and $\partial_\pm\Phi=\pm f\pi r/G_4$ in the right side of (1.3) to leading order around Schwarzschild. Subtract the two null components and use (1.2). Then
$$
\partial_{r_*}\Delta M_{\rm MS}
 =\Delta T^{(2)}_{tt}
 =4\pi r^2 f\,\Delta\rho ,
$$
where $T^{(2)}_{tt}=T^{(2)}_{++}+2T^{(2)}_{+-}+T^{(2)}_{--}$ and $\rho$ is the local four-dimensional spherical energy density. Thus $dr_*=dr/f$ yields the same integral as $N\Delta\rho\,dV$ on the static slice, with the redshift inside the integral.

Integrate separately from $B$ to $\Gamma^-$ and from $\Gamma^+$ to the outer boundary. At $B$ the background $\nabla r$ vanishes, so (1.2) gives $\Delta M_{\rm MS}(B)=\Delta r_B/(2G_4)=\Delta S_B/\beta_H$ to this order. Linearizing (1.4) about a negligible shell gives a jump $N_c\Delta\langle H_c\rangle$. Hence
$$
\begin{aligned}
\Delta M_- &=\Delta S_B/\beta_H+\Delta E_A,\\
\Delta M_\infty&=\Delta M_-+N_c\Delta\langle H_c\rangle+\Delta E_R,\\
\beta_c\Delta E_{\rm BY}(\Gamma^-)&=\beta_H\Delta M_-=\Delta S_B+\beta_H\Delta E_A .
\end{aligned}
$$
The last line uses $(\partial_M E_{\rm BY})_{r_c}=1/N_c$ on the background. It shows the precise term lost if the vacuum cavity first law of §1.3 is applied to a nonempty annulus. In particular
$$
\Delta S_B
 =\beta_H\Delta M_\infty-\beta_H(\Delta E_A+\Delta E_R)
   -\beta_c\Delta\langle H_c\rangle.
$$
To combine the two calculations, first subtract (2.2) for the reference. The part independent of the profile entropy and finite-width correction is
$$
-\beta_H(\Delta E_A+\Delta E_R)+\Delta S_W-\Delta\langle q\rangle
=\Delta S_B+\Delta S_W-\beta_H\Delta M_\infty
$$
at the stated order. Compare states with the **same mean total right energy**, $\Delta M_\infty=0$. This is a condition on the first moments in the linearized constraint. We have imposed no sharp energy projection on the product states. It follows that
$$
\boxed{\displaystyle
\Delta S_{\rm tr}\simeq
 \Delta\!\left(\frac{\langle A(B)\rangle}{4G_4}+S_W\right)
 +H[g]-H[g_0]+\epsilon_{\psi,f} .}
\tag{2.3}
$$
Here $\epsilon_{\Omega,f_0}=0$. The approximation sign refers to linearized gravitational backreaction. For a common clock profile the $H$ terms cancel. The error $\epsilon_{\psi,f}$ measures the effect of the finite clock width. If the outer energy changes, include $-\beta_H\Delta M_\infty$ on the right. The field energy can vary even when the total is fixed.

Equation (2.3) pairs the area of $B$ with the fields extending all the way to $B$. It gives no area prescription for $R$. In fact in the 2D test at fixed outer energy the difference
$$
\big[-S_{\rm rel}^{R}(\psi\Vert\Omega)-\beta_c\Delta\langle H_c\rangle\big]
   -\big[\Delta S_B+\Delta S_R\big]
 =D_{\rm cut}+\beta_H\Delta E_A
$$
at the same order displays both problems with the earlier substitution. This is a diagnostic identity between candidate expressions. It does not define a gravitational entropy for the truncated region. Fixing $\Phi_c$ would also hide a constant $A(\Gamma)/(4G_4)$ in an entropy difference.

**Independent checks.** [dilaton_reduction_check.py](dilaton_reduction_check.py) verifies the last identity symbolically with independent energy increments. The [analytic checks](CERTIFICATE.md) and [wedge_results.json](wedge_results.json) include two tests of what is lost by removing $A$.

* Hold the outer mass fixed, set $r_s=1$, $G_4=0.01$, and introduce supported shells at $4/3,2,4$, with the clock at $2$. Set their proper masses to $\lambda e_i/(\beta_H N(r_i))$ for background lapse $N$. Invert the unexpanded junction equation from outside inward, $\sqrt{f_{\rm in}}=\sqrt{f_{\rm out}}+G_4m/r$. For $(e_A,e_c,e_R)=(1,0,0)$ the derivatives with respect to $\lambda$ at zero of $S_B$ and $\beta_c E_{\rm BY}(\Gamma^-)$ are $-1$ and $0$. For $(1,1/4,1/2)$ they are $-1.75$ and $-0.75$. The absolute forward difference error for the horizon entropy slope in the second example falls from $7.04\times10^{-5}$ at $\lambda=0.1$ to $7.05\times10^{-8}$ at $10^{-4}$, while the gap from omitting $A$ tends to one nat.
* For two regulated registers take diagonal probabilities $(4,2,2,1)/9$ and $(5,1,1,2)/9$ in order $00,01,10,11$. Both marginals stay fixed. The reference is a product, with $K_W=(n_A+n_R)\log 2+\mathrm{const}$ for occupation numbers $n_i=0,1$. Thus $\Delta\langle K_W\rangle=0$ and the change in joint entropy is $\frac59\log(4/5)\simeq-0.123969$ nat, entirely from correlations. Even zero change of the annular energy and entropy need not justify using $\Delta S_R$. This is an entropy example, separate from the shell geometry.

[verify_revision.py](verify_revision.py) checks the thermal kernel using an analytic finite-interval integral and solves the junctions **outwards**, varying the horizon mass to keep the outer mass fixed. It also checks the register entropy against the logarithm above.

### 2.3 Limits on a radiation interpretation

The construction is a model of the residual symmetry. Extending it to a gravitational observable algebra would require control of the other constraints, the dressing of the clock and its supports, and the allowed asymptotic data. In particular, in the AdS boundary time-band example of [Geng et al.](https://arxiv.org/abs/2602.06543), §4.4.3, products of local operators can recover the stress tensor and thereby the Hamiltonian. That example warrants caution about closure. It supplies no quantitative bound on leakage for a sphere in asymptotically flat spacetime.

For comparison, if an extraction map such as the one in [Antonini et al.](https://arxiv.org/abs/2506.04311), §3.3, produces two states on a finite register with trace distance $\delta=\|\rho-\tilde\rho\|_1/2$, the [entropy continuity bound](https://arxiv.org/abs/quant-ph/0610146) gives $|\Delta S|\le\delta\log(d-1)+h_2(\delta)$ with binary entropy $h_2$ in nats. For $\log d=S_{\rm BH}$ an error much smaller than $1/S_{\rm BH}$ suffices for sub-nat accuracy at large $S_{\rm BH}$. The crude bound $|\operatorname{tr}(\rho^2-\tilde\rho^2)|\le4\delta$ would require exponentially tight control to **certify** small relative error for purity of order $e^{-S_{\rm BH}}$ by that bound alone. These are sufficient error budgets. We have no extraction error estimate as a function of $r_c$ for the clock model.

## 3. Limits of the spherical and clock approximations

### 3.1 Which modes are included?

Equations (1.2)–(1.6) describe the spherically symmetric mass constraint. A two-dimensional matter model captures neither the $\ell=1$ angular momentum and center-of-mass data nor the $\ell\ge2$ gravitational radiation. In four dimensions a detector can be sensitive to these modes. Its angular frame, charge sector and choice of observables would have to be specified before applying a corresponding entropy argument. The noise estimate below illustrates one of the missing effects.

### 3.2 Clock spread and a drift estimate

Let $\sigma_E$ be the spread of proper clock energy and $s=N_c\sigma_E$ its spread in Killing units. For illustration take the clock timing error to be $1/s$. If a mass uncertainty of order $s$ is inherited by the hole, the dependence of an evaporation time on $G_4^2M^3$ suggests a drift of order $r_s^2s$ for fixed species content. Setting the two numerical coefficients to one and adding independent errors in quadrature gives the model
$$
\delta t^2=s^{-2}+r_s^4s^2,\qquad
\sigma_E^*=\frac1{N_cr_s}=4\pi T_{\rm loc},\quad
\delta t_{\min}=\sqrt{2}\,r_s .
\tag{3.1}
$$
Only the minimization is exact here. The transmission of the mass uncertainty, evaporation rate, and correlations in the errors are model dependent. This estimate is separate from the trace entropy correction in (2.2).

As another example of detector dependence, the finite-register data in [algebra_weyl_results.json](algebra_weyl_results.json) include an illustrative storage scale. For a relativistic gas of fixed species count and size $R_{\rm dev}$ one has $S\sim(E R_{\rm dev})^{3/4}$. Using $G_4 E\ll R_{\rm dev}$ and $S\sim c_q S_{\rm BH}$ gives $R_{\rm dev}\gg\ell_P(c_q S_{\rm BH})^{2/3}$ up to constants, with $c_q$ an assumed overhead. Such a scale concerns the storage device only.

### 3.3 Flat-space spin-2 noise

Use linearized transverse-traceless (TT) modes in Minkowski vacuum. Smear $C_{0r0r}=-\partial_t^2h_{rr}^{\rm TT}/2$ at $r_c$ against an orthonormal spherical harmonic $Y_{\ell m}^*$ and a unit-integral Gaussian in time of standard deviation $T$. Call the result $C_{\ell m}$. Use the mode amplitude $\sqrt{32\pi G_4}/[(2\pi)^{3/2}\sqrt{2\omega}]$ and unit-norm real polarizations $e^\lambda_{ij}$.

For a wave along the polar axis, $e_{rr}^{+,\times}$ are $\sin^2\theta$ times $\cos 2\varphi,\sin 2\varphi$ divided by $\sqrt 2$. Only $m=\pm 2$ contribute. Put $z=\omega r_c$ and $F_\ell=(\ell+2)!/(\ell-2)!$. For $\ell\ge2$ the polar integral, by the associated Legendre formula and the plane-wave expansion, is
$$
\int_{-1}^1 P_\ell^2(u)(1-u^2)e^{izu}\,du
 =2i^{\ell-2}F_\ell\, j_\ell(z)/z^2 .
$$
Summing the two polarizations and the two nonzero $m$ values, then dividing by $2\ell+1$ for the rotational average, gives
$$
\int\frac{d\Omega_k}{4\pi}\sum_\lambda
\left|\int d\Omega\,Y_{\ell m}^*e^\lambda_{rr}\,
 e^{iz\hat k\cdot\hat r}\right|^2
=2\pi F_\ell\left[\frac{j_\ell(z)}{z^2}\right]^2 .
\tag{3.2}
$$
The variance and its leading large-$T$ approximation are therefore
$$
\left\langle|C_{\ell m}|^2\right\rangle
=4G_4 F_\ell\int_0^\infty d\omega\,\omega^5 e^{-\omega^2 T^2}
\left[\frac{j_\ell(\omega r_c)}{(\omega r_c)^2}\right]^2 ,
\tag{3.3}
$$
$$
\left\langle|C_{\ell m}|^2\right\rangle
\sim\frac{2 F_\ell\,\ell!}{[(2\ell+1)!!]^2}
\frac{G_4 r_c^{2\ell-4}}{T^{2\ell+2}}\qquad(T\gg r_c).
\tag{3.4}
$$
For $\ell=2$ the coefficient is $32/75$. At $r_c/T=0.1$ the dimensionless variance $T^6\langle|C_{2m}|^2\rangle/G_4$ is $0.42483594$, $0.42484273$, $0.42484273$ for integration cutoffs $\omega T=4,6,8$. [algebra_and_weyl_check.py](algebra_and_weyl_check.py) also tests (3.2) by angular quadrature for $\ell=2,3,4$.

For a hypothetical persistent Newtonian quadrupole with potential $-G_4 Q_{ij}\hat r^i\hat r^j/(2r^3)$, let $\delta Q_{2m}$ be the harmonic coefficient of $\delta Q_{ij}\hat r^i\hat r^j$. The change of tidal field is $-6G_4\delta Q_{2m}/r_c^5$. Equating its magnitude at $|\delta Q_{2m}|=r_s/(4\pi)$ to the rms noise in (3.4) gives
$$
T_2\simeq\left(\frac{16\pi}{15\sqrt6}\right)^{1/3}
r_c\left(\frac{r_c}{r_s}\right)^{2/3}
\left(\frac{S_{\rm BH}}{\pi}\right)^{1/6}.
\tag{3.5}
$$
No assumption that a Hawking quantum produces this persistent signal is needed for the variance. Extrapolating the estimate to a black-hole detector would require its state, curved-space modes, detector noise and a signal model. It places no bound on the entropy of $R$.

## 4. Conditional radius tests for island candidates

This section changes the question. Take the collection region to begin at $\Gamma$, as in the semiclassical island calculation, and **assume** a particular generalized-entropy functional. Where can it have radial extrema? The field entropies used here are inputs. Equation (2.3) gives no prescription for them. In particular $\Phi_c-\Phi_h$ below compares two radii in one geometry, whereas $\Delta S_B$ in §2.2 compares two states.

In the eternal examples, take a symmetric two-sided candidate at late times. Assume negligible correlations between the two remaining gaps and use an equal-time interval between the island end and the collector on each side. This uses the matter in the gaps, including matter inward of $\Gamma$. Hold the endpoints on $\Gamma$ fixed and absorb ultraviolet terms in a common subtraction convention. A term depending only on $\Gamma$ cannot affect radial stationarity. Require separations above the matter regulator and neglect the detector's perturbation of the interval entropy. In the static interval model the same-side distance is even in the endpoint time difference, so the equal-time configuration is stationary in that difference. The checks below distinguish radial minima, maxima and degenerate points. They do not select replica saddles.

### 4.1 JT and a near-horizon 2D interval

For JT in units $\ell_2=1$, take
$$
ds^2=-\sinh^2\rho\,dt^2+d\rho^2,\qquad
\Phi(\rho)=S_0+\phi_h\cosh\rho,\qquad \beta_t=2\pi .
$$
Use the Hartle–Hawking CFT interval without image terms from an AdS boundary. This is a choice of matter model. In the regular coordinates $U=-e^{-t}\tanh(\rho/2)$, $V=e^t\tanh(\rho/2)$, $ds^2=-4dU\,dV/(1+UV)^2$. The Weyl-dressed equal-time interval length entering the logarithm is $2\sinh((\rho_c-\rho_a)/2)$. Thus, up to constants,
$$
S_{\rm isl}=2\left[S_0+\phi_h\cosh\rho_a+\frac c3
 \log\frac{2\sinh((\rho_c-\rho_a)/2)}{\epsilon_{\rm UV}}\right],
\qquad 0<\rho_a<\rho_c .
$$
Its stationarity equation is
$$
g(\rho_a)=\sinh\rho_a\,\tanh((\rho_c-\rho_a)/2)=k,\qquad
k=\frac{c}{6\phi_h}.
\tag{4.1}
$$
$g$ is zero at both endpoints and positive inside. Its unique maximum solves $\sinh(\rho_c-\rho_a^*)=\tanh\rho_a^*$, since the left side decreases and the right side increases. At this point $g=\sqrt{2u^2-1}-u$ for $u=\cosh\rho_a^*$. Hence at the merger
$$
 u=k+\sqrt{1+2k^2},\qquad
 \rho_c^*=\operatorname{arcosh}u+\operatorname{arsinh}(\tanh\rho_a^*).
$$
For fixed $\rho_a$ the function increases with $\rho_c$. Above $\rho_c^*$ the smaller root is a radial minimum and the larger a maximum, because $\partial_{\rho_a}S_{\rm isl}$ has the sign of $g-k$. At equality there is a double root without a strict minimum. Below it there is no interior root of (4.1).

| $k$ | $\rho_c^*$ | $\rho_a^*$ | $(\Phi_c^*-\Phi_h)/\phi_h$ |
|---:|---:|---:|---:|
| 0.0001 | 0.028284035515 | 0.014142724847 | 0.0004000200 |
| 0.001 | 0.089435256045 | 0.044739983100 | 0.0040019990 |
| 0.01 | 0.282604030029 | 0.142007316668 | 0.0401989951 |
| 0.05 | 0.629659375303 | 0.322626365713 | 0.2048721867 |

**Leading near-horizon comparison.** Suppose a nonextremal 2D model has proper coordinate $\rho$, $\Phi=\Phi_h+\Phi_1\rho^2+O(\rho^4)$ with $\Phi_1>0$, and the per-side short-interval term $(c/3)\log[(\rho_c-\rho_a)/\epsilon_{\rm UV}]$. Require the corrections to the dilaton and the interval **derivatives** to be small on the merger scale. The resulting equation is
$$
2\Phi_1\rho_a(\rho_c-\rho_a)=c/3.
$$
The maximum of its left side is $\Phi_1\rho_c^2/2$ at $\rho_a=\rho_c/2$. Hence this leading equation has an interior root precisely when
$$
\Phi_1\rho_c^2\ \ge\ 2c/3,\qquad
\Phi_c^*-\Phi_h\simeq 2c/3 .
\tag{4.2}
$$
For JT, $\rho_c^*\sim\sqrt{8k}$, so the expansion needs small $c/\phi_h$. A large topological $S_0$ alone does not ensure that. In the Schwarzschild dilaton model $\Phi_1=\pi/(2G_4)$ gives $d_c^*\simeq0.651470\sqrt c\,\ell_P$. The corresponding Schwarzschild coordinate gap $b-r_s\simeq cG_4/(3\pi r_s)$ also appears in [Matsuo](https://arxiv.org/abs/2011.08814), Eq. (B.17). A Planck-scale result at $c=O(1)$ is a formal extrapolation, and the short-distance four-dimensional matter law is different.

### 4.2 Eternal Schwarzschild with two matter approximations

**Conformal interval.** Write $x_a=a/r_s$, $x_b=b/r_s=r_c/r_s$, $1<x_a<x_b$, and $\gamma=c/(6S_{\rm BH})$. Retaining the radial dependence of the late-time same-side interval in [Hashimoto, Iizuka and Matsuo](https://arxiv.org/abs/2004.05863) (HIM, v2, §3.2) gives the model
$$
\begin{aligned}
\frac{S_{\rm isl}}{2S_{\rm BH}}&=x_a^2+\gamma\log D^2,\\
D^2&=\frac4{\sqrt{x_a x_b}}\left[
 \sqrt{x_b-1}\,e^{(x_b-x_a)/4}
 -\sqrt{x_a-1}\,e^{(x_a-x_b)/4}\right]^2 .
\end{aligned}
\tag{4.3}
$$
Here $D$ is the conformal interval in units of $r_s$. Equivalently $D^2=16\sqrt{f(a)f(b)}\sinh^2[(r_*(b)-r_*(a))/(4r_s)]$. This continues a 2D matter expression into the near-horizon region as a diagnostic. It neglects higher partial waves and scattering.

To check the merger without relying on a scan, put $d=x_a-1$, $b'=x_b-1$, $v=b'e^{b'}$, $T=2/\gamma-(2+d)/[2(1+d)^2]$. Differentiating (4.3) gives
$$
 p=\sqrt{de^d/v}=\frac{dT}{1+dT},
 \qquad v=\frac{e^d(1+dT)^2}{dT^2}.
$$
For the reported $0<\gamma\le1/2$, $T>0$. The right side for $v$ tends to infinity at both ends of $0<d<\infty$. Its logarithmic derivative has the sign of a polynomial with descending coefficients
$$
\big(16,\ 64,\ 96-16\gamma-\gamma^2,\ 64-40\gamma-4\gamma^2,\
 16-32\gamma-6\gamma^2,\ 4\gamma^2-8\gamma\big).
$$
Multiplying that derivative by $4\gamma^2(1+d)^3dT(1+dT)>0$ gives the polynomial. There is one sign change and one positive root, so the minimum is unique. Each solution has $d<b'$ since $p<1$. Thus $v$ above the minimum gives two roots, equality gives a merger and lower $v$ gives none. The slope of (4.3) is negative near both endpoints, making the smaller root the radial minimum above threshold.

| $\gamma$ | Critical $x_b$ | $d_c^*/r_s$ | Proper gap from $a^*$ to $b^*$ in $r_s$ units | $(x_b^*-1)/(2\gamma)$ |
|---:|---:|---:|---:|---:|
| $10^{-6}$ | 1.0000019999980000 | 0.002828427 | 0.001414213 | 0.999999000 |
| $10^{-4}$ | 1.0001999800044988 | 0.028283800 | 0.014141900 | 0.999900022 |
| $10^{-3}$ | 1.0019980044876624 | 0.089427848 | 0.044713921 | 0.999002244 |
| $10^{-2}$ | 1.0198043798816271 | 0.282382340 | 0.141190249 | 0.990218994 |

The limit $x_b^*-1\sim2\gamma$ agrees with (4.2). [finite_radius_qes.py](finite_radius_qes.py) checks both derivatives of (4.3) at the merger and the radial curvatures of the split roots. The JT cutoff for $k=0.05$ and this cutoff for $\gamma=0.01$ agree at 30, 50 and 80 decimal digits of working precision to the 20 significant digits recorded in [qes_results.json](qes_results.json). [verify_revision.py](verify_revision.py) independently solves the simultaneous first- and second-derivative equations at these two parameters, using the tortoise form for Schwarzschild. Larger parameter values in the data test the equations outside the small-$c/S_{\rm BH}$ regime.

For example, at $\gamma=10^{-4}$, compare the smaller root to the expansion $x_a-1\simeq \gamma^2 e^{-b'}/(4b')$ and the normalized entropy to $1+(\gamma/2)[\log(16b'^2/x_b)+b']$ (HIM Eqs. (3.15), (3.18)). The relative error is for the **offset**, divided by the computed offset.

| $x_b$ | $x_a-1$ | Relative offset error | Absolute normalized entropy error |
|---:|---:|---:|---:|
| 1.001 | $2.78359\times10^{-6}$ | 0.102778 | $5.27\times10^{-6}$ |
| 1.1 | $2.26437\times10^{-8}$ | 0.001005 | $4.53\times10^{-8}$ |
| 5 | $1.14484\times10^{-11}$ | 0.00010046 | $2.29\times10^{-11}$ |
| 50 | $2.67521\times10^{-32}$ | 0.00010000 | $5.35\times10^{-32}$ |

For reproducibility, the supplementary `model_crossing_over_rs` compares (4.3) to the specific no-island expression $(\gamma/2)\log[16(b'/x_b)\cosh^2(t/(2r_s))]$ in the same units and subtraction convention. This formal crossing depends on the assumed entropy functions. Numerical accuracy in these comparisons gives no estimate of the error from omitted modes.

**Short-distance four-dimensional matter.** For proper separation $L\ll r_s$ and above the ultraviolet scale, assume instead $S_{\rm isl}\simeq2\pi a^2/G_4-2\kappa c\,4\pi b^2/L^2$ as in HIM §3.1, with positive mutual-information coefficient $\kappa$. Define $x=\sqrt{(a-r_s)/r_s}$ and $D_c=\sqrt{(b-r_s)/r_s}$. With $x,D_c\ll1$ and $L\simeq2r_s(D_c-x)$, stationarity gives
$$
x(D_c-x)^3=\frac{\pi\kappa c}{2S_{\rm BH}} .
$$
This is HIM v2 Eq. (3.4), the equation called (27) in the original submission. [Matsuo](https://arxiv.org/abs/2011.08814), §4, already discusses the loss of a radial minimum and the scale $\sqrt{r_s\ell_P}$. For clarity the coefficient here follows directly from the polynomial, also his Eq. (4.2). Its derivative is $(D_c-x)^2(D_c-4x)$ and its maximum is $27D_c^4/256$. Thus at the merger
$$
\frac{b^*-r_s}{r_s}=\sqrt{\frac{128\pi\kappa c}{27 S_{\rm BH}}},\qquad
d_c^*\simeq2\left(\frac{128\kappa}{27\pi}\right)^{1/4}
 (cS_{\rm BH})^{1/4}\ell_P .
\tag{4.4}
$$
The proper-distance coefficient is $0.604758$ for the illustrative boson value $\kappa=0.00554$ used by HIM. The equation has two interior roots above the merger within its range of validity, and a degenerate stationary point at equality. In particular (4.2) and (4.4) answer the same type of question with different approximations to the **matter** term. Neither determines the distance at which that functional computes the entropy of an actual detector with gravity.

### 4.3 Evaporating model and its limitations

**A late-time branch.** This is a near-horizon, adiabatic CFT interval model of the Unruh state, following [Matsuo](https://arxiv.org/abs/2011.08814), Appendix B. It uses no equilibrium modular-flow identification. Use a frozen $r_s$ as length and time unit, put $S_0=\pi r_s^2/G_4$ at the reference epoch, $\eta=c/S_0$, and keep the leading drift $r_s'(v)=-\eta/96$ from $dM/dv=-c/(192\pi r_s^2)$. Define $s=(v_c-v_I)/r_s$ and $m=(r_{\rm EH}(v_I)-r_I)/r_s$. For the following intermediate formulas express $U,v,r$ in $r_s$ units.

Near the event horizon in the ingoing Vaidya ansatz, $r_{\rm EH}\simeq r_s(v)+2r_s r_s'$ and $r-r_{\rm EH}\simeq-U e^{v/2}$, so $m=U_I e^{v_I/2}$. Put $Y=-U_c e^{v_c/2}>0$. Up to constants, the part of $S_{\rm gen}/S_0$ retained in stationarity is
$$
2[-\eta v_I/96-U_I e^{v_I/2}]
 +\frac{\eta}{6}\left[\log(U_I-U_c)+\log(v_c-v_I)+v_I/4\right].
$$
The last term in brackets comes from the conformal factor of $ds^2\simeq-2e^{v/2}dU\,dv$. Differentiating with respect to $U_I$ and $v_I$ independently gives $m+Ye^{-s/2}=\eta/12$ and
$$
m=\frac{\eta}{48}-\frac{\eta}{6s},\qquad
Ye^{-s/2}=\frac{\eta}{16}+\frac{\eta}{6s}.
\tag{4.5}
$$
Here $Y(s)$ decreases up to $s=4/3$ and increases thereafter, since its derivative has the sign of $(3s-4)(s+4)$. On the **larger-delay branch**, the candidate crosses the event horizon at $s=8$ (Matsuo, Eqs. (B.12)–(B.13)). It is strictly inside in this model when
$$
s>8\quad\Longleftrightarrow\quad Y>\frac{e^4}{12}\,\eta .
\tag{4.6}
$$
This is a sign change of $m$, distinct from the merger at $s=4/3$.

For comparison with the static radial coordinate, the sample calculation uses $Y=(x_b-1)e^{x_b-1}$, which follows in static Schwarzschild from $r_*/r_s=x_b-1+\log(x_b-1)$. With this matching and $\eta=10^{-4}$, the model gives the following values.

| $x_b$ | $s$ | $m$ |
|---:|---:|---:|
| 1.000450 | 7.977456 | $-5.89\times10^{-9}$ |
| 1.000455 | 8.001043 | $2.72\times10^{-10}$ |
| 1.001 | 9.665030 | $3.59\times10^{-7}$ |
| 1.01 | 14.436510 | $9.29\times10^{-7}$ |
| 1.5 | 23.363401 | $1.37\times10^{-6}$ |

**Accuracy of the radial translation.** Substitution into the static proper distance would give $2\sqrt{e^4/(12\pi)}\sqrt c\,\ell_P\simeq2.407\sqrt c\,\ell_P$. This coefficient is only a formal conversion. At crossing $x_b-1=O(\eta)$ while $(r_s-r_{\rm EH})/r_s\simeq\eta/48$ is also $O(\eta)$. Horizon drift in the matching, the choice of slice and omitted matter modes can matter at this order. The first two rows bracket a zero in (4.5), without resolving its physical location to the precision shown. A slowly varying mass over the delay and a radial matching calculation valid at the proposed cutoff are needed for a spacetime interpretation.

**Scattering and fluctuations.** The model omits the partial-wave potentials $r_s^2 V=(1-1/x)[\ell(\ell+1)/x^2+(1-j^2)/x^3]$, with $x=r/r_s$ and spin $j=0,1,2$ (axial for gravity). Examples of peaks are $x=4/3$ for $(j,\ell)=(0,0)$, $3/2$ for $(1,1)$ and $(9+\sqrt{17})/8\simeq1.640388$ for $(2,2)$. They indicate where a free propagation model may fail. They are not cutoffs for reliable entropy reconstruction.

For the separate linear noise estimate, let the mean mass obey $\dot M=-K/M^2$ with constant $K>0$ and assume independent Poisson emission with noise strength $\beta_{\rm spec} T_H |\dot M|$. With $\mu=M/M_0=(1-t/t_{\rm evap})^{1/3}$, initial entropy $S_{\rm init}=4\pi G_4M_0^2$ and zero initial variance, the equation $\dot V=4K V/M^3+\beta_{\rm spec} T_H|\dot M|$ gives
$$
\frac{V}{M_0^2}=\frac{\beta_{\rm spec}}{8 S_{\rm init}}\left(\mu^{-4}-1\right).
\tag{4.7}
$$
For a Planck number spectrum in $n$ spatial dimensions, the ratio of the second to first energy moments in units of $T_H$ is $(n+1)\zeta(n+2)/\zeta(n+1)$. This gives $1.461526$ in 1D and $3.832229$ in 3D. For example at $t/t_{\rm evap}=0.43$ the 1D estimate is $\sigma_M/M_0=0.451519/\sqrt{S_{\rm init}}$ and $\sigma_{r_s}=2G_4\sigma_M=0.254742\,\ell_P$. This illustrates a source of uncertainty without constituting a full error estimate for (4.5).

## 5. What the radius tests measure

| Question | Result in its model | Limitation |
|---|---|---|
| Can the prescribed classical shell be timelike? | $m_s<r_c\sqrt{f_{\rm in}}/G_4$ on the ordinary static branch | A clock also needs support and small backreaction. |
| Does moving $\Gamma$ restore thermal modular flow for the cut? | In the 2D example the defect at fixed $y/\beta_H$ is independent of $r_c$ | A bound on selected profiles is weaker than a bound on a whole algebra. |
| Is there a near-horizon radial stationary point in the 2D interval model? | Leading merger at $\Phi_c-\Phi_h=2c/3$, giving $d_c\simeq0.6515\sqrt{c}\,\ell_P$ for the Schwarzschild dilaton | This uses only the conformal matter approximation. |
| Where is the merger in the short-distance 4D model? | $d_c\simeq0.6048(c S_{\rm BH})^{1/4}\ell_P$ at $\kappa=0.00554$ | This is an eternal background and assumes short-distance mutual information. |
| Where is the evaporating model's candidate relative to its event horizon? | The large-delay branch has $r_I<r_{\rm EH}$ for $\Delta v/r_s>8$ in (4.5). | This is a sign test in a near-horizon approximation. |

The rows answer different questions. Taking the largest of these radii would not test whether a collection algebra has a Page curve. In particular the fixed-$x_c>1$ perturbative wedge construction does not control a limit in which $x_c\to1$ at a saddle merger.

## 6. What remains open

The main limitation is the gap between the full equilibrium wedge and the finite-distance **collected radiation** of an evaporating hole. The latter has a different state and a different region. A slowly changing metric alone supplies no estimate of their modular or entropy differences. One would need a prescribed gauge-invariant collection algebra or protocol, its modular or replica calculation including the annulus, and control of clock, metric and radiation correlations through evaporation. No such extension to an Unruh-state detector follows from Theorem 1.

Likewise the extremization tests presuppose matter entropies and an island rule. Establishing that rule for the measured algebra requires a comparison of competing saddles with dynamical massless gravity on both sides, including nonspherical modes and scattering. Neither a Hilbert-space log-dimension $A/(4G_4)$ nor a distance sufficient for the finite-cutoff central dogma has been derived here.

## Appendix A. What the matrix experiment checks

[algebra_and_weyl_check.py](algebra_and_weyl_check.py) tests (2.2) using a six-level field matrix with $k_i=1.3E_i$, $E=(0,0.3,0.7,1.2,1.9,2.8)$ and thermal probabilities $p_i=e^{-k_i}/Z$. This is a finite-dimensional field model with an inner modular action. It checks normalization, signs and clock errors. It cannot test the type of the continuum factor, the modular flow at a spatial cut or the gravitational constraint.

To evaluate the entropy directly, use a purification on indices $i,j$ with $h_{ij}=k_i-k_j$. After applying $U$ from §2.2 set $z=q+k_j$. Then $X+h$ acts by $k_i-z$, and the conjugated wave function has clock argument $z-k_i$. At fixed $z$ the trace measure is $e^{-z}dz/Z$ times matrix trace, by substituting $q=z-k_j$ in the reference trace. For field density $s$ the resulting matrix density is
$$
\rho(z)=Ze^z F(z)sF(z)^\dagger,\qquad F_{ii}(z)=f(z-k_i)
$$
with $F$ diagonal. Indeed summing the transformed product vector's outer product over the left index gives $F s F^\dagger$. The integral of $\operatorname{tr}[F s F^\dagger]$ is one.

For $s$ proportional to $\exp(-\operatorname{diag} k+0.4V)$ with real symmetric $V$ generated in the script (seed 42), a mean-zero Gaussian clock gives the following differences in nats. The code diagonalizes each matrix in the integral for $S_{\rm tr}$. The bounds use the modular average $\bar s_{ij}=s_{ij}\exp[-(k_i-k_j)^2/(8\sigma^2)]$ and the relative modular second moment in §2.2.

| $\sigma$ | $S_{\rm tr}$ | $\epsilon_{\psi,f}$ | $S(\bar s)-S(s)$ | Gaussian moment bound |
|---:|---:|---:|---:|---:|
| 1 | 1.340636 | 0.0374696 | 0.0506801 | 0.159617 |
| 3 | 2.407895 | 0.00611628 | 0.0105644 | 0.0177352 |
| 10 | 3.606329 | 0.000577089 | 0.00106017 | 0.00159617 |
| 30 | 4.704428 | 0.0000643804 | 0.000119002 | 0.000177352 |

Using 161 and 321 grid points from $k_{\min}-10\sigma$ to $k_{\max}+10\sigma$, then 481 points with $12\sigma$ margins, changes these entropies by less than $10^{-11}$ nat. These differences measure numerical stability in this example. The old comparison of a single expectation value did not measure entropy error.

For a second calculation, normalize each matrix at fixed $z$. Write $P(z)=\sum_i s_{ii}g(z-k_i)$ and $s_z=\sqrt{s}\,F^\dagger F\sqrt{s}/P(z)$. The latter has the same eigenvalues as $F s F^\dagger/P(z)$. Splitting the trace entropy into the entropy of $P$ and conditional matrix entropies, then subtracting the leading terms of (2.2), gives
$$
\epsilon=H[P]-H[g]+\int P(z)S(s_z)\,dz-S(s).
$$
Integrate each Gaussian component of $P$ on the entire line by Gauss–Hermite quadrature. At $\sigma=1$ the difference from the direct calculation decreases from $4.40\times10^{-10}$ nat with 32 nodes to $1.01\times10^{-13}$ with 64. With 96 nodes all four rows agree within $10^{-11}$ nat.

For diagonal $s_i\propto e^{-0.8E_i}$ the correction vanishes and the positive clock with $g(q)\propto q^3e^{-q/1.5}$ on $q>0$ gives $S_{\rm tr}=-3.62149691778$ from the Gamma distribution. On a common grid the discrete entropy identity has a residual below $10^{-13}$ irrespective of tail error. An independent adaptive integral at fixed $q_{\max}$ separates the trapezoid error from the cutoff error in [algebra_weyl_results.json](algebra_weyl_results.json).

| Points | $q_{\max}$ | Quadrature error | Cutoff error | Total absolute error (nats) |
|---:|---:|---:|---:|---:|
| 64 | 30 | $1.55\times10^{-4}$ | $4.15\times10^{-5}$ | $1.96\times10^{-4}$ |
| 512 | 30 | $6.31\times10^{-8}$ | $4.15\times10^{-5}$ | $4.16\times10^{-5}$ |
| 1024 | 60 | $5.94\times10^{-8}$ | $1.22\times10^{-12}$ | $5.94\times10^{-8}$ |
| 8192 | 90 | $9.37\times10^{-11}$ | $<10^{-13}$ | $9.37\times10^{-11}$ |
