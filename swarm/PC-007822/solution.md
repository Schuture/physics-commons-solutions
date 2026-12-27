# When higher harmonics fail to determine the Chern number (PC-007822)

## Summary

**Exact result (Theorem 1).** Consider clean, independent-electron magnetic Bloch insulators allowing decoupled filled Landau levels. With a prescribed spatially uniform field, every filled Landau level adds one signed unit of Chern number but only a **linear** current. For ideal spectra measured outside the drive's frequency support, different integers therefore give identical complex harmonic data. This includes all $n\ge 2$ for monochromatic forced response away from cyclotron resonance, even when intensity and ellipticity are varied continuously. The ambiguity includes $C=1$ and $C=2$ and persists with a common, possibly nonlinear, emitting layer.

**Finite pulses (Corollary 1 and Theorem 2).** A linear current can contribute to a windowed $n\omega$ bin. Write $L_{12}$ for the largest difference of the two Landau-level signals over **all** pulses and recorded bins, with the actual window and normalization. For a fixed finite collection and absolute complex-current tolerance $\epsilon>0$, our sufficient condition is
$$L_{12}<\epsilon.$$
Under this condition a decoder guaranteed correct within $\epsilon$ cannot distinguish the two Chern numbers throughout either of two classes. One allows arbitrarily weak periodic potentials on the Landau sectors. The other contains a Harper–Hofstadter sequence with a positive gap, increasing band count and bandwidth, and decreasing lattice spacing. The errors **relative to each filling's own linear response** are $O(|\lambda|)$ and $O(1/q)$ respectively. The raw difference tends to the difference of the linear responses. Section 4.1 gives both a finite-pulse counterexample to an unconditional inference and a two-parameter family with $L_{12}=0$.

**Scope.** These are obstructions for specified classes and measurements. The excluded weak-field Hall and time-domain pump–probe readouts are not inputs. For bounded band count and bandwidth at fixed lattice spacing and positive minimum gap, Section 5 gives numerical examples and a restriction to longitudinal detection. Recovery from full polarization-resolved data over a continuous drive range in that class remains open.

## 1. Current, harmonic data and resolution

We take electron charge $-e$ with $e>0$, $\mathbf E=-\dot{\mathbf A}$ and Peierls coupling $H(\mathbf K+e\mathbf A/\hbar)$ at conserved crystal momentum $\mathbf K$. The measured quantity is the spatially averaged sheet current. We prescribe the field, neglect back action and add currents of decoupled sectors coherently. For a cell of area $A_{\rm cell}$,
$$
 \mathbf J(t)=-\frac e{A_{\rm cell}}\left\langle
 {\rm tr}\big[\rho(\mathbf K,t)\mathbf v(\mathbf K+e\mathbf A(t)/\hbar)\big]
 \right\rangle_{\mathbf K},\qquad
 \mathbf v=\hbar^{-1}\nabla_{\mathbf k}H ,
$$
where the average is uniform over the Brillouin zone (BZ). Initially all occupied bands are filled. With a local occupied frame $U$, $P=UU^\dagger$,
$$
 \mathcal A_j=i\,{\rm tr}(U^\dagger\partial_j U),\quad
 \Omega=\partial_x\mathcal A_y-\partial_y\mathcal A_x
 =i\,{\rm tr}\big(P[\partial_xP,\partial_yP]\big),\qquad
 C=\frac{1}{2\pi}\int_{\rm BZ}\Omega\,d^2k.
$$
In this convention $\sigma_{yx}(0)=Ce^2/h$. Numerical Chern estimates use the Fukui–Hatsugai–Suzuki (FHS) sum of minus the argument of the oriented product of determinant links, including the orbital gluing in Section 3.

### Finite-pulse measurement and the noise assumption

For pulse $p$ starting in equilibrium, record both Cartesian components of the complex amplitude
$$
 F_{pn}[\mathbf J]=
 \frac{\int_0^{T_p}w_p(t)\mathbf J(t)e^{-in\omega_p t}\,dt}
 {\int_0^{T_p}w_p(t)\,dt},\qquad n\ge 2.
$$
The same definitions apply to sums over sample times. We use nonnegative windows with positive integral or sum, so $\|F_{pn}[\mathbf J]\|_2\le\sup_t\|\mathbf J(t)\|_2$. The exponent agrees with the code's FFT. We denote the whole array by $D(H)$ and its norm by $\|D\|_\infty=\max_{p,n}\|D_{pn}\|_{\mathbb C^2}$. We fix a finite set of pulses and recorded orders. For example, one can vary intensity and ellipticity independently across the pulses. For a fixed finite set of pulses, the same inequalities cover all orders in the continuous integral by replacing the maximum over orders with a supremum, since the projection bound is independent of $n$. A uniformly $\epsilon$-tolerant decoder must return $C(H)$ for **every** input $D(H)+\xi$ with $\|\xi\|_\infty\le\epsilon$ and every allowed $H$. It receives only the harmonic data and drive settings.

Let $D^{\rm L}_{\nu}$ be the same measurements on the linear Landau current (1), including the turn-on, free motion, envelope, window and any sampling. For two distinct fillings define
$$
 L_{12}=\|D^{\rm L}_{\nu_2}-D^{\rm L}_{\nu_1}\|_\infty .
$$
For instance, a signal below $\epsilon/2$ for each filling in every recorded channel suffices for $L_{12}<\epsilon$. For models with the same base contribution $D_0$ and data $D_i=D_0+D^{\rm L}_{\nu_i}+R_i$,
$$
 \left|\|D_2-D_1\|_\infty-L_{12}\right|
 \le\|R_1\|_\infty+\|R_2\|_\infty. \tag{A}
$$
If $L_{12}<\epsilon$ and the right side is less than $\epsilon-L_{12}$, the noiseless array $D_1$ is also a permissible observation of model 2. A decoder would have to assign it two different integers. This sufficient criterion leaves a strict margin and does not require optimizing the overlap of the two error balls.

The argument covers any subsequent computation of yields, polarizations or phases **from these noisy amplitudes**. It gives no bound on separately measured phase errors or on relative errors at vanishing signal. It makes no use of a linear-response subtraction or prior knowledge of the actual filling by the decoder. The finite-pulse condition is a hypothesis on the pair used to exhibit ambiguity.

## 2. Theorem 1 and Corollary 1

### Class and exact measurement

Fix $m^*>0$, $B_0>0$, $\omega_{c0}=eB_0/m^*$, $\ell_B=\sqrt{\hbar/(eB_0)}$ and $\Delta=\hbar\omega_{c0}\ge g_0>0$. Our class $\mathcal C_{\rm MB}(g_0)$ allows clean magnetic Bloch bands, including infinitely many unoccupied bands. For $\nu\ne0$ take $s=\operatorname{sgn}(\nu)$, $B=sB_0$, $\omega_c=s\omega_{c0}$ and
$$
 H_{\rm LL}^{(\nu)}=\frac{p_x^2+(p_y+eBx)^2}{2m^*}-|\nu|\Delta .
$$
At $\mu=0$ it has $|\nu|$ occupied levels. For $\nu=0$ use a trivial flat block $\operatorname{diag}(-\Delta/2,\Delta/2)$ with zero velocity. We may add a **common** gapped periodic $H_0$ by direct sum, $H_\nu=H_0\oplus H_{\rm LL}^{(\nu)}$. We require compatible magnetic cells (or a common supercell) and an empty spectral interval $(-g_0/2,g_0/2)$ in each sector. This ensures a gap of at least $g_0$ in the sum. The blocks alone already supply the counterexamples.

**Theorem 1.** For ideal, unwindowed response, the arrays of generated frequencies outside the drive support are identical for all $H_\nu$ with the same base, whereas $C(H_\nu)=C_0+\nu$. Here we use either localized drives with smooth Fourier transform and retarded response, or prescribed monochromatic or multitone forced response with no free cyclotron motion and no tone at $\pm\omega_{c0}$. Only frequencies outside **both** signs of the input support are used. For tones, one can select this solution by adiabatic switch-on. We assume the base observables exist and its preparation is identical in each experiment.

### Proof of Theorem 1

**Magnetic bands.** Choose $a_1a_2=2\pi\ell_B^2$, $G_y=2\pi/a_2$. Magnetic translations
$$
 (T_1 f)(x,y)=e^{isG_y y}f(x+a_1,y),\qquad
 (T_2 f)(x,y)=f(x,y+a_2)
$$
commute with one another and with $H_{\rm LL}^{(\nu)}$ since $eBa_1=\hbar sG_y$. For $0\le k_x<2\pi/a_1$, $0\le k_y<G_y$, a normalized eigenfunction in the magnetic cell is
$$
 \psi_{m,\mathbf k}(x,y)=\frac1{\sqrt{a_2}}\sum_{j\in\mathbb Z}
 e^{ik_xj a_1} e^{i(k_y-jsG_y)y}
 \phi_m\!\left(x+\frac{\hbar k_y}{eB}-j a_1\right),
$$
where $\phi_m$ is the real normalized oscillator wavefunction of frequency $\omega_{c0}$. Reindexing $j\mapsto j-1$ after $T_1$ gives the Bloch eigenvalue $e^{ik_xa_1}$ for **either** sign of $B$. The $T_2$ eigenvalue is $e^{ik_ya_2}$. The allowed $y$ Fourier components are linked by $T_1$, leaving one oscillator per fiber with energies $(m+1/2-|\nu|)\Delta$, $m\ge0$.

For $u=e^{-i\mathbf k\cdot\mathbf r}\psi$, $y$ integration removes the cross terms and the translated $x$ intervals tile the line. Thus
$$
 \mathcal A_x=\int_{\mathbb R}\left(v-\frac{\hbar k_y}{eB}\right)|\phi_m(v)|^2dv
 =-\frac{\hbar k_y}{eB},\qquad
 \mathcal A_y=\frac{i\hbar}{eB}\int_{\mathbb R}\phi_m\phi_m'\,dv=0 .
$$
Each band has curvature $\hbar/(eB)=s\ell_B^2$ on a BZ of area $2\pi/\ell_B^2$, hence Chern number $s$. The filled block has $C=\nu$ and density $n_\nu=|\nu|/(2\pi\ell_B^2)$. Chern numbers add under direct sum, by the trace formula.

**Current.** With $\boldsymbol\pi=\mathbf p+e(0,Bx)+e\mathbf A(t)$, $[\pi_x,\pi_y]=-i\hbar eB$. The Heisenberg equation for $\mathbf v=\boldsymbol\pi/m^*$ and $\mathbf J_{\rm LL,\nu}=-e n_\nu\langle\mathbf v\rangle$ gives Kohn's center-of-mass equation
$$
 \dot{\mathbf J}_{\rm LL,\nu}=\frac{n_\nu e^2}{m^*}\mathbf E(t)
                  +\Omega_c\mathbf J_{\rm LL,\nu},\qquad
 \Omega_c=\begin{pmatrix}0&-\omega_c\\\omega_c&0\end{pmatrix}. \tag{1}
$$
For the trivial block $\mathbf J_{\rm LL,0}=0$ and we use $n_0=0$ as the coefficient in (1). In (1) no small-field approximation has been made. For a pulse starting at $t_0$ with zero initial current,
$$
 \mathbf J_{\rm LL,\nu}(t)=\frac{n_\nu e^2}{m^*}\int_{t_0}^t
 e^{\Omega_c(t-u)}\mathbf E(u)\,du.
$$
For retarded response on the whole line take $t_0\to-\infty$. For the conductivity we use the phasor convention with time dependence $e^{-i\Omega t}$. Writing $z=\Omega+i0^+$, we obtain by Fourier transformation
$$
 \sigma_{xx}=\sigma_{yy}=\frac{|\nu|e^2}{h}
 \frac{-i\omega_{c0}z}{\omega_{c0}^2-z^2},\qquad
 \sigma_{yx}=-\sigma_{xy}=\frac{\nu e^2}{h}
 \frac{\omega_{c0}^2}{\omega_{c0}^2-z^2} . \tag{2}
$$
For real currents the FFT coefficient in Section 1 uses the conjugate phasor convention. In particular $\sigma_{yx}(0)=\nu e^2/h$ for this block. For smooth drive transforms the distributional product $\sigma\widehat{\mathbf E}$ vanishes on every open set disjoint from the support of $\widehat{\mathbf E}$. For nonresonant tones the forced solution has just those tones, by (1). A resonantly forced undamped orbit need not have a bounded steady amplitude.

**Indistinguishability.** At every measured frequency outside the input support, the total complex current is exactly the base current, independent of $\nu$. For a single tone this holds simultaneously for all $n\ge2$, at arbitrary amplitudes, phases, orientations and ellipticities. For two tones it applies to generated frequencies excluding the incident tones themselves. Yields and all defined polarization and phase observables agree. The same reasoning holds after any common gap-preserving deformation of $H_0$, including changes in dispersion or Berry-curvature distribution. Thus the ambiguity persists even if one requires a deformation-invariant assignment. $\square$

A compact pulse generally has spectral tails, and reading a finite time interval mixes frequencies. In particular the homogeneous cyclotron term fixed by the initial condition can contribute to $F_{pn}$ even if the field's own coefficient there vanishes. Equation (2) does **not** imply that the raw finite-pulse bins are silent.

### Corollary 1. Periodic potentials and finite pulses

Let $\Delta>g_0$ and perturb each nontrivial Landau block by a smooth magnetic-cell-periodic scalar $\lambda V(\mathbf r)$ with $2|\lambda|\|V\|_\infty<\Delta-g_0$. For any fixed pair $\nu_1\ne\nu_2$ and the finite measurements of Section 1 **satisfying $L_{12}<\epsilon$**, no uniformly $\epsilon$-tolerant map recovers $C$ throughout a class allowing these blocks for arbitrarily small nonzero $\lambda$.

**Proof.** The spectral edges shift by at most $|\lambda|\|V\|_\infty$ by the bounded perturbation estimate. The gap remains at least $\Delta-2|\lambda|\|V\|_\infty$ throughout the path from zero, keeping the rank per cell, density and Chern number fixed. For the difference of mean velocities between the perturbed system and the unperturbed linear solution the extra force gives
$$
 \dot{\delta\mathbf v}=\Omega_c\delta\mathbf v-
 (\lambda/m^*)\langle\nabla V\rangle_\lambda.
$$
Stationarity before the pulse bounds $\|\delta\mathbf v(0)\|\le|\lambda|\|\nabla V\|_\infty/(m^*\omega_{c0})$. Since $e^{\Omega_c t}$ is orthogonal, integration gives
$$
 \|\mathbf J_{\nu,\lambda}(t)-\mathbf J_{\rm LL,\nu}(t)\|_2
 \le|\lambda|\,\frac{e n_\nu\|\nabla V\|_\infty}{m^*}
 \big(\omega_{c0}^{-1}+t\big). \tag{3}
$$
For $\nu=0$ keep the trivial block and use zero error. Let $B_i$ be the coefficient of $|\lambda|$ on the right at $T_{\max}=\max_p T_p$ for filling $\nu_i$. Each projection has norm at most one. Consequently
$$
 D_2-D_1=D^{\rm L}_{\nu_2}-D^{\rm L}_{\nu_1}+R_2-R_1,\qquad
 \|R_2-R_1\|_\infty\le|\lambda|(B_1+B_2).
$$
Choosing $|\lambda|(B_1+B_2)<\epsilon-L_{12}$ and respecting the gap bound proves the claim by (A). The estimate (3) holds on any fixed finite time interval. It is an upper bound and does not guarantee nonzero emission in any particular channel. $\square$

## 3. Theorem 2. The Harper–Hofstadter sequence

**Statement.** Take a class of finite-band tight-binding models with uniform Peierls coupling that includes the sequence below for two distinct fillings $\nu_1,\nu_2$ with $|\nu_i|\le\nu_{\max}<\infty$. The class allows $a_q\to0$ and unbounded band number and bandwidth. Choose $\Delta>g_0$. Each fixed smooth pulse on $[0,T]$ gives the estimate
$$
 \sup_{0\le t\le T}\|\mathbf J_\nu^{(q)}(t)-\mathbf J_{\rm LL,\nu}(t)\|_2
 \le K_\nu(\mathbf E,T)/q
$$
for all sufficiently large $q$. For the fixed finite measurements of Section 1, **if $L_{12}<\epsilon$**, no uniformly $\epsilon$-tolerant map to $C$ exists on this class. The implication for raw spectra uses that extra hypothesis even with a common nonlinear emitting layer.

### Lattice Hamiltonian, gap and topology

For integers $q\ge 4$ and $s=\operatorname{sgn}(\nu)=\pm1$, put $a=a_q=\ell_B\sqrt{2\pi/q}$, $t_q=\hbar^2/(2m^*a^2)=q\Delta/(4\pi)$, $\phi=s\,2\pi/q$, $L=qa$. On a magnetic cell of area $La=2\pi\ell_B^2$ take
$$
 T_x|m\rangle=e^{ik_x a}|m+1\bmod q\rangle,\qquad
 T_y|m\rangle=e^{i(k_y a-m\phi)}|m\rangle,\qquad
 T_xT_y=e^{i\phi}T_yT_x .
$$
At time $t$ use $\mathbf k=\mathbf K+e\mathbf A(t)/\hbar$. With $C_\mu=(T_\mu+T_\mu^\dagger)/2$ and $D_\mu=T_\mu-I$, define positive operators
$$
 A=2t_q(I-C_x)=t_qD_x^\dagger D_x,\quad B'=2t_q(I-C_y)=t_qD_y^\dagger D_y,\quad
 H^{(q)}=A+B',\qquad v_\mu=-\frac{it_q a}{\hbar}(T_\mu-T_\mu^\dagger).
$$
Here $B'$ denotes the $y$ hopping energy. We work with this nonnegative Hamiltonian for energy estimates. A constant shift $-|\nu|\Delta I$ places the occupied bands below $\mu=0$ for large $q$ without affecting dynamics. The BZ has periods $2\pi/L,2\pi/a$, with gluing $G_{mm}=\exp(2\pi i m/q)$ in the $x$ direction and identity in $y$. Each filled band has density $1/(2\pi\ell_B^2)$. For $\nu=0$ one may use a dispersionless trivial insulator as before.

**Low-band lemma.** For fixed $j\ge0$ the $j$th energy (counted from zero, before the shift) tends uniformly in $\mathbf k$ to $E_j=(j+1/2)\Delta$. For all sufficiently large $q$ the band is simple and has Chern number $s$. We include the argument since finite meshes alone cannot certify a gap and a Chern number throughout this sequence.

*Upper bound.* Put $x_m=ma-s\ell_B^2 k_y$. A periodized sample of the normalized real oscillator eigenfunction $\phi_j$ is
$$
 u_{j,m}(\mathbf k)=\sqrt a\sum_{r\in\mathbb Z}
 e^{ik_x(ma+rL)}\phi_j(x_m+rL).
$$
This is periodic in the site index $m$. After extracting the phase $e^{ik_xma}$, the $x$ term is the centered negative second difference times $\hbar^2/(2m^*)$ (with the usual $1/a^2$ in the difference). The $y$ term multiplies by
$$
 U_a(x_m)=2t_q[1-\cos(a x_m/\ell_B^2)].
$$
It is periodic in $x$ with period $L$ and approaches $m^*\omega_{c0}^2x^2/2$ on compact intervals. Center the $q$ sites at $-L/2\le x_m<L/2$. Their Gram matrix for any fixed list of oscillator samples tends to the identity by Riemann summation, uniformly in the offset and twist. In fact
$$
 \|(H^{(q)}-E_j)u_j\|_2=O(a^2)
$$
uniformly. To see this, Taylor expansion of the second difference on each translated oscillator gives an error bounded by a constant times $a^2\sup_{|v-x|\le a}|\phi_j^{(4)}(v)|$. The potential error is at most a constant times $a^2 |x|^4|\phi_j(x)|$. These envelopes decay faster than any power, so their sampled norms with weight $a$ are bounded uniformly, and the translated tails $r\ne0$ sum to $o(1)$ in that norm. This also justifies the Gram limit. Min–max on the first $j+1$ samples gives the uniform upper bound $E_j+o(1)$.

*Lower bound.* Consider an arbitrary sequence of momenta with $q\to\infty$. Write a normalized vector as $e^{ik_xma}f_m$ on the centered sites, $f_{m+q}=e^{-ik_xL}f_m$. Its energy is
$$
 t_q\sum_m |f_{m+1}-f_m|^2+\sum_m U_a(x_m)|f_m|^2 .
$$
On the centered interval $U_a(x)\ge(2m^*\omega_{c0}^2/\pi^2)x^2$ by the elementary sine bound on $[-\pi/2,\pi/2]$. Thus bounded energy gives a uniform second spatial moment and a bound on $\sum_m|f_{m+1}-f_m|^2/a^2$. The piecewise constant functions with values $f_m/\sqrt a$ on cells of width $a$ (zero outside their union) have norm one and uniformly small tails outside large fixed intervals. On every compact interval the linear interpolants have bounded $H^1$ norm, since the integral of their squared derivative is bounded by that difference sum, and differ from the constant interpolants by $O(a)$ in $L^2$. Local compactness and the tail bound therefore give a subsequence converging strongly in $L^2(\mathbb R)$. Weak lower semicontinuity of the derivative norm and local convergence of the potential bound the oscillator energy of the limit by the liminf of the lattice energies, first on compact intervals and then on the line.

Apply this simultaneously to the lowest $j+1$ orthonormal eigenvectors along a subsequence attaining the liminf of the $j$th eigenvalue. The limits are orthonormal. Every normalized combination in their span has oscillator energy at most that liminf by applying the same bound to the corresponding combination. Oscillator min–max gives the lower bound $E_j$. The momentum sequence was arbitrary, proving uniform convergence. Applying it also to the adjacent levels gives isolation.

*Topology.* Let $P_j$ be the isolated band projector. The residual estimate and the gap to all other energies imply $\|(I-P_j)u_j\|_2=o(1)$ uniformly. The normalized $P_j u_j$ thus gives a smooth frame on the BZ rectangle. In $x$ it glues by the constant $G$ above. In $y$, $k_y\mapsto k_y+2\pi/a$ translates $x_m$ by $-sL$, so reindexing $r$ gives the phase $\exp(is k_x L)$. The top-edge connection equals the bottom one minus $sL\,dk_x$. Stokes' formula gives flux $2\pi s$ with the convention in Section 1. This proves the lemma.

Consequently the first $|\nu|$ bands have total $C=\nu$ and a gap to the rest tending to $\Delta$, uniformly for fixed $\nu_{\max}$. After the stated shift they leave $(-g_0/2,g_0/2)$ empty for large enough $q$. The bandwidth grows on the scale of $q$ since $\|H^{(q)}\|\le8t_q$, the mean eigenvalue is $4t_q$, and the lowest eigenvalue stays bounded.

### Proof of the current bound

Let $\langle\cdot\rangle$ denote the BZ average of the expectation in the evolved occupied states, divided by $|\nu|$, for $\nu\ne0$.

**Step 1. Discrete equation.** The magnetic translation relation gives
$[T_x,T_y^{\pm1}]=\pm i\tan(\phi/2)\{T_x,T_y^{\pm1}\}$,
where braces denote the anticommutator. Use this identity and its adjoint in $\dot v_\mu=[v_\mu,H^{(q)}]/(i\hbar)+\partial_t v_\mu$, with $\partial_t T_\mu=-iaeE_\mu T_\mu/\hbar$. The result is
$$
 \dot v_x=-\frac e{m^*}E_x C_x-\frac{\omega_c\tau_q}{2}\{C_x,v_y\},\qquad
 \dot v_y=-\frac e{m^*}E_y C_y+\frac{\omega_c\tau_q}{2}\{C_y,v_x\},\qquad
 \tau_q=\frac{\tan(\pi/q)}{\pi/q}=1+O(q^{-2}). \tag{4}
$$
These are full Heisenberg derivatives. The factors follow from $2t_q a^2/\hbar^2=1/m^*$ and $2t_q\phi/\hbar=\omega_c$.

**Step 2. Energy control.** Write $H=H^{(q)}$, $h=\langle H\rangle$ and $s_2=\langle H^2\rangle$. From $\sin^2\theta\le2(1-\cos\theta)$ one has $v_x^2\le2A/m^*$ and $v_y^2\le2B'/m^*$. Thus $\partial_t H=-e\mathbf E\cdot\mathbf v$ and Cauchy–Schwarz give
$$
 |h'|\le e\|\mathbf E\|_2\sqrt{2h/m^*},\qquad
 |s_2'|\le 2e\|\mathbf E\|_2\sqrt{s_2}\sqrt{2h/m^*}.
$$
Integrating, using positive regularizations of the square roots if necessary,
$$
 \sqrt{h(t)}\le\sqrt{h(0)}+\frac e{\sqrt{2m^*}}\int_0^t\|\mathbf E\|_2\,du,\qquad
 \sqrt{s_2(t)}\le\sqrt{s_2(0)}+e\sqrt{\frac2{m^*}}\int_0^t\|\mathbf E\|_2\sqrt h\,du . \tag{5}
$$
By the lemma, $h(0)$ and $\sqrt{s_2(0)}$ are at most $|\nu|\Delta$ for sufficiently large $q$. Both moments stay bounded independently of $q$ on $[0,T]$.

**Step 3. Noncommuting energies.** To bound the anticommutator errors in (4), we also need separate second moments. Use
$$
 D_x^\dagger D_xD_y^\dagger D_y=
 (D_yD_x)^\dagger(D_yD_x)+(D_yD_x)^\dagger[D_x,D_y]+
 D_x^\dagger[D_x,D_y^\dagger]D_y .
$$
Both commutator norms are bounded by $|\phi|$. For a unit vector $\psi$, take twice the real part of the expectation and multiply by $t_q^2$. The first two terms together are at least $-t_q^2\phi^2/2$ by $2u^2-2u|\phi|\ge-\phi^2/2$ with $u=\|D_yD_x\psi\|$. The last is at least $-t_q^2|\phi|(\|D_x\psi\|^2+\|D_y\psi\|^2)$. As $t_q|\phi|=\Delta/2$, averaging gives
$$
 \langle A^2+(B')^2\rangle
 =s_2-\langle AB'+B'A\rangle
 \le s_2+\tfrac{\Delta}{2}h+\tfrac{\Delta^2}{8}=O(1). \tag{6}
$$

**Step 4. Current error.** In $\frac d{dt}\langle\mathbf v\rangle=-e\mathbf E/m^*+\Omega_c\langle\mathbf v\rangle+\mathbf r$, equation (4) and $I-C_x=A/(2t_q)$ give
$$
 |r_x|\le\frac{e|E_x|h}{2m^* t_q}
 +\omega_{c0}|\tau_q-1|\sqrt{2h/m^*}
 +\frac{\omega_{c0}\tau_q}{2t_q}\sqrt{\langle A^2\rangle}\sqrt{2h/m^*}.
$$
The last term uses $|\langle\{A,v_y\}\rangle|/2\le\sqrt{\langle A^2\rangle\langle v_y^2\rangle}$. The $y$ estimate uses $B'$ instead of $A$. By (5)–(6) and $t_q=q\Delta/(4\pi)$, the time integral of $\|\mathbf r\|_2$ is $O(1/q)$ on the fixed interval. Initially the mean velocity vanishes by averaging the band-energy gradients over the BZ. Using (1) and orthogonality of the rotation,
$$
 \|\mathbf J_\nu^{(q)}(t)-\mathbf J_{\rm LL,\nu}(t)\|_2
 =e n_\nu\left\|\int_0^t e^{\Omega_c(t-u)}\mathbf r(u)\,du\right\|_2
 \le\frac{K_\nu(\mathbf E,T)}{q} . \tag{7}
$$

One explicit choice of constant illustrates the dependence on pulse duration. Put $I=\int_0^T\|\mathbf E(u)\|_2\,du$,
$$
 h_*=\left(\sqrt{|\nu|\Delta}+\frac{eI}{\sqrt{2m^*}}\right)^2,\quad
 M_*=\sqrt{h_*^2+\tfrac{\Delta}2 h_*+\tfrac{\Delta^2}8},\quad
 v_*=\sqrt{2h_*/m^*}.
$$
Inserting the first inequality of (5) under the second integral gives $h,\sqrt{s_2}\le h_*$. For $x=\pi/q\le\pi/4$, $\tau_q\le 2$ and $\tau_q-1=x^{-1}\int_0^x\tan^2 u\,du\le 2x^2/3$. Using these in the two component bounds above gives, for $q\ge4$ satisfying the initial energy bounds,
$$
 K_\nu=e n_\nu\left[
 \frac{2\pi e h_* I}{m^*\Delta}
 +\sqrt2\,\omega_{c0}T v_*
 \left(\frac{\pi^2}{6}+\frac{4\pi M_*}{\Delta}\right)\right] .
$$
This is a sufficient upper bound. The numerical data below are not estimates of its optimal value.

### What follows for different Chern numbers

Take $K_i$ to be the maximum of the constants in (7) over the fixed pulses for filling $\nu_i$. By Section 1, projection of the error costs at most a factor one. A common compatible base cancels, giving
$$
 \boxed{\displaystyle
 D^{(q)}_2-D^{(q)}_1=
 D^{\rm L}_{\nu_2}-D^{\rm L}_{\nu_1}+R^{(q)},\qquad
 \|R^{(q)}\|_\infty\le(K_1+K_2)/q .} \tag{8}
$$
In particular the raw distance converges to $L_{12}$. When $L_{12}<\epsilon$, choose $q$ large enough for the spectral gap and for $(K_1+K_2)/q<\epsilon-L_{12}$. The indistinguishable observation in (A) proves the conditional noise claim. No conclusion about an arbitrary raw pulse set follows from field boundedness alone. The constants depend on duration, and no interchange with a long-time limit is used. The raw differences across $C$ vanish as $O(1/q)$ **only when the projected linear difference is zero**. $\square$

## 4. Finite-pulse checks

We use $\hbar=e=m^*=\omega_{c0}=\ell_B=1$. The common pulse convention in `hhg_solver.py`, with orientation and carrier phase zero, is
$$
 \mathbf A(t)=-\frac{E_0}{\omega\sqrt{1+\eta^2}}\sin^2(\pi t/T)
        (\cos\omega t,\eta\sin\omega t),\quad
 T=\frac{2\pi N}{\omega},\quad \mathbf E=-\dot{\mathbf A}
$$
on $[0,T]$ and zero outside. Here $\eta$ is ellipticity (`eps` in code) and $N$ is the number of cycles. $E_0/\omega$ is a vector potential scale before polarization normalization. Write $H_n=\|F_{pn}[\mathbf J]\|_2$. Unless specified otherwise, numerical spectra use $t_j=jT/N_t$, $0\le j<N_t$, the symmetric Hann $w_j=\sin^2(\pi j/(N_t-1))$, and the FFT bin $nN$ divided by $\sum_jw_j$. A norm of a **difference** is always taken after subtracting the two complex vectors. Numerical gaps in the tables are minimum direct gaps on the stated meshes. A sampled direct gap alone does not certify a common insulating energy interval. Sections 2–3 establish that interval analytically for the families used in the proofs.

### 4.1 Linear signal at the recorded harmonics

`verify_pulse_windows.py` writes `pulse_windows.json`. It compares the original RK4 current and FFT with an independent mode expansion of (1). In the following, the continuous Hann is $w(t)=\sin^2(\pi t/T)$ with normalization $T/2$. Its samples on the endpoint-excluded grid form the **periodic** Hann $\sin^2(\pi j/N_t)$, slightly different from the symmetric window in the original code.

**Mode calculation.** Let $\kappa=2\pi/T$, $b=\omega_c/\kappa$, and write $-(A_x+iA_y)=\sum_m a_m e^{im\kappa t}$, where
$$
 m=\sigma N+r,\qquad
 a_m=\frac{E_0(1+\sigma\eta)c_r}{2\omega\sqrt{1+\eta^2}},
 \quad \sigma=\pm1,\quad c_0=\tfrac12,\quad c_{-1}=c_{+1}=-\tfrac14.
$$
For the examples $b$ differs from all six forcing indices $m$. The solution with zero initial current is
$$
 J_x+iJ_y=\frac{|\nu|}{2\pi}\sum_m\frac{m a_m}{m-b}
 \left(e^{im\kappa t}-e^{ib\kappa t}\right). \tag{9}
$$
The second exponential enforces the initial condition. It is linear in the drive through its coefficient. Both real components are projected separately, as in Section 1.

**Four-cycle example.** Take $\nu_1=1,\nu_2=2$, $N=4$, $\omega=0.5$, $E_0=\eta=0.5$. The free cyclotron mode is at $b=8=2N$, exactly the second harmonic. The forced indices $\pm3,\pm4,\pm5$ miss that bin even after the Hann shifts of $0,\pm1$. The sum $\sum_m m a_m/(m-8)=217/(2145\sqrt5)$. A circular phasor of modulus $u$ here contributes norm $u/\sqrt2$ in the two positive-frequency Cartesian projections. Thus
$$
 \|F_{p2}[\mathbf J_{\rm LL,2}-\mathbf J_{\rm LL,1}]\|_2
 =\frac{217}{4290\pi\sqrt{10}}=0.00509157997\ldots .
$$
Dividing the Hann integral by $T$ instead gives $0.00254578998\ldots$. For the discrete symmetric Hann, changing the denominator from $\sum_j w_j$ to $N_t$ multiplies the answer by $(N_t-1)/(2N_t)$.

| $N_t$ | RK4, divide by $\sum w_j$ | RK4, divide by $N_t$ | RK4 error vs (9), same symmetric window and $\sum w_j$ |
|---:|---:|---:|---:|
| 300 | 0.005085211 | 0.002534130 | $8.43\times10^{-7}$ |
| 600 | 0.005088419 | 0.002539969 | $5.28\times10^{-8}$ |
| 1200 | 0.005090003 | 0.002542880 | $3.31\times10^{-9}$ |
| 2400 | 0.005090792 | 0.002544336 | $2.07\times10^{-10}$ |
| 4800 | 0.005091186 | 0.002545063 | $1.29\times10^{-11}$ |

The last column is a complex-vector error at fixed sampling. The remaining change with $N_t$ includes the changing window. This pulse violates the hypothesis at, for instance, $\epsilon=10^{-5}$. Increasing $q$ or decreasing $|\lambda|$ retains the linear contribution.

**Two-parameter check.** For $N=10$, take all six combinations $(\eta,E_0)\in\{0,0.5,1\}\times\{1,1.5\}$ and orders $2,3,4,5,7$. The table uses (9) with the same pair $+1,+2$. The maxima include every recorded bin.

| $\omega$ | Hann and normalization | $L_{12}$ | Largest individual Landau signal |
|---:|---|---:|---:|
| 0.37 | continuous, $T/2$ | $1.027\times10^{-6}$ | $2.053\times10^{-6}$ |
| 0.37 | symmetric, $\sum w_j$, $N_t=600$ | $1.208\times10^{-6}$ | $2.415\times10^{-6}$ |
| 0.40 | continuous, $T/2$ | $0$ | $0$ |
| 0.40 | symmetric, $\sum w_j$, $N_t=600$ | $6.260\times10^{-8}$ | $1.252\times10^{-7}$ |

All four rows satisfy the condition for $\epsilon=10^{-5}$. This checks the Landau term alone. For example, in the second row one must also make the sum of the two approximation errors less than $10^{-5}-L_{12}$ using (3) or (7). We make no assertion that a particular small $q$ in the tables below already suffices.

**An exact zero for a finite window.** At $N=10,\omega=0.4$ the forced bins are $\pm9,\pm10,\pm11$ and the cyclotron bin has $|b|=25$ for either sign of $B$. Taking real and imaginary parts includes their reflections. Multiplication by the continuous Hann shifts these integer indices by at most one. None reaches $10n$ for **any** $n\ge2$. Fourier orthogonality gives the exact zero in the table for any amplitude and ellipticity, independently of $\nu$. This supplies pulse sets for which the two bounds give ambiguity at every positive tolerance, with the choice of $q$ or $\lambda$ depending on that tolerance. For the five recorded orders on this grid the periodic sampled Hann also gives zero up to roundoff (maximum individual amplitude below $2\times10^{-16}$). The symmetric sampled Hann need not. The statement for arbitrarily high orders uses the continuous integral, since sampling can alias high frequencies.

**A finite perturbation within the margin.** For the last continuous example use a square magnetic cell of side $\sqrt{2\pi}$ and $V(x)=\cos(Gx)+\tfrac12\sin(2Gx)$ with $G=\sqrt{2\pi}$. Then $\|V\|_\infty\le3/2$ and $\|\nabla V\|_\infty\le2G$. For $+1,+2$, $\lambda=10^{-8}$ and $T=50\pi$, (3) bounds the sum of the errors by
$$
 10^{-8}\frac{3}{2\pi}\,2\sqrt{2\pi}\,(1+50\pi)<3.79\times10^{-6}.
$$
The perturbed gap is at least $1-3\times10^{-8}$. With $L_{12}=0$ this gives an explicit pair for $\epsilon=10^{-5}$ at the same two-parameter scan. The lattice result uses the large-$q$ bound (8) separately.

### 4.2 Direct comparison of two lattice fillings

For the four-cycle pulse of Section 4.1, let $d_q$ and $d_{\rm L}$ be the two-component complex differences at $n=2$ ($+2$ minus $+1$) on the lattice and in (9), respectively. With the original $N_t=600$ symmetric Hann, $\|d_{\rm L}\|_2=0.00508841585$ from exact current samples. The $q$ limit in this table holds the window and output times fixed.

| $q$ | Raw $\Vert d_q\Vert _2$ | Error $\Vert d_q-d_{\rm L}\Vert _2$ | $q\Vert d_q-d_{\rm L}\Vert _2$ |
|---:|---:|---:|---:|
| 32 | 0.00697023 | 0.011842 | 0.379 |
| 64 | 0.00724067 | 0.009857 | 0.631 |
| 128 | 0.00610457 | 0.005204 | 0.666 |
| 256 | 0.00554937 | 0.002595 | 0.664 |
| 512 | 0.00530399 | 0.001287 | 0.659 |
| 1024 | 0.00519217 | 0.000640 | 0.655 |

Equation (8) concerns the third column. The raw norm in the second column is approaching a nonzero value. In particular, loss of relative phase information by subtracting two norms would give a different error estimate.

For comparison, with $N=10,\omega=0.4,E_0=1,\eta=0.5$ and a **periodic** Hann on $N_t=1200$ samples, the linear term vanishes by Section 4.1. The raw **third**-harmonic differences at $q=64,128,256,512$ are $9.93\times10^{-4}$, $4.67\times10^{-4}$, $2.31\times10^{-4}$ and $1.15\times10^{-4}$. These two tests illustrate the distinction between a residual and the raw data.

**Numerics and error checks.** `verify_lattice_windows.py` writes `lattice_windows.json`, including the complex components. For equal positive field, the lower occupied state cancels in the difference, so one can propagate just the initially second band. The $x$ hopping is diagonal in the site Fourier basis and the $y$ hopping in the site basis. We use symmetric half-$y$, full-$x$, half-$y$ steps at the midpoint field, composed with relative time increments $(c,1-2c,c)$, $c=1/(2-2^{1/3})$. We take two such composite steps per output interval in the four-cycle run and three in the ten-cycle run. The $2\times2$ momentum mesh uses the reduced $k_y$ period $2\pi/(qa)$ because shifting by this amount conjugates the Hamiltonian and velocities by a fixed cyclic site shift for the whole pulse.

* For the four-cycle case at $q=16$ on a $3\times3$ mesh, separate full-zone runs of the original dense midpoint solver at $600,1200,2400$ times, sampled back at the same 600 output times, differ from the split calculation in $d_q$ by $1.41\times10^{-6}$, $3.52\times10^{-7}$ and $8.80\times10^{-8}$. The reduced and full grids here agree up to cyclic shifts since $3$ and $16$ are coprime.
* At $q=32$ and $1024$ the largest changes across the five orders $2,3,4,5,7$ from increasing $2\times2$ to $3\times3$ were $1.86\times10^{-8}$ and below $10^{-14}$, respectively. Doubling the number of internal steps at fixed output times changed these orders by at most $2.39\times10^{-8}$ at the tested endpoints. These differences are numerical diagnostics. The estimates in Section 3 are for the exact evolution.

### 4.3 Additional checks at fixed filling

**Operator checks.** For $q=6,10,16,24$, both signs and $\mathbf k=(0.23,-0.41)$, the largest Frobenius error in the commutator part of (4) is below $1.2\times10^{-14}$. The smallest eigenvalues of $2H-v_x^2-v_y^2$ and $H^2+H/2+I/8-A^2-(B')^2$ exceed $0.083$ and $0.198$ respectively in these tests (`theorem1_2_data.json`). For the separate damped steady-state check of (2) with $\omega=0.5$, damping $0.05$ and final time 600, the largest component discrepancy over the last 4000 samples is $1.68\times10^{-11}$ (`theorem1_2_supp.json`). The finite pulses use zero damping.

**Strong-field pulse.** The following data in `theorem1_2_data.json` use $\omega=0.37$, $E_0=1$, $\eta=0.5$, $N=10$, $N_k=6$ per direction, $N_t=600$ and an $8\times8$ FHS mesh. The time error $e_t=\max_j\|\mathbf J_\nu^{(q)}(t_j)-\mathbf J_{\rm LL,\nu}(t_j)\|_2$ compares each filling with its own RK4 Landau current. $H_n$ gives raw bins. The gaps are estimates on the FHS mesh.

| $q$ | $\nu$ | $C_{\rm FHS}$ | Gap | $e_t$ | $H_1$ | $H_2$ | $H_3$ | $H_5$ | $H_7$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | +2 | +2.000 | 0.584 | $3.94\times10^{-1}$ | 0.0173 | $4.23\times10^{-3}$ | $5.64\times10^{-3}$ | $7.06\times10^{-4}$ | $1.14\times10^{-4}$ |
| 16 | +1 | +1.000 | 0.905 | $1.07\times10^{-1}$ | 0.0749 | $1.09\times10^{-3}$ | $5.69\times10^{-3}$ | $9.54\times10^{-4}$ | $2.01\times10^{-4}$ |
| 16 | +2 | +2.000 | 0.813 | $3.17\times10^{-1}$ | 0.0981 | $1.72\times10^{-3}$ | $1.15\times10^{-2}$ | $1.76\times10^{-3}$ | $3.28\times10^{-4}$ |
| 16 | +3 | +3.000 | 0.724 | $5.49\times10^{-1}$ | 0.1011 | $7.27\times10^{-3}$ | $1.67\times10^{-2}$ | $2.44\times10^{-3}$ | $3.14\times10^{-4}$ |
| 16 | -2 | -2.000 | 0.813 | $7.69\times10^{-2}$ | 0.1005 | $1.02\times10^{-3}$ | $7.95\times10^{-3}$ | $6.87\times10^{-4}$ | $1.19\times10^{-4}$ |
| 24 | +2 | +2.000 | 0.873 | $8.67\times10^{-2}$ | 0.1960 | $2.42\times10^{-3}$ | $8.86\times10^{-3}$ | $5.33\times10^{-4}$ | $1.81\times10^{-4}$ |
| 24 | -2 | -2.000 | 0.873 | $3.29\times10^{-2}$ | 0.1034 | $2.90\times10^{-5}$ | $3.74\times10^{-3}$ | $6.08\times10^{-5}$ | $1.34\times10^{-6}$ |
| 32 | +1 | +1.000 | 0.952 | $1.60\times10^{-2}$ | 0.0955 | $1.02\times10^{-5}$ | $2.18\times10^{-3}$ | $5.11\times10^{-5}$ | $2.71\times10^{-6}$ |
| 32 | +2 | +2.000 | 0.904 | $5.33\times10^{-2}$ | 0.1997 | $3.41\times10^{-4}$ | $4.87\times10^{-3}$ | $1.90\times10^{-4}$ | $1.57\times10^{-5}$ |
| 32 | +3 | +3.000 | 0.858 | $1.37\times10^{-1}$ | 0.3110 | $1.55\times10^{-3}$ | $1.02\times10^{-2}$ | $9.56\times10^{-4}$ | $1.77\times10^{-4}$ |
| 32 | -2 | -2.000 | 0.904 | $2.40\times10^{-2}$ | 0.1026 | $1.94\times10^{-7}$ | $2.58\times10^{-3}$ | $4.23\times10^{-5}$ | $8.93\times10^{-7}$ |

At $q=6,\nu=3$ the sampled gap is numerically zero, so we exclude that point from the gapped comparisons. At $q=16,\nu=2$, raising $N_k$ from 6 to 10 at $N_t=600$ changes $H_3$ from $1.15\times10^{-2}$ to $1.09\times10^{-2}$ and $H_5$ from $1.76\times10^{-3}$ to $1.54\times10^{-3}$. Raising $N_t$ from 600 to 1200 at $N_k=6$ gives $H_3=1.152\times10^{-2}$ and $H_5=1.761\times10^{-3}$. These are finite-grid diagnostics.

**Second pulse.** The data in `theorem1_2_supp.json` use $\omega=0.5$, $E_0=0.5$, $\eta=0.5$, $N=10$, $\nu=+2$, $N_k=4$, $N_t=600$. The corresponding RK4 Landau bins are $H_1=0.1148$, **$H_2=1.543\times10^{-3}$**, $H_3=1.03\times10^{-8}$ and $H_5=2.99\times10^{-10}$. A small signal at the odd orders does not settle the condition at $n=2$.

| $q$ | Gap | $e_t$ | $H_1$ | $H_2$ | $H_3$ | $H_5$ |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 0.5842 | $2.64\times10^{-1}$ | 0.0217 | $2.59\times10^{-3}$ | $2.12\times10^{-3}$ | $5.89\times10^{-4}$ |
| 12 | 0.7514 | $1.79\times10^{-1}$ | 0.0691 | $1.28\times10^{-3}$ | $2.80\times10^{-3}$ | $6.14\times10^{-4}$ |
| 16 | 0.8128 | $1.26\times10^{-1}$ | 0.1041 | $8.54\times10^{-4}$ | $3.79\times10^{-3}$ | $6.27\times10^{-4}$ |
| 24 | 0.8734 | $6.38\times10^{-2}$ | 0.1407 | $1.48\times10^{-4}$ | $1.80\times10^{-3}$ | $9.59\times10^{-5}$ |
| 32 | 0.9043 | $3.93\times10^{-2}$ | 0.1311 | $2.50\times10^{-4}$ | $7.83\times10^{-4}$ | $1.24\times10^{-5}$ |
| 48 | 0.9357 | $2.45\times10^{-2}$ | 0.1243 | $1.37\times10^{-4}$ | $3.73\times10^{-4}$ | $2.30\times10^{-6}$ |

The fits over the five $q\ge12$ points give log–log slopes $-1.48$ for the time error, $-1.63$ for raw $H_3$ and $-4.37$ for raw $H_5$. These describe that finite range only. Equation (7) bounds the error relative to the exact linear current, so the last two fits cannot be extrapolated to claim zero raw signal.

**Two-parameter scan.** For $\nu=2,\omega=0.37,N=10$ and $(\eta,E_0)\in\{(0,1),(0,1.5),(1,1),(1,1.5),(0.5,1.5)\}$, the raw $H_3$ at $q=32$ ranges from $2.40\times10^{-3}$ to $2.24\times10^{-2}$. The Landau terms for these pulses are included in the six-pulse scan of Section 4.1.

### 4.4 Decoupled stack with nonzero harmonics

Here the common layer $H_0$ is the $\mathcal H_2$ model of Section 5 with $M_0=2$ and $C_0=-2$. We use the strong-field pulse of Section 4.3. For this stack take the base lattice spacing $a_0=\sqrt{\pi}/2=2a_{32}$ so the layers at $q=32$ have a common supercell of sides $32a_{32}$ and $2a_{32}$. Zone folding leaves each layer's Chern number unchanged since the curvature trace sums over the folded copies of its BZ. Energy offsets may be chosen to align the insulating gaps without affecting currents. This is a model of decoupled sectors with separately specified static hoppings, driven by the same uniform field.

In the dimensionless momentum of $\mathcal H_2$, the vector potential enters as $a_0\mathbf A$ and the current prefactor is $1/a_0$ (velocity factor $a_0$, density factor $1/a_0^2$). On a $40\times40$ base mesh with $N_t=600$ the base amplitudes $H_{0,n}$ for $n=1,3,5,7$ are $0.1022$, $0.007350$, $0.005214$ and $0.001541$. The table gives ratios $r_n=\|F_{pn}[\mathbf J_{\rm stack}-\mathbf J_0]\|_2/H_{0,n}$ from `theorem1_2_data.json`. The fundamental is shown only for comparison.

| $\nu$ | $C_{\rm tot}$ | $r_1$ | $r_3$ | $r_5$ | $r_7$ |
|---:|---:|---:|---:|---:|---:|
| $-2$ | $-4$ | 1.00 | 0.350 | 0.00811 | 0.000579 |
| $0$  | $-2$ | 0 | 0 | 0 | 0 |
| $+1$ | $-1$ | 0.934 | 0.296 | 0.00981 | 0.00176 |
| $+2$ | $0$  | 1.95 | 0.663 | 0.0364 | 0.0102 |
| $+3$ | $+1$ | 3.04 | 1.39 | 0.183 | 0.115 |

For nonzero $\nu$, the change in the third-harmonic vector at $q=32$ is about $30\%$ to $139\%$ of the base amplitude. For comparisons of two stacks, the common base cancels. Equation (8) leaves the **difference of the two windowed Landau currents** in the large-$q$ limit. This table does not establish vanishing differences or satisfaction of a specified noise threshold.

### 4.5 Periodic scalar potentials

**Continuum comparison of two fillings.** For the four-cycle pulse, `verify_periodic_windows.py` tests the approach to the linear difference using the potential of Section 4.1. Use $B=+1$ and write $X=x+k_y$, $P=-i\partial_X$. At fixed $k_y$, up to scalar phases, the Hamiltonian and velocity are
$$
 H=\tfrac12(P^2+X^2)+\lambda V(X-k_y)+A_xP+A_yX,
 \qquad \mathbf v=(P+A_x,X+A_y).
$$
The lowest state cancels between the two fillings. We propagate the second eigenstate of the field-free perturbed Hamiltonian and evaluate $-\langle\mathbf v\rangle/(2\pi)$, averaging uniformly over a period of the guiding center $-k_y$. The potential is independent of $y$, so different $k_y$ sectors do not mix. The code projects the potential onto 40 oscillator levels using plane-wave matrix elements, checks these elements by Gauss–Hermite quadrature, and uses 12 guiding centers and the DOP853 integrator with relative tolerance $2\times10^{-10}$. The output times and symmetric Hann are as in Section 4.2.

Let $d_\lambda$ denote the resulting $+2$ minus $+1$ vector at $n=2$. The reference $d_{\rm L}$ is the same as in Section 4.2.

| $\lambda$ | Raw $\Vert d_\lambda\Vert_2$ | Error $\Vert d_\lambda-d_{\rm L}\Vert_2$ |
|---:|---:|---:|
| 0.01 | 0.00508936 | $2.188\times10^{-6}$ |
| 0.02 | 0.00509218 | $8.664\times10^{-6}$ |
| 0.05 | 0.00511173 | $5.163\times10^{-5}$ |
| 0.10 | 0.00518242 | $1.795\times10^{-4}$ |

At $\lambda=0$ the maximum error in the sampled time trace against (9) is below $10^{-11}$. At $\lambda=0.10$, increasing the level count to 56, doubling the center count to 24, or tightening the relative tolerance to $2\times10^{-12}$ separately changes the projected vectors by at most $2.91\times10^{-8}$, $1.91\times10^{-10}$ and $1.33\times10^{-13}$ respectively over $n=2,3,4,5,7$. With all three refinements together the largest changes at $\lambda=0.01$ and $0.10$ are $2.69\times10^{-10}$ and $2.90\times10^{-8}$ (`periodic_windows.json`). These finite-cutoff results illustrate the nonzero limit of the raw signal. The estimate for Corollary 1 comes from (3).

**Fixed filling on the lattice.** For $q=20,\nu=+2$ and the strong-field pulse of Section 4.3, take $V_m=\lambda[\cos(2\pi m/q)+0.5\sin(4\pi m/q)]$. In `theorem1_2_supp.json`, at $\lambda=0.005,0.01,0.02,0.05,0.10,0.20$ the sampled gaps range from $0.7997$ to $0.8478$ and $C_{\rm FHS}=2$ to numerical precision. The corresponding values of $\|F_{p2}[\mathbf J_\lambda-\mathbf J_{\lambda=0}]\|_2$ are $4.65\times10^{-5}$, $9.85\times10^{-5}$, $2.18\times10^{-4}$, $6.75\times10^{-4}$, $1.71\times10^{-3}$ and $1.97\times10^{-3}$. This comparison at **one filling** measures the change induced by the potential, including changes in linear response. It neither isolates the nonlinear current nor tests the continuum bound (3) directly.

---

## 5. Examples with bounded band count and bandwidth

Section 3 lets $q$ grow without bound. Here we keep a fixed lattice spacing and a finite number of orbitals per model. Only the mirror argument in Section 5.2 gives exact equality of a measured channel for distinct integers, and it concerns a restricted measurement.

In the dimensionless momenta used for the square lattice ($a=1$ here) write $x=k_x,\ y=k_y$. The first two models are the $k_z=0$ slices of Eqs. (17)–(18) of González et al. (Section 6), with unit hoppings,
$$
 \mathcal H_1=\sin x\,\sigma_x+\sin y\,\sigma_y+(M_0-1-\cos x-\cos y)\sigma_z,
$$
$$
 \mathcal H_2=(\cos y-\cos x)\sigma_x+\sin x\sin y\,\sigma_y+
 (M_0-1-\cos x-\cos y)\sigma_z .
$$
For $H=\mathbf d\cdot\boldsymbol\sigma$ the lower-band Chern number in Section 1 is the degree of $\mathbf d/\|\mathbf d\|_2$, by substituting $P=(I-\mathbf d\cdot\boldsymbol\sigma/\|\mathbf d\|_2)/2$. At $M_0=2$ the south pole occurs only at $(0,0)$ for both models. There $d_x+i d_y$ has leading term $x+iy$ for $\mathcal H_1$ and $(x+iy)^2/2$ for $\mathcal H_2$. The south-pole chart reverses orientation, giving $C=-1,-2$ respectively. For $M_0>3$ the image is in the northern hemisphere and $C=0$.

For later gap checks, at $M_0=2$ the squared length for $\mathcal H_2$ is
$$
 (1-uv)^2+(1-u-v)^2,\qquad u=\cos x,\quad v=\cos y.
$$
If $|1-u-v|<1/2$ then $uv\le(u+v)^2/4\le9/16$. Thus the length is always at least $7/16$.

### 5.1 A numerical fit of orders 2 and 3 for four drives

The target is $\mathcal H_2(M_0=2)+0.35\sin x\,\sigma_z$. Its gap is at least $2(7/16-0.35)=0.175$ along the turn-on of the extra term, so $C=-2$. The trivial starting model uses $M_0=4$ with the same inversion-breaking term. Deform its Pauli coefficients by the 72 real cosine and sine coefficients on the 12 modes $1\le |m_x|+|m_y|\le 3$ (one of each opposite pair). `theorem3a_exact.json` stores the modes and coefficients as `modes` and `theta_star`, ordered by Pauli coordinate, then cosine/sine, then mode.

For $(\eta,E_0)\in\{0,0.6\}\times\{1.5,2.5\}$ at $\omega=3$, $N=4$, fit both complex components at $n=2,3$, giving 32 real entries of the observation vector $\mathbf y$. `run_3a_polish.py` uses damped Gauss–Newton steps on a $24\times24$ BZ grid at $N_t=240$. The Bloch-vector and complex two-component propagators agree to better than $10^{-12}$ per entry at the starting model. Using the latter for both final spectra gives the following residuals with **no refit** on the finer meshes.

| $N_k$ | $N_t$ | $\Vert \mathbf y_{\rm def}-\mathbf y_{\rm tgt}\Vert _2$ |
|---:|---:|---:|
| 24 | 240 | $1.98\times10^{-16}$ |
| 24 | 480 | $2.77\times10^{-5}$ |
| 36 | 240 | $1.06\times10^{-5}$ |
| 36 | 480 | $2.41\times10^{-5}$ |

The initial residual is $1.68\times10^{-2}$. The fitted relative residual is $1.26\times10^{-14}$ on the optimization mesh. On the last mesh the relative residual is $1.53\times10^{-3}$. The $32\times72$ fitting Jacobian has numerical rank 32 with smallest singular value $9.83\times10^{-4}$. This rank gives no guarantee of an exact continuum match. At $(\eta,E_0)=(0,1.5)$ the finite-field fundamental still differs by $|\Delta J_y(\omega)|=0.0825$ on the fitting grid.

**Insulating path check.** On the $40\times40$ FHS mesh the target and the fitted model have gaps $1.011$ and $2.049$ and bandwidths $6.119$ and $10.554$. The minimum sampled gap over 21 values of the interpolation parameter $\alpha\in[0,1]$ for $\alpha\theta^*$ is $1.884$. A separate bound checks the entire path. At $\alpha=0$, $d_z\ge0.65$. At $\alpha=1$ evaluate $d_z$ on the product of two circular grids with rational coordinates
$$
 (\cos x,\sin x)=\pm\frac{(1-t^2,2t)}{1+t^2},\qquad t=j/16,\quad -16\le j\le16 .
$$
Each angle is within $1/16$ of a grid angle since $|(2\arctan t)'|\le2$. For the fitted $z$ coefficients $c_m,s_m$, the sum of the two derivative bounds is at most
$$
 2.35+\sum_m (|m_x|+|m_y|)(|c_m|+|s_m|).
$$
`verify_certificates.py` uses the stored decimal coefficients as rationals, evaluates each mode by complex multiplication, and subtracts this bound divided by 16 from the grid minimum. The result exceeds $1/2$. Since $d_z$ is affine in $\alpha$, the gap exceeds 1 along the path and the deformed model stays at $C=0$. This certifies only the gap and topology of this fit.

### 5.2 A restriction to longitudinal detection

Assume $H^*(k_x,k_y)=H(k_x,-k_y)$, with entrywise conjugation, as for $\mathcal H_1$ and $\mathcal H_2$. The occupied projectors are related by the same reflection, hence $C[H^*]=-C[H]$. For any real $x$-polarized vector potential,
$$
 H^*(K_x+A_x(t),K_y)=H(K_x+A_x(t),-K_y).
$$
Identical initial projectors at the reflected momenta therefore evolve identically in forward time. Differentiation with respect to $k_x,k_y$ gives the velocity signs $+,-$. Changing the BZ variable $K_y\mapsto-K_y$ gives
$$
 J_x[H^*](t)=J_x[H](t),\qquad J_y[H^*](t)=-J_y[H](t).
$$
This also holds with a constant unitary change of basis in the reflection relation. There is no temporal symmetry requirement. Thus $H_+=H\oplus H$ and $H_-=H\oplus H^*$ have $C=2C(H)$ and $0$ respectively, yet equal longitudinal harmonics for every such drive and every window. Their transverse currents are $2J_y[H]$ and zero.

For $M_0=2$, $N_k=32$, $N_t=400$, $\omega=0.45$, $E_0=1$, $\eta=0$ and $N=8$, `theorem3_data.json` gives maximum time differences below $10^{-14}$ in $J_x$ for each pair. The corresponding differences in $J_y$ are $0.308$ for $\mathcal H_1$ and $0.478$ for $\mathcal H_2$. This argument leaves measurements of both polarizations unrestricted.

### 5.3 Changes of dispersion and Berry curvature

**A scalar shift.** Adding $h_0(\mathbf k)I$ changes a fixed-momentum state by a phase. With a filled lower band, $\operatorname{tr}\rho=1$ and the BZ average of $\nabla h_0(\mathbf K+\mathbf A)$ vanishes by periodicity. The current is therefore unchanged if the band stays filled. For $\mathcal H_2(M_0=2)$ take
$$
 h_0=0.15[\cos x+0.5\sin(2y)+0.3\cos(x+y)] .
$$
Its norm is at most $0.27$, leaving a spectral gap at least $2(7/16-0.27)=0.335$. The original amplitude $1.5$ allows energy ranges to overlap. At $(0,0)$ the lower energy is $0.95$, above the upper energy $\sqrt5-1.95$ at $(\pi,0)$. On a $128\times128$ mesh the indirect gap (minimum upper energy minus maximum lower energy) changes from $-2.3454$ at amplitude $1.5$ to $1.0797$ at $0.15$. For the smaller shift, the maximum change in the current trace under right-circular driving is below $10^{-13}$ on the $36\times36$ mesh, using the pulse specified below (`theorem3_data.json`).

**Deformations at fixed $C=-2$.** Multiplication of $\mathcal H_2(M_0=2)$ by $1+\alpha\cos x$ for $|\alpha|<1$ leaves the eigenstates and Berry curvature unchanged. Precomposition with $(x,y)\mapsto(x+\beta\sin x,y+\beta\sin y)$, $|\beta|<1$, is an orientation-preserving diffeomorphism of the BZ. This redistributes curvature and preserves its integral. Both paths keep a gap. The true gap is unchanged in the second case, although its sampled minimum can shift.

**Finite-grid data.** For comparison with $|C|=0,1,3$, we also use $\mathcal H_1$ and the $k_z=0$ slice $\mathcal H_3$ of Eq. (19) of González et al. with $(t_0,t_1,t_2)=(1,0.25,0.5)$, implemented in `make_H3_slice`. Its reciprocal basis is $(2\pi,2\pi/\sqrt3)$ and $(0,4\pi/\sqrt3)$. At $\omega=0.35,E_0=0.8,N=8,N_t=480$, let $I_{\eta}^{(n)}=H_n^2$ for the driving ellipticity $\eta$. Here LP denotes $\eta=0$ and
$$
 \widetilde{\mathrm{CD}}_{\rm tot}^{(n)}
 =\frac{I_{+1}^{(n)}-I_{-1}^{(n)}}{I_{+1}^{(n)}+I_{-1}^{(n)}}
$$
uses both emitted polarizations. `run_3c_fine.py` records these data in `theorem3c_fine.json`. The indicated $N_k$ is for propagation. The FHS number, gap and spectral diameter $W$ use separate meshes of size 48 per direction for $\mathcal H_1,\mathcal H_2$ and 60 for $\mathcal H_3$.

| Model / deformation ($N_k$) | $C_{\mathrm{FHS}}$ | Gap $g$ | $W$ | $\widetilde{\mathrm{CD}}_{\mathrm{tot}}^{(3)}$ | $\widetilde{\mathrm{CD}}_{\mathrm{tot}}^{(5)}$ | $\widetilde{\mathrm{CD}}_{\mathrm{tot}}^{(7)}$ | $I_{\mathrm{LP}}^{(3)}$ | $I_{\mathrm{LP}}^{(5)}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $\mathcal{H}_1$ trivial ($M_0 = 4.0$, 64) | $0$ | 2.000 | 10.00 | $+0.715$ | $-0.415$ | $+0.273$ | $9.53 \times 10^{-7}$ | $1.30 \times 10^{-7}$ |
| $\mathcal{H}_1$ topological ($M_0 = 2.0$, 64) | $-1$ | 2.000 | 6.00 | $-0.223$ | $-0.826$ | $+0.796$ | $1.63 \times 10^{-5}$ | $1.03 \times 10^{-6}$ |
| $\mathcal{H}_2$ trivial ($M_0 = 4.5$, 64) | $0$ | 3.000 | 11.00 | $+0.681$ | $+0.425$ | $+0.638$ | $1.38 \times 10^{-9}$ | $3.84 \times 10^{-10}$ |
| $\mathcal{H}_2$ topological ($\alpha = 0.0$, 64) | $-2$ | 1.299 | 6.00 | $-0.059$ | $-0.982$ | $-0.765$ | $6.12 \times 10^{-5}$ | $4.33 \times 10^{-5}$ |
| $\mathcal{H}_2$ scaled ($\alpha = +0.3$, 64) | $-2$ | 1.540 | 5.81 | $-0.183$ | $-0.864$ | $-0.975$ | $6.60 \times 10^{-6}$ | $2.50 \times 10^{-5}$ |
| $\mathcal{H}_2$ scaled ($\alpha = +0.6$, 64) | $-2$ | 1.697 | 7.16 | $-0.617$ | $-0.632$ | $+0.521$ | $1.52 \times 10^{-5}$ | $2.57 \times 10^{-5}$ |
| $\mathcal{H}_2$ scaled ($\alpha = -0.6$, 64) | $-2$ | 0.566 | 9.60 | $-0.846$ | $-0.911$ | $-0.750$ | $2.06 \times 10^{-4}$ | $3.40 \times 10^{-5}$ |
| $\mathcal{H}_2$ warped ($\beta = +0.4$, 64) | $-2$ | 1.301 | 6.00 | $-0.404$ | $-0.982$ | $-0.335$ | $1.01 \times 10^{-4}$ | $2.91 \times 10^{-5}$ |
| $\mathcal{H}_2$ warped ($\beta = -0.4$, 64) | $-2$ | 1.294 | 6.00 | $+0.266$ | $-0.653$ | $+0.923$ | $1.74 \times 10^{-5}$ | $5.96 \times 10^{-7}$ |
| $\mathcal{H}_3$ trivial ($M = 2.5$, 72) | $0$ | 1.667 | 8.78 | $+0.999$ | $+0.575$ | $+0.980$ | $3.53 \times 10^{-6}$ | $3.20 \times 10^{-8}$ |
| $\mathcal{H}_3$ topological ($M = 0.0$, 72) | $-3$ | 0.416 | 3.78 | $-0.637$ | $-0.379$ | $+0.295$ | $2.25 \times 10^{-5}$ | $3.81 \times 10^{-6}$ |

At $N_k=64$ the displayed $C=-2$ models give a range of about $73$ in the ratio of largest to smallest $I_{\rm LP}^{(5)}$. They give both signs of the total dichroism at orders 3 and 7. In the same finite calculations $|\widetilde{\mathrm{CD}}_{\rm tot}^{(5)}|$ at $C=-2$ reaches $0.632$, below the $0.826$ at $C=-1$. These are examples of sensitivity of particular indicators.

**Momentum-grid checks.** The `refinements` entries in `theorem3c_fine.json` use the same pulses and time steps.

| Model | $N_k$ | $\widetilde{\mathrm{CD}}_{\rm tot}^{(5)}$ | $I_{\rm LP}^{(5)}$ |
|---|---:|---:|---:|
| $\mathcal H_1$, $M_0=4$ | 96 | $-0.8033$ | $1.131\times10^{-7}$ |
| $\mathcal H_1$, $M_0=4$ | 128 | $-0.8000$ | $1.132\times10^{-7}$ |
| $\mathcal H_2$, $\alpha=0$ | 96 | $-0.9737$ | $4.257\times10^{-5}$ |
| $\mathcal H_2$, $\beta=-0.4$ | 96 | $-0.6704$ | $7.284\times10^{-7}$ |
| $\mathcal H_3$, $M=0$ | 108 | $-0.3657$ | $3.939\times10^{-6}$ |

The fifth-harmonic LP ratio for the two $\mathcal H_2$ rows here is about $58$. For the trivial $\mathcal H_1$, the fifth-order dichroism shifts from $-0.415$ at $N_k=64$ to about $-0.80$ at $N_k=128$. For $\mathcal H_3$ at $M=0$ the sampled gap drops from $0.416$ to $0.384$ on raising the FHS mesh to $200\times200$. The tabulated values describe the stated discretizations. No general impossibility claim about full two-polarization data follows from these variations.

## 6. Relation to earlier work and what remains open

The problem allows a negative result for a specified class. The construction compares **entire complex data arrays** for distinct Chern numbers in that class. The exclusions matter. A static Hall measurement would see the added sector by (2), and a transverse-current trace contains information absent from the selected harmonic bins.

* [Kohn, Phys. Rev. **123**, 1242 (1961)](https://journals.aps.org/pr/abstract/10.1103/PhysRev.123.1242) is the center-of-mass precedent for (1). [Kaplan, Holder and Yan](https://arxiv.org/abs/2209.09531) discuss the vanishing second-order Hall response of Landau levels. The linear equation here follows directly from the parabolic Hamiltonian and the uniform force.
* [Neufeld et al.](https://arxiv.org/abs/2303.17300) test proposed harmonic signatures in specific materials. [Parks and Moloney](https://journals.aps.org/prb/abstract/10.1103/1cw4-pzsd) analyze ellipticity and Berry curvature in an inversion-symmetric Chern insulator. Failure of a particular indicator alone would leave open a decoder using other harmonics.
* The [Haldane-flake study of Sufyan and Neufeld](https://arxiv.org/html/2604.21121v2) relates double circular dichroism to the Chern sign in its examples. The [quantum-optical study of Granados et al.](https://arxiv.org/abs/2610.28046) uses photon statistics. Our data consist of current harmonics under classical uniform drives. We make no inference about photon correlations or edge-resolved measurements.
* [Titov's PC-005271 solution](https://raw.githubusercontent.com/DTitovAI/physics-commons-research/065f2a5978a3e4f91de2bf95cf13e93d7cbde537/pc-5271/proof.md) uses a time-domain readout of transverse current, excluded here.
* [González et al., Eqs. (17)–(19)](https://arxiv.org/html/2612.36038v1) supply the Hamiltonians used as two-dimensional slices in Section 5. The numerical Chern calculation follows [Fukui, Hatsugai and Suzuki](https://arxiv.org/abs/cond-mat/0503172), with the sign convention of Section 1.

### What remains open

Theorem 1 gives equal ideal out-of-drive spectra at different $C$ for the magnetic Bloch class of Section 2. For raw finite pulses the two approximation results exclude a uniformly $\epsilon$-tolerant decoder on the stated classes when $L_{12}<\epsilon$. They give no such conclusion for a general collection of raw bins with resolvable linear signal. The lattice estimate gives convergence at fixed filling and finite times.

It remains open here whether all polarization-resolved harmonics $n\ge2$ over a continuous range of drives determine $C$ for fixed lattice spacing, bounded band count and bandwidth, and a positive gap bound. The two-band fit of Section 5.1 is numerical, for four drives and two orders. It does not give equality on refined grids or general finite sets.

## 7. Reproduction

Run the scripts in this folder with Python 3.10, NumPy, SciPy and Numba. The first two checks require only NumPy and the standard library. The scripts write the indicated files, except for the final read-only check. The later computations include the original finite-grid examples and can be run separately.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 verify_pulse_windows.py          # pulse_windows.json
python3 verify_certificates.py           # certificates.json, reads the saved two-band fit
python3 verify_lattice_windows.py        # lattice_windows.json
python3 plot_windows.py                  # window_convergence.svg from that file
python3 verify_periodic_windows.py       # periodic_windows.json
python3 verify_theorem1_2.py             # theorem1_2_data.json
python3 verify_theorem1_2_supp.py        # theorem1_2_supp.json
python3 verify_theorem3_deformations.py  # theorem3_data.json
python3 run_3a_polish.py                 # theorem3a_exact.json
python3 run_3c_fine.py                   # theorem3c_fine.json, including the refinements
python3 verify_certificates.py           # recheck if the fit has been regenerated
python3 verify_tables.py                 # check the tables and result.json against the data
```

`hhg_solver.py` contains the pulse, FFT, FHS and propagation conventions. The original file names containing `theorem3` refer to examples. The `3a_finite_set_matching` field in `theorem3_data.json` is an unsuccessful exploratory fit with four orders. Section 5.1 uses only `theorem3a_exact.json` with two orders. Values at machine precision can vary across numerical libraries.
