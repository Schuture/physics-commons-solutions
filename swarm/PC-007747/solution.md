# PC-007747 — Dual cocycles on dimensionally regulated two-loop cuts

## 1. Result and scope

This is a **partial result on maximal cuts** at $D=4-2\epsilon$. Within each specified sector we project onto canonical master classes, modulo integrals missing a cut propagator. Write $\omega=d\log u$ for the twist connection and $\nabla_{\pm\omega}=d\pm\omega\wedge$. The normalized cut forms $\psi_K$ are taken modulo $\nabla_\omega$-exact forms. Our projectors are logarithmic **cocycles** $\Omega_J$ in the opposite twist. For $[\phi]$ in the span of the displayed master classes of that sector, they give
$$
\langle\psi_K\mid\Omega_J\rangle_\omega=\delta_{KJ},\qquad
[\phi]=\sum_J\langle\phi\mid\Omega_J\rangle_\omega[\psi_J].
$$
This is an intersection pairing of forms. To evaluate the same functional by integrating over a **cycle** one must also specify a loaded chain, its boundary and the period normalization.

| Planar sector | Classes tested | Level of the result |
|---|---|---|
| Four-point double box | $f_1,f_2$ | Symbolic intersection duals and homogeneous differential equation |
| Five-point pentabox | $I_{59},I_{60},I_{61}$ | Symbolic reduced forms, intersection duals, $\mu$ identities and homogeneous differential equation. Closed, period-normalized paths on the reduced curve |
| Five-point pentagon-bubble and two one-mass double boxes | $I_{37},I_{38}$, $I_{52},I_{53}$, $I_{56},I_{57},I_{58}$ | Sectorwise pairings, with the kinematic checks specified in §6 |

For five points the labels and pure master normalizations are those of Gehrmann, Henn and Lo Presti ([GHLP, arXiv:1807.09812](https://arxiv.org/abs/1807.09812)). We use the known canonical integrals and test their homogeneous cut equations. A cut equation in $\epsilon$-form controls the increase of weight under iterated integration. It does not determine the boundary constants of the full Laurent series. We make no independent all-orders purity claim from cut data alone.

The pentabox reduction itself is known from [Frellesvig et al., §15.1 and Appendix B.2](https://arxiv.org/abs/1901.11510). Sections 5.1–5.3 relate their conventions to GHLP, give the canonical-basis projectors, and construct dual periods on that reduced cut. The contour weights require the master periods at the chosen kinematics and regulator. Extracting coefficients directly from regulated leading singularities of the unreduced integrand remains open. In particular, the dual cocycles alone do not specify small-loop contours.

We assume generic external kinematics, distinct punctures and a generic regulator. Identities of rational functions apply away from their poles, with singular limits taken separately. Statements about $\epsilon=0$ concern limits or untwisted residues taken explicitly. The pentabox determinant insertion illustrates the distinction. Its regulated cut class is proportional to $-3I_{59}+I_{61}$ and is generically nonzero, yet every ordinary simple-pole evaluation at a transverse $\mu=0$ solution annihilates its numerator. Section 7 gives the precise local obstruction and its limits. The change of basis to the four-dimensional prescriptive numerators is open.

## 2. Reproduction

Run the following command from the directory containing this file.

```bash
bash run_all.sh
```

The scripts run serially and use Python 3, SymPy and mpmath. The checks were run with Python 3.10.19, SymPy 1.14.0 and mpmath 1.3.0. All data are local. The reference files in `ref_data/` include GHLP's `Atilde_W.txt`, the relevant terms of `pentabox_basis2.txt` in two JSON extracts, and `two_loop_masters.m` from the four-dimensional study [arXiv:2610.10672](https://arxiv.org/abs/2610.10672).

| Script | Calculation and output |
|---|---|
| `baikov_intersection.py` | Local series and iterated intersections, with self-tests |
| `01_baikov_derivation.py` | Measure and dimension shift, `out_01_baikov.json` |
| `02_four_point_double_box.py` | Four-point Gram, dual forms, reductions and residues, `out_02_4pt_doublebox.json` |
| `03_five_point_pentabox.py` | Rational kinematic examples and derivatives, `out_03_5pt_pentabox.json` |
| `04_subsectors_and_4d_limit.py` | Five-point subsector checks, `out_04_5pt_subsectors.json` |
| `05_symbolic_proofs_and_4d.py` | Symbolic logarithmic pairings and massless limit, `out_05_symbolic_proofs.json` |
| `06_1m_dbox_56_57_58.py` | Four-line arrangement at two points, `out_06_1m_dbox_56_58.json` |
| `07_independent_checks.py` | Interval periods, derivatives and ancillary counts, `out_07_independent_checks.json` |
| `08_pentabox_match.py` | Convention match, Gram, numerator and differential identities, `out_08_pentabox_match.json` |
| `09_closed_paths.py` | Twisted boundaries and independent contour integrals, `out_09_closed_paths.json` |

For the input conventions and the optional comparison with the original ancillary basis see [the reference notes](ref_data/README.md). For just the reduction and contour checks run `python3 08_pentabox_match.py` and `python3 09_closed_paths.py`. Neither needs previously generated JSON outputs.

## 3. Baikov measure and normalization

Let $E$ be the rank of the external momenta and $d=D-E$. Split each loop momentum into parallel and orthogonal parts. In $(+,-,-,-)$ signature set $M_{ab}=-\ell_a^\perp\cdot\ell_b^\perp$. For two loops the Schur complement gives
$$
G(p,\ell_1,\ell_2)=G(p)\det M,\qquad
d^d\ell_1^\perp d^d\ell_2^\perp
\ \longrightarrow\
\frac{\pi^{d-1/2}(\det M)^{(d-3)/2}}{\Gamma(d/2)\Gamma((d-1)/2)}
\,dM_{11}\,dM_{22}\,dM_{12}.
$$
The arrow denotes angular integration for invariant integrands, first on the Euclidean positive cone and then by analytic continuation. In terms of the full Gram determinant the Baikov power is $(D-L-E-1)/2$ and the external Gram power is $-(D-E-1)/2$. For $L=2$ the two pairs of powers are $(-1-\epsilon,\epsilon)$ at $E=3$ and $(-3/2-\epsilon,1/2+\epsilon)$ at $E=4$.

For a check, put $M_{11}=u$, $M_{12}=w$, $M_{22}=v+w^2/u$. The Jacobian is one and $\det M=uv$. Integrating the Gaussian $\exp(-a M_{11}-b M_{22}-2c M_{12})$ gives $\pi^d/(ab-c^2)^{d/2}$ and $\langle\det M\rangle=d(d-1)/(4(ab-c^2))$. At $(a,b,c)=(1.7,2.3,0.6)$ the largest relative error in the scalar and determinant quadratures in `01`, for $d=2,3,3.5,4,5$, is $5.12\times10^{-51}$ at 50 working digits.

Use a factor $1/(i\pi^{D/2})$ per loop and keep common scale factors fixed when shifting dimension. The ratio of angular normalizations gives
$$
I^D[\det M]=\frac{d(d-1)}4\,I^{D+2}[1].
$$
At five points $M=\mu$ measures the extra dimensions, and the factor is $\epsilon(2\epsilon+1)/2$. At four points $M=\widetilde\mu=yy^T+\mu$ includes a fourth physical direction $y$. The factor is $\epsilon(2\epsilon-1)/2$, and
$$
\det\widetilde\mu=y_1^2\mu_{22}+y_2^2\mu_{11}-2y_1y_2\mu_{12}+\det\mu.
$$
Thus $\mu=0$ at four points imposes rank at most one on $\widetilde\mu$, without setting every entry of $\widetilde\mu$ to zero.

## 4. Four-point double box

Write $p_{i\cdots j}=p_i+\cdots+p_j$, $s=p_{12}^2$ and $t=p_{23}^2$. Cut the negatives of the squares of
$$
k_1,\ k_1+p_1,\ k_1+p_{12},\ k_2,\ k_2+p_{12},\ k_2+p_{123},\ k_1-k_2 .
$$
With $x=z_8=-(k_1-p_4)^2$, $y=z_9=-(k_2+p_1)^2$ the external and full Gram determinants are
$$
G_3=-st(s+t)/4,\qquad B_{\rm db}=(s/16)xyQ,\qquad Q=xy-sx-sy-st .
$$
In particular
$$
\widetilde\mu_{11}=\frac{s(t+x)^2}{4t(s+t)},\quad
\widetilde\mu_{22}=\frac{s(t+y)^2}{4t(s+t)},\quad
\widetilde\mu_{12}=\frac{st^2+st(x+y)-(s+2t)xy}{4t(s+t)},\quad
\det\widetilde\mu=-\frac{xyQ}{4t(s+t)}.
$$
After moving the integer power into the forms, the twist is $[t(s+t)/(xyQ)]^\epsilon$ up to a kinematics-independent factor. For $f_1=\epsilon^4s^2t I_{\rm db}[1]$ and $f_2=\epsilon^4s^2 I_{\rm db}[x]$ the stripped forms are
$$
\begin{aligned}
\psi_1&=\frac{st\,dx\wedge dy}{xyQ}
 =-d\log(x/Q)\wedge d\log(y/(y+t)),\\
\psi_2&=\frac{s\,dx\wedge dy}{yQ}
 =d\log Q\wedge d\log((y-s)/y).
\end{aligned}
$$
These are the two top classes. At fixed $y$ the $x$ fiber has the three punctures $0,s(y+t)/(y-s),\infty$. Its rank-one beta integral leaves a four-punctured base $y=0,-t,s,\infty$ with two classes, as in [Frellesvig et al., §§11, 18.2, 19.3 and Appendix B.1](https://arxiv.org/abs/1901.11510). The two interior critical points have $x=y=(3s\pm\sqrt{9s^2+8st})/4$.

Throughout, the intersection matrix pairs the displayed representatives in the two opposite twists. With the convention of `baikov_intersection.py`, recursive intersections in `02` give
$$
C=\frac{1}{\epsilon^2}\begin{pmatrix}3&-1\\-1&0\end{pmatrix},\qquad
\Omega_1=-\epsilon^2\psi_2,\qquad \Omega_2=-\epsilon^2(\psi_1+3\psi_2).
$$
Here and below the right forms are $\Omega_J=\sum_L\psi_L(C^{-1})_{LJ}$. The critical-point evaluation agrees exactly at $(s,t,\epsilon)=(1,2,1/5),(1,5,3/7),(1,9,2/9)$.

The homogeneous cut equation is $d\vec f=\epsilon(a_s\,d\log s+a_t\,d\log t+a_u\,d\log(s+t))\vec f$, with
$$
a_s=\begin{pmatrix}-2&-2\\0&-2\end{pmatrix},\quad
a_t=\begin{pmatrix}-2&0\\1&1\end{pmatrix},\quad
a_u=\begin{pmatrix}2&2\\-1&-1\end{pmatrix}.
$$
Their sum is $-2\mathbf1_2$, the connection is flat, and these matrices agree with the massless limit of GHLP's 52–53 block. For an independent check, `07` integrates $x$ from $0$ to $s(y+t)/(y-s)$ by beta continuation and uses $s/y\in[0,1]$. At $(s,t,\epsilon)=(2.3,3.7,1/7)$ central differences with step $10^{-12}$ give maximum errors $7.16\times10^{-26}$ and $1.22\times10^{-27}$ for $s,t$, respectively, dividing each component's absolute residual by its period magnitude.

For clarity let $(F_1,F_2)=(f_1,f_2)/\epsilon^4$. The extra-dimensional reductions below are on the seven-propagator cut. Each row gives the coefficients of $(F_1,F_2)$.

| Insertion | $F_1$ | $F_2$ |
|---|---|---|
| $s^2 I_{\rm db}[\widetilde\mu_{11}]$ or $s^2 I_{\rm db}[\widetilde\mu_{22}]$ | $\frac{s(\epsilon s+2\epsilon t-t)}{4t(2\epsilon-1)(s+t)}$ | $\frac{s(3\epsilon s+4\epsilon t-t)}{4t(2\epsilon-1)(s+t)}$ |
| $s^2 I_{\rm db}[\widetilde\mu_{12}]$ | $-\frac{s^2}{8t(s+t)}$ | $-\frac{s(3s+2t)}{8t(s+t)}$ |
| $s I_{\rm db}[\det\widetilde\mu]$ | $\frac{\epsilon s((3\epsilon-1)s+(2\epsilon-1)t)}{8t(2\epsilon-1)^2(s+t)}$ | $\frac{\epsilon s((9\epsilon-3)s+(8\epsilon-3)t)}{8t(2\epsilon-1)^2(s+t)}$ |

## 5. Five-point pentabox

Use $v_i=(p_i+p_{i+1})^2$ cyclically. Set the GHLP reference scale to one and suppress their common $e^{2\gamma_E\epsilon}$ throughout. Following [GHLP, Eq. (3.1)](https://arxiv.org/pdf/1807.09812#page=7), take $z_1,\ldots,z_8$ to be the negatives of the squares of
$$
k_1,\ k_1+p_1,\ k_1+p_{12},\ k_1+p_{123},\quad k_2,\ k_2+p_{123},\ k_2+p_{1234},\ k_1-k_2.
$$
Set these eight variables to zero. The remaining scalar products are represented by
$$
z=z_9=-(k_1+p_{1234})^2,\qquad x=z_{10}=-(k_2+p_1)^2,\qquad y=z_{11}=-(k_2+p_{12})^2 .
$$
Define
$$
\begin{aligned}
q(z)&=Az^2+Bz+C_q,\qquad A=v_1+v_2-v_4,\\
B&=-v_1v_2+v_1v_5+v_2v_3-v_3v_4-v_4v_5,\qquad C_q=-v_3v_4v_5,\\
\Delta_5&=B^2-4AC_q=16G(p_1,\ldots,p_4),\qquad S^2=\Delta_5,\qquad
r_\pm=\frac{-B\pm S}{2A}.
\end{aligned}
$$
Here $\Delta_5$ equals the Gram discriminant of [GHLP, Eq. (2.3)](https://arxiv.org/pdf/1807.09812#page=5). Take $S>0$ at the real examples below. The signs label algebraic roots independently of their order on the real line.

### 5.1 Known one-variable reduction and conventions

[Frellesvig et al., arXiv:1901.11510v2, §15.1, Eqs. (15.2)–(15.12)](https://arxiv.org/pdf/1901.11510#page=66) already obtain the massless planar pentabox maximal cut as a one-variable twisted cohomology with three masters. They use a monomial basis. [Appendix B.2, Eqs. (B.16)–(B.19)](https://arxiv.org/pdf/1901.11510#page=106) carries out the three-to-one reduction by iterative intersections. We use the following dictionary to fix conventions for the canonical basis.

Let primes denote their labels. Choose $(p'_1,\ldots,p'_5)=(p_4,p_5,p_1,p_2,p_3)$ and $(k'_1,k'_2)=(k_2+p_{123},k_1+p_{123})$. Then
$$
(D'_1,\ldots,D'_8)=-(z_6,z_7,z_5,z_8,z_1,z_2,z_3,z_4),\qquad
(z',D'_{10},D'_{11})=-(z_9,x,y).
$$
Here $z'=D'_9$. They use dot products, so
$$
(v'_{12},v'_{23},v'_{34},v'_{45},v'_{15})=\tfrac12(v_4,v_5,v_1,v_2,v_3).
$$
Consequently $a+z'=v_4-z$ and $b+ez'+f(z')^2=-q(z)/2$ in their Eq. (15.4). Their powers $\alpha=D/2-3=-1-\epsilon$ and $\beta=2-D/2=\epsilon$ give the same punctures and exponents as
$$
u_{\rm eff}(z)\ \propto\ [z(z-r_+)(z-r_-)]^{-1-\epsilon}(z-v_4)^{\epsilon}.
$$
Here $\propto$ allows a $z$-independent factor. The discriminant $e^2-4bf$ is $\Delta_5/4$. Under the sign change of variable their punctures become $0,v_4,r_+,r_-,\infty$. The polynomial inside the power in their Eq. (B.17) becomes $\Delta_5\det\mu$.

**Schur complement and moments.** For use with numerator insertions, the following calculation keeps the kinematic factors. Write $G_p=(p_i\cdot p_j)_{1\le i,j\le4}$ and let $u_a$ be the column with entries $k_a\cdot p_i$. On this cut $k_a\cdot k_b=0$ and $\mu_{ab}=u_a^T G_p^{-1}u_b$. In particular
$$
2u_1=(0,-v_1,v_1-v_4,v_4-z)^T,\quad
2u_2=(-x,x-y-v_1,y+v_1-v_4,v_4)^T,\quad
m=\mu_{11}=-\frac{v_1v_2}{\Delta_5}q(z).
$$
For $w=(x,y)^T$, set $F=\det\mu=\delta+(w-w_*)^T A_{\rm in}(w-w_*)$. Direct expansion gives
$$
\begin{aligned}
w_*&=\frac{1}{2(z-v_4)}
\begin{pmatrix}(v_4-v_2)z+v_4v_5\\(v_4-v_1)z+v_4v_3\end{pmatrix},\\
\det A_{\rm in}&=\frac{v_4 z(z-v_4)m}{4\Delta_5},\qquad
\delta=\Delta_{\rm in}=\frac{v_4 z m}{4(z-v_4)},\qquad
\mu_{12}(w_*)=-\frac{v_4m}{2(z-v_4)} .
\end{aligned}
$$
One detail matters when using Appendix B.2 for numerators. In [Eqs. (B.23) and (B.24) of v2](https://arxiv.org/pdf/1901.11510v2#page=107) the two printed right-hand sides become $-y_*$ and $-x_*$, respectively. In the variable order $(D'_{10},D'_{11})$ of (B.16) the stationary point of (B.17) is $(-x_*,-y_*)$. We use the latter order. Script `08` verifies both substitutions and the two stationary equations. This ordering detail leaves the scalar cut and its rank unchanged.

Away from the punctures the two-dimensional quadratic fiber gives a factor proportional to $(\det A_{\rm in})^{-1/2}\delta^{-1/2-\epsilon}$, by translation and linear rescaling of $F^{-3/2-\epsilon}$. Absorb the constant phase, angular and numerical factors in a common cut normalization. We take the rational measure to be
$$
h(z)=\frac{16}{S v_4 z m}=-\frac{16S}{v_1v_2v_4 z q(z)}.
$$
Indeed $16h^2(\det G_p)^2\det A_{\rm in}\,\delta=1$. This fixes the magnitude up to the stated numerical convention, with the displayed sign fixing orientation. The remaining twist and the form for a numerator $N$ are
$$
u(z)=\delta^{-\epsilon}
=\left[K\,\frac{z(z-r_+)(z-r_-)}{z-v_4}\right]^{-\epsilon},\quad
K=-\frac{v_1v_2v_4 A}{4\Delta_5},\qquad
\phi_N=h(z)\,\overline N(z)\,dz .
$$
The bar is the normalized fiber average. Thus the integer poles of $u_{\rm eff}$ are now in the form. Periods of $\phi_N$ use only $u$ as the loading.

For $\xi=w-w_*$ and $\gamma=-3/2-\epsilon$, integrating derivatives of $F^{\gamma+1}$ and $\xi_iF^{\gamma+1}$ on the regularized fiber gives
$$
\overline\xi=0,\qquad
2(\gamma+1)\overline{\xi\xi^T}A_{\rm in}=-\overline F\,\mathbf1_2 .
$$
Taking the trace and using $\overline F=\delta+\operatorname{tr}(\overline{\xi\xi^T}A_{\rm in})$ yields
$$
\overline{\xi\xi^T}=\frac{\delta}{2\epsilon-1}A_{\rm in}^{-1},\qquad
\overline{\det\mu}=\frac{2\epsilon+1}{2\epsilon-1}\delta .
$$
These rules suffice through degree two in $x,y$. The reduced space is $X=\mathbb P^1\setminus\{0,r_+,r_-,v_4,\infty\}$. For a nontrivial rank-one local system it has $\dim H^1=3$, for example by retracting to four circles with a common vertex and a rank-one boundary map. We work on this reduced space. The reduction and rank are prior results. The application here is to evaluate **the GHLP intersection matrix, dual logarithmic forms and $\mu$-insertion identities** in this convention.

### 5.2 Dual cocycles, insertion identities and closed paths

**Intersection duals.** Denote the reduced representatives of $I_{59},I_{60},I_{61}$ with their common $\epsilon^4$ removed by $\psi_K$. To check the normalization, define $V=v_1v_2v_4$ and
$$
D_\pm=\tfrac14(v_1v_5-v_2v_3+v_3v_4-v_4v_5\pm v_1v_2).
$$
On the eight-propagator cut the stripped numerators in `ref_data/ghlp_pentabox_top.json` simplify to
$$
\begin{aligned}
N_{59}&=(V/S)\,z\big[(v_1-v_3-v_4)x+D_+\big],\\
N_{60}&=Vz,\\
N_{61}&=(V/S)\big[v_3(v_4-z)x+D_-z\big].
\end{aligned}
$$
They have degree at most one in the fiber variables, so $\psi_K=h(z)N_K(z,x_*)\,dz$. In particular $v_3(v_4-z)x_*+D_-z=(Bz+2C_q)/4$. This gives
$$
\psi_{59}=4\,d\log q-8\,d\log(z-v_4),\qquad
\psi_{60}=-16S\,\frac{dz}{q},\qquad
\psi_{61}=4\,d\log q-8\,d\log z .
$$
Script `08` checks the three numerators before averaging and all three rational form identities symbolically modulo $S^2-\Delta_5$, as well as the polynomial and connection comparisons in §5.1. The residues are

| Form | $0$ | $r_+$ | $r_-$ | $v_4$ | $\infty$ |
|---|---:|---:|---:|---:|---:|
| $\omega=d\log u$ | $-\epsilon$ | $-\epsilon$ | $-\epsilon$ | $\epsilon$ | $2\epsilon$ |
| $\psi_{59}$ | 0 | 4 | 4 | −8 | 0 |
| $\psi_{60}$ | 0 | −16 | 16 | 0 | 0 |
| $\psi_{61}$ | −8 | 4 | 4 | 0 | 0 |

For logarithmic forms the local primitive in the left twist has constant term $\mathrm{Res}_p\phi/\mathrm{Res}_p\omega$. Hence
$$
\langle\phi\mid\eta\rangle_\omega=
\sum_{p}\frac{\mathrm{Res}_p\phi\,\mathrm{Res}_p\eta}{\mathrm{Res}_p\omega},
\qquad
C=\frac{32}{\epsilon}
\begin{pmatrix}1&0&-1\\0&-16&0\\-1&0&-3\end{pmatrix}.
$$
The sum includes infinity. Multiplication by $C^{-1}$ gives the following representatives in $H^1(X,\nabla_{-\omega})$.
$$
\begin{aligned}
\Omega_{59}&=\frac{\epsilon}{16}\,d\log\frac{z(z-r_+)(z-r_-)}{(z-v_4)^3}
 \ \equiv\ -\frac{\epsilon}{8}\,d\log(z-v_4),\\
\Omega_{60}&=\frac{\epsilon}{32}\,d\log\frac{z-r_+}{z-r_-},\\
\Omega_{61}&=\frac{\epsilon}{16}\,d\log\frac{z(z-v_4)}{(z-r_+)(z-r_-)}
 \ \equiv\ \frac{\epsilon}{8}\,d\log z .
\end{aligned}
$$
The differences in the first and third lines are $-\omega/16$ and $+\omega/16$, respectively, exact for the right twist. Script `05` verifies $\langle\psi_K\mid\Omega_J\rangle_\omega=\delta_{KJ}$ with the roots kept symbolic.

**Insertion identities.** Here $I_{\rm pb}^D[N]$ has the normalization of §3 and no extra $\epsilon^4$. The GHLP $I_J$ now include $\epsilon^4$. Write $\mathcal M_3=(-3I_{59}+I_{61})/4$. On this cut,
$$
\begin{aligned}
\epsilon^4 v_4 S\, I_{\rm pb}^D[\mu_{11}]&=-(I_{59}+I_{61}),\\
\epsilon^4 v_4 S\, I_{\rm pb}^D[\mu_{12}]&=I_{59}-I_{61},\\
\epsilon^4(2\epsilon-1)S\,I_{\rm pb}^D[\det\mu]&=(2\epsilon+1)\mathcal M_3,\\
\epsilon^5(2\epsilon-1)S\,I_{\rm pb}^{D+2}[1]&=2\mathcal M_3 .
\end{aligned}
$$
For instance $v_4 S\phi_{\mu_{11}}=16\,dz/z$ differs from $-(\psi_{59}+\psi_{61})$ by $-8\omega/\epsilon$. Also $v_4 S\phi_{\mu_{12}}=\psi_{59}-\psi_{61}$. For the determinant,
$$
S\phi_{\det\mu}=\frac{2\epsilon+1}{2\epsilon-1}\frac{4\,dz}{z-v_4},\qquad
\frac{-3\psi_{59}+\psi_{61}}4
=\frac{4\,dz}{z-v_4}+\nabla_\omega(2/\epsilon).
$$
The last power of $\epsilon$ in the shifted-scalar identity follows from $I_{\rm pb}^D[\det\mu]=\epsilon(2\epsilon+1)I_{\rm pb}^{D+2}[1]/2$. In particular the pole location of a **representative** does not define a cycle or an invariant support of its class.

With $\mathcal M_1=I_{60}$ and $\mathcal M_2=(I_{61}-I_{59})/2$ the stripped basis has
$$
C_{\mathcal M}=\frac1\epsilon
\begin{pmatrix}-512&0&0\\0&0&16\\0&16&24\end{pmatrix},
\qquad
\Omega_{\mathcal M_3}=\frac{\epsilon}{4}d\log\frac{z-v_4}{z}.
$$
For a logarithmic one-form with finite residues $(c_0,c_+,c_-,c_v)$ in table order, the three coefficients in this stripped basis are
$$
\left(\frac{c_- - c_+}{32},\ -\frac{2c_0-c_--c_+}{8},\ \frac{c_0+c_v}{4}\right).
$$

**Closed cycles on the reduced curve.** A loaded path carries a horizontal section of $\nabla_{-\omega}$, locally a constant multiple of a branch of $u$, for integration against $\phi$. We use complex coefficients in $H_1(X,\ker\nabla_{-\omega})$ at fixed kinematics and regulator. On the real chamber used for the numerical checks, put the finite punctures in **path order**
$$
(p_0,p_1,p_2,p_3)=(v_4,r_+,0,r_-),\qquad p_0<p_1<p_2<p_3,
\qquad \alpha=(\epsilon,-\epsilon,-\epsilon,-\epsilon).
$$
Write $m_j=\exp(2\pi i\alpha_j)$. At infinity $m_\infty=\exp(4\pi i\epsilon)$. Assume these monodromies differ from one. On interval $i$ choose the loading
$$
u_i(z)=|K|^{-\epsilon}
\prod_{j\le i}(z-p_j)^{\alpha_j}
\prod_{j>i}(p_j-z)^{\alpha_j}
$$
with real logs of positive bases there and analytic continuation along each path. This fixes the constant multiplier on each interval, including any phase from replacing $K$ by $|K|$ and taking positive bases. A new nonzero constant loading on each row just rescales that row and the corresponding inverse column.

Take $a_i=p_i+\rho_i$ and $b_i=p_{i+1}-\rho_{i+1}$ for small disjoint endpoint disks. Denote by $L_j(t)$ the counterclockwise circle about $p_j$ starting at $t$ with the interval loading at $t$. Its twisted boundary is $(m_j-1)[t]$, where $[t]$ includes the starting load. In particular **neither the loop about $v_4$ nor the loop about $0$ closes**. Use the regularization of [Mizera, §4.1, Eq. (4.5)](https://arxiv.org/pdf/1706.08527#page=24) on each adjacent interval. For $i=0,1,2$ take the chains
$$
T_i=\frac{L_i(a_i)}{m_i-1}
      +[a_i,b_i]
      -\frac{L_{i+1}(b_i)}{m_{i+1}-1}.
$$
The interval is oriented from left to right. The boundary is $[a_i]+([b_i]-[a_i])-[b_i]=0$. These are ordinary compact chains with local coefficients. Their classes are unchanged by varying the radii within the disjoint disks. Branches on the circles must be continued through the full turn.

**Period normalization.** Set $\Pi_{iK}=\int_{T_i}u\psi_K$ with columns ordered $59,60,61$. The following formula specifies the weights by convergent integrals near the regulator origin. For one interval $(a,b)=(p_i,p_{i+1})$, let $R_a,R_b$ be the residues of $\psi_K$, $\ell=(b-a)/2$, and define
$$
g_a(t)=t^{-\alpha_i}u_i(a+t)\frac{\psi_K}{dz}(a+t),\qquad
g_b(t)=t^{-\alpha_{i+1}}u_i(b-t)\frac{\psi_K}{dz}(b-t).
$$
Let $A_a=\lim_{t\to0}t g_a(t)$ and $A_b=\lim_{t\to0}t g_b(t)$. For $j=a,b$ use $\alpha_a=\alpha_i,\ \alpha_b=\alpha_{i+1}$. Then
$$
\Pi_{iK}=\sum_{j=a,b}\left[
\int_0^\ell t^{\alpha_j}\left(g_j(t)-\frac{A_j}{t}\right)dt
+\frac{A_j\ell^{\alpha_j}}{\alpha_j}\right].
$$
The subtracted integrals converge for $\Re\alpha_j>-1$. Indeed the cap of $t^{\alpha_j-1}dt$ contributes the local primitive $\rho_j^{\alpha_j}/\alpha_j$ with the indicated endpoint orientation, cancelling the cutoff term in the straight segment. The regular remainder on the shrinking cap tends to zero. At the right endpoint the reversed integration limits cancel the sign of $dz=-dt$, and the pole $R_b/(z-b)=-R_b/t$ contributes with a minus sign.

As $\epsilon\to0$, $(A_a,A_b)\to(R_a,-R_b)$. Thus the residue table gives
$$
L=\lim_{\epsilon\to0}\epsilon\Pi=
\begin{pmatrix}-4&-16&4\\-4&16&-12\\4&16&12\end{pmatrix},
\qquad \det L=-2048 .
$$
Since the subtracted integrals are regular at the origin, $\Pi$ is invertible in a punctured neighborhood of $\epsilon=0$ and generically by analytic continuation. With the paths and loadings continued from this chamber, wherever $\Pi$ is invertible the **period-dual cycles** are
$$
\boxed{\displaystyle
\Gamma_J(v,\epsilon)=\sum_{i=0}^2(\Pi^{-1})_{Ji}\,T_i,\qquad
\int_{\Gamma_J}u\psi_K=\delta_{JK}.}
$$
For a reduced class $[\phi]$ the resulting period equals $\langle\phi\mid\Omega_J\rangle_\omega$ by expansion in the three $\psi_K$, since $\int_{\Gamma_J}d(u f)=0$ for a single-valued primitive factor $f$. Restoring a common normalization of all forms requires its reciprocal on the cycles. This is a **pointwise** duality. The $\Gamma_J$ have period-dependent coefficients and need not be flat as kinematics vary. This construction does not give local residue contours or an explicit lift through the original quadratic fiber.

**Relation to ordinary residues.** Write $s_j=\alpha_j/\epsilon$ and $b_j=\operatorname{Res}_{p_j}\phi$ in path order for a fixed logarithmic form. Its $i$th interval period has coefficient $b_i/s_i-b_{i+1}/s_{i+1}$ at order $1/\epsilon$. Applying $L^{-1}$ to these three differences gives, in master order,
$$
\left(-\frac{c_v}{8}+\frac{c_\infty}{16},\quad
\frac{c_- - c_+}{32},\quad
-\frac{c_0}{8}-\frac{c_\infty}{16}\right),
\qquad c_\infty=-(c_v+c_++c_0+c_-).
$$
Here $(b_0,b_1,b_2,b_3)=(c_v,c_+,c_0,c_-)$. This agrees with the cocycle pairing, including infinity. Restricted to the three $\psi_K$ the $c_\infty$ terms vanish, which explains the simple residue tests at leading order. They matter, for example, for $4\,dz/(z-v_4)$, where the result is $(-3/4,0,1/4)$. These limits concern periods and do not make isolated loops into twisted cycles.

**What happens to the loop difference?** The two root loops with the same initial loading at a common base point have equal boundary, so their difference closes. A difference of circles based at different points has boundary terms in different fibers. For example, base both loops between $r_+$ and $0$ and pass above $0$ on the way to $r_-$. Write $m=e^{-2\pi i\epsilon}$. The returning stems have $m$ times the outgoing load. Dividing the difference by $m-1$ therefore gives the regularized joining path.

For the upper detour $P$ from the left of $0$ to its right, continuation of $(-z)^{-\epsilon}$ gives the multiplier $c=e^{i\pi\epsilon}$. If $U_-,U_+$ are circles about $0$ starting on the negative and positive sides with the respective interval branches, conjugating $U_+$ by $P$ gives $U_-=(1-m)P+cU_+$ in loaded chains modulo boundaries. Thus the two caps at $0$ in $T_1+cT_2$ combine to $P$. With unit leading normalization the root-loop difference represents
$$
-\frac{L_+-L_-}{64\pi i}
=-\frac{m-1}{64\pi i}\left(T_1+e^{i\pi\epsilon}T_2\right)
$$
in twisted homology, where $L_\pm$ now include their stems. Its leading weights are $\epsilon(0,1,1)/32$, in agreement with row $60$ of $\epsilon L^{-1}$. For real $\epsilon$ the two interval periods on $\psi_{59}$ are real with leading terms $-4/\epsilon$ and $4/\epsilon$. The respective weights are $\epsilon(1-i\pi\epsilon)/32+O(\epsilon^3)$ and $\epsilon/32+O(\epsilon^3)$. Thus the imaginary part of the loop difference's normalized period on $\psi_{59}$ is $\pi\epsilon/8+O(\epsilon^2)$. It fails the duality test already at first order.

At the real point in §5.3 with $\epsilon=1/7$, this period is approximately $0.0269344+0.0716546\,i$. For comparison, the three dual cycles at this point use the following weights in columns $T_0,T_1,T_2$ and rows $59,60,61$, rounded here to eight decimal places.
$$
\Pi^{-1}\simeq
\begin{pmatrix}
-0.03174714 & -0.02714434 & -0.01511122\\
-0.00132601 & 0.00554684 & 0.00462140\\
0.01209183 & 0.00174872 & 0.00703727
\end{pmatrix}.
$$

### 5.3 Exact and numerical checks

**Dependence on the kinematics.** For this calculation use the residue-table order $P=(0,r_+,r_-,v_4)$, $\sigma=(-1,-1,-1,1)$ and $D_a=dz/(z-P_a)$. Thus $\sum_a\sigma_aD_a=\omega/\epsilon\equiv0$. For any kinematic variation $\partial$, add $\nabla_\omega((\partial P_a)/(z-P_a))$ to the derivative to cancel the double pole. This gives
$$
[(\partial+\partial\log u)D_a]
=\epsilon\left[-(\partial\log K)D_a
+\sum_{b\ne a}\sigma_b\,\partial\log(P_a-P_b)(D_a-D_b)\right].
$$
The brackets denote cohomology classes. In [GHLP's notation, Eqs. (4.3)–(4.9)](https://arxiv.org/pdf/1807.09812#page=10), $W_{31}=S$ on our sheet. The relevant identities are
$$
\begin{aligned}
r_+r_-&=W_3W_4W_5/W_{16}, & r_+/r_-&=W_{30},\\
(r_+-v_4)(r_--v_4)&=W_4W_{18}W_{19}/W_{16},&
\frac{r_+-v_4}{r_--v_4}&=\frac{W_{30}}{W_{27}W_{28}},\\
r_+-r_-&=-W_{31}/W_{16},&
K&=\frac{W_1W_2W_4W_{16}}{4W_{31}^2}.
\end{aligned}
$$
Script `08` checks these identities modulo $S^2-\Delta_5$. Applying the derivative to the three residue rows and eliminating $\sum_a\sigma_aD_a$ gives the homogeneous connection $\epsilon\,d\widetilde A$. All nine entries agree symbolically, coefficient by coefficient in $d\log W_i$, with the 59–61 block of `Atilde_W.txt`.

**Independent checks at points.** Script `03` differentiates the Gram reduction and the canonical numerators in each of the five $v_j$ directions and projects onto the dual cocycles. All $3\times5\times9=135$ differences from the GHLP 59–61 block vanish as rational functions of $\epsilon$ **at the following three points**.

| Seed | $(v_1,v_2,v_3,v_4,v_5)$ |
|---:|---|
| 0 | $(1,1,-5/3,5,-2/3)$ |
| 1 | $(-3,-9,-24/7,-6,-3/7)$ |
| 2 | $(-5,-14,69/5,-20,16/5)$ |

At $v=(-3.1,-8.9,-3.5,-6.1,-0.45)$, script `07` uses endpoint subtraction with 45 working digits and $\epsilon=1/7$. For $\partial_{v_j}\Pi=\epsilon\Pi(\partial_{v_j}\widetilde A)^T$, central differences of step $10^{-10}$ for the periods and $10^{-15}$ for the GHLP logarithms give maxima from $2.48\times10^{-21}$ to $3.92\times10^{-20}$ across the five directions, with each entry scaled by $\max(1,|\text{predicted entry}|)$. Here $\Pi$ uses the transported interval classes $T_i$ before multiplication by $\Pi^{-1}$. For $\epsilon=10^{-5}$ the maximum absolute entry of $\epsilon\Pi-L$ is $7.21\times10^{-4}$.

For the real loadings above define the symmetric tridiagonal matrix $H$ by $H_{ii}=\cot(\pi\alpha_i)+\cot(\pi\alpha_{i+1})$ and $H_{i,i+1}=-\csc(\pi\alpha_{i+1})$. With this fixed sign convention, the twisted period check (compare [Duhr et al., Eq. (3.15)](https://arxiv.org/pdf/2408.04904#page=11))
$$
-\pi^{-1}\Pi(\epsilon)^T H^{-1}\Pi(-\epsilon)=C
$$
has maximum absolute residual $5.76\times10^{-29}$ at $1/7$.

**Independent contour check.** At the same $v$, `09` computes weights $W$ by inverting the endpoint-subtracted periods at 50 working digits. Using the unrounded weights for comparison, it separately computes $Q_{iK}$ by integrating the truncated segments and both circles, tracking the local log as $\log\rho_j+i\theta$ for $0\le\theta\le2\pi$. The table gives the largest absolute entry of $WQ-\mathbf1_3$. Each segment is split in half. $n$ is the Gauss–Legendre order per half and per circle. Each radius is the indicated fraction of the nearest puncture distance.

| $n$ | Radius fraction | $\epsilon=1/7$ | $\epsilon=1/7+i/20$ |
|---:|---:|---:|---:|
| 32 | $1/4$ | $6.41\times10^{-12}$ | $6.38\times10^{-12}$ |
| 80 | $1/4$ | $1.04\times10^{-29}$ | $1.03\times10^{-29}$ |
| 80 | $1/6$ | $8.85\times10^{-30}$ | $9.38\times10^{-30}$ |

The same test integrates the exact form $\omega=\nabla_\omega 1$. It projects $v_4 S\phi_{\mu_{11}}$ and $v_4 S\phi_{\mu_{12}}$ onto $(-1,0,-1)^T$ and $(1,0,-1)^T$, respectively, and $4\,dz/(z-v_4)$ onto $(-3/4,0,1/4)^T$. The largest absolute error across these three projections, both regulators and both radii at order 80 is $1.88\times10^{-29}$.

Script `09` also integrates the two root loops of §5.2 directly with their stems and the upper semicircle about zero, using $q$ and $q'$ in the three forms. At order 80 and radius fraction $1/4$, the largest differences from the combination of interval periods in §5.2 are $1.02\times10^{-31}$ and $1.20\times10^{-31}$ for the real and complex regulators, respectively. As a check of the first-order term, the imaginary part of the normalized loop difference on $\psi_{59}$ divided by $\epsilon$ is $0.39341175$ at $10^{-3}$ and $0.39270621$ at $10^{-5}$, approaching $\pi/8\simeq0.39269908$. The weights, period matrices and residuals are in `out_09_closed_paths.json`.

## 6. Selected five-point subsectors

All comparisons below are within the indicated maximal-cut block. Each binary tuple records which of $z_1,\ldots,z_8$ are cut. No separation across sectors is assumed. For the first two examples `04` uses seed 3, $v=(-7,-5,175/11,-21,210/11)$ and $S=945/11$.

1. **Pentagon-bubble, 37–38** $(1,1,1,1,0,0,1,1)$. Here $I_{\rm pbub}$ uses the propagator powers $(1,1,1,1,0,0,2,1)$ before the numerator. The bubble with this doubled propagator contributes a factor proportional to $z^{-1-\epsilon}$. The full one-variable weight is proportional to $[z(z-r_+)(z-r_-)]^{-1-\epsilon}$. After shifting integer powers and stripping $\epsilon^3$, the residue rows in order $(0,r_+,r_-,\infty)$ are $(1,-1/2,-1/2,0)$ and $(0,-1,1,0)$. Their pairing is $\operatorname{diag}(-3/(2\epsilon),-2/\epsilon)$. The form $dz/z$ projects to $(2/3,0)$, giving $\epsilon^3 S I_{\rm pbub}[\mu_{11}]=(2/3)I_{37}$ in this sector's conventions. The right duals are $-2\epsilon\psi_{37}/3$ and $-\epsilon\psi_{38}/2$. The homogeneous equation matches all five derivatives at seed 3.

2. **One-mass double box, 52–53** $(1,1,0,1,1,1,1,1)$. Group $p_2+p_3$ into the massive leg and use $s=v_4,\ t=v_5,\ M^2=v_2$. With $x=z_9,y=z_{10}$ the reduced Gram polynomial is proportional to $xyQ_M$, where $Q_M=xy+(M^2-s)x-sy-st$. The stripped forms are $st\,dx\wedge dy/(xyQ_M)$ and $s\,dx\wedge dy/(xQ_M)$. The first has the logarithmic form of $\psi_1$ in §4 with $Q_M$ in place of $Q$. The second equals $-d\log Q_M\wedge d\log((x-s)/x)$. The intersection matrix at seed 3 equals the one in §4, so the same dual formulas hold with $(1,2)$ replaced by $(52,53)$. All five derivatives match the GHLP 52–53 block there. Its $M^2=0$ limit agrees with the four-point system.

3. **One-mass double box, 56–58** $(1,1,1,0,1,1,1,1)$. After integrating $z_{10},z_{11}$ the two examples in `06` have a four-line arrangement in $(z_4,z_9)$ with weight proportional to $(L_0L_1L_2)^{-1-\epsilon} L_3^\epsilon$. The lines are given explicitly in `out_06_1m_dbox_56_58.json`. Writing $\det A_{\rm in}=c_A L_0L_1L_2L_3$ and $\delta=c_\delta L_0L_1L_2/L_3$, the rational measure includes $1/(|\det G_p|\sqrt{|c_A c_\delta|})$ on the chosen real branch. At seed 3 and seed 4 ($v=(1,7,17,2,12/5)$, $S=438/5$), respectively, this factor is $704/7$ and $11680$ in the stored line normalizations. The logarithmic pairing at the two points is
$$
C_{56:58}=\left(\frac{64}{\epsilon}\right)^2
 \begin{pmatrix}3&-1&0\\-1&0&0\\0&0&-1/16\end{pmatrix}.
$$
The calculation sums products of the two-form residues over intersections of two lines, including the line at infinity, divided by the corresponding products of twist exponents. The JSON lists the dual coefficients on $d\log L_i\wedge d\log L_j$. For example $\Omega_{56}$ is $-\epsilon^2 d\log L_1\wedge d\log L_2/64$ at seed 3 with the given order. Complementary 50-digit critical-point checks give maximum absolute errors $4.79\times10^{-46}$ and $9.31\times10^{-45}$ for $\epsilon^2 C_{56:58}$. The maximum absolute differences between the localized logarithmic derivative matrices and the five GHLP derivatives are $6.09\times10^{-49}$ and $4.42\times10^{-47}$ respectively. This is a numerical comparison of the localized matrices. The script does not establish a full symbolic differential equation for this sector.

## 7. What local residues test in four dimensions

Two different operations enter the comparison. The following arguments concern the pentabox on the eight-propagator cut.

**Twisted boundary.** At a smooth point of $F=\det\mu=0$, take $F$ as a normal coordinate. A positive meridian has multiplier
$$
m_F=\exp(2\pi i(-3/2-\epsilon))=-e^{-2\pi i\epsilon}.
$$
A torus loaded by one branch needs trivial holonomy on **each** generator for its top-dimensional chain to close. In particular, cutting it open along a generator winding once around $F=0$ gives opposite faces whose coefficients differ by $m_F$. This excludes that local Cauchy torus at generic $\epsilon$, even at $\epsilon=0$ for unit winding. For a generator of winding $k$ the test is $m_F^k=1$.

At the singular point $\mu=0$ one can also check the usual product torus directly. If $|\mu_{11}\mu_{22}|>|\mu_{12}|^2$, the first two coordinate circles have winding one in $F$. If the inequality is reversed, the third has winding two. Equality makes the torus meet the divisor. Thus generic monodromy obstructs both product tori. This argument concerns individual loaded tori and allows combinations with cancelling boundaries such as §5.2. The reduced monodromy at infinity is $e^{4\pi i\epsilon}$, generally distinct from the smooth meridian multiplier.

**Simple poles after removing the twist.** For a transverse zero of $(\mu_{11},\mu_{22},\mu_{12})$, write $J=\det\partial(\mu_{11},\mu_{22},\mu_{12})/\partial(z,x,y)$. For a holomorphic numerator $N$, the normalized residue of
$$
\frac{N\,dz\wedge dx\wedge dy}{\mu_{11}\mu_{22}\mu_{12}}
$$
is $N/J$ at the zero, by change of local coordinates. It vanishes on the ideal generated by $\mu_{11},\mu_{22},\mu_{12}$, hence on $\det\mu$. This is a statement about ordinary simple poles. Derivative residues with higher poles can probe Taylor coefficients. Stripping a branch factor does not commute in general with quotienting by $\nabla_\omega$.

**Four-dimensional solutions.** For the solution count, $\mu_{11}=0$ forces $z=r_+$ or $r_-$. In $Y=(x+v_5,y+v_3)^T$ write $\mu_{22}=Y^T H_2Y$ and $\mu_{12}=z/2+\ell^T Y$. The Gram calculation gives $\det H_2=-v_4^2/(4\Delta_5)$. Over the complex numbers the conic splits into two distinct lines through $Y=0$. Since $A_{\rm in}=mH_2-\ell\ell^T$, the determinant formula in §5.1 gives
$$
m-\ell^T H_2^{-1}\ell=\frac{\det A_{\rm in}}{m\det H_2}
=-\frac{z(z-v_4)}{v_4}
$$
as a rational identity before taking $m\to0$. At either root, $\ell^T H_2^{-1}\ell\ne0$, so the linear part of $\mu_{12}$ is nonzero along each of the two null lines. The affine equation $\mu_{12}=0$ misses the crossing since $z\ne0$ and meets each line transversely. Both roots of $q$ are simple. Script `03` finds four solutions with nonzero $J$ at each of seeds 0–2 and rank three for the four-by-three table of the unshifted GHLP numerator evaluations divided by $J$. In particular **$z=0$ is an additional puncture of the reduction**. The four solutions project only to $r_+,r_-$. The representative for $\phi_{\det\mu}$ has zero ordinary residues at $0,r_+,r_-$ and poles at $v_4,\infty$. Its nonzero class, calculated in §5.2, shows exactly what evaluation at $\mu=0$ loses.

**Comparison with the four-dimensional record.** For the double box define $\psi_{\det\widetilde\mu}=\det\widetilde\mu\,dx\wedge dy/(xyQ)$, the form for $s I_{\rm db}[\det\widetilde\mu]$. The ordered residue tests in `02` at $(x,y)=(0,0),(\infty,s),(-t,0),(0,-t)$ give respectively $(-1,0,0),(0,-1,0),(1,-1,0),(1,0,0)$ on $(\psi_1,\psi_2,\psi_{\det\widetilde\mu})$. The residues are taken first in $x$ except at $(-t,0)$, where $y$ is first, using the coefficient convention of `02`. These give rank two on the displayed classes. For the pentabox the leading residue functional for $\psi_{60}$ is antisymmetric in $r_+$ and $r_-$. Its finite-regulator contour is the weighted sum in §5.2.

The ancillary count in `07` gives eight entries for the four-point `[3,1,3]` case and four for the five-point `[4,1,3]` case in [arXiv:2610.10672](https://arxiv.org/abs/2610.10672). It finds zero literal matches for `mu11`, `mu12` and `mu22` in the source and decoded data. These counts and local tests do not identify the individual four-dimensional contours or numerators. In particular the four discrete pentabox solutions must not be equated with a basis of three regulated master classes.

## 8. Closest prior results and contribution

- [H. Frellesvig, F. Gasparotto, S. Laporta, M. K. Mandal, P. Mastrolia, L. Mattiazzi and S. Mizera, *Decomposition of Feynman Integrals on the Maximal Cut by Intersection Numbers*, arXiv:1901.11510](https://arxiv.org/abs/1901.11510) is the direct antecedent. Section 15.1 gives the same one-variable planar pentabox cut, its five punctures, exponents and three masters, and considers reduction and differential equations in a monomial basis. Appendix B.2 reduces the three-variable Baikov cut to this form. Section 5.1 above checks the change of variables. Our contribution relative to that example is the calculation for the GHLP canonical forms, their intersection matrix, dual $d\log$ cocycles and $\mu$ identities, with period-normalized paths on the reduced curve.
- [T. Gehrmann, J. M. Henn and N. A. Lo Presti, arXiv:1807.09812](https://arxiv.org/abs/1807.09812) supply the planar five-point canonical basis and differential equations. For the four-point canonical approach see [J. M. Henn, arXiv:1304.1806](https://arxiv.org/abs/1304.1806).
- Background on twisted pairings and duals includes [Mastrolia and Mizera, arXiv:1810.03818](https://arxiv.org/abs/1810.03818), [Caron-Huot and Pokraka, arXiv:2104.06898](https://arxiv.org/abs/2104.06898) and [Duhr et al., arXiv:2408.04904](https://arxiv.org/abs/2408.04904).
- The [four-dimensional prescriptive construction](https://arxiv.org/abs/2610.10672) separates infrared regions. The [dimensionally regulated cut-sum construction](https://arxiv.org/abs/2606.28052) reconstructs integrands by Möbius inversion. The distinct question here is whether regulated contours can directly select pure master coefficients with a prescribed four-dimensional restriction.

## 9. Limits and open work

The explicit paths apply only after the pentabox fiber reduction, with kinematics and $\epsilon$ fixed. Turning them into unitarity contours of the unreduced problem, constructing corresponding contours for the other sectors, and relating them to the four-dimensional prescriptive numerators remain open. A leading expansion in $\epsilon$ and a strict restriction of loop momenta to four dimensions are different operations.

The other limitations are the sampled subsector comparisons in §6, the remaining five-point sectors, and the absence of a relative dual basis separating lower-propagator terms. There is no projection here of the full dimensionally regulated two-loop MHV integrand or construction for $n\ge6$. The local obstruction in §7 leaves open a more general contour construction.
