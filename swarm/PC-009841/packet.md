# Coherent expansion on the three fixed modes

**Proved analytically.** This file connects a root of the nonlinear field equation to the physical likelihood. We keep the three constraints on the network and both signs of the field. The comparison scale in (8) below is for a single prescribed mask at the given constraints. It need not be the Haar mean likelihood.

## 1. Records and counts

Use the unscaled coordinates of [recenter.md](recenter.md). Fix a bit string, and $a\in(0,1)$ with $t=1-a$. At a root put
\[
 R_i=t e^{-t|A_i|^2},\quad
 M_i=0\ \text{at vacuum},\quad M_i=A_i/(1-R_i)\ \text{at click},
       \quad C=aM+tA=\mathcal K M,\qquad \mathcal K v=\lambda RR^t\bar v.
\]
Here $\lambda=\tanh r_{\rm phys}$, $R$ is the active frame. For an output list $Z$ write $[|Z|^2]=\|Z\|^2/m$, also using brackets for site averages. Let
\[
      \mu=M^\dagger C/m,\qquad x=[n_i],\qquad
      n_i=0\ \text{at vacuum},\quad
       n_i=\frac a t\left(\frac1{1-R_i}-
             \frac{t|A_i|^2 R_i}{(1-R_i)^2}\right)\ \text{at click}.
                                                                    \tag{1}
\]
Both $\mu,x$ approach fixed positive constants at the typical data of field.md for fixed $\beta>1$. We allow $a$ close to the limiting value there. At the target data, with $\ell=q/(1-q)$, $u=a/t$ and $z=\phi'(-\log(1-q))$, these constants are
\[
               x=u(1-z),\qquad
               \mu=(1+u)\ell+uz=\rho-x.                          \tag{2}
\]
Indeed $T=t|A_i|^2$ has mean $\ell$, $\mathbb E[TR/(1-R)]=z$, $\mathbb E|M|^2=(\ell+z)/t$ and $\mathbb E\bar M A=\ell/t$.

Take the real and imaginary active lists of $U^\dagger M$ as the first two orthogonal active directions and its inactive part as the third direction. The real lists are orthogonal since $M^\dagger C$ is real. These three modes are exactly the three enlarged matches of field.md. Indeed $M$ and $A$ span the same space as its $w,B$, and the real-linear input diagonal $L$ there separates the real and imaginary active sectors and the inactive sector. In particular the two real lists of either generating vector give the same two real directions up to signs whenever the scalar factors are nonzero. For $M$ the factors relative to $U^\dagger B$ in scaled coordinates are $1+cL=C_{\rm cov}/(z C_{\rm cov}+\tau)>0$ at the parameters of field.md. Here $C_{\rm cov}$ denotes its covariance, to distinguish it from the vector $C$.

Call the output orthonormal columns of these modes $Y_1,Y_2,Y_3$, fixing signs and phases so that
\[
        M=\sqrt m(b_1 Y_1+i b_2 Y_2+b_3 Y_3),\quad
        C=\lambda\sqrt m(b_1 Y_1-i b_2 Y_2),\quad
              b_1,b_2,b_3>0,\quad \lambda(b_1^2-b_2^2)=\mu .
\]
The positive limits follow from (4) of field.md. The two matched directions $M,C$ and the additional column in their complex complement specify the same information as these three columns, given the $b_i$. Denote the three-space and its projection by $P_0$ and the complement by $Q$, of dimension $B=m-3$. A record comprises the string, field, matched input and output data, and scalars. For the conditional analysis, take a fresh Haar isometry $V$ between the complements. In [transfer.md](transfer.md) the true average is compared with this analysis.

Require the following finite-size alignment, with a fixed constant in the error,
\[
       a=\frac{\lambda\sqrt{x(\alpha+x)}}{1+x}+O(m^{-1}).        \tag{3}
\]
Here the limiting $\alpha$ can be replaced by $k/m$ up to this error. We also impose sufficiently small **fixed** tolerances on the empirical law, $a$, and the following condition on the extra column. In coordinates $M,A$ and the third unit direction orthogonal to their span (scaled by $\sqrt m$), the joint empirical law has the specified limit of $M,A$ and an independent standard circular normal, with second moments. As in field.md, a conclusion for small fixed tolerances may be proved along sequences of tolerances tending to zero. These conditions and how to obtain them will be addressed in [alignment.md](alignment.md) and transfer.md.

## 2. A positive bound for each coherent amplitude

Write $D(b,y)=(b+y)\log(b+y)-b\log b-y\log y$, $D_j(B)=\binom{B+j-1}j$. Let $P_S$ be the physical pattern projection (vacuum or nonvacuum at every mode) and let $\Xi$ denote the unnormalized input pair exponential. Its output is a product in the three-space and its complement. The first factor is the exponential with pair matrix
\[
        \lambda(Y_1Y_1^t+Y_2Y_2^t)=Z_1 Z_1^t+Z_2 Z_2^t,\quad
 Z_1=\frac{\lambda}{\sqrt\mu}(b_1 Y_1-i b_2 Y_2),\quad
 Z_2=\frac{\lambda}{\sqrt\mu}(i b_2 Y_1+b_1 Y_2).                \tag{4}
\]
In particular $\sqrt{m\mu}Z_1=C$, $M^\dagger Z_2=0$. This complex orthogonal change in the two generating columns will let a real angle pass through the fitted field. It is an identity for homogeneous polynomials, even if a Gaussian integral of absolute norms would diverge.

For even $L$ let $\psi_L$ be the $L$-photon component of this factor. For $L>0$ and unnormalized coherent vectors,
\[
 \begin{split}
  \psi_L &= c_L e^{-L/2}\int e^{-i L\varphi}
                |\zeta\rangle\,\frac{d\varphi\,d\theta}{(2\pi)^2},\\
   \zeta&=e^{i\varphi}\sqrt L(Z_1\cos\theta+Z_2\sin\theta),\quad
   c_L=e^{L/2}2^{L/2}(L/2)!L^{-L/2}\asymp\sqrt L.                 \tag{5}
 \end{split}
\]
This follows from the two-dimensional standard real Gaussian moment identity with radial moment $2^{L/2}(L/2)!$ and phase extraction. Use vacuum and prefactor one at $L=0$.

Let $\chi_r$ denote the normalized $r$-photon pair ket on the complementary inputs (even $r$), with squared normalization before the common physical prefactor
\[
                  g_r=\lambda^r ((k-2)/2)_{r/2}/(r/2)!.
\]
Use $\Gamma$ for Fock action. The physical probability is
\[
  (1+s)^{-k/2}\sum_{n\ {\rm even}}\left\|
       \sum_{r+L=n} \sqrt{g_r}\,P_S
              (\psi_L\otimes\Gamma(V)\chi_r)\right\|^2 .          \tag{6}
\]
Only $n$ with $|n-k s|\le\sqrt m\log m$ are needed in the evaluator. The discarded total probability over the masks is smaller than every inverse polynomial by the negative-binomial tail, uniformly over $U$.

Here is an exact coherent bound. For $0<v<1$, $h\in P_0$ put
\[
 \begin{split}
   A'&=(\zeta-vh)/(1-v),\\
   \Phi(v,\zeta,h)
       &=v[|h|^2]+\frac1m\sum_{\rm click}
                \log\big((1-v)^{-1}e^{(1-v)|A'_i|^2}-1\big).
 \end{split}
\]
At each site use the Hilbert–Schmidt operator
\[
          S_i|z\rangle=e^{-\sqrt v\,\bar h_i z}
                            P_{S_i}|\zeta_i+\sqrt v\, z\rangle ,
\]
with $P_{S_i}$ the site's measurement projection. Its squared Hilbert–Schmidt norm is $s_i=e^{v|h_i|^2}$ at vacuum and $s_i=e^{v|h_i|^2}((1-v)^{-1}e^{(1-v)|A'_i|^2}-1)$ at a click. More precisely $S_i^\dagger S_i/s_i$ is the state in (1)–(2) of recenter.md at field $A'_i$, with the translation vector there replaced by $h_i$ in the coherent amplitudes. Thus it is the centered state displaced by $\sqrt v(M_i(A')-h_i)$, where $M_i(A')$ uses $1-v$ in place of $t$. To verify, compare the kernels on unnormalized coherent vectors. The unprojected term has exponential
\[
       |\zeta_i|^2+\sqrt v\{(\bar\zeta_i-\bar h_i)z+
                      (\zeta_i-h_i)\bar z'\}+v\bar z' z ,
\]
and the vacuum term has exponential $-\sqrt v(\bar h_i z+h_i\bar z')$. The displaced thermal kernel of logdegree.md gives precisely the stated form, also proving the trace formulas. Denote by $W(\zeta,h;v)$ the tensor product of $S_i/\sqrt{s_i}$, of Hilbert–Schmidt norm one. With $I_Q$ embedding the residual Fock space using vacuum on $P_0$, on any ket $\chi$ of $r$ photons in $Q$,
\[
        P_S(|\zeta\rangle\otimes\chi)
                 =e^{m\Phi/2}v^{-r/2} W(\zeta,h;v) I_Q\chi .    \tag{7}
\]
Indeed on coherent test kets in $Q$ the linear multiplier is one by orthogonality. Extract the homogeneous component.

Write
\[
 \begin{split}
    f(y)&=\tfrac12 D(\alpha,y)-D(1,y)+y\log\lambda,\\
    E(y,l;v,\zeta,h)&=f(y)-y\log v-l+\Phi(v,\zeta,h),\\
    E_*&=E(x,\mu;a,C,M),\qquad
                    W_*=(1+s)^{-k/2}e^{mE_*}.                   \tag{8}
 \end{split}
\]
By Stirling, for bounded $r/m=y,L/m=l$, $(g_r/D_r(B))$ is $e^{mf(y)}$ times a factor between fixed powers of $m$, also for bounded rounding changes in $k$. Consequently, including all prefactors in (5)–(6), the squared Haar mean norm (meaning the mean of the squared norm) of the vector integrand for $(r,L)$ is bounded by
\[
              m^{O(1)} W_*\,\exp[m(E(y,l;v,\zeta,h)-E_*)].       \tag{9}
\]
Use irreducibility on $Q$ and $\|W\|_{\rm HS}=1$. This holds with **any** choice of $v,h$. For $v=a,\zeta=C,h=M$ the centered product from recenter.md is obtained exactly, the three-space contains all displacements, and $\partial_{\log v}\Phi=x$ at fixed $\zeta,h$. This derivative follows by differentiating the display, or from $v\partial_v S_i|z\rangle$ at fixed $\zeta,h$, which inserts half the input number. Also $\partial_h\Phi=0$ and $\tfrac12\nabla_\zeta\Phi=M/m$ in real Euclidean convention at that point, by direct differentiation. The phase and angle derivatives of the real exponent vanish there by (4). Since $\partial_y f(x)=\log a+O(m^{-1})$ by (3), the reference is a stationary value up to the stated precision.


## 3. The scale is attained in conditional mean

Assume a fixed gap for the angular bound at $l=\mu$ with $v=a$, as proved in [radial.md](radial.md) near the transition. Specifically use
\[
       h=e^{i\varphi}\sqrt L\left(\cos\theta\, M/\sqrt{m\mu}
                                      +\sin\theta\,H_2\right)     \tag{10}
\]
with $H_2$ a bounded-norm linear combination of the three columns with bounded coefficients. At $L/m=\mu$ require $\Phi(a,\zeta,h)\le\Phi(a,C,M)-c_1\sin^2\theta$ for some fixed $c_1>0$, with an $O(1/m)$ allowance if $L$ is rounded to the nearest even integer. In this section it suffices for $c_1$ to depend on the fixed physical parameters. We shall use
\[
                       \mathbb E_V P_U(S)\ge m^{-C_2} W_* .       \tag{11}
\]
This is for the **whole** probability, including all $n$.

Indeed in (6) after averaging over $V$ there are no cross terms between different $r$ by phase invariance. Take $r,L$ nearest even integers to $mx,m\mu$ respectively. By (5) and (7), apart from the common factors, the required trace is the squared Hilbert–Schmidt norm of the angle integral of
\[
       e^{-iL\varphi}
       e^{m(\Phi(a,\zeta,h)-\Phi(a,C,M))/2}
                       W(\zeta,h;a) I_Q\Pi_r
\]
with $\Pi_r$ the $r$-particle projection on $Q$. Test the integral against $W(C,M;a)I_Q\Pi_r$, of Hilbert–Schmidt norm at most one. We show the resulting scalar has modulus at least a fixed inverse polynomial.

Use full number phase $\omega$ to select $r$ and the vacuum projector on the three modes. For a frame $Y=(Y_1,Y_2,Y_3)$ that projector tensored with identity on $Q$ equals
\[
           \int_{\mathbb C^3}e^{-|v'|^2/2}D_{Yv'}\,d^6v'/\pi^3
\]
by the coherent Gaussian integral for the Weyl displacement $D$. Thus after including the displayed scalar factors, the test is the integral in $\theta,\varphi,\omega,v'$ of a product of one-site Hilbert–Schmidt inner products
\[
    \operatorname{tr}\left[ W_{i,*}^\dagger W_i(\zeta,h;a)
                       e^{i\omega N_i}D_{(Yv')_i}\right]         \tag{12}
\]
times $e^{-ir\omega-|v'|^2/2}$. Here $W_i=S_i/\sqrt{s_i}$, and $*$ denotes the central value. Constant factors of $2\pi$ in angle measures are harmless. The order of the number and vacuum projectors is immaterial. All site tests have modulus at most one.

We detail the saddle justification. The angle $\theta$ can be restricted to one period modulo $\pi$, shifting $\varphi$ by $\pi$ since $L$ is even. Use a neighborhood of zero in this period. The angular bound and the bare Gaussian give modulus at most $C\exp[-c m\theta^2-|v'|^2/2]$. For the other two phases use a positive fraction of clicked sites with $|A_i|$ in a compact subinterval of $(0,\infty)$ and all entries of $\sqrt m Y$ bounded by a fixed constant. Such a fraction exists by the target law and the column norms. On these sites, at $\theta=0$, $L=m\mu$, $v'=0$, the phase test has modulus strictly below one except when $\varphi=\omega=0$ modulo $2\pi$. In fact a common rotation by $\varphi$ conjugates the operator $S_i$ by $e^{i\varphi N_i}$. Equality requires the same phase on every nonzero number entry after the additional input phase $\omega$. In output counts one and two the vacuum-input coefficients are nonzero since $C_i=(1-tR_i)M_i\ne0$, forcing $\varphi=0$. An input count one entry is nonzero, as is seen by differentiating the coherent kernel, forcing $\omega=0$. The same entries give a strict variance Hessian for the two angles. Compactness gives a uniform quadratic loss. It persists with an additive $O(\theta^2+m^{-2}+|v'|^2/m)$ in the log modulus upper bound on the selected sites. For example, use the distance of the two unit Hilbert–Schmidt vectors modulo phase, which is $\sqrt{2(1-|\langle u,v\rangle|)}$. It changes by at most $C(|\theta|+m^{-1}+|v'|/\sqrt m)$ by bounded first derivatives on this compact set, or by the trivial bound away from that set. Taking a sufficiently small positive power of this bound and using the bound one for the remaining power absorbs the positive costs in the two previous Gaussian losses. Thus the entire integrand is bounded by
\[
                 C\exp[-c(m\theta^2+m\varphi^2+m\omega^2+|v'|^2)]
\]
with principal angles, on the indicated period.

At the origin replace $\sqrt L$ for the moment by $\sqrt{m\mu}$. The logarithmic derivative of the product including the real prefactor with respect to the ket variation $\delta\zeta$ is $M^\dagger\delta\zeta$. Indeed the kernel without the normalizing $s_i$ is analytic in $\zeta_i$, so differentiate its squared norm in that variable, using the derivative of $\Phi$ in Section 2. The variation in $\bar h$ has zero derivative by the same reasoning and stationarity. Thus the $\theta$ derivative is zero, and the $\varphi$ derivative cancels $-i m\mu$. The $\omega$ derivative cancels $-imx$ by the mean number of the centered product, and the displacement derivatives vanish by centering. Rounding the radii and the two frequency factors changes these first derivatives by $O(1)$ in unscaled angles and $O(m^{-1/2})$ in $v'$.

Here are details to justify the quadratic expansion without requiring a sup bound on the three columns. The empirical convergence including second moments gives $\max_{i,j}|Y_{ij}|=o(1)$ along sequences with vanishing tolerance. At general fixed small tolerances the maximum is arbitrarily small, by the tail bound for squared masses. In the variables $\sqrt m\theta,\sqrt m\varphi,\sqrt m\omega,v'$ each site's perturbations on bounded sets are bounded by a constant times
\[
                       e_i=m^{-1/2}+\sum_j|Y_{ij}|,
            \qquad \sum_i e_i^2=O(1).
\]
Write $B_i$ for the unnormalized operator $S_i$ at the central value divided by its central Hilbert–Schmidt norm. In differentiating the ket at $\zeta=C+\delta\zeta$, $h=M+\delta h$, after factoring out the scalar linear exponential $e^{\bar M_i\delta\zeta_i}$, its first three derivatives have bounded Hilbert–Schmidt norms locally uniformly in $i$. To check this, use the squared norm formula in Section 2. The log of the squared norm at a click is $v|h_i|^2+(1-v)|A'_i|^2-\log(1-v)+\log(1-(1-v)e^{-(1-v)|A'_i|^2})$. Its Hessian is bounded globally, and the linear term is exactly the removed one in real part. At vacuum the claim follows directly. The operator is analytic in $\zeta,\bar h$ and Cauchy estimates apply on a fixed local disk. For derivatives on the number or displacement side of the overlap, move the adjoint phase and displacement to the fixed vector in Hilbert–Schmidt space. All fixed input number moments there are uniformly bounded by recenter.md. Products of annihilators and creators of bounded length after a bounded displacement have the same bounds by the displacement commutation rule. These facts give the same bounded derivatives for the normalized overlap near one, also for its log. Scalar linear factors kept outside the product have convergent quadratic expansions with bounded coefficients by Cauchy–Schwarz and the column norms.

It follows that on any fixed rescaled ball the log has a quadratic expansion with remainder $O(\sum e_i^3)+o(1)$ times a constant depending on the ball. Rounding the radius changes the value at zero by a real bounded scalar in log and $o(1)$ in the centered part, since the squared norm of the rounding shift is $O(1/m)$. The Hessian in these variables is bounded and its real part strictly negative definite, by the quadratic modulus losses (equivalently apply them before rounding). Along any convergent Hessian subsequence the rescaled integral thus tends, up to the bounded positive factor, to a nonzero complex Gaussian integral. The determinant cannot vanish by strict real part, and the modulus is bounded below by the norm bound. The Gaussian tail bound just proved justifies passage from compact sets. This proves a lower bound of order $m^{-3/2}$ for the test along sequences of vanishing empirical errors and hence a fixed positive multiple of that bound for sufficiently small fixed tolerances, by contradiction. Together with (5), Stirling and (7) this proves (11).

The same reasoning only needs the indicated moment and angular properties of the record. It does not require typicality in any conditional output distribution.

