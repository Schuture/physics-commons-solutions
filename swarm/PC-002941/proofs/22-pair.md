# 22. The two-insertion matrix and the scaled free resolvent

**Proved.** Continue the vector calculation. The comparatively weak estimate (21.1) is sufficient for higher connected blocks. On blocks of size two we now prove estimates with **no** power loss. They are needed at the many parallel edges of Section 18. The matrix convention in this section preserves the order of multiplication.

## 22.1 A uniform covariance formula by a change in one input

Use (20.7) and define a linear map on $d\times d$ matrices $Q$ by
$$
 \mathcal H_\kappa(u,v;\rho)[Q]=
 \sum_{j\in\mathbb Z^d} e^{i\kappa(u-v)\cdot j}\,
  \mathbb E_\xi\big[b_0(\kappa u,\kappa v)\,Q\,b_j(\kappa v,\kappa u)\big] .
 \tag{22.1}
$$
Either of the two factors may also use $\bar\rho$, as will occur across the two sides of a squared norm. All estimates of boundedness below apply to that case. With the same $\rho$ the map is analytic. We will show that on $|u|,|v|\le2L$ it is bounded with each fixed number of scaled derivatives and
$$
 \begin{split}
 \mathcal H_\kappa(u,v;\rho)[Q]&=
       \mathcal H_\infty(u,v;\rho)[Q]+O(\kappa^\beta)\|Q\|,\\
 \mathcal H_\infty(u,v;\rho)[Q]&=
       \rho^2 D_\rho(u)\,
       \mathfrak C[D_\rho(v) Q D_\rho(v)]\, D_\rho(u),\\
             \mathfrak C[J]&=\sum_l\mathbb E_\xi[M_l J M_l] ,
 \end{split}
 \tag{22.2}
$$
where $\beta>0$ and $M_l$ are the zero-frequency matrices in (19.2). The first estimate includes each fixed derivative order in $u,v$. In particular $\mathfrak C[\mathbf1]=\alpha_*\mathbf1$. To see this last symmetry after proving (22.2), at $u=v=0$ take a simultaneous signed permutation of the clusters about the common midpoint. The multiplier $K$ is equivariant, and (22.1) with $Q=\mathbf1$ commutes with the permutation by invariance of the law. Passing to the limit gives the symmetry. The trace fixes the scalar. The same reasoning for arbitrary $Q$ gives equivariance of the map $\mathfrak C$. It requires no symmetry of the lexicographic order used in (12.1).

We supply the moment and resampling details behind (22.2).

### Mixed norms

The bounds of (11.6) hold uniformly for $F^\kappa_u$ and its $u$ derivatives on this scaled compact set, in the sense of a uniform $6,r$ mixed norm with some $r>2$. Here are the changes to Section 11.3. The multiplier $K(D+\kappa u)$ and its $u$ derivatives have the uniform $L^p$ bounds of Section 20.1. Split it at a fixed smooth low-frequency cutoff in $D$, equal to one on a neighborhood of zero. The low part maps occupied inputs to the cell supremum in sixth mean with cost $C f^{1-1/r}$, exactly as in Section 11.3, since one can smooth on either side and use the stationary $L^6$ bound in between. The high part has uniform off-origin kernel bounds with rapidly decreasing tails on the fixed scale by the same dyadic proof. On an individual ball take the full modulated free-space self compression $M_b$ first. For $L$ sufficiently large,
$$
              \left|\frac{\lambda}{2+\lambda}\right|
                     \|2 M_b-\mathbf1\|_{2\to 2}<1
$$
uniformly. Indeed the compression differs by $O(L^{-2})$ from one of a nonnegative contraction by (19.6), including at complex $\rho$. Its $L^4$ norm is bounded. Thus interpolation as in (11.7) inverts the self equation uniformly in $L^r$ with $r>2$ close to two. Subtracting this self term from the high part leaves the smooth low kernel on the same ball, bounded uniformly there by the volume of the fixed cutoff times the symbol bound. Distinct balls and exterior clusters give the same bounds as in Section 11.3. The entire mixed-norm compression remainder is therefore $O(f a^{-d}+f)$, small by the choice of $a$. This proves the asserted bound by recovery of the field on the whole cube. It also gives boundedness of the inverse on the mixed space for general inputs by the same compression. Differentiating (19.8) in $u$ now works successively, since the differentiated multipliers have uniform bounds in the same estimates (for the self part only boundedness is needed for the differentiated kernel). These derivative identities can first be used on $L^2$, with the mixed bounds applied to the right sides.

By (19.10) and interpolation we thus have $F^\kappa_u\to F_0 D_\rho(u)$ with error $O(\kappa^{1/8})$ in the mixed $4,r'$ norm for some $r'>2$, including derivatives of each fixed order. Indeed interpolate the $2,2$ bound with weight $1/4$ and the $6,r$ bound with weight $3/4$. All constants here are for the fixed law.

### The identity

For a resampling of the label of type $l$ at the origin, use the conditioning $\mathbb E_l$ of Section 12. Put
$$
 N_l^\kappa(u,v;\rho)=\rho\,
   \mathbb E_l\int_{\mathbb R^d} e^{i\kappa(v-u)\cdot x}
      F^\kappa_u(\xi',x;\bar\rho)^*\,
             \lambda(I-I')(x)\, F^\kappa_v(\xi,x;\rho)\,dx .
 \tag{22.3}
$$
The anchored fields in this expression have the plane phase removed. Equation (12.2) holds by the mixed bounds above, uniformly in $\kappa$. It allows any fixed polynomial weight in the distance from the changed label because the changed volumes decrease rapidly. In particular
$$
             N_l^\kappa(u,v;\rho)=
              \rho D_\rho(u) M_l D_\rho(v)+O_{L^2}(\kappa^{1/8}),
 \tag{22.4}
$$
also with fixed scaled derivatives. Use the moment bounds for the phase, (19.10) with interpolation for the fields, and $D_{\bar\rho}(u)^*=D_\rho(u)$ since $C_0$ is real scalar.

The exact identity is
$$
 \begin{split}
 N_l^\kappa(u,v;\rho)
   &=\sum_j e^{i\kappa(v-u)\cdot j}\,
                   \mathcal D_{0,l} b_j(\kappa u,\kappa v),\\
 \mathcal H_\kappa(u,v;\rho)[Q]
   &=\sum_l\mathbb E_\xi[N_l^\kappa(u,v;\rho)\,
                                       Q\,N_l^\kappa(v,u;\rho)] .
 \end{split}
 \tag{22.5}
$$
For the first line restore the incoming phase with momentum $\kappa v$. The difference $\delta Z$ of the two polarization fields $\lambda I e^{i\kappa v\cdot x} F^\kappa_v$ obeys
$$
 (\mathbf1+\lambda I' K)\delta Z=
          e^{i\kappa v\cdot x}\lambda(I-I')F^\kappa_v
$$
in physical space. Indeed the differences of the total fields equal $-K\delta Z$ by the two equations. The source has rapidly decreasing cell $L^2$ norms in mean square by Hölder on the changing volumes and Section 22.1's moment bounds. For each fixed $\kappa$ the inverse is well-defined on such fields. Solve by subtracting $\lambda I' K$ on the source followed by the compressed inverse on the primed balls, i.e. use
$(\mathbf1+\lambda I' K)^{-1}=\mathbf1-\lambda(\mathbf1+\lambda I' K I')^{-1}I' K$.
The operators have summable block majorants with all moments at fixed $\kappa$ by (20.2) and (20.4), using the bounded $L^2$ norm locally. The difference thus has the same rapid decrease, as does $K\delta Z$. There is uniqueness on polynomially growing lifts by Section 20.2, since any homogeneous solution would be supported on the primed balls.

Test the equation for this difference by the adjoint inverse on the output plane at $\kappa u$. This gives exactly $e^{i\kappa u\cdot x}F^\kappa_u(\xi',x;\bar\rho)$ by (19.8). The pairing is justified by the summable block bounds and rapid decrease just proved, or first for compact tests and then by truncation of the plane. Taking the conditional expectation gives (22.3). On the other side, splitting the two polarization fields by their own clusters before subtracting gives precisely the sum in (22.5). Such differences are summable: in each named cluster the change is the sum of the changed indicator times the old field and the new indicator times the field difference, with the bounds just used. The deterministic subtracted mean cancels. The factor $\rho$ in (22.3) is from $\mathcal L$ in (19.7). This proves the first line.

For the second line expand the expectation in (22.1) in the orthogonal label differences on both sides (linearity also gives the bilinear formula without conjugation). A common shift to put that label at zero gives the two sums in (22.5) with opposite phases. Absolute summability at fixed $\kappa$ follows from (20.8) at $s=1$ by applying its bound separately to the two translated differences. This proves the identity. Combining (22.4) and (22.5) proves (22.2). For different choices of $z,\bar z$ on either side use their respective factors in (22.5). No approximation by a product of independent polarization fields has been made.

## 22.2 Scaled matrix and radial estimates

For $\rho_* =m^{-2}$ write
$$
 \begin{split}
 P_\kappa(v,\rho)&=|v|^2 T(\hat v)
                        -\rho(\mathbf1+\chi(v)^2 C^\kappa_v),\\
 P_*(v)&=|v|^2 T(\hat v)
              -\rho_*(\mathbf1+\chi(v)^2 C_0 D_{\rho_*}(v)).
 \end{split}
 \tag{22.6}
$$
Thus $P_\kappa$ is $(A_z-\mu)/\kappa^2$ at physical momentum $\kappa v$. Near $|v|=1$ we have $P_*(v)=|v|^2 T(\hat v)-\mathbf1$. Away from the sphere $P_*$ is invertible with uniform bounds on compact sets away from it. For $|v|\ge L$ use $C_0=O(f)$ and large $L$. Define $P_*^{-1}$ as a distribution in $v$ by taking the usual inverse off the sphere and using
$$
           \frac{T(\hat v)}{|v|^2-1-i0}-\Pi(v)
$$
in the inner region, with the convention of (16.11).

Consider $z$ such that $\rho=z/\kappa^2$ has $\operatorname{Re}\rho=\rho_*+O(\sqrt\kappa)$ and $\operatorname{Im}\rho=\delta=h\kappa^d$, where $h$ is as in Section 17. For a bounded matrix $S(v)$ let
$$
              \mathcal R_S(v)
           =[P_\kappa(v,\rho)-\kappa^d S(v)]^{-1}.
 \tag{22.7}
$$
Given a fixed bound on $\|S\|_\infty$, take $h_0$ large enough. On $|v|\le2L$,
$$
 \sup\|\mathcal R_S\|\le C/\delta,\quad
 \int_0^{2L}\|\mathcal R_S(r\omega)\|\,dr\le C(1+|\log\kappa|),
 \quad
 \int_0^{2L}\|\mathcal R_S(r\omega)\|^2dr\le C/\delta
 \tag{22.8}
$$
uniformly for $|\omega|=1$. Moreover for $S=0$ or $S$ fixed and scalar constant on a neighborhood of the sphere, the inverse converges, on integration against smooth compact tests in that ball, to $P_*^{-1}$. The same convergence holds for uniformly $C^1$ tests converging in $C^1$ with error $O(\kappa^\beta)$, including matrix tests contracted entry by entry. We prove these facts next.

Put $P^r=P_\kappa(v,\operatorname{Re}\rho)$. It is Hermitian. Away from $1/2<|v|<3/2$, (19.10) gives the asserted off-shell bounds and convergence. Within this annulus,
$$
 \begin{split}
 P^r&=|v|^2 T(\hat v)-\mathbf1+O(\sqrt\kappa),\\
 P_\kappa(v,\rho)&=P^r-i m^2\delta\mathbf1+
                                         O(\delta\sqrt\kappa).
 \end{split}
 \tag{22.9}
$$
Use the scaled derivative bounds of (19.10) in the annulus, also for the $\rho$ derivative since $\chi=1$ there on the larger disk of the analytic estimate. The errors in (22.9) include two fixed spatial derivatives. For each ray put $s=r^2-1$ and split into the transverse subspace of $\omega$ and the line along $\omega$. The longitudinal block of $P^r$ is $-\mathbf1+O(\sqrt\kappa)$ and both cross blocks are $O(\sqrt\kappa)$. The transverse Schur complement of $P^r$ is
$$
                       F(s)=s\mathbf1+O_{C^2}(\sqrt\kappa)
$$
and is Hermitian. All its ordered eigenvalues are strictly increasing with slopes between $1/2$ and $2$ in the sense of difference quotients, by the form bounds on $F'$.

For (22.7), eliminate the same longitudinal block. By (22.9) its transverse complement is
$$
             F(s)-i m^2\delta\mathbf1
                     +O(\delta\sqrt\kappa+\delta\|S\|_\infty/h).
$$
In fact the change through the cross blocks of the elimination contributes at most this error by their size and the bounded inverse on the longitudinal line. Use $h$ large so the perturbation times the inverse norm of the displayed main part is less than $1/2$. The norm of the transverse inverse is thus bounded by $C$ times the sum of $1/(|\lambda_j(s)|+\delta)$ over the eigenvalues of $F$. The remaining inverse entries are bounded by a constant times one plus that norm by block inversion. Monotonicity along the ray proves (22.8). These estimates require no simple eigenvalues or differentiable eigenvectors.

For the convergence assertion we only need to analyze the annulus near the sphere. When $S$ is scalar constant there, include its real part times $-\kappa^d$ in $P^r$ and replace $m^2\delta$ by $\delta'=\delta(m^2+\operatorname{Im} S/h)$, interpreting the imaginary part as a scalar. Now $\delta'\asymp\delta$ and the perturbation in the transverse complement is $O(\delta\sqrt\kappa)$. The integrated error on replacing its inverse by $(F(s)-i\delta'\mathbf1)^{-1}$ is $O(\sqrt\kappa)$ by the squared-norm estimate and the inverse identity, with $F$ now the real-parameter Schur complement including that scalar real adjustment. The inverse cross blocks have $L^1$ size $O(\sqrt\kappa(1+|\log\kappa|))$ and the longitudinal inverse converges in $L^1$ to $-\mathbf1$ by the same block formula. It remains to take the distribution limit of the transverse inverse.

### Allowing crossing branches

Write $B(s)=F(s)-i\delta'\mathbf1$ and take the matrix logarithm with scalar arguments in $(-\pi,0)$ on these eigenvalues. For the derivative,
$$
      \frac{d}{ds}\log B(s)= B(s)^{-1}
                       + D\log_{B(s)}[F'(s)-\mathbf1] .
 \tag{22.10}
$$
In an orthonormal eigenbasis at the given $s$ the linear map in the last term multiplies entry $(i,j)$ by the divided difference of the logarithm at $\lambda_i-i\delta',\lambda_j-i\delta'$ (the derivative at equal values). To verify this without differentiating eigenvectors, use the scalar Cauchy formula on a contour in the domain of this logarithm enclosing the spectrum, with the matrix resolvent replacing the scalar kernel. It gives the logarithm by diagonalization. Differentiate the resolvent under the contour and evaluate the two-denominator integral by partial fractions, or by differentiation for a repeated root.

The absolute divided difference is at most
$$
     C(1+|\log\delta'|)
       \left(\frac1{|\lambda_i|+\delta'}+
             \frac1{|\lambda_j|+\delta'}\right).
$$
For separation at least a small fixed fraction of the smaller modulus use the sup bound on the two logs and divide by separation. At smaller separation integrate the derivative on the segment. Hence the last term in (22.10) tends to zero in $L^1(ds)$, bounded there by $C\sqrt\kappa(1+|\log\delta|)^2$. The logarithm itself tends in $L^1$ to $\log(s-i0)\mathbf1$. It converges uniformly away from zero by the spectral bounds on $F$. Near zero the absolute eigenvalue logs have uniformly small integrals over sufficiently short intervals, by the eigenvalue slope bounds and integrability of $|\log|s||$. All these estimates are uniform in $\omega$.

Integrate (22.10) by parts against a smooth cutoff times the radial test, including the radial Jacobian. The limit is the derivative of $\log(s-i0)$ times identity, namely $\operatorname{pv}(1/s)+i\pi\delta_{\rm D}(s)$. The identity follows either by a symmetric deletion at zero or the ordinary scalar limit. This proves the integrated convergence in (22.7), since test errors of positive power size are absorbed even by the logarithmic $L^1$ bound. In particular the limit does not require replacing two nearby real peaks by one at a scale finer than their separation.

**Numerical.** [The small matrix integral tests](../data/check_linewidth.txt) use a noncommuting two-branch model whose splitting is larger than the damping, checking (22.8) and (22.10) and the limiting imaginary part.
