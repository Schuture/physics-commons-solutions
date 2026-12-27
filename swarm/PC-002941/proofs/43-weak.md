# 43. The weak-contrast line at a fixed bulk momentum

**Proved, with Section 44.** Assume the second version of (41.1), fix $p=t n$ as in Section 41.1 with $C(p)>0$, and send real $\lambda\ne0$ to zero, keeping the law fixed. Put
$$
       \Gamma=\lambda^4,\qquad m^2=1+\lambda\bar I,\qquad
       c_p=\lambda_{\min}(C(p))>0
$$
on the scalar or transverse space. For the coherent amplitude of (16.3) or (19.3) we claim
$$
   \boxed{\displaystyle
      \limsup_{\lambda\to0}
         \left\|\mathcal A_p\left(\frac{2t T}{\Gamma}\right)\right\|
                           \le e^{-c_p|T|}.}                \tag{43.1}
$$
The upper bound holds up to $o(1)$ uniformly on compact $T$ sets. It is equality in the scalar or one-polarization case. Section 44 gives the full limits in moving frames, including a possible noncommuting dispersion and damping matrix in dimension three. In particular at time $(2t/\lambda^4)(\log 3)/c_p$ the infinite-volume amplitude is below half for **every** sufficiently small fixed nonzero contrast. The theorem gives a linewidth at weak contrast and retains the qualifications about fixed-wavelength, arbitrarily late time in Section 16.1.

We use Sections 17–18, so estimates of cumulants of all sizes enter. We give the parameter changes, including two potential problems with using the old proof unchanged. Reciprocal momentum shifts can now occur in a single block, and the two-mode radiation correction need not be scalar.

## 43.1 The separated operator and cumulants

Write $\epsilon=|\lambda|$. Take a smooth radial cutoff $0\le\chi\le1$, equal to one on a ball of radius larger than $t$, supported in $|q|\le L<t_{\max}$. Here physical momenta are not rescaled. Let
$$
 \begin{split}
       A_z(q)&=A(q)-m^2 z,\qquad X=\chi(D+p),\qquad B=\lambda z V,\\
       R_H(q)&=(1-\chi(q)^2) A_z(q)^{-1},\\
       U&=X\sum_{j=2}^4 B(R_H B)^{j-1}X
                            =\lambda^2 X\mathcal K X.
 \end{split}                                                    \tag{43.2}
$$
Use $R_H(D+p)$ on stationary fields. All estimates can be taken on a sufficiently small fixed complex disk about $t^2$ and for small enough contrast. The symbol $R_H$ is smooth of order zero and analytic in both parameters there, defined by zero where necessary. In particular the longitudinal part is retained. As $2L<K$ the gap gives $XBX=0$. Equations (16.5), (19.7) apply with the exact insertion $\mathcal U=XB(1-R_H B)^{-1}X$. Thus $\|\mathcal U-U\|=O(\epsilon^5)$ and $\|U\|+\|\mathcal U\|=O(\epsilon^2)$, also with one $z$ derivative on a smaller disk. Adjoint symmetry at real contrast proves the inverse bounds $C/\operatorname{Im}z$ for both $A_z-\mathcal U,A_z-U$ by their imaginary parts, as in Section 16.2. For $\operatorname{Im}z=h\Gamma$ with $h$ fixed positive, using $U$ costs $O(\epsilon)$ in the propagator multiplied by $\Gamma$.

In (16.7) use the matrix elements of the **physical** $\mathcal K$, with output over $Q_j$, as in (20.7) with the ball set replaced by the whole cell. Denote the uncentered and centered elements by $B_j(q',q), b_j(q',q)$. Use
$$
 \begin{split}
     \mu(q,z)&=\lambda^2\chi(q)^2\mathbb E_a B_0(q,q),\qquad
                 W=U-\mu(D+p,z),\\
     \mathcal H(q,q';z)[J]&=\sum_j e^{i(q-q')\cdot j}
                   \mathbb E_a\big[b_0(q,q') J b_j(q',q)\big].
 \end{split}                                                     \tag{43.3}
$$
We suppress $\lambda$ in these functions. As in (16.8), the periodic mean between the cutoffs is diagonal since $L<\pi$.

Here are details giving the uniform kernel controls. The cube blocks of $R_H$ have operator bounds $C_N(1+|j-l|)^{-N}$ in $L^2$ and $L^4$. For $L^4$ use the proof of Section 11.3 with the dyadic kernel bounds in Section 20.1, now with a fixed lower frequency cutoff. Thus in the cube decomposition of any term of $B_j$ the list of at most four visited cells gives a function of those cells with Lipschitz norm bounded by
$$
             C_N\prod_{\text{successive steps }b}(1+|b|)^{-N} .
                                                               \tag{43.4}
$$
For a difference telescope a single $V$, and use its $L^2$ norm between the $L^4$ norms propagated from each end of the word, using the adjoint on the left. The phases restricted to the end cubes have modulus one, and fixed momentum derivatives cost a fixed polynomial in one plus the sum of step lengths. These bounds also hold with fixed parameter derivatives by the symbol estimates. Thus the sums of physical blocks and their anchored plane integrals, including their stationary lifts, have the interpretation in Sections 20.2 and 23.2. In particular (43.3) is smooth in the real momenta with uniformly bounded derivatives, with $\mu=O(\epsilon^2)$ in these norms. It is analytic in $z,\lambda$ by (41.1) and the uniformly summable analytic series, expanding $\mathcal K$ as in (43.2) also at $\lambda=0$.

For $r\ge2$ the joint cumulant of $r$ entries of the $b_j$ satisfies (16.10) uniformly, including adjoint words at $\bar z$. Indeed fix the at most three internal steps per word and divide out (43.4), using centered entries. Connect their cell lists as in Section 16.3, and let $R_*$ be the first integer radius of connectivity. If $R_*>1$ there is a split with separation at least $R_*-1$. In moments involving both parts replace the two groups by independent copies with their original marginals. Each moment error is $\le(Cr)^{Cr} e^{-c R_*^\alpha}$ by applying (41.1) to products of normalized tests, adjusting constants. The cumulant after replacement is zero. In the log formula in Section 16.3 there are at most $(Cr)^{Cr}$ terms, each with at most $r$ moment factors. The difference by telescoping has the same bound with changed constants. The count $(Cr)^{Cr}(1+R)^{d(r-1)}$ of relative anchor choices with $R_*\le R$ still holds. Summation against $e^{-c R^\alpha}$ costs $(Cr)^{Cr}$ by maximizing the polynomial times $e^{-c R^\alpha/2}$. Restoring the step bounds and summing them proves (16.10), including the uniform supremum in the low momenta. At fixed $r$ all needed derivatives and polynomial anchor weights are allowed by the same argument.

## 43.2 The limiting radiation matrix

Let $\mathcal H_0$ be (43.3) at $\lambda=0,z=t^2$. For real $q,q'$ the map $\mathcal H_0(q,q')$ takes positive matrices to positive matrices. In fact let $c_j=b_j(q',q)$ there. Then
$$
         \mathcal H_0(q,q')[J]=
              \sum_j e^{i(q-q')\cdot j}\mathbb E_a[c_0^* J c_j].
                                                               \tag{43.5}
$$
To check, split $b_0(q,q')$ by its input cube $l$. At these real parameters the physical kernel is self-adjoint after centering. Its adjoint piece with output $l$ and input zero is a piece of $c_l$ times $e^{i(q-q')\cdot l}$, since the original phase was referred to cell zero. Take adjoints back, shift both factors by $-l$, and use the phase $e^{i(q-q')\cdot(j-l)}$ in the new indices. Summation proves (43.5) by (43.4) and (41.1), and positivity follows by the variance argument with phases. It follows also that the map respects adjoints.

Use $d\bar q'=dq'/(2\pi)^d$ and define
$$
 \begin{split}
 R_*(q')&=\frac{T(q')}{|q'|^2-t^2-i0}
                            -\frac{\mathbf1-T(q')}{t^2},\\
 S_*(q)&=\chi(q)^2\int\chi(q')^2
                  \mathcal H_0(q,q')[R_*(q')]\,d\bar q',\\
 S_p&=T(p)S_*(p)T(p)\big|_{T(p)},\qquad
                            \operatorname{Im} S_p=C(p).
 \end{split}                                                     \tag{43.6}
$$
The first line uses the convention in (16.11), with the ordinary smooth inverse at zero. The second is smooth by (43.3). For the last assertion only the sphere in the first line contributes by (43.5). On it, with $q=p$ on the incoming side, $c_j=t^4 Y_j(q'-p)$ of Section 41. Indeed the term in $\mathcal K$ at $\lambda=0$ is $t^4 V R_H V$, and on $V$ the multiplier $R_H(D+p)$ equals $F_{p,t^2}(D)$ by $K-t>L$. Thus (43.5) gives $t^8$ times (41.5). Radial integration of $\pi\delta_{\rm D}(|q'|^2-t^2)$ gives exactly (41.7). This identifies the imaginary part of the line correction with the fourth-order coefficient, including the longitudinal intermediate contribution.

## 43.3 A matrix radial limit

Let $z=E+i h\Gamma$, $E=t^2+O(\epsilon)$ real, $\eta=h\Gamma$ with $h_0<h<2h_0$ for sufficiently large fixed $h_0$. Use a matrix function $S$ supported in the cutoff ball and set
$$
              r_S(q)=(A_z(q)-\mu(q,z)-\Gamma S(q))^{-1}.
$$
Uniformly for $\|S\|_\infty\le C_0$ fixed before choosing $h_0$, (22.8) holds on $[0,L]$ with $\delta=\eta$, $\kappa$ inside the logarithm replaced by $\epsilon$, and $r_S$ as the inverse. Indeed in the variable $s=|q|^2-t^2$ near the sphere, take the transverse Schur complement of $A_E-\mu(q,E)$ at each direction. It is Hermitian
$$
                   F(s)=s\mathbf1+O_{C^2}(\epsilon).
$$
The longitudinal block is $-t^2+O(\epsilon)$ and the cross terms are $O(\epsilon^2)$. In the scalar case just use the whole expression. The true transverse inverse is the inverse of
$$
     F(s)-i\eta\mathbf1-\Gamma S_T(s)+O(\epsilon\eta),
                                                               \tag{43.7}
$$
where $S_T$ is the transverse block. Use the derivative bounds on $\mu$ and the bounded longitudinal inverse. The eigenvalue slope bounds in Section 22.2 and a perturbation at most half the damping prove (22.8). Off the sphere the ordinary bounds hold.

For **smooth fixed** $S$ within the stated ball, $r_S\to R_*$ on integration against smooth tests. Here $S$ may be nonnormal. In (43.7) the $O(\epsilon\eta)$ error gives $O(\epsilon)$ after integration by the squared inverse bounds. As in Section 22.2 the off-diagonal blocks tend to zero and the longitudinal inverse tends to $-1/t^2$ in $L^1$ on a fixed annulus. To prove the transverse assertion put
$$
            D(s)=F(s)-i\eta\mathbf1-\Gamma S_T(s).
$$
The Hermitian part of $iD$ is $\ge\eta/2$. Define
$$
      \log D=-i\pi\mathbf1/2+
          \int_0^\infty
          \left(\frac{\mathbf1}{1+y}-(iD+y\mathbf1)^{-1}\right)\,dy .
                                                               \tag{43.8}
$$
The integral converges by the $O(y^{-2})$ difference at infinity. Its derivative in the identity direction is $D^{-1}$ by integrating $i(iD+y)^{-2}$ directly. For the remaining direction $D'-\mathbf1=O(\epsilon)$, differentiation of the inverse gives an integrated derivative error bounded by
$$
          C\epsilon\int_0^\infty\!\int
                         \|(iD(s)+y)^{-1}\|^2\,ds\,dy
                   \le C'\epsilon(1+|\log\eta|).
$$
For $y\le1$ use the same squared bound with damping $\eta+y$, for $y>1$ use $1/y$ for the inverse. Moreover (43.8) converges in $L^1(ds)$ to $\log(s-i0)\mathbf1$. Away from zero this is ordinary convergence by the integral formula. For uniform integrability the inverse in (43.8) for $0<y<1$ is bounded by $C\sum_i(|\lambda_i(F(s))|+\eta+y)^{-1}$ by the same perturbation. Integration in $y$ gives uniformly integrable absolute logarithms by the eigenvalue slope bounds, exactly as in (22.10). The scalar value of (43.8) follows by integrating on the right half-plane. Integration by parts as in that section proves the distributional inverse limit. The argument is uniform in the angular variables and permits test errors $O(\epsilon)$ in sup norm by the logarithmic bound.

It follows as in (23.4)–(23.6) that the equation
$$
      S(q)=\chi(q)^2\int\chi(q')^2
                    \mathcal H(q,q';z)[r_S(q')]\,d\bar q'
                                                               \tag{43.9}
$$
has a bounded smooth solution $S=S_*+o(1)$ uniformly. Take the ball of radius $2+2\|S_*\|_\infty$. The Lipschitz constant is $C\Gamma/\eta=C/h$ by the inverse identity and squared bounds. The map takes zero and $S_*$ to $S_*+o(1)$ by the radial argument and $\mathcal H=\mathcal H_0+O(\epsilon)$. Uniformity in the output argument follows directly from the same radial estimates with the smooth output-dependent tests, including their first output derivatives. Fix $h_0$ large and apply contraction.

**Numerical.** [check_on_shell.py](../scripts/check_on_shell.py) integrates a nonnormal two-branch inverse with real splitting much greater than the damping. Its [output](../data/check_on_shell.txt) includes the squared radial integral and the distributional limit. Section 44 justifies the use of (43.9) for the actual propagator.
