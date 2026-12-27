# 11. Bulk Maxwell loss in frequency bins at fixed momentum

**Proved.** This and [Sections 12](12-fluctuations.md) and [13](13-limit.md) give another fixed-contrast result for (8.1). We now treat the curl-curl equation. This includes the longitudinal electric near fields, which do not become small just because the frequency is small. The response is measured at fixed spatial momentum, with a frequency window. This differs from Section 10, where momentum varies through the test. The proof is independent of Sections 8.3–9.4 except for static estimates and a stress calculation in Section 9.3.

## 11.1 Result

Write $p=\kappa n$, $|n|=1$, let $e\in\mathbb C^d$ be a unit polarization (in particular take $e\perp n$), and let $P_0$ project onto constants in the unweighted space of (8.3). Define the matrix coherent propagator and loss observable by
$$
 \begin{split}
 G_p(z)&=P_0[A(D+p)-z w]^{-1}P_0,\qquad A(t)=|t|^2\mathbf1-tt^T,\\
 \mathcal L_p(E)&=-\operatorname{Im}\left[e^* G_p(E+i0)^{-1}e\right] .
 \end{split}
 \tag{11.1}
$$
Use $\mathbf1$ for identity, $I$ for the inclusion indicator, $w=1+\lambda I$. Inversion of the compressed propagator is on constants, **before** taking the polarization. Use the distribution boundary value in energy $E$ as in Section 10. It is a positive measure on $E>0$.

For any fixed $\lambda>-1$, $\lambda\ne0$, and all sufficiently small fixed $a>0$, for every smooth test $\phi$ compactly supported in $(0,\infty)$,
$$
 \boxed{\displaystyle
 \lim_{\kappa\downarrow0}
 \kappa^{-d-2}\int \phi(x)\mathcal L_{\kappa n}(\kappa^2 x)\,dx
       = B_e \int\phi(x)x^{1+d/2}\,dx,\qquad B_e>0 .}
 \tag{11.2}
$$
The scaling inside the integral means $\kappa^{-2}\int\phi(E/\kappa^2)\,d\mathcal L_{\kappa n}(E)$. Equation (13.7) gives $B_e$ as an angular integral of a static fluctuation covariance. Thus the loss divided by $2|p|$, averaged in any fixed positive proportional energy bin, has a strictly positive leading coefficient times $\kappa^{d+1}$. These bins can contain the effective transverse frequencies. No claimed estimate resolves the much smaller width of a putative dispersion peak.

The proof eliminates longitudinal components exactly, computes a low spectral density using differences in one input, and uses a low-frequency limit on the resulting random source. Keeping that source in the same probability space as the propagator is important.

## 11.2 Static and dynamic reductions

Let $Q=\mathbf1-P_0$, $\Pi(t)=tt^T/|t|^2$ for $t\ne0$, $\Pi(0)=0$. Use the longitudinal and transverse projections
$$
 L_p=\Pi(D+p)Q,\qquad T_p=Q-L_p .
$$
For the rest of Sections 11–13 take $|p|<1$. On $P_0+T_p$ define
$$
 \begin{split}
 F_p(h)&=(\mathbf1+\lambda L_p I)^{-1}h ,\\
 Z_p(h)&=\lambda I F_p(h),\\
 \mathcal W_p h&=(P_0+T_p)w F_p(h)=h+(P_0+T_p) Z_p(h).
 \end{split}
 \tag{11.3}
$$
Write $F_p,Z_p$ without argument for their matrices on constant inputs, and use $C_p=P_0 Z_p$, $H_p^{\rm stat}=\mathbf1+C_p$, $H=\mathbf1+C_0$. The $F_p$ in this calculation are static correctors with the plane phase removed. They are unrelated to hypothetical eigenfields in Section 8. For any stationary field without its plane phase, in anchored physical coordinates we write $F_p(\xi,j+x)=F_p(S_j\xi,x)$.

In (11.3) $F_p(h)-h$ is longitudinal and $L_p w F_p(h)=0$. The first inverse exists on the whole space with uniformly bounded norm by first solving on $L_p$ using $L_p w L_p\ge c_w L_p$, $c_w=\min(1,1+\lambda)>0$. The quadratic form of $\mathcal W_p$ is $\min_{l\in L_p}\langle h+l,w(h+l)\rangle$ by this orthogonality, so
$$
 c_w\mathbf1\le\mathcal W_p\le C_w\mathbf1,\qquad C_w=\max(1,1+\lambda).
 \tag{11.4}
$$
In particular $H$ is real symmetric positive definite. Put $W_p=T_p\mathcal W_p T_p$, $Y_p=T_p Z_p e$ and $K_p=|D+p|^2$ on $T_p$. For $\operatorname{Im}z>0$ use
$$
 R_p(z)=(K_p-z W_p)^{-1}.
$$
Its norm is at most $1/(c_w\operatorname{Im} z)$ by the imaginary part bound for the operator and its adjoint. Eliminating first $L_p$ (whose stiffness is zero) and then $T_p$ gives
$$
 - e^*G_p(z)^{-1}e=
 -e^*A(p)e + z e^*H_p^{\rm stat} e + z^2\langle Y_p,R_p(z)Y_p\rangle .
 \tag{11.5}
$$
This is simply the constant Schur complement. In particular (11.1) exists as a measure. To see this directly, factor $W_p$ out of $R_p$ and use the nonnegative self-adjoint operator $W_p^{-1/2}K_p W_p^{-1/2}$, defined with domain $W_p^{1/2}\operatorname{Dom}(K_p)$. Self-adjointness follows as in (8.3). The last term gives $\pi E^2$ times its spectral measure for $W_p^{-1/2}Y_p$ by integration of the Poisson kernel. The first two terms are real on the axis. This also justifies (10.6) for the last term at fixed $\kappa$, with the same proof by first adding positive imaginary part.

## 11.3 Moment bounds used for changes of one label

Here are details ensuring that all subsequent covariance calculations are convergent, including at large material contrast. Use the mixed norm
$$
 \|u\|_{s,r}=\left(\mathbb E_\xi \|u(\xi,\cdot)\|_{L^r([0,1)^d)}^s\right)^{1/s}.
$$
We will need some $r>2$ such that
$$
 \sup_{|p|<1}\|F_p\|_{6,r}<\infty,\qquad
 F_p\longrightarrow F_0\quad\text{in }\|\cdot\|_{4,r'}\quad
       (p\to0),\qquad 2<r'<r .
 \tag{11.6}
$$
We prove this for all sufficiently small fixed $a$. In fact the same continuity holds at all $|p|<1$.

### Projection bounds

For completeness we give the needed singular integral argument. The ordinary longitudinal projection $\Pi$ is bounded on every Euclidean $L^s$, $1<s<\infty$. Its $L^2$ norm is one and its kernel off zero is $-\nabla\nabla^T\Phi$, with size $C|y|^{-d}$ and gradient bounded by $C|y|^{-d-1}$. To obtain the weak $L^1$ bound on a smooth compactly supported input $u$, select the maximal dyadic cubes on which the average of $|u|$ exceeds $t>0$. They are disjoint of total volume at most $\|u\|_1/t$, and on each the average is at most $2^d t$ by the parent. Outside, $|u|\le t$ a.e. by continuity. Replace $u$ on each such cube by its average. The new input has squared $L^2$ norm at most $2^d t\|u\|_1$, so the output exceeds $t$ only on a set of volume at most $2^d\|u\|_1/t$. For each discarded mean-zero difference, outside a fixed enlargement of its cube of side $l$ the absolute output integrates to at most $C$ times the $L^1$ norm of the difference. Subtract the kernel at the cube center and integrate $C l |y|^{-d-1}$ over $|y|>c l$. The discarded differences have total $L^1$ norm at most $2\|u\|_1$ and their sum converges also in $L^2$. Including the enlarged cubes proves the weak bound, extended to $L^1\cap L^2$ by approximation. For $1<s<2$ split the input at $|u|=t$. Apply the weak bound to the large part and the squared norm bound to the small part. Integrating the level estimate against $t^{s-1}dt$ gives a constant times $\|u\|_s^s$ by integrating first in $t$ on $0<t<|u|$ and $|u|<t<\infty$, respectively. Duality gives $s>2$.

The same bounds, with fixed constant factors, hold for $\Pi(D+p)$ and $L_p$ on stationary $L^s(\Omega)$, uniformly in $p$ for $|p|<1$. Indeed use the symbols at $q+p$ with smooth cutoffs at very small and very large radii, removing zero. Their kernels are Schwartz, with uniform $L^s$ **operator** bounds in physical space by convolution with rescaled smooth cutoffs, modulation and the preceding proof. For a compactly supported convolution kernel the physical bound transfers by applying it to lifted inputs truncated on a large cube enlarged by the kernel radius, integrating the $s$th power over the inner cube in expectation with uniform observation point and dividing by volume. Pass to infinite cube size. Kernel truncation in $L^1$ proves the same for each Schwartz kernel. Take the cutoffs away by strong $L^2$ convergence and the resulting $L^s$ bound by subsequences for $s\ge2$. Subtracting $\Pi(p)P_0$ is bounded. We only need exponents at least two on the stationary space.

We use that an operator with bounds $M_2,M_4$ has bound $M_2^{1-t}M_4^t$ on $L^r$, $1/r=(1-t)/2+t/4$. One proof tests the bilinear pairing on simple functions of unit $r,r/(r-1)$ norm. Keep unit vectors in their pointwise directions and replace their nonzero magnitudes by the powers $r((1-z)/2+z/4)$ and $(r/(r-1))((1-z)/2+3z/4)$, using a bilinear dual pairing. The resulting analytic scalar function divided by $M_2^{1-z}M_4^z$ has boundary moduli at most one on the strip. Apply the maximum modulus principle on rectangles after multiplying by $\exp(\epsilon z^2)$, send heights to infinity and then $\epsilon$ to zero. This gives the asserted bound at $z=t$ by density. In particular
$$
 |c|\,\|L_p\|_{L^r\to L^r}<1,\qquad c=\lambda/(2+\lambda),
 \tag{11.7}
$$
for some fixed $2<r<4$ near two since $|c|<1$. This holds also with $L_p$ replaced by the free-space projection, or its compression to a ball, and by decreasing $r$ if needed.

### Inverting on separated balls

On the occupied set solve $(\mathbf1+\lambda I L_p I) I F_p= I\mathbf1$ columnwise with constant unit inputs. Split $I L_p I$ into the self projection on each individual ball (ordinary compression of $\Pi$, modulated by $p$) and a remainder. For a self projection $M$ the inverse of $\mathbf1+\lambda M$ is uniformly bounded on the ball in $L^r$ for $r$ sufficiently close to two. Factor it as $(1+\lambda/2)(\mathbf1+c(2M-\mathbf1))$. The second multiplier $2M-\mathbf1$ has $L^2$ norm at most one by $0\le M\le1$, and bounded $L^4$ norm independently of the ball, so use the preceding interpolation and geometric series. The direct sum acts with the same bound in the mixed norm.

The remainder in $\|\cdot\|_{6,r}$ has norm at most $C(f a^{-d}+f)$ on occupied inputs. For the low part of $\Pi(D+p)$, cut off smoothly near zero physical frequency. A slightly larger smooth cutoff maps occupied inputs to stationary $L^6$ with norm at most $C f^{1-1/r}$ by summing Schwartz kernel suprema over cells and using Hölder on their occupied parts. Then apply the stationary projection bound in $L^6$ and smooth again to bound the cell supremum in sixth mean. Restriction to balls gains $C f^{1/r}$. The subtracted constant projection satisfies the same estimate. For the high part, subtract the full self projections. On a single ball the difference kernel is bounded, coming from the removed low frequencies. Distinct balls in the same cube are at distance $\gtrsim a$, giving kernel bound $C a^{-d}$. All other cubes have summable kernel bounds as in (9.11). Again use $L^1$ input norm on occupied cells and restrict the output, gaining $C f$ in total. These arguments apply to the modulated kernels with the same absolute bounds, and are justified for the singular self part by the local $L^2$ splitting of Section 9.3.

Since $f a^{-d}\to0$, invert by perturbation of the self blocks. This gives $\|I F_p\|_{6,r}\le C f^{1/r}$, agreeing with the unique $L^2$ solution. Recovering $F_p=\mathbf1-\lambda L_p I F_p$ gives (11.6)'s bound. For the recovery without output restriction, the low part has the preceding supremum bound and the high part acting from nearby cubes has the ordinary $L^r$ bound, with summable kernel tails for distant cubes. Finally $L_p$ varies strongly continuously on $L^2$ for $|p|<1$, since the only translation atom that can meet the symbol discontinuity here is the constant and it is removed. Use Section 8.2 and dominated convergence. The inverse identity gives strong $L^2$ continuity of $F_p$. Together with the uniform sixth moment of the cell $L^r$ norm, this implies continuity in $\|\cdot\|_{4,r'}$ by Hölder, first in the cell variable and then in probability (or interpolate $\|u\|_{2,2}$ with $\|u\|_{6,r}$ taking $r'$ sufficiently near two). In the sequel one such $r'>2$ suffices.

**Numerical.** The [bulk vector checks](../data/check_maxwell.txt) include Schur and resolvent identities, ellipticity, kernel differences and interpolation-scale examples. No estimated norm in these tests is used to choose the analytic smallness threshold.
