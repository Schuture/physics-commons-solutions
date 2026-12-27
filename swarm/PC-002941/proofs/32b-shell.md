# 32B. Exact dispersion crossings and width in momentum

**Proved.** In the real-frequency example one can place the measurement at an exact zero of the dispersive part. This also identifies a linewidth without postulating a complex dispersion law. All statements are local to a fixed number of scaled widths about (28.1).

For real $p>0$, at each small $E>0$ put
$$
    \mathcal D(p)=\operatorname{Re}[(G^\perp_{pn}(E+i0))^{-1}],
       \qquad \operatorname{Re}B=(B+B^*)/2.
$$
In the window $|p^2-P^2|\le B W$ for any fixed $B>0$ and $E$ sufficiently small, each ordered eigenvalue of $\mathcal D$ passes through zero exactly once. The crossings $p_j$ may coincide. At any such crossing
$$
 \begin{split}
       p_j &=P+o(W/P),\\
       \mathcal D'(p_j)&=\tfrac{4P}{\pi}\mathbf1+o(P),\\
       -\operatorname{Im}[(G^\perp_{p_j n}(E+i0))^{-1}]
             &=W\big(\sqrt{2/\pi}\,|D_*|\mathbf1+o(1)\big).
 \end{split}                                                     \tag{32B.1}
$$
For any unit transverse $e$, in a sufficiently large fixed scaled window the function $\operatorname{Im}(e^*G^\perp_{pn}(E+i0)e)$ has a single maximum, and its full width at half maximum is
$$
                    \frac{W}{P}\sqrt{2\log 2}\,|D_*|
                                 +o(W/P).                      \tag{32B.2}
$$
All estimates are uniform in $n,e$. Width, inverse loss, and the spatial profile are given separately because the line shape is Gaussian.

## Derivative estimates

We strengthen (28.3) to convergence with two derivatives in the variable $x=(p^2-P^2)/W$. It suffices to prove for $0\le j\le3$ on a neighborhood of this window
$$
         \|\partial_p^j G^\perp_{pn}(E+i0)\|
                           \le C_j E^{j/2} W^{-1-j}.            \tag{32B.3}
$$
Indeed $p\asymp\sqrt E$, $W=o(E)$. Thus the scaled functions in (28.3) have three uniformly bounded derivatives on any fixed compact interval of $x$. Uniform convergence gives convergence with two derivatives on a slightly smaller interval by finite differences with Taylor errors, first for the first derivative and then the second.

Apply the low-source proof of (30.2) at $\eta=E^{10}$ with $n$ there equal to $L(E)$. Here and below $p$ derivatives are directional on the ray. In twisted coordinates put $A=A_b(D+pn)$, $B=A^{1/2}$, $S^a=A+V$ and $R=(S^a)^{-1}$. Put $r=\eta+E^\mu h_L y$ as in (30.8). We have $\|V\|\le C E$ with the same bound on its first three momentum derivatives, $\|R\|\le C/r$, and
$$
  \|BR\|+\|RB\|\le C\sqrt E/r,\qquad
                         \|BRB\|\le C E/r .                    \tag{32B.4}
$$
For the first estimate take the real part of the equation for $R u$, giving
$\|B R u\|^2\le \|R u\|\|u\|+CE\|R u\|^2$, and use the adjoint as well. For the second apply the same argument to $R B u$ using $\|R B u\|\le C\sqrt E\|u\|/r$ and
$|\langle R B u,B u\rangle|\le\|B R B u\|\|u\|$.
Here $r\le C E$.

The first derivative of $A$ has form $B D_1+D_1^* B$ with a uniformly bounded multiplier $D_1$. For scalar symbols this follows from the bounded radial derivative of the square root, using the value zero at the origin for $D_1$ if necessary. For $A_b(q)=a(|q|)T(\hat q)$ use $a'/(2\sqrt a)$ times the directional radial derivative of $|q|$ on the transverse space, and $-\sqrt a\,(\partial_p\hat q)\hat q^T$ in the transverse-longitudinal block of $D_1$. This is bounded since $\sqrt a/|q|$ is bounded. The derivative of $A_b$ at zero vanishes. Higher derivatives of $A_b$ are bounded. Thus differentiating $R$ a total of $j$ times costs at most $C_j E^{j/2} r^{-1-j}$. In the inverse product rule each first derivative of $A$ gives a factor $B$ on one neighboring inverse. If two such factors land on the same inverse use the second bound of (32B.4). First derivatives of $V$ already cost $O(E)$. An insertion with $l\ge2$ derivatives costs a bounded factor and one inverse, sufficient since $r^{-1}\le C_l E^{l/2}r^{-l}$. The smooth cutoff end factors obey the same required estimates.

Applying $\partial_t+i\varsigma\partial_y$ as in (30.9) costs at most an extra $C y^9$ in this argument. More explicitly, first insert the term (30.9) between inverses and then apply the $p$ derivatives. This new insertion with any of those derivatives still costs $C y^{10} h_L^{11} E^\mu$, hence at most $C y^9$ with its extra inverse. The preceding derivative count on the remaining inverses persists. The top and area integrals therefore give the right side of (32B.3) at $\eta=E^{10}$, since the extra powers of $y^{-1}$ are integrable with $y^9$. The packet errors in Section 30.1 are negligible. Move the final height to zero by the **unimproved** mixed derivative bound (32.1) at cost $C_j E^{10} W^{-j-2}$. As $E^{10}/W=o(E^{3/2})$, this proves (32B.3).

## Consequences of the profile

Write $F(x)=i\int_0^\infty e^{-ixt-D_*^2 t^2/2}\,dt$. Its imaginary part is the strictly positive Gaussian of Section 32.3. Integration by parts gives $D_*^2 F'(x)=1-x F(x)$ so $\operatorname{Re}F(x)$ has the strict sign of $x$ off zero by the integrating factor. At zero $\operatorname{Re}(1/F)'=2/\pi$. Thus on a small fixed neighborhood of zero the derivative of $\mathcal D/W$ in $x$ is positive definite uniformly by the convergence just proved. Off this neighborhood the matrices have the strict sign of $x$ on any fixed compact window. By the variational characterization on finite-dimensional subspaces, strict increase in the form sense with a uniform derivative lower bound implies strict increase of every ordered eigenvalue there. The intermediate value property and uniform convergence give the crossings with $x=o(1)$. Changing derivative by $dx/dp=2p/W$ proves (32B.1). The Gaussian has negative second derivative near zero, nonzero first derivative elsewhere and half-height at $x=\pm\sqrt{2\log 2}|D_*|$. Apply the same $C^2$ convergence and the change of variable to obtain (32B.2).

**Numerical.** [The shell tests](../data/check_shell.txt) include the transverse derivative decomposition, both scaled inverse estimates in a matrix example and the two profile constants.
