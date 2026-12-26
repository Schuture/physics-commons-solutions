**Summary — proved.** For the spin-$1/2$ chain, the current of the energy current has a nonzero bulk term. After subtracting it, the expectation in the sector ground states of magnetization zero and one is $v^2$ times the finite-size correction of the energy density up to $O(N^{-2}\log^{-2}N)$, where $v=\pi/2$. We derive this response using alternating spectral parameters. This supplement uses [BETHE.md](BETHE.md), especially (E2)–(E11). It is independent of the entropy proof in §§1–10 of [NOTES.md](NOTES.md).

# Energy currents and alternating row parameters

## H.1. Local definitions and the diagonal estimate — proved

Use $B_i$ from Appendix A on bond $(i,i+1)$ in the conjugated basis. Equivalently, in the physical basis $B_i$ is minus the exchange of the two spins. Define
\[
 h_i=-B_i/2-1/4,\quad j_i=\frac i4[B_{i-1},B_i],\quad
 C_i=[B_{i-1},[B_i,B_{i+1}]],\qquad t_i=(C_i-2B_i)/8 .          \tag{H1}
\]
In the prefactor of $j_i$ the $i$ is the imaginary unit. Physical time differentiation is $\partial_\tau O=i[H,O]$ in the appropriate basis. On the ring
\[
 \partial_\tau h_i=j_i-j_{i+1},\qquad
 \partial_\tau j_i=t_{i-1}-t_i,\qquad [H,\textstyle\sum_i j_i]=0. \tag{H2}
\]
In the second identity the bonds $i-2,i+1$ give $C_{i-1},-C_i$ in the numerator with denominator eight. The bonds $i-1,i$ give $2(B_i-B_{i-1})$, since $B_i^2=1$ and the adjacent $B$'s satisfy the braid relation. We call $t_i$ the flux of the energy current. The additive constant matters when quoting its value.

Take $k=0$ or $1$ and let $\langle\cdot\rangle_k$ denote the sector ground vector of E.1. We will show
\[
 \left\langle t_i-t_\infty-v^2(h_i-e_\infty)\right\rangle_k
      =O\left(\frac1{N^2\log^2 N}\right),\qquad
 t_\infty=\frac{1-\tfrac32\zeta(3)}4,\qquad e_\infty=\tfrac14-\log 2.    \tag{H3}
\]
Here $\zeta(3)=\sum_{m\ge1}m^{-3}$. The statement is as $N\to\infty$ through even integers.

## H.2. An exact eigenvalue derivative — proved

Use $T(u;z)$ with the parameter at site $i+1$ equal to $u+s_i$, $s_i=(-1)^i z$. In this section $s_i$ denotes the displacement, and $s(x)$ continues to mean $C_{1/2}(x)$ from E.4. The matrices commute for varying $u$ at fixed $z$ by (A1), where the common shift at each site cancels in the auxiliary difference. For $z$ near zero let
\[
 D(z)=(\partial_u T)(0;z)T(0;z)^{-1}.
\]
The inverse exists by continuity from translation. The eigenvalue $d_N(z)$ in the chosen sector continuing the one on the positive Perron vector at $z=0$ is simple near zero by (A4) and sector simplicity. It is the logarithmic derivative in $u$ at zero of the corresponding row eigenvalue. Indeed the positive row near $u=1/2$ has a simple Perron vector analytic in the displacements, and commutation identifies that line. All analyticity assertions here are for each fixed $N$.

Write $A_i=[B_i,B_{i+1}]$, $W_i^b=B_i B_{i+1}B_i$. Up to terms of degree at least three in $s_i$ the expansion is
\[
 D=\sum_i B_i+\sum_i s_i(A_i-1)
       +\sum_i s_i^2(B_i+B_{i+1}-W_i^b)+\sum_i s_i s_{i+1} C_{i+1}.       \tag{H4}
\]
For verification, use independent shifts first. When at least one vertex has parameter zero, the row equals the ordered product of the $1+s_i B_i$ followed on the right by translation, with increasing cyclic indices starting after a zero. This follows by moving the auxiliary exchanges to the right, or following the two wires at each displaced vertex through the ordinary exchanges. In the derivative with respect to a single shift keep one other parameter zero. This suffices for every monomial needed here since at most three indices occur. The logarithmic derivative on the left of the row for that shift is $B_i(1+s_i B_i)^{-1}$ conjugated by all earlier factors. Its own expansion is $B_i-s_i+s_i^2B_i$. Conjugating $B_i$ by the preceding factor adds $s_{i-1} A_{i-1}+s_{i-1}^2(B_i-B_{i-1} B_i B_{i-1})$. The next conjugation adds the double commutator in (H4). Summing gives (H4).

Let $\Omega$ be the real unit Perron vector at zero. The derivative of its right eigenvector with $\langle\Omega,\Omega(z)\rangle=1$ is
\[
 V=\tfrac12\sum_i(-1)^i B_i\Omega .
\]
Indeed it is orthogonal to $\Omega$ by translation, and commuting $\sum_l B_l$ through the alternating sum gives $-D'(0)\Omega$. This also gives $d_N'(0)=0$. Set $b=\langle B_i\rangle_k$, $c=\langle C_i\rangle_k$ and $w_b=\langle W_i^b\rangle_k$. For the second coefficient, (H4) gives
\[
 \frac1N[z^2]d_N(z)
  =2b-w_b-c+\frac1N\langle\Omega,D'(0)V\rangle
  =b-c/2=-4\langle t_i\rangle_k .                               \tag{H5}
\]
In fact the additional term is $\frac14\sum_l(-1)^l\langle[A_i,B_{i+l}]\rangle_k$ since $A_i$ is real antisymmetric and $B_{i+l}$ real symmetric. The nonzero possibilities in order $l=-1,0,1,2$ have expectations $-c,-2(b-w_b),2(b-w_b),c$. This gives $c/2-b+w_b$ for the term.

## H.3. Alternating Bethe equations — proved

Let $p(x)=2\arctan(2x)$, $d(x)=2\arctan x$, $n=N/2-k$ and $I_j=j-(n+1)/2$ as in E.3. For small real $z$ set
\[
 p_z(x)=\tfrac12\big(p(x+iz)+p(x-iz)\big).
\]
There is a symmetric real list $u_j(z)$, ordered and analytic in $\xi=z^2$ near zero, continuing a list from E.3 and satisfying
\[
 N p_z(u_j)-\sum_l d(u_j-u_l)=2\pi I_j,\qquad
 d_N(z)=-\frac N{1-z^2}+2\pi\sum_j s(u_j(z))+O_N(z^4).              \tag{H6}
\]

Here are details justifying continuation of the eigenvalue. In E.2–E.3 give site $i+1$ parameter $w+\zeta s_i$ and use $x=1-2w/\zeta$, so the arguments in (E5) of the two vacuum weights are $x-2s_i$. For $\zeta$ near $\pi/2$ and $z$ near zero the implicit solution at the free point continues, with the driving phase equal to the average of $p_\zeta(u+iz)$ and $p_\zeta(u-iz)$. The commutations (E2) are unchanged. Only the products of the vacuum eigenvalues change. Nonvanishing and overlap with the left Perron vector follow by continuity at the free homogeneous point. The positive row is primitive on the sector for $|x|<1/2,\ |z|<1/8$ and $0<\zeta\le\pi/2$. After the normalization of E.3 it is analytic also at $\zeta=0$. The maximal-minor argument there therefore gives vanishing maximal minors for all these parameters. To pass to the endpoint use the following basis of the unknown trigonometric polynomials for $0\le j\le n$,
\[
 e^{-i\zeta nx/2}\left(\frac{e^{i\zeta x}-1}{i\zeta}\right)^j ,
\]
which at zero becomes the polynomial basis $x^j$. For each fixed tuple of rows in $x$ the minors vanish by analytic continuation from the open set near the free point.

Thus the rational equation for a polynomial $q$ of degree $\le n$ is
\[
 \Lambda(x;z)q(x)=(-1)^n
 \left(\big((1+x)^2-4z^2\big)^{N/2}q(x-2)
      +\big((1-x)^2-4z^2\big)^{N/2}q(x+2)\right).                \tag{H7}
\]
Here $\Lambda$ uses the normalization $2^N T((1-x)/2;z)$. It is polynomial in $x$ since the row at $x=0$ is simple on its Perron line and commutes with all the others. At $z=0$ there is just one line of polynomial solutions. The Wronskian argument of E.3 now gives a polynomial of degree at most $2n-2<N$ with a zero of order at least $N$, and a periodic rational function must be constant. By E.3 the monic solution has degree $n$ with distinct imaginary roots. Choose $n$ independent rows, normalize the leading coefficient to one and solve near zero. The monic solution remains unique, is real for real $z$, and is even in $z$ by one-site translation. It has parity $(-1)^n$ in $x$ since $\Lambda(x;z)=\Lambda(-x;z)$ by partial transpose at every site and the exchange of the two displacements. Thus its roots near $2i u_j(0)$ remain purely imaginary, being individually fixed by reflection about the imaginary axis, and are analytic in $\xi$ by simplicity. Substituting these roots in (H7) gives the counting equations in (H6) after taking the same continuous phases as at zero. Finally differentiate (H7) at $x=1$ and multiply the logarithmic derivative by $-2$. The second vacuum product and its derivative there contribute only $O_N(z^4)$ for $N\ge4$, since its derivative is zero and its value $(-4z^2)^{N/2}$. This proves (H6).


## H.4. A lower bound for the counting slope — proved

Use $P,\rho,K,R,F,e,\delta,L$ and equations (E7)–(E11), first at $z=0$. In particular the error $e$ of the counting staircase is bounded and odd away from its jumps. We check a bound up to the outermost root. There is a constant $c_0>0$ such that
\[
 F'(x)\ge c_0 N\rho(x) \quad(|x|\le u_n),\qquad
 \sum_j 1/F'(u_j)=O(1+L).                                        \tag{H8}
\]
Set $M=\|e\|_\infty$, $M_-=\operatorname{ess\,sup}_{x>0}(-e(x))$, $m(x)=N(1/4-P(x))$. The even kernel $R=C_{1/2}*\rho$ decreases on $[0,\infty)$ by convolution (write both factors as integrals of centered interval indicators). It has $R(0)=(\log2)/\pi$ by E.5. Therefore
\[
 F'\ge N\rho-2R(0)M .
\]
The right side is positive on $x\ge0$ where $m(x)\ge 3M/20$, for all large $N$. Indeed $1/2\le M=O(1)$ and $N\rho/m\to\pi$ at the last such point, while $3\pi/20>2R(0)$. In this initial region $e\ge-1/2$ because $F$ increases and $e$ starts at zero or $-1/2$ and resets to $-1/2$ at roots. Farther right, (E13) gives
\[
 e(x)\ge -3M/20-M_-/2-o(1).
\]
Here the contribution of negative $y$ to $(R*e)(x)$ is $o(1)$ uniformly since $x\to\infty$. It follows that $M_-\le\max(1/2,3M/10)+o(1)$.

If $M>\max(1,k)$ and the absolute maximum comes from positive $e$ on the positive axis, it must occur before a next root $y$. Beyond the last root $e\le k/2+M/2$ by (E13) with equality in that counting formula. Such maxima with $M>1$ must occur at $x\to\infty$, since on every fixed compact interval the staircase oscillates between $-1/2$ and $1/2$ by (E9) and the preceding discussion there. Comparing to the left limit at $y$ by (E8) gives
\[
 M-1/2\le (R*e)(x)-(R*e)(y)\le (M+M_-)/2+o(1).
\]
Together these inequalities imply $M\le3/2+o(1)$ and $M_-\le1/2+o(1)$. Indeed a subsequential limit greater than $3/2$ would require the positive maximum case by the bound on $M_-$, giving $M\le1+\max(1/2,3M/10)+o(1)$, impossible.

Taking the right limit at $u_n$ in (E13), now an equality, gives $m(u_n)\ge1/4-o(1)$, since $u_n\to\infty$ by (E8). Thus $N\rho\ge\pi/4-o(1)$ throughout the roots, using symmetry, and $3R(0)<\pi/4$. This proves the first estimate in (H8). For the second, (E8) bounds the number of roots in any unit interval by $O(1+N\sup\rho)$ there. The variation of $\log\rho$ on such an interval is bounded, and the roots lie in $[-L-O(1),L+O(1)]$ by E.5. Consequently the sum of $1/F'(u_j)$ in each unit interval is bounded.

## H.5. Differentiating the edge calculation — proved

A dot here denotes derivative with respect to $\xi=z^2$ at zero. Add subscript $z$ to the counting functions $F,e$ for the deformed list, and put
\[
 \rho_z(x)=\tfrac12(\rho(x+iz)+\rho(x-iz)),\qquad P_z(x)=\int_0^x\rho_z(y)\,dy .
\]
The identities (E8) hold with $P_z,\rho_z$ in the bulk terms and unchanged $R$, by the same convolution or shifting the two sources. In particular
$\dot P=-\rho'/2$. Put
\[
 w=\frac{\rho'}{2\rho}=-\frac\pi2\tanh(\pi x),\qquad
 W=\dot F+w F'.
\]
The purpose of using $W$ is that the derivative of $N P_z(x+\xi w(x))$ is zero. We claim for each fixed nonnegative integer $a$,
\[
 \sup_x |W^{(a)}(x)|\le C_a L^{-3/2}.                              \tag{H9}
\]
As distributional identities,
\[
 \dot e+w e'=W\,dx-\sum_j \frac{W(u_j)}{F'(u_j)}\delta_{u_j},\qquad
 W=R*(\dot e+w e')+G,\quad
 G(x)=\int R(x-y)(w(x)-w(y))\,de(y).
\]
For the first equality differentiate $F_z(u_j(z))=I_j$. In the formula for $G$, $de$ means the distributional derivative in space. The cancellation of the bulk terms and (E8) give the second equality.

For each fixed $a$,
\[
 |G^{(a)}(x)|\le C_a(L+|x|)^{-2}.
\]
To see this integrate by parts in $y$ once to use $e$ instead of $de$. For $|y|\le L/2$ integrate again using (E9) and its reflection. The primitive there is $O(e^{-\pi L/2})$, and the kernels and derivatives are bounded by $C_a(1+|x-y|)^{-2}$. This gives the claimed estimate including the endpoint terms, by considering $|x|\le L$ and $|x|>L$ separately. For $|y|\ge L/2$ with opposite signs of $x,y$ the differentiated kernel is bounded by
$C_a[(1+|x-y|)^{-3}+e^{-2\pi|y|}(1+|x-y|)^{-2}]$.
For the same sign, if $|x|<L/4$ use this same bound. Otherwise on $|y-x|\le |x|/2$ there is exponential decay in $|x|$ from the difference of $w$'s or a derivative of $w$. On the rest use the preceding bound again. Integration gives the assertion.

Apply $\delta_0+K$ by convolution and use $(\delta_0+K)*R=K$ to get
\[
 W(x)+\sum_j K(x-u_j)W(u_j)/F'(u_j)=G_1(x),\qquad G_1=G+K*G .
\]
The preceding bounds hold for $G_1$ as well, by splitting the convolution according as the displacement is at most $|x|/2$ or larger. Evaluate at the roots and take the scalar product with $W(u_j)$ weighted by $1/F'(u_j)$. The matrix $[K(u_j-u_l)]$ is positive semidefinite by the nonnegative Fourier transform in E.4. Thus
\[
 \sum_j\frac{|W(u_j)|^2}{F'(u_j)}
 \le\sum_j\frac{|G_1(u_j)|^2}{F'(u_j)}=O(L^{-3}),
\]
using (H8). Differentiating the displayed equation for $W(x)$ in $x$ now proves (H9) by Cauchy–Schwarz, since the sum of $|K^{(a)}(x-u_j)|^2/F'(u_j)$ is uniformly bounded by the unit-interval estimate in H.4.

Let $\mathcal J(z)$ be the expression in (E11) with $e_z$ in the integrand. Then
\[
 \dot{\mathcal J}=O(L^{-2}).                                      \tag{H10}
\]
For detail put $B(x)=\int_0^\infty R'(x+y)e(y)\,dy$. For $x\ge0$ we have $|B^{(a)}(x)|\le C_a(L+x)^{-2-a}$ by (E9) on $y\le L/2$ and (E7) above it. In $\int_0^\infty B(x)\dot e(x)\,dx$ the $W$ and atomic terms cost $O(L^{-5/2})$ by (H9),(H8). For $-w e'$ integrate by parts, using $w(0)=0$, bounded $w$ and integrable $w'$, giving $O(L^{-2})$. Both differentiated factors cost the same. Differentiation under the integrals for fixed $N$ is valid by splitting at the moving roots, with the fixed jump at zero treated by the right limit. Away from a bounded region the differentiated counting functions are bounded for each fixed $N$ near $z=0$ by (H6) and the explicit rational phase derivatives.

For use with (E10), put
\[
 A(z)=(\cos\pi z)^{-1},\qquad b_z(x)=\rho'(x)+\pi A(z)\rho_z(x),\qquad x\ge0 .
\]
The functions $b_z$ and their derivatives of any fixed order in space and in $\xi$ near zero are $O(\rho^3)$ there. The leading $e^{-\pi x}$ terms cancel, as follows by expanding the hyperbolic secant on $x\ge1$. We have, for both the value and the $\xi$ derivative at zero,
\[
 N\int_0^\infty e_z b_z
       =-\pi A(z)J_\delta(0)+O(N^{-1}),                         \tag{H11}
\]
where $J_\delta$ is the mean-zero periodic primitive in E.4. To justify differentiating the error, make the substitution $x\mapsto x+\xi w(x)$ in that integral. This fixes zero and is increasing for small $\xi$. The new counting function $\widehat F$ has derivative in $\xi$ equal to $W$ at zero. The new weight $\widehat b$ includes the Jacobian and obeys the same bounds as $b_z$. On $[0,L]$ we have $\widehat F'\ge c N\rho$ at zero, and all spatial derivatives of positive order are $O_a(N\rho)$ there, also after one $\xi$ derivative by (H9). One can vary $L$ by a bounded decrease to avoid a root at the upper endpoint. For each fixed $N$ the sawtooth relation then persists on $[0,L]$ for sufficiently small $\xi$. In the two integrations by parts of (E10) the first weight is $\widehat b/\widehat F'$, and the next is $(\widehat b/\widehat F')'/\widehat F'$. Their bounds with the necessary derivatives are $O(\rho^2/N)$ and $O(\rho/N^2)$, respectively, unchanged after a $\xi$ derivative. The primitives at $\widehat F$ have bounded derivatives in $\xi$ almost everywhere, since they are Lipschitz and $W$ is bounded. This proves the differentiated remainder bound on that interval, with leading lower endpoint $-N J_\delta(0)b_z(0)/F_z'(0)$. At zero and to first order, $F_z'(0)=N\rho_z(0)+O(1)$ by (E8),(H9) and $\dot P+w\rho=0$. Since $b_z(0)=\pi A(z)\rho_z(0)$ this gives the term in (H11). The tail from $L$ before multiplication by $N$ costs $O(N^{-3})$ for both value and derivative, by boundedness of $e$ and the formula for $\dot e+w e'$ with (H8)–(H9) and the unit-interval bound. This proves (H11).

Finally (E11) holds identically near zero with $e_z,\rho_z,\mathcal J(z)$ since the jump values and limits are unchanged. From (H6) and (E8) we get, through first order in $\xi$,
\[
 \begin{split}
 d_\infty(z)&=-1/(1-z^2)+2\pi\int_{\mathbb R} s(x)\rho_z(x)\,dx,\\
 N(d_N(z)-N d_\infty(z))
 &=4\pi N\int_0^\infty e_z\rho'\\
 &=-4\pi^2 A(z)\big(k^2/4-\delta/8-\mathcal J(z)+J_\delta(0)\big)
      +O(N^{-1}).
 \end{split}
\]
In the first integral for the finite-size term, $\rho'$ is undeformed because the test $s$ in the root sum is undeformed. The last error bound includes its derivative at zero. By Fourier transformation as in E.5,
\[
 \dot d_\infty=-1+\int_0^\infty\frac{y^2}{1+e^y}\,dy=-1+\tfrac32\zeta(3)
\]
by summing the alternating exponential series. Since $\dot A=\pi^2/2$, (H10) gives
\[
 N(\dot d_N-N\dot d_\infty)
    =(\pi^2/2) N(d_N(0)-N d_\infty(0))+O(L^{-2}).
\]
Now $d_N(0)=-2E_k(N)-N/2$, $d_\infty(0)=-2e_\infty-1/2$. Use (H5) and $v^2=\pi^2/4$ to get (H3).

**Numerical.** `tests/stress.py` and `output/stress.txt` check the two conservation equations, (H4)–(H6), the counting slope, the derivative in moving coordinates and the rescaled diagonal flux. A first ordinary central difference missed the tolerance for the second-order term. The script cancels the leading step-size error with a second difference at half the step. No numerical value enters the proof.

