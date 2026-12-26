**Summary — proved.** In the antiferromagnetic family of S.1 the second derivative of the ground energy with respect to the total spin twist, multiplied by the number of sites, tends to $m/2$ at spin $m/2$. I derive this from the zero-twist hierarchy of Appendix T. The boundary data for the differentiated system come from a finite-ring singlet calculation at arbitrarily large auxiliary spin.

# Appendix X. Spin stiffness

## X.1. A seam and a linear equation — proved

Use [FUSION.md](FUSION.md) for the bond $h$, physical spin conventions and finite-ring Hamiltonian $H$. Write $G_r(\alpha)=\exp(i\alpha J^z)$ on the spin-$r/2$ space, using $S^z$ for the generator at physical sites. Replace the last bond $h_{N,1}$ by $G_m(\alpha)_1^* h_{N,1}G_m(\alpha)_1$. Write $H(\alpha)$ for this Hamiltonian and $E_N(\alpha)$ for its **total** lowest energy. We prove, as even $N\to\infty$,
\[
                D_N:=N E_N''(0)\longrightarrow m/2 .             \tag{X1}
\]
In the question's units at spin $1/2$ this limit is $1/4$, since the bond of S.1 is twice the bond in the question up to a scalar. Only a strictly positive lower bound for the liminf will be needed for the entropy lower estimate of Appendix Y.

Use [HIERARCHY.md](HIERARCHY.md) T.2–T.5. In the auxiliary trace of $T_r(z)$ insert $G_r(\alpha)$ to the left of the product in increasing site order. These rows at a common real $\alpha$ still commute and satisfy (T6). Indeed, the twists on two auxiliary factors give a simultaneous rotation commuting with the exchange vertex. In fusion they act by one on the singlet, and the quotient identification in T.3 is a spin intertwiner. Also $T_r(z;\alpha)^*=T_r(1-\bar z;\alpha)$ since conjugating the complex conjugate of $G_r$ by the spin reversal of S.3 restores $G_r$. The row $T_m(0;\alpha)/(m!)^N$ is the left shift sending the first spin through $G_m(\alpha)$ to the last site. Its logarithmic derivative in $z$ at zero is
\[
         T_m(0;\alpha)^{-1} T'_m(0;\alpha)
                     =-H(\alpha)-N H_m^{\rm har}.
\]
As in S.3 insert the derivative at one site at a time. The auxiliary input to each flip except the last site is the next spin. At the last site it is the first spin acted on by $G_m(\alpha)$, giving exactly the stated conjugation after undoing the twisted shift.

For fixed $N$ the simple singlet at $\alpha=0$ continues to a simple eigenvalue and a differentiable unit vector $\Omega(\alpha)$, real analytic in real $\alpha$ near zero. For instance integrate the matrix resolvent on a small enclosing circle to project the original vector and normalize. This is a joint eigenvector of the commuting rows. Denote its polynomial row eigenvalues by $\Lambda_r(z;\alpha)$. They are even in $\alpha$ by a global half-turn on physical and auxiliary spins, and have real coefficients by complex conjugation and evenness. The logarithms
\[
 h_r^N(y;\alpha)=\log\frac{|\Lambda_r(iy;\alpha)|^2}{\Phi_r(iy)^N},
 \quad
 L_r^N(y)=-\left.\partial_\alpha^2 h_r^N(y;\alpha)\right|_0
\]
are well defined for each fixed $N,r$ near zero twist, uniformly in $y$. In fact, for each such pair the whole closed physical strip stays zero free. Use (T4) on compact sets and the leading coefficient given up to sign by $\operatorname{Tr}G_r(\alpha)$ at infinity. This also gives uniform boundedness of the first two twist derivatives for fixed $N,r$. We need no common neighborhood for all $r$.

The second line of (T5) still holds by the same Poisson calculation. In (T6) at $z=iy$ the left product on this vector is $|\Lambda_r(iy;\alpha)|^2$. The difference with the singlet contribution is strictly positive at twist zero except possibly for $r=m,y=0$, by (T8). For fixed $r,N,y$ it keeps its sign near zero twist when nonzero. At $r=m,y=0$ it vanishes identically. Thus we may use (T8) and differentiate twice at zero by bounded convergence in the two convolutions. The first derivatives vanish. With $h_r^N$ now denoting the zero-twist functions,
\[
   L_0^N=0,\qquad L_r^N=p_r^N\mathcal S L_r^N,\qquad
   p_r^N=1-\exp(-h_r^N),\qquad
   \mathcal S L_r^N=s_0*(L_{r-1}^N+L_{r+1}^N).                  \tag{X2}
\]
Here $s_0(x)=1/(2\cosh(\pi x))$. At $r=m$ use also (T6) for $y$ near zero. The difference divided by $\Phi_m(iy)^N$ and its first two twist derivatives are $O_N(|y|^N)$. In the boundary derivative calculation of S.4 we can therefore differentiate twice, giving the absolutely convergent formula
\[
                 D_N=\pi N\int_0^\infty L_m^N(y)
                                 \frac{\cosh(\pi y)}{\sinh^2(\pi y)}\,dy .  \tag{X3}
\]
Indeed $\partial_x(\log|\Lambda_m(x;\alpha)|-N\log|f_m(x)|)|_{x=0}
=N e_\infty-E_N(\alpha)$. The boundary data are $h_m^N/2$ and both signs of $y$ contribute equally.

## X.2. The boundary at large auxiliary spin — proved

We claim, for fixed $N$ and uniformly on the whole line,
\[
                 L_r^N(y)=r(r+2)/6+O_{m,N}(r)\qquad(r\to\infty).       \tag{X4}
\]
Normalize the product of vertices at $iy$ by dividing by $\Phi_r(iy)^{N/2}$, so it is unitary by (T3). Write $A(\alpha)$ for its twisted trace, $\lambda(\alpha)$ for the corresponding eigenvalue. At $\alpha=0$ the physical matrix element of that product between two copies of the vacuum is scalar on the auxiliary spin. This follows by simultaneous spin invariance, the singlet property and irreducibility. Hence, with derivatives here in $\alpha$,
\[
 \langle\Omega,A''(0)\Omega\rangle
       =-\frac{\operatorname{Tr}(J^z)^2}{r+1}\lambda(0)
       =-\frac{r(r+2)}{12}\lambda(0).
\]
By normality, taking the vacuum matrix element of the differentiated eigenvector equation gives
\[
 \lambda''(0)=\langle\Omega,A''(0)\Omega\rangle+
                     2\langle\Omega,A'(0)\Omega'(0)\rangle .
\]
The last term is $O_{m,N}(r^2)$ by unitarity, $\|A'(0)\|\le(r+1)r/2$ and independence of $\Omega'(0)$ from $r,y$. But $|\lambda(0)|\ge r+1-m$ for $r>m$ by (T9) and the comparison in T.4. Use $L_r^N=-2\Re(\lambda''(0)/\lambda(0))$ to obtain (X4).

Put $b_j=j(j+2)/6$ for nonnegative $j$. The result is
\[
                b_{(r-m)_+}\ \le\ L_r^N\ \le\ b_r .                    \tag{X5}
\]
Indeed $b_r=(1-1/(r+1)^2)(b_{r-1}+b_{r+1})/2$. By the coefficient bounds of T.5 the two sides of (X5) are a subsolution and supersolution of (X2). Multiply the upper by $1+\delta$ and the lower by $1-\delta$, $0<\delta<1$. On any sufficiently high boundary $R$ these bound $L_R^N$ by (X4). The finite interval comparison follows by taking the largest positive excess in sup norm, since $p_r^N\le 1-1/(r+1)^2<1$. Let $\delta\downarrow0$. In particular
\[
  \frac{1}{4(1+\exp d_N(y))}\le L_m^N(y)
       \le C_m\exp(-d_N(y)),\qquad
          d_N(y)=-N\log|\tanh(\pi y/2)|.                             \tag{X6}
\]
For the lower bound take the contribution of $m+1$ alone in (X2), using $b_1=1/2$, and bound $p_m^N$ from below by (T8). The upper bound uses the bounded neighbors at $m$ in both equations. This already proves strict positivity of the liminf in (X1) by integration on $y=(\log N)/\pi+[0,1]$.


## X.3. Evaluation of the limit — proved

Use the one-end profile $h_r(x)$ and $d(x)=2e^{-\pi x}$ of T.4. Then
\[
 L_r^N((\log N)/\pi+x)\longrightarrow U_r(x),\qquad
 U_0=0,\quad U_r=p_r\mathcal S U_r,\quad
 p_r=1-e^{-h_r},\quad b_{(r-m)_+}\le U_r\le b_r .                    \tag{X7}
\]
Indeed the zero-twist profiles converge locally uniformly by (T14), or by equicontinuity on compact sets from (T8), convergence of the translated drive there and uniqueness in T.4. Equicontinuity of the translates in (X7) follows also, from (X2),(X5) and continuity of translations in $L^1$ for $s_0$. Take a diagonal subsequence converging on compacts and use bounded convergence in each convolution. Two possible limits differ by $O_m(r)$ uniformly in $x$. Bound the absolute difference from above by $\delta b_r$ using the same finite interval comparison as for (X5), and send $\delta\downarrow0$. This proves (X7).

By (X3),(X6), as in (T15), we have
\[
                  \lim D_N=\pi\int_{\mathbb R} d(x)U_m(x)\,dx.
\]
Indeed $0<y<1/4$ contributes exponentially little by absorbing the inverse square in two powers of $\tanh(\pi y/2)$. On the rest the translated integrand is bounded by $C_m d e^{-d}$ since $d_N(y)\ge2Ne^{-\pi y}$, and $N\cosh(\pi y)/\sinh^2(\pi y)\to d(x)$ in the translated coordinates.

Use $W_r=h'_r$ of T.4. As in (T16), multiply $W_r/p_r-\mathcal S W_r=1_{\{r=m\}}\pi d$ by $U_r$, subtract $W_r$ times the equation $U_r/p_r-\mathcal S U_r=0$, integrate on the entire line and sum up to $R>m$. This gives
\[
 \pi\int d U_m
   =\int\left[W_R(s_0*U_{R+1})-U_R(s_0*W_{R+1})\right] .              \tag{X8}
\]
Every convolution pairing is absolutely integrable since $W_r\ge0$ has mass $A_r$ from T.4, and each $U_r$ is bounded.

Here is a useful regularity detail for taking the boundary to infinity,
\[
            \|W_{r+2}-W_r\|_1=o_m(1/r).                             \tag{X9}
\]
Fix $M>m$. By T.5, for $r>M$, $W_r\le K_{r,M}*W_M$, from the first-arrival representation and the upper weights $q_r$. Consequently
\[
 \|K_{r,M}*W_M-W_r\|_1
     =\frac{M+1}{r+1} A_M-A_r,\qquad
 A_r=2\log\frac{r+1}{r+1-m}\quad (r>m).
\]
For fixed $M$, $r\|K_{r+2,M}-K_{r,M}\|_1\to0$. To see this, the densities $r^2 K_{r,M}(r x)$ have transforms $r\widehat K_{r,M}(t/r)$ tending by (T11) to
\[
          (M+1)e^{-|t|/2}(1+|t|/2).
\]
For $r\ge 2M+2$ they are bounded in transform by $C_M(1+|t|)e^{-|t|/4}$. The limit is the transform of the positive integrable density $(M+1)2a^3/(\pi(a^2+x^2)^2)$, $a=1/2$, of mass $M+1$, by integrating the exponential on the half-line. Thus there is pointwise convergence by inversion, and $L^1$ convergence by convergence of masses, applying dominated convergence to the minimum with the limiting density. The same proof gives the same limit for $r^2 K_{r+2,M}(r x)$. By the triangle inequality the limsup of $r\|W_{r+2}-W_r\|_1$ is at most $2((M+1)A_M-2m)$, which goes to zero as $M\to\infty$.

In (X8) put $U_r=r^2/6+V_r$, with $\|V_r\|_\infty=O_m(r)$ by (X7). Average the identity over $R=B,\ldots,2B$. After shifting one sum and moving the convolution, the internal error terms are integrals of $V_r$ against $s_0*(W_{r-1}-W_{r+1})$, each $o(1)$ by (X9). The two unpaired end terms are bounded before division by $B+1$. The main term at $R$ is
\[
        \frac{(R+1)^2 A_R-R^2 A_{R+1}}{12}\longrightarrow m/2,
\]
by the Taylor expansion of the logarithm through order $R^{-2}$. This proves (X1).

## X.4. A sign constraint at spin one — proved

Here is a separate consequence of the mixed row calculation. At $m=2$ the entire normalized center row is bounded below by minus the identity,
\[
   \frac{T_2(1/2+iy)}{(9/4+y^2)^N}
       =\frac{T_1(iy)T_1(iy)^*}{(9/4+y^2)^N}-1\ \ge -1 .
\]
This is (T6) at $r=1$. The denominator is precisely the bulk factor by (T7), since $f_0=1$ and $f_2(1/2+iy)$ is real positive by definition. In particular the ground eigenvalue there at $y=0$ is positive for large $N$ by (T1),(T4). For any negative eigenvalue at $y=0$ the $D$ of (S7) satisfies
\[
    ND\ge N l_N(1/2)=\frac{\pi}{4}
             +\frac{\pi}{4\log^3 N}+o(\log^{-3}N).
\]
This reaches the bulk contribution in the estimate, and gives no fixed positive margin over it. No upper spectral gap estimate for the rest of the spectrum follows here.

**Numerical.** [tests/stiffness.py](tests/stiffness.py) checks the twisted matrices, energy curvature, (X2),(X3),(X5) and the large auxiliary spin singlet overlap. It also checks (X7),(X8) with finite cutoffs, and the sign constraint on the entire zero-weight space for two small rings. See [output/stiffness.txt](output/stiffness.txt). The integral on the grid has errors from the auxiliary boundary, the spatial cutoff, the quadrature and the iteration. All the limits in this appendix are proved analytically.

