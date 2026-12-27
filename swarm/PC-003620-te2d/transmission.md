# How much crosses an angular cutoff?

**Proved.** In a single strip with the full same-sign interaction, the mean squared norm crossing a transverse cutoff is \(O(\epsilon^2 S)\) at propagation time \(S\), with no logarithm. We prove this by continuing the transverse position of the strip into a complex half disk and estimating the determinant of the compression of the evolution on one side of the cutoff. The resulting bound gives a comparison to dynamics damped outside each angular interval. It will be used for the gap count in [count.md](count.md). This chapter uses the two traces in [strip.md](strip.md) §1. All arguments through §4 are **proved**.

## 1. The transmission estimate

Let \(0<\epsilon\le2^{-1000}\), \(0\le s\le1/32\), \(\sigma=\pm1\). Use the spectral coordinates of [blocks.md](blocks.md) §2. Take any interval \(I\subset[-.25,.25]\), and translate it and all its marked points by \(c\) uniform on \([-.01,.01]\). Write \(p\) for the **untranslated** transverse variable. In these coordinates use
\[
 \begin{gathered}
 d_s(w)=\sqrt{1+s-w^2},\qquad G_s(w)=(2d_s(w))^{-1/2},\\
 H(c)=z-\sigma d_s(p+c)
       -\sigma\epsilon(1+s)G_s(p+c) V G_s(p+c).
 \end{gathered}
\]
Here \(z\) is the axial variable and \(V\), compressed to \(I\), is multiplication by the normalized potential, of norm at most one. Translating to these coordinates preserves the transverse norm of strip.md since the momentum differences do not change.

At \(b\in I\), let \(P\) be the projection onto one side of \(b\) in \(I\), \(Q=1-P\). Let \(\Lambda\) be any bounded nonnegative diagonal function of \(p\) vanishing on \(P\), fixed in the untranslated variables. At either time sign \(\eta=\pm1\), define
\[
         U_c(S)=\exp\!\left(S(-i\eta H(c)-\Lambda)\right),
                             \qquad S\ge0.
\]
These are contractions. For example expand by the integral equation with the diagonal free evolution and bounded perturbations, or take the finite sections of §3 and pass to the strong limit. We use the norms with the common axial phase stripped off as in strip.md §1.

**Lemma T.** For either choice of side and time sign,
\[
       \mathbb E_c\left(\|Q U_c(S)P\|_2^2+\|P U_c(S)Q\|_2^2\right)
                                  \le 2^{80}\epsilon^2 S.         \tag{T1}
\]
In particular \(\Lambda=0\) is allowed. The sign and the cutoff are independent of \(c\). For the undamped evolution, integrating over \(b\) also bounds the first moment of transverse displacement:
\[
  \mathbb E_c\int\sum_{q=(u,v)} |u|\,
             |(U_c(S))_q(p)|^2\,dp\le 2^{80}\epsilon^2 S .        \tag{T2}
\]
Indeed a transition from \(p\) to \(p+u\) lies on opposite sides of a set of cuts of length \(|u|\). The two norms in (T1) count the two directions. We now prove (T1).

## 2. A finite determinant bound

Use any finite list of allowed momenta with unshifted transverse coordinates \(p_j\in I\), any real axial entries \(z_j\), and a Hermitian contraction \(V\) on this list. We first assume
\[
          L_j=|p_j-b|\ge g=2^{24}\epsilon
                                   \quad\text{for every }j .
\]
Use \(L\) for the corresponding diagonal. Write
\[
  \Omega=\sum_{i\in Q,\ j\in P}\frac{|V_{ij}|^2}{L_i+L_j} .
\]
For finite matrices in this section use ordinary trace and the associated Schatten norms, in particular \(\|X\|_2^2=\operatorname{tr} X^*X\). We prove the analogue of (T1) with right hand side \(2^{42}\epsilon^2 S\,\Omega\). Empty blocks give zero, so suppose both sides are nonempty.

### 2.1. Upper estimate on a half disk

Let \(\nu=1\) if \(P\) lies above \(b\) and \(\nu=-1\) otherwise. With \(R=.02\) and \(|\zeta|\le R\), use the analytic continuation
\[
 A(\zeta)=\eta H(\sigma\eta\nu\zeta)-i\Lambda,\qquad
 U(\zeta,l)=e^{-il A(\zeta)},\quad 0\le l\le S,\quad
 J=\operatorname{Im} A=(A-A^*)/(2i).
\]
For \(\zeta=x+iy,\ y\ge0\), there is a scalar \(m=m(\zeta)\) such that
\[
        P J P\ge mP+(y/4)P L,\qquad
        Q J Q\le mQ-(y/4)Q L,\qquad
        |J_{ij}|\le128\epsilon y |V_{ij}|\quad(i\in Q,\ j\in P).
                                                                    \tag{T3}
\]
To see this use the analytic bounds of blocks.md §4, which only require \(|p_j+\sigma\eta\nu\zeta|\le .30\). The derivative of the free entry in \(\zeta\) is \(\nu f_s(p_j+\sigma\eta\nu\zeta)\) with \(f_s(w)=w/d_s(w)\). The real part of \(f_s'\) is at least \(1/2\) on this disk. Take \(m\) to be the imaginary part of the free entry at \(p=b\). Integrating the derivative vertically gives the inequalities for the free terms with \(1/2\) in place of \(1/4\). The remaining potential has norm at most \(16\epsilon\), derivative bounded by \(128\epsilon\), and is Hermitian on the real axis. Entrywise these two bounds hold with the extra factor \(|V_{ij}|\), by differentiating the multiplier on each side. Thus the imaginary part has norm at most \(128\epsilon y\) and the stated cross-entry bound. The gap \(g\) absorbs this norm on the two diagonal blocks. The damping only decreases the second block of \(J\). This proves (T3).

Consider the analytic function
\[
  F(\zeta)=\det\nolimits_P(PU(\zeta,S)P)\,
                          \exp(iS\operatorname{tr}(P A(\zeta)P)).
\]
The determinant is on the range of \(P\). Uniformly on the upper half disk,
\[
                   \log|F(\zeta)|\le2^{18}\epsilon^2 S\,\Omega . \tag{T4}
\]
To prove this, let \(Y(l)\) be the columns of \(U(\zeta,l)\) with initial labels in \(P\) and put \(D=Y(Y^*Y)^{-1}Y^*\). This is a projection of trace \(\operatorname{tr}P\), since the exponential is invertible. The logarithm of \(\det(Y^*Y)^{1/2}\) has derivative \(\operatorname{tr}(JD)\) by differentiation of the Gram matrix and the determinant. Projecting these columns back to \(P\) at the end can only decrease that volume, since \(Y^* P Y\le Y^* Y\). The other factor in \(F\) has log modulus \(-S\operatorname{tr}(JP)\).

Put
\[
       B=\operatorname{tr}(P L (1-D))+\operatorname{tr}(Q L D).
\]
We have
\(\sum_{i\in Q,j\in P}(L_i+L_j)|D_{ij}|^2\le B\).
For the \(L_i\) term extend the sum of squares across each row of \(D\), and for \(L_j\) across the columns of \(1-D\). Thus (T3) and Cauchy–Schwarz give
\[
      \operatorname{tr}J(D-P)
           \le -y B/4+256\epsilon y\sqrt{\Omega B}
           \le 2^{18}\epsilon^2 y\,\Omega .
\]
Integration proves (T4).

### 2.2. Lower estimate at an interior point

At \(\zeta_0=iR/2\), put \(a_0=R/8=.0025\). Then
\[
                   \log|F(\zeta_0)|\ge-2^{20}\epsilon^2 S\,\Omega .
                                                                    \tag{T5}
\]
Write \(A=A(\zeta_0)\) with blocks \(A_{ab}\), \(a,b=P,Q\). For a solution \(v'= -i A v\) starting with nonzero \(v(0)\in P\) one has \(\|Qv(l)\|<\|Pv(l)\|\) at all times. Indeed at a first equality, say with both norms \(r>0\), the derivative of their squared difference in that order is at most
\[
                    (-4a_0 g+64\epsilon)r^2<0
\]
by (T3) on each diagonal part and the \(16\epsilon\) bound on each off-diagonal part of \(A\). This contradicts first contact. Consequently \(PY(l)\) is invertible as a map onto \(P\), and
\[
   X(l)=(QY(l))(PY(l))^{-1},\quad \|X(l)\|\le1,\quad
     X'=-i(A_{QP}+A_{QQ}X-X A_{PP}-X A_{PQ} X).
\]
Define \(B_X=\sum_{i\in Q,j\in P}(L_i+L_j)|X_{ij}|^2\). Differentiating the squared norm and using (T3),
\[
         \frac{d}{dl}\|X\|_2^2
             \le -2a_0 B_X+64\epsilon\sqrt{\Omega B_X}.
\]
For the term with \(A_{QP}\) this uses the weighted Cauchy–Schwarz inequality. For the quadratic term first cycle the trace to pair \(A_{PQ}\) with \(X X^* X\). The weighted squared norm \(B_{XX^*X}\) is at most \(B_X\) by \(\|X\|\le1\), weighting \(X\) on the left and right separately. Since \(X(0)=0\), integration and Cauchy–Schwarz give
\[
            \int_0^S B_X\,dl
               \le(32/a_0)^2\epsilon^2 S\,\Omega .
\]
The equation for \(PY\) has coefficient \(-i(A_{PP}+A_{PQ}X)\). The first term cancels from the log modulus of the normalized determinant. Bound the contribution of the second by \(16\epsilon\int_0^S\sqrt{\Omega B_X}\,dl\) to get (T5).

### 2.3. Returning to real positions

For real \(\zeta\), \(U(\zeta,S)\) is a contraction and the exponential factor of \(F\) has modulus one. If \(d=\operatorname{tr}P\) and \(s_j\) are the singular values of \(PUP\) on \(P\), then
\[
     \|QUP\|_2^2+\|PUQ\|_2^2
          \le2(d-\|PUP\|_2^2)=2\sum_j(1-s_j^2)\le-4\log|F(\zeta)|.
                                                                    \tag{T6}
\]
This works with zeros by the extended value.

For completeness we give the elementary mean inequality needed to pass from (T4),(T5) to (T6). The map
\[
   w=\left(\frac{1+\zeta/R}{1-\zeta/R}\right)^2,\quad
   w_0=(-7+24i)/25,\qquad u=\frac{w-w_0}{w-\overline w_0}
\]
takes the open upper half disk onto \(|u|<1\) and \(\zeta_0\) to zero. The inverse uses the square root in the first quadrant and extends continuously to the boundary by limits. The uniform probability measure on \(|u|=1\) on the diameter has density
\[
    \frac{\operatorname{Im}w_0}{\pi |w-w_0|^2}
               \frac{4(1+x/R)}{R(1-x/R)^3},\qquad \zeta=x,
\]
by differentiating the argument. It is at least \(10^{-4}/R\) on \([-R/2,R/2]\).

For an analytic \(f\) on the disk continuous on its closure, the boundary mean of \(\log|f|\) is at least \(\log|f(0)|\). Indeed \(\frac12\log(|f|^2+\tau)\) for \(\tau>0\) has Laplacian \(2\tau |f'|^2/(|f|^2+\tau)^2\ge0\). Its angular mean is nondecreasing in the radius by integrating that Laplacian over concentric disks in polar coordinates. Take the boundary limit by continuity, then \(\tau\downarrow0\) by monotone convergence after subtraction from a constant. Apply this to \(F\) composed with the inverse map. The boundary mean of \(2^{18}\epsilon^2 S\,\Omega-\log|F|\), nonnegative by (T4), is at most \((2^{18}+2^{20})\epsilon^2 S\,\Omega\) by (T5). Hence the real average in (T6) on \([-R/2,R/2]\) costs at most \(2^{42}\epsilon^2 S\,\Omega\). The possible reflection of \(c\) in \(\zeta\) preserves this average.


## 3. Removing the separation and passing to the transverse trace

For an arbitrary finite list let \(P_g\) select the labels with \(|p_j-b|<g\). Replace \(V\) by \((1-P_g)V(1-P_g)\). At real parameters the change of generator has trace norm at most \(32\epsilon\operatorname{tr} P_g\), by removing rows then remaining columns, and the change of evolution has trace norm at most \(32\epsilon S\operatorname{tr} P_g\) by integrating between contractions. The change in the two squared norms together is at most \(128\epsilon S\operatorname{tr}P_g\), since the norm of each compressed evolution is at most one. The removed labels are now decoupled, giving zero transmission. Apply the finite bound on the remaining labels.

Choose a basis of \(\Gamma\), and let \(C_n\) be the box of labels with the two basis indices of modulus at most \(n\). For a real base transverse momentum \(p\), use the labels \(r\in C_n\) with \(p+r_1\in I\), with axial entries \(r_2\) and matrix \(V_{r-r'}\) in row \(r\), column \(r'\). This is a contraction by the Fourier representation. Integrate in \(p\) on the line and divide by \(\# C_n\).

* The integrated cost of \(\operatorname{tr}P_g\) in this average is at most \(2g\).
* For \(\Omega\) the denominator is exactly \(|u|\) for transfer \(q=(u,v)\) crossing the cutoff. At each starting label, the set in \(p\) where the transfer crosses has length at most \(|u|\). The case \(u=0\) gives no crossings. Thus the averaged \(\Omega\) is at most \(\sum_q|V_q|^2\le1\). Neither this argument nor the graph estimate requires separation within either side.

The right side of the resulting inequality is at most \((2^{42}+2^{32})\epsilon^2 S\). We spell out the limit on the left side. Sum squared column norms in the finite trace and move each starting label \(r\) to zero by \(p\mapsto p+r_1\) and relabeling by \(-r\). The shifted axial coordinate contributes only a unit scalar phase. Now average the zero column over the sections \(C_n-r\), with \(p\in I\).

For fixed \(p,c,S\), these columns converge to the full ones as the section contains increasing boxes about zero, independently of the rest of the section. In detail, retain the diagonal free evolution on the full label space, compress only the potential by the section, and use the fixed diagonal damping. The compressed potentials converge strongly with their adjoints for any sequence of sections containing boxes of radii tending to infinity. This follows by applying the two projections on each test vector and using uniform boundedness. The integral series with free factors then converges strongly term by term, by dominated convergence in the time simplex. The norms are dominated by \((16\epsilon S)^j/j!\) at order \(j\). This proves the indicated convergence, also uniformly over all sections containing a given box as its radius tends to infinity, by the sequential criterion. For each fixed box the proportion of shifts \(r\in C_n\) not containing that box in \(C_n-r\) tends to zero. Thus the averages converge to the squared full column norms. Use bounded convergence in \(p,c\) since the evolutions at real parameters are contractions. This proves (T1), including for non-discrete transverse projections of the lattice.

## 4. A comparison with damped evolutions

Partition \(I\) into intervals \(I_j\) with projections \(P_j\), at most \(2^{10}/\phi\) of them, for some \(0<\phi\le1\). For a fixed sign \(\nu=\pm1\), take \(b_j\) the lower endpoint of \(I_j\) if \(\nu=1\), the upper endpoint if \(\nu=-1\). Define
\[
    \Lambda_j(p)=\phi[\nu(b_j-p)]_+,\quad
    U(S)=e^{-i\eta S H(c)},\qquad
    U_j(S)=\exp(S(-i\eta H(c)-\Lambda_j)).
\]
These act on the full strip. For both time signs and both choices of \(\nu\),
\[
 \mathbb E_c\sum_j\|P_j U(S)-U_j(S)P_j\|_2^2
       \le 2^{120}\epsilon^2\frac{S}{\phi}
                         \big(1+\log_2(1+S\phi^2)\big).           \tag{T7}
\]
In particular the same bound applies when all the evolutions are adjointed. All partition choices are fixed in the translated variables, or may be sampled independently of \(c\).

**Leakage through the two ends.** Put \(Q_j=1-P_j\). For a family of evolutions \(V_j\) use
\[
       L(V)=\mathbb E_c\sum_j\left(
               \|Q_j V_j P_j\|_2^2+\|P_j V_j Q_j\|_2^2\right).
\]
At time \(S\), for \(V_j=U\) for all \(j\), or \(V_j=U_j\), we have
\[
                            L(V)\le2^{92}\epsilon^2 S/\phi .      \tag{T8}
\]
Indeed at each endpoint of \(I_j\) take the side in direction \(\nu\) as \(P\) in (T1). For either endpoint \(\Lambda_j\) is zero on that side. The two applications cover all transitions between \(I_j\) and its complement, in either direction. Sum over the intervals. Also by (T2),
\[
        \mathbb E_c\sum_j\|\Lambda_j^{1/2}U(S)P_j\|_2^2
                        \le 2^{80}\phi\epsilon^2 S                \tag{T9}
\]
since a starting \(p\) belongs to just one interval and \(\Lambda_j(p+u)\le\phi |u|\) in that interval. Both estimates work with reversed time sign.

**Short times.** Put \(D_j(S)=(U_j(S)-U(S))P_j\). Then
\[
     \|D_j(S)\|_2^2+\int_0^S\|\Lambda_j^{1/2}D_j(r)\|_2^2\,dr
             \le\int_0^S\|\Lambda_j^{1/2}U(r)P_j\|_2^2\,dr .
\]
Indeed its evolution equation has damping \(\Lambda_j\) and force \(-\Lambda_j U P_j\). Differentiate the squared norm on each column, using twice the product bounded by the sum of squares, then integrate. This computation also follows in the interaction picture after removal of the undamped group, where the derivative uses bounded operators. In particular \(\int_0^S\|\Lambda_j^{1/2}U_j(r)P_j\|_2^2\,dr\) is at most four times the right side. For
\[
       E(S)=\mathbb E_c\sum_j\|P_j(U(S)-U_j(S))P_j\|_1
\]
the variation of constants formula and (U1) therefore give
\[
 \begin{split}
 E(S)&\le\mathbb E_c\sum_j\int_0^S
        \|\Lambda_j^{1/2}U_j(S-r)^*P_j\|_2
        \|\Lambda_j^{1/2}U(r)P_j\|_2\,dr\\
     &\le 2^{82}\epsilon^2\phi S^2 .                              \tag{T10}
 \end{split}
\]
Use Cauchy–Schwarz over time, the interval index and \(c\), with (T9) for both signs.

**Long times.** Insert \(P_j+Q_j\) halfway in both evolutions at time \(2S\). For the \(P_j\) parts use the difference of the two products of contractions compressed to \(P_j\). For each \(Q_j\) part bound the trace norm by the product of the two leakage norms, hence by half the sum of their squares. This yields by (T8)
\[
               E(2S)\le 2E(S)+2^{92}\epsilon^2 S/\phi .
\]
For \(S\phi^2>1\) iterate down to a time \(\le \phi^{-2}\), and then use (T10). For smaller \(S\) use (T10) directly. In both cases
\[
          E(S)\le 2^{95}\epsilon^2(S/\phi)(1+\log_2(1+S\phi^2)).
\]
Finally \(P_j U-U_j P_j\) has two off-diagonal blocks bounded in squared sum by (T8) for the two families. Its diagonal block \(P_j(U-U_j)P_j\) has norm at most two, so the averaged squared sum there is bounded by \(2E(S)\). This proves (T7). The use of (T9) at short times avoids a logarithm counting all the time scales from 1 to \(\phi^{-2}\).

## 5. Tests and scope

**Numerical.** [transmission.py](scripts/transmission.py) tests the half-disk measure and logarithmic inequality, determinant growth, moving graph, removal of the small region, transverse averaging, and the damped evolution comparison ([output](output/transmission.txt)). The determinant and graph tests include both orientations and time signs, with zero and positive damping. The averaged estimates do not assert any such crossing bound on an individual translate before averaging.

