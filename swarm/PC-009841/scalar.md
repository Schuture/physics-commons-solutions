# Uniform spin bound after fitting the field

**Proved with a computer-assisted inequality.** This verifies (1) of [subspace.md](subspace.md) for all fixed physical points with $\beta>1$. The hypotheses on small spins are already proved there. The additional proof here concerns spins of order the number of modes. Only a single explicit choice of the two measurement tilts is needed, with either of two upper bounds on the input rate. All scalar comparisons are made at limiting parameters, before choosing any neighborhoods in the sampling proof.

The numerical part is the interval proof in [spin_bound.cpp](spin_bound.cpp), with [rounding.md](rounding.md) giving the arithmetic justification and the reproduction command. There is an unbounded ratio of two scales. [thin.md](thin.md) treats the extreme end analytically. It uses an inequality for a displaced superposition of one photon and vacuum.

## 1. The trial and its simplification

Use (4)–(5) of recenter.md, and let $v=y/x$ where $y$ is the spin density in subspace.md. Use the following local notation throughout this calculation. In particular $w$ is a scalar.
\[
 \begin{gathered}
 a=\frac{u}{1+u},\qquad t=1-a,\qquad q=\frac{\ell}{1+\ell},\qquad e=1-q,
 \qquad p=1-te=a+tq,\qquad d=te,\qquad \rho=p/d,\\
 X=1-z,\qquad x=u X,\qquad
 P=\frac{x}{1+x},\qquad k=\frac{x}{p+x},\qquad w=\frac{x}{\alpha+x}.
 \end{gathered}
\]
All points used have $0<a,q<1$, $0<X\le1$, $0<P\le w<1$. For $0<v<1$ take
\[
       s_\pm=e^{\delta\pm\sigma/2}=
       \frac{\sqrt{(1\pm v)(1\pm wv)}}{1\pm Pv}.                  \tag{1}
\]
Here and below an exponential with a superscript uses the natural exponential. We have $s_+\ge1\ge s_-$, by $w\ge P$. The proof checks $u(s_+-1)<1$, so that the moment exists with slack. At $v=1$ initially take $s_-=0$, interpreting the test by a limit. Strictness then gives a finite test by continuity, since the coefficient of $\log s_-$ is zero and the one-site transform is continuous and positive there. For example its vacuum matrix element is a lower bound and at almost every clicked field is strictly positive. A uniform log bound for convergence also follows from the Gaussian formula below. At fixed $u$ and bounded $T$ the trace at $s_-=0$ is positive even at $T=0$, since the measurement on both colors contains a positive diagonal contribution from $|1,1\rangle$ at that point. Away from $T=0$ the vacuum diagonal of (2) of recenter.md is positive unless the vacuum is the kernel line. The inverse thermal operator applied to the subtracted ket has coherent amplitude $\mu+(\mu_0-\mu)/a$ in that formula, which is nonzero for $T>0$. As $T\to\infty$ the transform tends to the thermal one. For domination from above use the displaced thermal term of recenter.md with moment margin. These observations also apply on compact trials approaching $s_-=0$.

Write $f(b)=(1+b)\log(1+b)-b$, $b_c(v)=f(v)-f(cv)/c$. By the entropy difference in Section 3 of weak.md, taking $F$ on both sides instead of $F_c$ in (1) of subspace.md bounds its first four terms by
\[
           x\sum_{\pm}\big[b_P(\pm v)-\tfrac12 b_w(\pm v)\big].
\]
The other option, (3) there, replaces the **plus** summand by $b_k(v)$. In the first version, substituting (1) and combining with $-2x\delta-y\sigma$ gives the whole log bound
\[
                 G-\log(1-P^2v^2)+\tfrac\alpha2\log(1-w^2v^2).
                                                                    \tag{2}
\]
In the second version add $x[b_k(v)-b_P(v)+b_w(v)/2]$. It suffices to show the lesser of these two numbers is strictly negative. The code multiplies the numbers by
\[
            \frac{D}{a t^2 e v^2},\qquad D=1-P^2v^2.             \tag{3}
\]
The positive multiplier is important for a short proof on intervals. It scales out both the vanishing spin and most of the cancellation at large photon number.

## 2. A change of integration variable and some identities

Below $\langle\cdot\rangle$ means integration against $\exp(-Y)dY$ for $Y\ge0$. In the original expectations in recenter.md, $T$ has density $\ell^{-1}\exp(-T/\ell)$. Changing to $T=qY$ gives, for terms containing one factor $E=\exp(-T)$,
\[
                       \mathbb E[E B(T)]=e\langle B(qY)\rangle .
\]
Use $R_0=t E$, $I=1-R_0$, $m_0=a/I$, $\zeta=T/I$. These are the row variables called $R0$, implicit $I$, $m$, $Z0$ in the verifier. In this scalar proof $m_0$ is a number in $[0,1]$. Use two coordinate systems $\chi=\max(a,q)$, $H=a/\chi$, $K=q/\chi$, one of $H,K$ being one. Put
\[
\begin{split}
  M&=\langle\chi Y/I\rangle,\qquad M_2=\langle\chi YE/I\rangle,\quad
  Z=KM,\qquad z=t e Z,\qquad B=1-a z,\qquad F=1-(1+a)z/2,\\
  H_0&=\frac{M(H+tK)}{1+Ht e^2 M},\qquad
  H_1=\frac{H_0-1}t=\frac{M_2-(e+a e^2)M}{\chi(1+Ht e^2 M)},\\
  W&=\frac{2H_0 F}{B^2},\qquad R=W/2-Z/B,\qquad
                P_0=X/B .
\end{split}                                                       \tag{4}
\]
The two $H_1$ formulas agree by $M=\chi+t M_2$. Direct substitution of (5) of recenter.md, or (1) of weak.md, gives
\[
            P=aP_0=1-t/B,\qquad 1-w=t^2 e W.
\]
For the second identity use $1-x/\rho=(q+ae z)/p$ and $1-P_0=t z/B$. The quantities $W$ and $R$ here are scalar auxiliary variables.

Write $g_\pm=u(s_\pm-1)$, $h=1-g_+$, $l=1-g_-$, $\mathcal U=(h+l)/2$, $j=hl/\mathcal U$. The following forms in the verifier remove small divisors. They are obtained by rationalizing the roots in (1).
\[
\begin{split}
 c_\pm&=\frac{t^2 e W^2}{2(\sqrt{1\pm v}+\sqrt{1\pm wv})^2},\\
 h(1+Pv)&=1+a t e v(R+vc_+)=H_+,\qquad
 l(1-Pv)=1-a t e v(R-vc_-),\\
 G_t&=1/B-te(W/2+vc_+),\qquad G_m=1/B-te(W/2-vc_-),\\
 g&=G_t/(1+Pv),\qquad g_+=av g,\qquad
 g_-=-av G_m/(1-Pv),\qquad E_p=G_t/H_+,\\
 U_1&=c_++c_--a t e(R+vc_+)(R-vc_-),\qquad
 N=Dhl=1+a t e v^2 U_1,\\
 C_0&=((1-Pv)c_++(1+Pv)c_-)/2,\qquad
 Y_c=D\mathcal U=1+a t e v^2(C_0-PR),\\
 j&=N/Y_c,\qquad J=(C_0-PR-U_1)/Y_c,\qquad 1-j=a t e v^2 J.
\end{split}                                                       \tag{5}
\]
Thus $g_+/h=av E_p$. The code variable $y$ outside the critical-corner check is $\sqrt{1-v}$. If a box touches a singularity of the expression for $c_-$ use $0\le c_-\le W/(2v)$, by rationalization.

## 3. The measurement term

By Section 1 of subspace.md the maximizing phase is zero. Let $r_0=R_0/I$. For a click the positive trace in $G$ is exactly
\[
 \frac{\exp S}{hl}\,f_0,\qquad
 S=2T r_0^2 g_+/h,\qquad
 f_0=\frac{1-2R_0 j\exp L+R_0^2 hl\exp K'}{I^2},
 \quad
 \begin{cases}
 L=T(1-j(1-r_0 g_+/h)^2),\\
 K'=2T(1-h(1-r_0 g_+/h)^2).
 \end{cases}                                                      \tag{6}
\]
In fact the continuous coherent amplitude in (2) of recenter.md has variance $u$ and mean $-r_0\sqrt{uT}$ after a phase choice, and the subtracted point is $-(1+r_0)\sqrt{uT}$. Weight two copies by the normalized coherent kernel of the color transform, which is the exponential quadratic with eigenvalues $g_\pm/u$ in the sum and difference coordinates. Gaussian completion gives the continuous integral $\exp(S)/(hl)$. Under this weighting the two complex variances in those coordinates become $u/h,u/l$, and each original coordinate has variance $u/j$ and mean $-r_0\sqrt{uT}/h$. The density ratios at the point for one coordinate and both coordinates are exactly $j\exp L$ and $hl\exp K'$. This proves (6) by inclusion and exclusion. At vacuum the trace is one. Thus $G=-p\log(hl)+\mathbb E[I(\log f_0+S)]$.

The following identities specify the integrand used for the second term after (3). Put
\[
  \phi_i(z)=\sum_{n\ge0}\frac{z^n}{(n+i)!},\qquad
  L_i(z)=\int_0^1\frac{r^{i-1}}{1-rz}\,dr \quad(z<1).
\]
In particular $L_1(z)=-\log(1-z)/z$ and $L_2(z)=(-\log(1-z)-z)/z^2$. Put
\[
\begin{split}
 L_d&=(G_t(1-Pv)+G_m(1+Pv))/2,\\
 Z_h&=v(aP_0^2+te U_1)-N g,\qquad X_j=D(1+j)t e v J,\\
 t_j&=2DeJ,\qquad t_1=2 L_d^2/Y_c-G_t G_m,\\
 b&=R_0 m_0 v E_p,\qquad
 L_b=T e v J+j\zeta E E_p(2-b),\qquad K_b=2g(T+\zeta R_0(2-b)).
\end{split}
\]
Then $L=avt L_b,\ K'=av K_b$. Define
\[
\begin{split}
 A_1={}&E\left(t_1+2\zeta E_p\left[
  2X_j+(1+R_0)Z_h+E_p(R_0D-R_0m_0v(X_j+R_0 Z_h))\right]\right)\\
 &\quad-2t jD L_b^2\phi_2(L)+E N K_b^2\phi_2(K'),\\
 A={}& t_j(1-j\zeta)+m_0 A_1,\qquad
 C=v A/D-2\zeta E E_p,\qquad b_0=m_0 v t^2 E C .
\end{split}                                                       \tag{7}
\]
In this notation
\[
 A=\frac{D I}{a t^2 E v^2}(f_0-1+S),\quad b_0=f_0-1,\qquad
 \frac{D\mathbb E[I(\log f_0+S)]}{a t^2 e v^2}
   =\left\langle A-m_0 D t^2 E C^2 L_2(-b_0)\right\rangle .     \tag{8}
\]
For a check of (7), expand the two exponentials in (6) through their linear terms, keeping the exact $\phi_2$ remainders. In the constant terms use
\[
 hl-1=-2(1-j)+2[(g_+-g_-)/2]^2/\mathcal U+g_+g_- .
\]
For the linear terms including $S$, after the contribution $-t_j j\zeta$ the remaining bracket is proportional to
\[
 \frac{-2D(j^2-1)+(Nh-D)(1+R_0)+r_0(g_+/h)(Dj^2-R_0 Nh)}{I}.
\]
Here $D(j^2-1)=-av X_j$ and $Nh-D=av Z_h$. This gives exactly the term with $2\zeta E_p$ in (7). The log remainder in (8) is nonpositive with its sign as displayed. Its omission is allowed, also on individual integration intervals.



## 4. Deterministic terms

With $A_0=P^2v^2$, $A_w=w^2v^2$, combining the remaining terms of (2) gives
\[
 -p\log N-te\log D+\tfrac\alpha2\log(1-A_w).
\]
Multiplication by (3) gives
\[
    -p\,\frac{DU_1}{t} L_1(-atev^2 U_1)
       +\frac{D}{t}\big[aP_0^2 L_1(A_0)-XWw L_1(A_w)/2\big].     \tag{9}
\]
Here $\alpha=x(1-w)/w$. The positive contributions of $c_+,c_-$ to $U_1$ in the prefactor of the first term may be dropped for an upper bound. In the negative term involving $L_1(A_w)$ one may use any known lower bound on $wv$ in $[0,1)$ in its argument before squaring.

At small $t$ use instead for the second term of (9)
\[
 \frac{X}{B^2}[-1+z/2+F(teW-H_1 w)]D L_1(A_0)
    -\tfrac12 XWw(w+P)(1/B-te W)v^2 D L_1[A_0,A_w] .             \tag{10}
\]
Square brackets with two arguments denote a divided difference. This uses $aX-F=t(-1+z/2)$ and $w-P=t(1/B-teW)\ge0$. Write
\[
 H_*(b)=(1-b)L_1'(b)=L_1(b)-L_2(b),\qquad
                 \mathfrak r=(A_w-A_0)/D.
\]
The integral definitions show that $H_*$ increases from $1/2$ to $1$, and $(1-b)L_1(b)$ decreases from $1$ to $0$. Hence
\[
      D L_1[A_0,A_w]\ \ge\ H_*(A_0)L_1(\mathfrak r)\ \ge\ H_*(A_0).
\]
Indeed integrate the derivative along the segment. Both lower bounds are used by the verifier. In the derivative calculation below we may simply discard the last, nonpositive term of (10).

For the optional addition to (2) put $h_f(b)=L_1(-b)-L_2(-b)=f(b)/b^2$. Its scaled value is
\[
 \mathcal T=\frac{DX}{t^3 e}
 \big[P h_f(Pv)-k h_f(kv)+\tfrac12(h_f(v)-w h_f(wv))\big].        \tag{11}
\]
Here is an upper bound without small divisors. Define
\[
\begin{split}
 B_0&=HX+t(H+tK),\quad l_p=(H+tK)/B_0,\qquad k=HX/B_0,\\
 \Lambda&=HX/(B B_0)=(k-P)/(t^2 e),\\
 C_c&=(W/2-\Lambda)/t
       =(1-z/2+F H_1-HXt e/B_0)/B^2,\\
 c_1&=1/B+l_p-teW,\qquad c_2=k/B+l_p-teW .
\end{split}
\]
In particular $t^3e C_c=-x F_{\rm plane}''(x)>0$ by (1) of fixedplane.md, with the function from subspace.md. By the integral representation of $h_f$ we have
\[
 \frac{\mathcal T}{DX}
  =\int_0^1(1-r)
   \left[\frac{C_c}{(1+vr)(1+wvr)}
       -\frac{\Lambda v r(c_1+c_2 v r)}
               {\prod_{b\in(1,w,P,k)}(1+bvr)}\right]\,dr.         \tag{12}
\]
This follows by subtracting the two denominators $(1+vr)(1+wvr)$ and $(1+Pvr)(1+kvr)$, whose difference is $tvr(c_1+c_2 vr)$. For any nonnegative lower bound $c_*$ on $c_1+c_2vr$ over $0\le r\le1$, Jensen under density $6r(1-r)$ gives
\[
 \mathcal T\le DX\left(\frac{C_c}{2}
            -\frac{\Lambda v c_*}{6\prod_{b\in(1,w,P,k)}(1+bv/2)}\right).
                                                                    \tag{13}
\]
Products here count all four entries, including repetitions. The reciprocal of the product is log-convex and hence convex. We use $c_1+\min(0,c_2v)$ when positive. In the critical corner we use $7c_1/8$ after checking both endpoints and replace the product by $(1+v/2)^4$.

## 5. Factoring out the thinner scale

When $K=1$ and $H=a/q$ is small, $q$ and $H$ can both be small. To get a sharp bound, separate the following part of $A$ in (7).
\[
     1-j\zeta=m_0-\zeta\big[T\phi_2(-T)+a\phi_1(-T)-ate v^2 J\big].
                                                                    \tag{14}
\]
Indeed $1-\exp(-T)=T\phi_1(-T)$ and $1-\phi_1(-T)=T\phi_2(-T)$. Use
\[
 \zeta\le\frac{T}{1-\exp(-T)}\le1+T/2+T^2/12,\quad
 \langle\zeta\rangle\le 1+q/2+q^2/6\le2,\quad
 \langle\zeta T\phi_2(-T)\rangle\le q/2+q^2/6.
\]
For the first upper bound multiply by $\exp(T)-1$ after rearranging and use the power series. The coefficient of $T^n$ for $n\ge3$ in $(1-T/2+T^2/12)(\exp(T)-1)-T$ is $(n-3)(n-4)/(12n!)$, and the lower ones vanish. For the last use $\zeta T\phi_2(-T)\le T/(1-\exp(-T))-1$.

In the scaled boxes the verifier checks $J<0$. Discarding the negative $w$ term in (9), the whole bound without $\mathcal T$ is therefore at most
\[
\begin{split}
 q C_q+\langle m_0 C_m\rangle,\qquad
 C_q={}&-(H+t)\frac{DU_1}{t}L_1(-atev^2U_1)
       +\frac{H P_0^2}{t}D L_1(A_0)\\
       &\quad -t_j(1/2+q/6+2H(1-J)),\\
 C_m={}&t_j+A_1-D t^2 E C^2 L_2(-b_0).
\end{split}                                                       \tag{15}
\]
If $C_q$ is negative one can multiply its upper bound by a nonnegative lower bound on $q$. The remainder in $C_m$ may again be dropped on any integration intervals. This is useful when bounding the tail. Formula (15) is also the starting point for the analytical end calculation in thin.md.

## 6. Coverage by the certificate

The two unit-square charts are $(a,q/a)$ when $q\le a$, and $(q,a/q)$ when $q\ge a$. The third box variable is $y=\sqrt{1-v}$ except in the special derivative test. At every box outside the two corners below, [spin_bound.cpp](spin_bound.cpp) verifies a negative upper bound by (8)–(13) or (15). This applies to all physical points in that box. No assertion about points unrelated to the field equations is needed. The test uses $g_+<3/4$ and $j>1/2$, both explicitly checked, so $a s_+<1$.
 
* Group 0 covers the first chart outside $q/a\le1/64,\ y\ge63/64$. Group 1 covers the second chart for $a/q\ge1/64$. Group 2 covers the second chart in dyadic intervals from $2^{-68}$ to $1/64$. The driver uses all 16 intervals in each of the first and third coordinates, with the exceptional rectangle removed in group 0. Every subdivision bisects one coordinate, keeping both children. The comparison is of entire boxes with zero. See [spin_bound.txt](spin_bound.txt) for the run.
* For $q/a=h'\le1/64,\ y\ge63/64$, use $0\le v\le1/32$. Form the differentiable function $\mathcal E$ by adding the first term of (9), the first term of (10), the right side of (13) with the two replacements specified there, and $\langle A\rangle$. For physical points this bounds the scaled conditional trial from above. At $h'=v=0$ it vanishes identically in $a$. For example $z=0,\ W=2/(1+t),\ k=1/(1+t)$ there, and substitution in (5), (7), (9), (10), (13) gives zero. Equivalently this is the central equality at the critical point. The omitted log remainder in (8) vanishes at this corner. The formulas are smooth up to these faces with right derivatives, using the integral forms for divided expressions. The derivative check in the program verifies $\partial_{h'}\mathcal E<0$ and $\partial_v\mathcal E<0$ on the entire box, including $a\in[0,1]$, using (4) in its two equivalent forms. The denominators are bounded away from zero on the finite integration ranges by the same checks. Here $g_+\le (1/32)10<1$ by the bound on $g$ there. The derivative proves strict negativity as soon as $h'+v>0$.
* The remaining range $0<a/q\le 2^{-68}$ in the second chart is proved by [thin.md](thin.md), with no computation.

The endpoint $v=1$ has the strict bound needed for taking a finite trial by the argument after (1). This proves the scalar condition, hence the full sampling statement of subspace.md, subject to the arithmetic verification and the analytical end proof just cited.

