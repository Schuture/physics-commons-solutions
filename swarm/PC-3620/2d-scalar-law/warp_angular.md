# A stability estimate for varying the angular grid

**Proved.** This auxiliary result is for [the shorter-period variant](warp.md) only. It proves that the one-sided table of [angle.md](angle.md) is preserved by a particular change of mesh. The local spacing can increase by an unbounded factor. A small slope on a logarithmic scale is important in this argument.

## 1. Mesh and statement (proved)

Keep \(N\equiv 1\bmod 4,\ h=\pi/N,\ A=.30,\ \kappa=.259\) and the **same** matrix \(G\) as in [angle.md](angle.md). All limits here are for \(h\downarrow0\). An absolute parameter \(0<\beta\le10^{-7}\) will be fixed sufficiently small. Put
\[
 \nu=30\beta,\quad d_0=h^{.08},\quad \Delta=h^{.04},\quad
 B=h^{-2\beta},\quad H=h B .
\]
Take any set of centers \(\mathcal C\) on the angle circle, invariant by \(\pi\)-translation, of mutual distances \(\ge h^{4\beta}\) on the \(2\pi\)-circle. We take it nonempty. Write \(\operatorname{dist}_\pi\) for distance modulo \(\pi\). Define
\[
 b(s)=\max\{1,(\Delta/\max(s,d_0))^\nu\},
 \qquad a_0(t)=b(\operatorname{dist}(t,\mathcal C)).
\]
Outside distance \(\Delta\) of the centers put \(a(t)=1\). Within each such neighborhood, at distance \(s\) from its center, put
\[
 a(t)=a_0(t)-2c_0\sin^2(\pi s/\Delta),\qquad
 c_0=\Delta^{-1}\int_0^\Delta(b(s)-1)\,ds\le\nu/(1-\nu).
\]
Let \(f\) be the increasing angular change with derivative \(a\) and equal to the identity off the neighborhoods. It exists by the integral condition on each half, is a lift to \(\mathbb R\), fixes the centers and satisfies \(f(t+\pi)=f(t)+\pi\). We have
\[
  1-3\nu\le a\le B,\quad |\log(a/a_0)|\le 4\nu,\quad
  \operatorname{Lip}(\log a)\lesssim\nu/d_0,\quad |f(t)-t|\lesssim\nu\Delta .
                                                               \tag{V1}
\]
Indeed \(b\le h^{-1.2\beta}\), its logarithm has Lipschitz constant \(\nu/d_0\), and the two nonnegative terms \(b-1\) and \(2c_0\sin^2(\pi s/\Delta)\) each integrate to \(c_0\Delta\) on a half-neighborhood.

Set \(t_j=jh,\ a_j=a(t_j),\ h_j=h a_j\), with \(j\) modulo \(2N\). Take any vectors \(v_j\) with \(v_{j+N}=-v_j\) and
\[
 |v_j|=\sqrt{1+\kappa h_j^2}+O(h^\beta h_j^2),\qquad
 \arg v_j=f(t_j)+O(h^{1.9}) .                                  \tag{V2}
\]
Angles are understood modulo \(2\pi\). Given an offset \(\xi\ne0\), define \(t_*\) by \(f(t_*)=\arg\xi-\pi/2\), put \(a_*=a(t_*)\) and \(x=|\xi|/(h a_*)\). For \(\xi=0\) set \(x=0\). The claim is that for all sufficiently small fixed \(\beta>0\) and then all sufficiently small \(h\), for every \(0\le x\le .500001\), the entire table of [angle.md](angle.md) applies to
\[
           D+G,\qquad D_j=\frac{|v_j+\xi|^2-1}{h_j^2}.          \tag{V3}
\]
An arbitrary diagonal unitary conjugation is harmless. Constants in estimates with \(O(\nu)\) or \(O(\sqrt\nu)\) will be uniform in both small parameters. Terms \(o(1)\) are uniform in the offsets and centers, with \(\beta\) fixed and with fixed constants in (V2).

## 2. The case \(x\ge h^{.01}\) (proved)

Compare with the usual table matrix with diagonal
\[
    D^0_j=\kappa+x^2+
             \frac{2\sqrt{1+\kappa h^2}\,x}{h}\sin(t_j-t_*).
\]
This reference matrix has a **uniform** margin from every excluded interval in the table, including the endpoints of the intervals. Indeed on \(x\ge .04\) the strict bound \(1.0001\) and continuity on the compact sets of endpoints in §A.2 of [angle.md](angle.md) allow a fixed enlargement in energy. The \(10^{-8}\) approximation error there still holds with room to spare for a small enlargement (or use the same proof with \(o(1)\) error as \(h\downarrow0\)). The lower bound on the series argument remains greater than \(-\pi^2\). For \(x\le.04\) the argument in §A.1 still works with positive and negative endpoints enlarged by \(10^{-5}\), since \(\kappa-.22001>.038\) and \(\kappa+.04091<.30\).

Let \(m=\operatorname{dist}_\pi(t_j,t_*)/h\). For \(m\le h^{-.04}\), (V1) gives
\[
  a_j/a_*=1+O(mh/d_0),\quad
  \sin(f(t_j)-f(t_*))=a_*\sin(t_j-t_*)+
           O\big(a_* (mh)^2/d_0+a_*^3(mh)^3\big).
\]
This follows by integrating \(a\) from the nearer translate of \(t_*\) and using the cubic sine error. Expanding (V3), the radial term is \(\kappa+O(h^\beta)\) and the offset square is \(x^2(a_*/a_j)^2\). The cross term is
\[
   \frac{2x a_*}{h a_j^2}|v_j|
               \big(\sin(f(t_j)-f(t_*))+O(h^{1.9})\big).
\]
Consequently \(\sup_{m\le h^{-.04}}|D_j-D^0_j|=o(1)\), using \(m^2h/d_0+B^2 m^3 h^2+B h^{.9}=o(1)\).

On the remaining coordinates \(|D_j|,|D_j^0|\gtrsim x m/B^2\gg h^{-.02}\). Indeed the sine of the changed angle has magnitude at least \(2(1-3\nu)mh/\pi\), by the lower derivative bound also between translates by \(\pi\). The offset square \(O(B^2)\) and all errors are smaller than the cross term. Eliminate these coordinates at each energy of the excluded interval for the row in question, including energy 0. The eliminated block, including the compression of \(G\), has inverse of norm \(o(1)\) for each matrix, so the two Schur complements differ by \(o(1)\) in norm, since \(\|G\|=A\). For the reference the inverse of the Schur complement is a compression of the full inverse by block elimination and hence uniformly bounded. This proves the claim in this case.

## 3. Small offsets and a factorization (proved)

Now take \(0<x<h^{.01}\). With \(C=2|\xi|/h^2\), let
\[
          d(t)=C\,\frac{\sin(f(t)-f(t_*))}{a(t)^2}.
\]
Then \(D_j=\kappa+d(t_j)+o(1)\) uniformly, using (V2) and
\(Bh^{.01}=o(1)\) for the offset square. For the cross term errors one may use \(O(C(H^2+h^{1.9}))=o(1)\). The zero offset itself follows from (V2) and \(G^2=A^2 I\). For nonzero offsets we prove that \(d+G-z\) has a uniformly bounded inverse for
\[
                    -.2999\le z\le-.039                         \tag{V4}
\]
where \(d\) acts by its sampled values. This suffices since only the first rows for both signs apply for small \(h\), and subtracting \(\kappa\) gives exactly (V4).

Let \(R\) denote translation by \(N\) on the indices, and \(\mathcal J=G R/A\). It is a self-adjoint involution commuting with \(R\), with entries \(g_{j-k}/A\). Write \(P=(I+\mathcal J)/2,\ S=(I-\mathcal J)/2\). For any real diagonal function \(y\) with \(y(t+\pi)=-y(t)\), set
\[
 V_\pm(y)=y-z\pm AR,\qquad
 M(y)=V_-(y)V_+(y)^{-1}=I-\frac{2A R(y+z+AR)}{y^2+A^2-z^2}.
\]
Indeed \(yR=-Ry\) and the denominator commutes with every factor of the numerator. Both \(V_\pm(y)^{-1}\) have norm \(\le1/(A-|z|)\), since \((y\pm AR)^2=y^2+A^2\). The norms of \(M(y)\) and its inverse are bounded by absolute constants for (V4), **independent** of the sampled values. We have
\[
            (y+G-z)V_+(y)^{-1}=P+S M(y).                      \tag{V5}
\]

Use a reference \(d_*(t)=\lambda\sin(t-t_*)\) with \(0<\lambda\le C\) specified below. We have \(\lambda h\le 2Bh^{.01}=o(1)\). By (A1) in [angle.md](angle.md), \(d_*+G\) has no eigenvalues even on \([-.29995,-.03]\). In that formula the hopping is \(\lambda/2\), the argument of the discriminant is the absolute energy, and \(|\Delta_{\rm tr}|/2\ge \pi |z|/(\lambda h)\) for energies \(z\) in this enlarged interval, since \(\alpha\) is real. Thus \(P+S M(d_*)\) has a uniformly bounded inverse, as
\[
      V_+(d_*)(d_*+G-z)^{-1}
          =I+A(I-\mathcal J)R(d_*+G-z)^{-1}.
\]
By its block triangular form in \(P,S\), this implies the same for \(S M(d_*) S\) on the range of \(S\).

We will prove
\[
  W=M(d) M(d_*)^{-1},\qquad
                \|[\mathcal J,W]\|\lesssim\sqrt\nu+o(1).         \tag{V6}
\]
Here is why this is enough. In view of the uniform bounds on \(W,W^{-1}\), the compression \(S W S\) has a uniformly bounded inverse on the range of \(S\) once (V6) is sufficiently small. Its product there with \(S W^{-1}S\) differs from the identity by \(-S W P W^{-1}S\), of norm at most \(\|[\mathcal J,W]\|\|W^{-1}\|/2\). Also \(S M(d) S\) differs from \((S W S)(S M(d_*) S)\) by \(S W P M(d_*) S\). Thus this compression too has uniformly bounded inverse, by first taking \(\nu\) small, then \(h\) small. By block triangular inversion in (V5) and the bound for \(V_+(d)^{-1}\), the desired result follows.


## 4. Matching and localization (proved)

On a pair \(t,t+\pi\) write \(u=y(t)\). The matrix \(M(y)\) then acts by
\[
 \mathcal M(u)=I+\frac{2A}{u^2+A^2-z^2}
                    \begin{pmatrix}-A&u-z\\-u-z&-A\end{pmatrix}.
\]
Its inverse has the signs of the off-diagonal entries reversed. The matrices and inverses are bounded, and their derivatives with respect to \(\log |u|\) are bounded by \(C_0\min(|u|,|u|^{-1})\) on either half-line, with an absolute constant \(C_0\) by differentiation and the compact range (V4).

Use distances \(r=\operatorname{dist}_\pi(t,t_*)\), \(D_*=\operatorname{dist}(t_*,\mathcal C)\), and \(b_*(r)=b(\max(D_*,r))\). For \(r>0\),
\[
  \frac{\sin(f(t)-f(t_*))}{\sin(t-t_*)}
                = b_*(r)\big(1+O(\nu)+o(1)\big).                \tag{V7}
\]
For \(r\ge 2\Delta\) use (V1) and \(\sin r\ge 2r/\pi\). For \(r\le 2\Delta\), integrating the derivative from the nearest translate of \(t_*\), it suffices to prove the analogous bound on the average of \(a_0\) over the interval of length \(r\). Indeed (V1) controls the correction, and replacing the sines by their arguments costs a relative \(o(1)\) since \(B\Delta\to0\). If \(D_*\ge2r\) the argument in \(b\) for \(a_0\) stays between \(D_*/2\) and \(3D_*/2\). Otherwise there is just one relevant center \(c\), nearest to the chosen translate of \(t_*\), by the separation. With \(D'=\max(D_*,r)\) all distances to it on the interval are \(\le2D'\). Hence \(a_0/b_*(r)\ge2^{-\nu}\). For an upper bound its excess over 1 is at most \(\big((2r/|t'-c|)^\nu-1\big)_+\) at the running point \(t'\), of integral at most \(4r\nu/(1-\nu)\). This proves (V7).

Choose \(\lambda\) by
\[
          \lambda b_*(r_*)=C,\qquad r_*=\min(1,1/\lambda).
\]
Such a choice exists by continuity, since the left side runs from 0 to infinity, and \(\lambda\le C\). Write
\[
     y_0(t)=d_*(t)\,b_*(r_*)/b_*(r).
\]
We have uniformly
\[
    \|\mathcal M(y_0(t))-\mathcal M(d_*(t))\|\lesssim\nu .        \tag{V8}
\]
To see this, first suppose \(\lambda\ge1\). Then \(|d_*|\) lies between \(2r/(\pi r_*)\) and \(r/r_*\). The logarithmic change of magnitude is at most \(\nu|\log(r/r_*)|\) by the profile \(b\). All intermediate magnitudes have minimum of magnitude and reciprocal bounded by \((\pi/2)\exp(-(1-\nu)|\log(r/r_*)|)\). Apply the derivative bound. If \(\lambda<1\), the change is zero at \(r\ge1\), and at \(r<1\) the initial magnitude is at most \(r\) and decreases by a factor no worse than \(r^\nu\). The same derivative argument gives (V8), with \(r=0\) immediate. Meanwhile, by (V1) and (V7),
\[
 d(t)= y_0(t)\left(\frac{b_*(r)}{a_0(t)}\right)^2
                         (1+O(\nu)+o(1)).                       \tag{V9}
\]

For each center \(c\) define \(D_c=\operatorname{dist}_\pi(c,t_*)\), \(l_c=\min(D_c,\Delta)\). Ignore \(l_c\le d_0\). For \(s=\operatorname{dist}_{2\pi}(t,c)\le l_c\), set
\[
 \begin{split}
      d_c &=d_*(c)b_*(r_*)/b(l_c),\qquad
      Y_c(s)=(\max(s,d_0)/l_c)^{2\nu},\\
      T_c(t) &=
        \big(\mathcal M(d_cY_c(s))-\mathcal M(d_c)\big)
                         \mathcal M(d_*(c))^{-1}.
 \end{split}                                                     \tag{V10}
\]
Extend by zero elsewhere. In particular \(T_c\) is continuous and each of its entries has Lipschitz constant \(O(\nu)\) as a function of \(\log\max(s,d_0)\) including this extension.

Represent \(W-I\) by its two row coefficients, the multipliers of \(I,R\). These are the first row of \(\mathcal M(d(t))\mathcal M(d_*(t))^{-1}-I\). **Each coefficient differs in supremum norm by \(O(\sqrt\nu)+o(1)\) from the corresponding entry in the first row of \(\sum_c T_c(t)\).** To verify this, by (V8) one may subtract \(\mathcal M(y_0(t))\) in place of \(\mathcal M(d_*(t))\) before multiplying by the inverse. First suppose \(s=\operatorname{dist}(t,\mathcal C)\) is at least \(\sqrt\nu\,l_c\) for the nearest center \(c\), or \(l_c\le d_0\). The arguments \(s\) and \(\max(r,D_*)\) in the two profiles of (V9), after clipping to \([d_0,\Delta]\), have ratio in either direction \(\le 3/\sqrt\nu\). In fact \(s\le r+D_*\) by the triangle inequality and symmetry by \(\pi\), and \(r,D_*\le s+D_c\). If \(D_c>\Delta\) use the upper clip at \(\Delta\). Thus the factor squared in (V9) changes the log magnitude by \(O(\nu\log(3/\nu))\), and \(T_c\) itself is this small by (V10), or zero. This gives the assertion by the derivative bound.

In the other case \(s<\sqrt\nu\,l_c,\ l_c>d_0\). Now \(d_*(t)\) agrees with \(d_*(c)\) to relative error \(O(\sqrt\nu)\), since \(|\sin(c-t_*)|\ge2D_c/\pi\). Also \(|r-D_c|\le s\) and \(D_*\le D_c\), so \(b_*(r)=b(l_c)(1+O(\sqrt\nu))\). Consequently \(y_0(t)\) differs by relative \(O(\sqrt\nu)\) from \(d_c\), and the squared ratio in (V9) by the same relative amount from \(Y_c(s)\). Apply the derivative bounds for both \(\mathcal M\) and its inverse. All other \(T_{c'}\) vanish, proving the assertion.

## 5. A discrete commutator bound (proved)

The uniform errors just proved cost \(O(\sqrt\nu)+o(1)\) in (V6), since \(\mathcal J,R\) have norm 1. It remains to commute \(\mathcal J\) past a diagonal function equal to the sum of single entries in (V10), since \([\mathcal J,R]=0\). Enlarge the intervals about all centers to radius \(h^{.02}\). They are still disjoint. In the commutator matrix keep the blocks with both indices in the same enlarged interval. The discarded part has squared Frobenius norm
\[
               O(\#\mathcal C\, \Delta/h^{.02})=o(1).
\]
Indeed at least one index is in a support of radius \(\le\Delta\), giving \(O(\#\mathcal C\,\Delta/h)\) choices, and the circular index distance to the other is at least \(h^{.02}/(2h)\). The entries of \(\mathcal J\) off the diagonal are bounded by the reciprocal of circular index distance by its sine formula. Sum their squares and use the uniform bounds for \(T_c\).

Within a block unwrap the angles and use consecutive indices with the center at a real index \(i_0\). Put \(u_i=d_0/h+|i-i_0|\). By the logarithmic Lipschitz estimate following (V10), the off-diagonal entries to bound are at most
\[
                  C_1\nu\,\frac{|\log(u_i/u_j)|}{|i-j|}.
\]
Indeed replacing the cutoff maximum by the sum changes the slope by at most a factor 2. The kernel without \(C_1\nu\) maps \(u_i^{-1/2}\) to at most a constant times itself. For \(u_j\in[u_i/2,2u_i]\), use \(|\log(u_i/u_j)|\le 2|i-j|/u_i\) and \(O(u_i)\) choices. For \(u_j/u_i\) between \(2^n\) and \(2^{n+1}\), \(n\ge1\), the weighted row bound after dividing by \(u_i^{-1/2}\) is \(O((n+1)2^{-n/2})\), using \(|i-j|\ge u_j/2\) and \(O(2^n u_i)\) choices. The same bound holds for the inverse ratio in this range by \(|i-j|\ge u_i/2\) and \(O(2^{-n}u_i)\) choices when nonempty. We used \(d_0/h>1\). By symmetry and the weighted Cauchy–Schwarz argument of (P8) in [polygon.md](polygon.md), each block has norm \(O(\nu)\), hence so does their direct sum. This proves (V6) and finishes (V3).

**Numerical and failed test.** [warp.py](scripts/warp.py) with [output](output/warp.txt) checks (V5), the compression product identities, the profile approximation, the logarithmic kernel and small matrices with variable spacing. Simply increasing the logarithmic slope does not preserve the reference table in the sampled small-offset model. Slopes .01 and .035 gave examples entering (V4), while .0005 passed the same sampling. No numerical slope threshold is inferred for the theorem.
