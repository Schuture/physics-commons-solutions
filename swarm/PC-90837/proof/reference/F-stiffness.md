# F. Obtaining the preliminary exponent

**Proved.** Here and in G we give the ingredients of (E.1), for completeness. These two sections concern only a classical sphere integral with real ferromagnetic couplings. Our proof of the small-stiffness estimate follows [DG, Proposition 3, Lemmas 9–13], including its constants, auxiliary moment functional and choice of test fields. This is the short version of the preliminary estimate via pinned squares of [C3, §2] and [C4, §3]. G also needs an estimate for scalar bond observables.

## F.1 Definition and first scale

In a square \(Q_R=[0,R]^2\cap\mathbb Z^2\) use arbitrary fixed spins on its perimeter. Write
\(V=-\sum_{e=xy} w_e q_x\cdot q_y\)
with the edges oriented in positive coordinate directions, \(0\le w_e\le b\), halving the allowed weights on edges *along* the perimeter. Integrate \(e^{-V}\) against product probability area in the interior. A field \(F=(F_1,F_2)\) on \([0,1]^2\) has columns in \(\mathbb R^3\). Identify \(a\) with the generator \(a\times{}\) so the bracket is cross product. Define \(Z_Q(F)\) by replacing \(q_y\) in each dot product by \(U(1/R)q_y\), where
\[
 U(0)=1,\qquad \dot U(r)=-U(r)F_\mu(x/R+r e_\mu),\qquad y=x+e_\mu .
\]
Use the Euclidean norm on generators and Frobenius norm on fields. Let
\[
 H_Q(A,A)=-\partial_t^2\log Z_Q(t A)|_0,\qquad
 h_R=\sup_{Q_R,\ |A|=1} H_Q(A,A)
\]
for **constant** \(A\), with the supremum over weights and pins too. The second variation is the mean of
\(\sum_e (w_e/R^2) (A_\mu\times q_x)\cdot(A_\mu\times q_y)\)
minus a variance. Thus \(0\le h_R\le b\), using zero weights for the lower bound.

Set \(u=1/144,\ R_0=\lfloor \exp(2\pi u b)\rfloor\).
We first prove \(h_{R_0}\le(1-3u/4)b\) for large \(b\).
At a point \(x\) of distance at least \(R_0/b\) from the boundary, the marginal has a smooth density \(e^{-W}\) on the sphere. Move \(q_x\) along a great circle at speed one and make the corresponding change of variables at all other sites with the angle multiplied by
\[
 f_y=\left(1-\frac{\log\max(1,|y-x|)}{\log r}\right)_+,\qquad
 r=\lfloor R_0/(2b)\rfloor .
\]
Only the differences of the angles enter. Dropping the variance gives
\[
 \nabla^2 W\le \kappa\,{\rm Id},\qquad
 \kappa=b\sum_{yz}(f_y-f_z)^2
       = b(2\pi\log r+O(1))/\log^2 r=1/u+o(1),
\]
where the sum is over **all** bonds. To see the constant, the two squared increments of \(\log|\cdot|\) at distance \(d\ge2\) sum to \(1/d^2+O(d^{-3})\). The replacement of \(1/d^2\) by the integral over the unit cell has the same summable error, and the two cutoffs cost \(O(1)\).

For any unit axis let \(z\) be the projection, \(Y=\nabla z,\ M=\mathbb E z^2\) in this marginal. The identities \(\operatorname{div}Y=-2z\), \(\nabla_Y Y=-zY\) and integration of divergences of \(zY\) and \((YW)Y\) give
\[
 \mathbb E(zYW)=1-3M,\qquad
 \mathbb E(YW)^2\le\kappa(1-M)-3(1-3M).
\]
Here the second expectation is of the square. Squaring the first equality and using Cauchy–Schwarz yields \(1\le(\kappa+3)M-\kappa M^2\). Thus \(\mathbb E|a\times q_x|^2\le(1-1/(\kappa+3))|a|^2\). Cauchy–Schwarz handles the contacts with both ends in this interior. The remaining bonds are an \(O(1/b)\) fraction, giving the assertion since \(1/147>3u/4\).

## F.2 Moment bound with arbitrary pins

We give a detail important for the range of sides in this argument. For \(\log(2+R)\le16b,\ 1\le p\le4\), the derivatives at zero satisfy
\[
 |D^p\log Z_Q(0)[F_1,\ldots,F_p]|
 \le P(b)\prod_i\|F_i\|_{C^1}.                               \tag{F.1}
\]
Here and below \(P\) may change, and denotes a polynomial independent of the side, strengths and pins. Iterating the transport equation bounds derivatives of the action itself for \(p\ge2\) by \(C_p b R^{2-p}\prod\|F_i\|_\infty\). The first derivative tests \(w_e(q_x\times q_y)\) against the field averaged on the edge, with a sign and factor \(R^{-1}\). The averages are Lipschitz in the edge midpoints, extending the field by nearest point projection. We bound this current in every fixed \(L^p\) by
\(C_p(1+b)\log(2+R)\|F\|_{\rm Lip}\).
Then (F.1) follows by differentiation and Hölder.

Write \(q^f\) for a rotation with fixed unit generator about angles \(f\) zero on the perimeter. For \(Y_f=\partial_t V(q^{tf})|_0,\ D(f)=\sum (f_y-f_x)^2\),
\[
 \mathbb E e^{tY_f}\le e^{b t^2D(f)/2},\qquad
 \mathbb E\left(\frac{d{\cal P}^f}{d{\cal P}}\right)^p
       \le e^{b p(p-1)D(f)/2}\quad (p>1),
\]
where \({\cal P}^f\) is the push-forward of the Gibbs law \({\cal P}\).
Indeed \(V(q^{-tf})\le V(q)-tY_f+bt^2D(f)/2\), and the integral is invariant under substitution. For the second inequality change variables in the density moment to obtain the expectation of \(\exp[(p-1)(V(q^f)-V(q))]\) and use the first.

Take a scalar Lipschitz test \(g\) on a patch of side \(d\ge1\) with room for a concentric triple patch. Write \(B=\sup |g|+d\,{\rm Lip}(g)\) in lattice units with \(g\) zero off the patch. For the wanted direction \(\mu\), take a cutoff linear slope \(\xi=(y_\mu-y_{0,\mu})/d\) on the doubled patch, with support in the triple and Lipschitz constant \(C/d\), \(y_0\) the centre. Choose perpendicular unit generators \(a_1,a_2\) whose bracket is the desired spin component. Use \(Y_\xi\) with \(a_2\), and \(q^{\pm f}\) with \(a_1\) for \(f=\arcsin(g/D)\), \(D=C\sqrt{1+b} B\), omitting zero tests. We have \(D(\xi)=O(1)\), \(bD(f)=O(1)\). Thus both \(Y_\xi(q^{\pm f})\) have \(L^p\) norm \(O_p(\sqrt b)\). Their difference multiplied by \(D/2\), up to a sign, is
\[
 d^{-1}\sum_{e\parallel e_\mu} w_e g((x+y)/2)
         (q_x\times q_y)\cdot[a_1,a_2]+O(bB).
\]
In fact replacing the two angles by the midpoint angle has error \(O(B/(d D))\) in each spin factor, times \(O(b/d)\) on \(O(d^2)\) edges before multiplication. Conjugation of \(a_2\) by the two opposite rotations differs by \(2\sin(f)[a_1,a_2]\).

Partition into maximal dyadic squares with boundary distance at least four times side. Small fixed enlargements have bounded overlap and comparable sides when intersecting, by failure of the parent test. Normalize smooth bumps equal to one on the squares by their sum. This gives patch tests with \(B\le C\|F\|_{\rm Lip}\) in the above convention, since the cutoff derivatives cost \(C/d\). Each scale has \(O(R/d)\) patches (a strip of width \(O(d)\)) and each estimate is multiplied by \(O(d/R)\). Patches below unit size are in a fixed-width strip with only \(O(R)\) bonds, handled directly. This proves the stated logarithmic bound.

## F.3 A positive quadratic test space

Fix \(0<\delta<1\). Assume \(h_R\ge\delta\) and define
\[
 t=\sqrt b,\quad l=\lceil e^t\rceil,\quad M=e^{\sqrt t},\quad K=l/M,
 \quad N=l/M^2,\quad v=h_R+1/b .
\]
Work on \(Q_{lR}\) assuming \(\log(2+lR)\le16b\). Write \({\rm err}\) for absolute errors bounded by every inverse power of \(b\) uniformly here. On commuting linear symbols \(J(F)\) use the functional defined by mixed Taylor derivatives at zero in
\[
 {\cal L}\,e^{J(F)}=\exp\left(\frac v2\int F:F\right)\frac{Z_Q(F)}{Z_Q(0)} .
                                                                    \tag{F.2}
\]
All operations extend complex bilinearly, with \(\overline{J(F)}=J(\bar F)\). In particular \(\operatorname{Var}_{\cal L}J(A)=v-H_Q(A,A)\) for a constant unit field. Let \(g\) be a smooth rotation equal to identity at the perimeter. Substituting \(q=g\widetilde q\) gives the transport \(g(x)^T U g(y)\) in scaled coordinates, hence the same partition function at \(g^{-1}F g-g^{-1}\nabla g\). Differentiating at \(g=\exp(t'\zeta),\ t'=0\) and using \(F:[F,\zeta]=0\) gives
\[
 {\cal L}\big[J(\nabla\zeta)Q\big]={\cal L}D_\zeta Q,\qquad
 D_\zeta J(F)=J([F,\zeta])+v\int F:\nabla\zeta .                 \tag{F.3}
\]
Here \(D_\zeta\) is extended as a derivation. The identity follows first for the exponential, then for each polynomial \(Q\).

For fields with frequencies in \(2\pi\mathbb Z^2\) of length \(\le K\) we have \({\cal L}|Q|^2\ge0\) for polynomials of degree \(\le2\). To prove this, condition on the grid of \(l^2\) cells of side \(R\) at zero field. For each grid value the new logarithmic generator is
\[
 \frac v2\int F:F+\sum_c\big(\log Z_c(F^c/l)-\log Z_c(0)\big),
 \quad F^c(y)=F(z_c+(y-(1/2,1/2))/l)
\]
where \(z_c\) denotes the cell centre. Shared edges get half weight from each cell. Exponentiating and averaging recovers (F.2). Denote its conditional second through fourth derivatives (of the **log**) by \(C,\kappa_3,\kappa_4\). In the real \(L^2\) field space on this band, for a symmetric kernel \(B\) and a vector \(a\),
\[
 C\ge (2b)^{-1}\,{\rm Id},\qquad
 |\kappa_3(B,a)|\le P(b) M^{-1}\|B\|_{\rm HS}\|a\|_2,\qquad
 |\kappa_4(B,B)|\le P(b) M^{-2}\|B\|_{\rm HS}^2 .              \tag{F.4}
\]
Here one kernel contracts two slots. Indeed the Taylor coefficients about the cell centre for \(F^c\) have root mean square over cells bounded by \(c_\alpha\|F\|_2\), \(c_\alpha=(K/l)^{|\alpha|}/\alpha!\). Those for \(B\) with both arguments in this same cell have bound \(CK c_\alpha c_\lambda\|B\|_{\rm HS}\). Sampling integrates squared moduli exactly as \(4K<2\pi l\). For the second estimate the restriction to the diagonal sums Fourier coefficients with indices \(k+k'=n\), at most \(O(K^2)\) choices per \(n\). This gives the extra factor \(K\) by Cauchy–Schwarz and Parseval. The monomial \(C^1\) norms are \(\le C(1+|\alpha|)\), and the corresponding weighted sum of \(c_\alpha\) over nonzero indices is \(O(M^{-1})\). Thus for the Hessian the constant values in each cell give the average of \(v\,{\rm Id}-H_c\ge b^{-1}\,{\rm Id}\) tested on \(F(z_c)\). All further terms are bounded by \(P(b) M^{-1}\|F\|_2^2\) from (F.1). For order three and four use the two root mean square estimates and Cauchy–Schwarz in the cell sum. The factors after summation are \(l^{2-3}K\) and \(l^{2-4}K^2\) respectively. This proves (F.4).

Subtract conditional means from the symbols to obtain the vector \(Y\). For a real polynomial \(d+a\cdot Y+Y^T B Y-\operatorname{tr}(BC)\), its conditional square under the functional is
\[
 d^2+a^TCa+2\operatorname{tr}(BCBC)+2\kappa_3(B,a)+\kappa_4(B,B).
\]
This follows by expanding the exponential of the conditional log to degree four. The middle two positive forms dominate the errors of (F.4). Average, and separate real and imaginary parts. This establishes positivity in exactly the degree range needed. We also have
\[
 |{\cal L}J(F)|+|{\cal L}|J(F)|^2|^{1/2}\le P(b)\|F\|_{C^1}
                                                                    \tag{F.5}
\]
from (F.1) on the full square.

## F.4 Weighted transverse currents

Fix a unit axis \(a\), and for columns perpendicular to it use \(F'=[F,a]\), so \(F''=-F\). For a scalar \(w\) vanishing on the perimeter set \(D_w=D_{aw}\) and \(D_w^*=J(a\otimes\nabla w)-D_w\). They are bilinear adjoints by (F.3), and \(D_w J(F)=J(wF')\) for these transverse fields. The \(D_w\)'s commute, as is checked on the generators, and \([D_w,D_u^*]=v\int\nabla w\cdot\nabla u\). Hence if \(Y_i\) are linear and \({\cal S}=\sum_i D_{\bar w_i}^*Y_i\),
\[
 {\cal L}|{\cal S}|^2=
 v\int {\cal L}\left|\sum_i Y_i\nabla\bar w_i\right|^2+
 \sum_{ij}{\cal L}\big[\overline{D_{w_j}Y_i}D_{w_i}Y_j\big] .    \tag{F.6}
\]
Indeed start from \(\sum_i{\cal L}[\bar Y_i D_{w_i}{\cal S}]\), use the commutator and move the remaining adjoint to \(\bar Y_i\).

Use a fixed trigonometric polynomial \(0\le\psi\le1\) zero on the perimeter with \(\chi=\psi^2,\ I=\int\chi^2>1-u/16\). Take a product of \(1-\cos^{2d}(\pi z_\mu)\) with sufficiently large integer \(d\), by bounded convergence. Put \(e_k=e^{ik\cdot z}\), \(\langle k\rangle^2=1+|k|^2\), with frequencies as in F.3. For an orthonormal basis of constant transverse fields \(B\) we need
\[
 B_n=\sum_B {\cal L}|J(\chi e_n B)|^2,\qquad
 \sum_{|n|\le3N}\langle n\rangle^{-2} B_n\le C v(v+t).            \tag{F.7}
\]
Use all eight fields \(F=r\otimes\nabla f\) where \(r\) runs over an orthonormal pair in \(a^\perp\), and \(f\) over \(\psi\sin(2\pi z_\mu),\psi\cos(2\pi z_\mu)\) in both directions. For each \({\cal L}J(F)^2=v\int |F|^2\) by (F.3) in direction \(r\). Take \(w_k=\psi e_k/\langle k\rangle,\ |k|\le H,\ 4N\le H\le K/10\), and \(Y_k=D_{w_k}J(F)\). Let \(U_F(H)=\sum_k{\cal L}|Y_k|^2={\cal L}[J(F){\cal S}]\), \(U(H)=\sum_F U_F(H)\). Parseval gives \(\|\sum d_k\nabla\bar w_k\|_2\le C\|d\|_2\). The same bound applies inside the first term of (F.6) by positivity of the Gram matrix of the \(Y_k\). We have \(D_{w_l}Y_k=-J(w_lw_k F)\). Cauchy–Schwarz in F.3's positive space and (F.6) give
\[
 U_F(H)^2\le Cv\left(vU_F(H)+\sum_{k,l}{\cal L}|J(w_k w_l F)|^2\right).
\]
The convolution of the two \(\langle k\rangle^{-2}\) weights at \(n\) is bounded by \(C\log(2+H)\langle n\rangle^{-2}\), separating the larger radius \(\ge|n|/2\). Expand one \(\psi\) in the product \(w_kw_l\) in its fixed finite series. These shifts preserve comparable weights, and \(\{F'\}\) agrees up to signs with \(\{F\}\). Thus \(U(H)^2\le Cv(v+t) U(3H)\). Every field in a positivity argument has frequency radius below \(K\). Iterate from \(4N\) for \(\lceil 2\log_2 t\rceil\) steps, permitted since \(K/N=M\). The last value is \(\le e^{Ct}\) by (F.5), so \(U(4N)\le Cv(v+t)\). Finally, writing \(c,s\) for cosine and sine in direction \(\mu\),
\(c\nabla(\psi s)-s\nabla(\psi c)=2\pi\psi e_\mu\), with \(e_\mu\) here the coordinate vector. Multiply by \(\psi e_n\) and use the two fixed shifts for \(c,s\), proving (F.7).

## F.5 The decrement

For a given constant unit \(A\) choose \(a\) perpendicular to its two columns. Over \({\cal A}=\{k:M\le|k|\le N\}\) let \(P_k=\hat k\hat k^T,\ \hat k=k/|k|\). The sum \(T=\sum_{\cal A}|k|^{-2}\) is \(\log(N/M)/(2\pi)+O(M^{-1})=(1+o(1))t/(2\pi)\), by unit-frequency-cell integration as in F.1 with cell area \(4\pi^2\). By the square symmetries \(\sum_{\cal A}P_k/|k|^2=T\,{\rm Id}/2\). For (F.6) take
\[
 w_k=\chi e_k/|k|,\qquad
 Y_k=J\left((A'\hat k)\otimes\nabla\frac{\chi e_k}{i|k|}\right)/|k|,
 \qquad \Lambda=IT/2.
\]
The terms in \({\cal S}\) pair to real sums at opposite frequencies. For \(\zeta=r\,\xi e_n/(i|n|)\) with \(|n|\ge M\) and \(\xi=0\) at the boundary, we have
\[
 {\cal L}[\overline{J(\nabla\zeta)}J(e_n B)]
     =v\int\overline{\nabla\zeta}: e_n B+{\rm err}              \tag{F.8}
\]
when \(r,\xi,B\) have bounded \(C^1\) norms (\(r\) constant). Indeed \([e_n B,\bar\zeta]\) loses its oscillations and has \(C^1\) norm \(O(M^{-1})\). Use (F.3) and (F.5). In \(Y_k\) the gradient numerator has leading amplitude \(\chi A'P_k\), whose contraction with itself and with \(\chi A'\) both give \(\chi^2|A'\hat k|^2\). By (F.8) and adjunction,
\[
 {\cal L}[J(A){\cal S}]=\sum_k{\cal L}[J(\bar w_k A')Y_k]=v\Lambda+{\rm err},
 \qquad\sum_k{\cal L}|Y_k|^2=v\Lambda+{\rm err}.
\]
The derivative of the cutoff has relative coefficient \(O(1/M)\) in the amplitudes. The gradient map \(d\mapsto\sum d_k\nabla\bar w_k\) has norm at most \(1+C/M\) by Parseval and \(\chi\le1\). Thus the first term of (F.6) is at most \(v^2\Lambda+{\rm err}\).

For the second term write \(n=k+l\). The two symbols paired in a summand, after removal of \(-1/(|k||l|)\), have fields
\[
 e_n\left(\chi^2 AP_k+(A\hat k)\otimes\chi\nabla\chi/(i|k|)\right)
\]
and its version with \(l\). Let \(b_n\) sum \(B_{n+m}\) over the finite shifts of \(\chi,\nabla\chi\), including zero. Then \(\sum_{|n|\le2N} b_n/(M+|n|)^2\le Cv(v+t)\) by (F.7). The two pieces have current norms at most \(C\sqrt{b_n}\) and \(C\sqrt{b_n}/M\) by factoring \(\chi e_n\). The weights \(p_{kl}=|k|^{-2}|l|^{-2}\) summed at fixed \(n\) are bounded by \(C(1+T)/(M+|n|)^2\). For \(|n|<2M\) one can omit \(1+T\), by Cauchy–Schwarz and summation of fourth powers of inverse radii. For \(|n|\ge2M\) one can omit \(1+T\) if the summands include \(\min(1,|k|/|n|,|l|/|n|)\). In fact when both lengths exceed \(|n|/2\) use the fourth powers again. When \(|k|\le |n|/2\), one pays \(4/|n|^2\) for \(|l|^{-2}\), and \(\sum |k|^{-2}\) costs \(T\) while \(\sum (|k||n|)^{-1}\) costs \(O(1)\). Exchange \(k,l\) for the other end.

Thus the pieces with a derivative on \(\chi\) cost \({\rm err}\), and sums at \(|n|<2M\) cost \(Cv(v+t)\). Otherwise split \(AP_k\) on the right using \(P_n\) and \(1-P_n\). Complete the first part with its cutoff and phase to
\((AP_k\hat n)\otimes\nabla(\chi^2 e_n/(i|n|))\).
This costs another negligible derivative of the cutoff. Pairings with either such gradient cost \(Cv+{\rm err}\) before weighting, by (F.8), totaling \(CvT^2+{\rm err}\). In the remaining pairing the factor \(Cb_n\) gains
\[
 |\sin\angle(k,n)\sin\angle(l,n)|\le \min(1,|k|/|n|,|l|/|n|)
\]
by the determinant of \(k,l\). The improved sum bounds its contribution by \(Cv(v+t)\). Therefore Cauchy–Schwarz, using \({\cal L}{\cal S}=0\), gives
\[
 v-H_Q(A,A)\ \ge\
 \frac{(v\Lambda+{\rm err})^2}
      {v^2\Lambda+C(vT^2+v(v+t))+{\rm err}}.
\]
The reciprocal of this gain is bounded by \(1/\Lambda+C/t^2+C/v+{\rm err}\). Subtracting \(1/b\) from the gain increases the bound by \(O_\delta(1/b)\) since \(v\ge\delta\). This holds uniformly, so
\[
     h_{lR}<h_R,\qquad
     (h_R-h_{lR})^{-1}\le(4\pi/I+o(1))/t+C/h_R .                \tag{F.9}
\]

Start at \(R_0\) and iterate (F.9) until \(h_R\le\delta\). For \(j\) steps preceding the last, multiply (F.9) by the decrements and sum, using \((h-h')/h\le\log(h/h')\). This bounds the total steps including the next by
\(1+(4\pi/I+o(1))h_{R_0}/t+C\log(b/\delta)\).
Thus before each required dilation the size condition holds and the process stops, since
\[
 \log R\le [2\pi u+4\pi(1-3u/4)/I+o(1)]\,b
             < (4\pi-\pi u/2)b <16b .
\]
The strict slack absorbs any fixed polynomial enlargement. This completes the preliminary stiffness estimate for every fixed sufficiently small \(\delta>0\).
