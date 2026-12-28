# An independent edge calculation with two fields

**Status.** Proved consequences of the paired Euler principle, now allowing a biased preparation at one edge. The off-diagonal application is a further physical prediction. The full interval argument in [interval.md](interval.md) is independent of this extension. This calculation distinguishes a current variance at fixed preparation from the sixth derivative of the one-time count.

## 1. Transfer at an interface

Use preparation field \(\eta\) on the right, so \(\ell_R,\delta,n_R\) here use \(\eta\) in place of \(\lambda\), and use transfer field \(\beta\). On commuting Euler variables the weight in the original state is
\(\exp[(\eta-\beta)Q_0+\beta Q_T]/Z_\eta\). Its symmetric version at the operator level is as in (31) with bias \(\eta\) and counting exponent \(\beta\). On the diagonal \(\eta=\beta\) the initial insertion cancels exactly.

Take unit Euler time, with positive transfer to the right. Reverse the straight coordinate in (8), so \(u>0\) is initially to the left. Write \(f^0_k(u)=n_L(k)\) for \(u>0\), \(n_R(k)\) for \(u<0\), and denote the shared pair field by \(f_k\). Use the signed indicator \(I_y(u)={\bf1}_{0<u<y}-{\bf1}_{y<u<0}\). The dimensionless-time transfer variational problem is
\[
 \begin{split}
 y=v+K q,\qquad q(k)=\int I_{y(k)}(u)f_k(u)\,du,\qquad
 {\cal G}(\beta|\eta)=\sup_f\bigg\{\beta\langle q\rangle-
       \left\langle\int{\cal D}(f_k\Vert f^0_k)\,du\right\rangle_+\bigg\}.
 \end{split}                                                           \tag{34}
\]
Indeed \(y=-A\) and \(q=-H(A)\) in (9), and (6) with the shifted right drive gives exactly this cost. The signed flux can equivalently be defined by the height difference at the origin, so no integral of a uniform current at spatial infinity is subtracted. The ordering \(y_+\ge y_-\) follows from (10). At zero cost the displacement is \(W=W_0\) from (22) at preparation \(\eta\), since \(q=m_0 W\) with \(m_0\) chosen by the sign of \(W\).

First consider the **diagonal**. Use \(a,b\) from (20) and the source
\(\psi=a_+ I_{y_+}+a_- I_{y_-}\). For a reservoir \(j\) write \(\Phi_j(u)=\log(1-n_j+n_j e^u)\). The pressure integrated over \(u\) is a linear form with three possible rows of coefficients:
\[
\begin{array}{c|cc}
 &y_+&y_-\\ \hline
 y_+\ge0\ge y_- &\Phi_L(a_+)&-\Phi_R(-a_-)\\
 y_-\ge0 &\Phi_L(a_+)&\Phi_L(a_++a_-)-\Phi_L(a_+)\\
 y_+\le0 &\Phi_R(-a_-)-\Phi_R(-a_+-a_-)&-\Phi_R(-a_-)
\end{array}                                                            \tag{35}
\]
When \(\eta=\beta\), \(a_++a_-=\delta\) and \(\Phi_R(x)=\Phi_L(\delta+x)-\Phi_L(\delta)\). All three rows are identical. By (12) the objective in (34) is \(\langle vb\rangle\) minus the relative entropy to \(N(\operatorname{logit} f^0+\psi)\). It is saturated: set
\[
 m_*=N(\ell_L+a_+)=N(\ell_R-a_-),\quad
 y_*=(1-Km_*)^{-1}v
\]
with \(m_*\) extended evenly. Then \(y_*\) is odd and positive at \(k>0\). Use filling \(m_*\) between \(y_{*,-}\) and \(y_{*,+}\) and \(f^0\) outside. This gives \(q=m_* y_*\), as required. Therefore \({\cal G}(\lambda|\lambda)=g(\lambda)\). The optimizer has opposite signed displacements, but the bound included both ways of having two partners on the same side. This distinction is essential.

## 2. What the current variance sees

Keep \(\eta\) fixed and small. Write \(H=h_{m_0}\), \(\chi_0=m_0(1-m_0)\) in this section. The quadratic response of (34) at \(\beta=0\) is
\[
 \begin{split}
 {\cal G}(\beta|\eta)&=\beta\langle m_0 W\rangle+
     \tfrac12\beta^2\left[\langle |W|\chi_0 H^2\rangle+V_{\rm pair}\right]
       +o(\beta^2),\\
 V_{\rm pair}
 &=2\left\langle {\bf1}_{W_+ W_->0}\chi_0(k)H_+H_-
                     \min(|W_+|,|W_-|)\right\rangle_+\\
 &=\frac{{\cal C}}6\,\eta^4+O(|\eta|^5).
 \end{split}                                                           \tag{36}
\]
The first term in the square bracket is the stationary BFT variance, by differentiating the current at fixed initial splice in (22) and using \(d\langle v m h_m\rangle=\langle w_m h_m\,dm\rangle\). The positive pair term is the overlap of two oriented transfer segments. Unlike (25) it measures a **gain** over stationary noise.

Here are details controlling linearization of the random displacements. Write \(E\) for the cost in (34). For \(0<r\le1\), (12) at \(\psi=\pm r\) implies
\[
 |f-f^0|\le C r f^0+{\cal D}(f\Vert f^0)/r .
 \tag{37}
\]
Comparison of the height equation with its zero-cost version gives
\(\|y-W\|_\infty\le C(\sqrt E+E)\). In detail, separate the change of the upper limits at \(f^0\), whose contribution after \(K\) is bounded by \(\|K\max(n_L,n_R)\|_\infty\|y-W\|_\infty\) with coefficient strictly below one. For the remaining term use (37) on the integration segments. Its absolute integral in rapidity is bounded by \(C r(1+\|y-W\|_\infty)+2E/r\) since \(W=v+O(1)\) and both reservoirs have finite first moment. The factor two allows for both partners. Convolution maps this integral to a sup bound. Take \(r\) to be a small fixed constant times \(\min(\sqrt E,1)\) and absorb. This also bounds \(|\langle q-m_0 W\rangle|\le C(\sqrt E+E)\). Thus only \(E=O(\beta^2)\) need be considered against the zero-cost trial for small \(\beta\).

For \(E\downarrow0\) expand \(q\) as
\[
 q-m_0 W=m_0(y-W)+\int I_{W}(f-f^0)\,du+o_{L^1(dk)}(\sqrt E).
\]
Indeed the kink in the integral of \(f^0\) at zero gives an \(O(E)\) integrated error by the simple zero of \(W\). On the changed segments of length \(O(\sqrt E)\), (37) with \(r=E^{1/4}\) gives \(O(E^{3/4})\). Using \(y-W=K(q-m_0W)\) and transposing gives the linear functional with coefficient
\[
 L_k(u)=H_+ I_{W_+}(u)+H_- I_{W_-}(u)\quad(k>0).
\]
Now optimize the linearized problem pointwise by (12). The optimizing logistic shift \(\beta L\) has \(E=O(\beta^2)\), giving the matching lower bound. The quadratic coefficient before division by two is \(\langle\int f^0(1-f^0)L^2\,du\rangle_+\), proving the first two lines of (36). On the common segment the signs agree, so the two fillings there coincide with the same reservoir. For the last line the common length is \([M(b_*|\eta|-k)]_++O(\eta^2)\) on \(k=O(|\eta|)\), and zero outside that sector by (26). Insert (5) and integrate \(x^2(1-x)\) from zero to one. This gives \(2{\cal C}\eta^4/12\) as claimed.

The same proof for a linear combination of transfers at two times \(t,t'>0\) uses \(tW,t'W\) at zero cost. The pair part of the covariance on the Euler scale is therefore
\[
 \left\langle{\bf1}_{W_+ W_->0}\chi_0 H_+H_-
   [\min(Ut,Vt')+\min(Vt,Ut')]\right\rangle_+,\qquad U=|W_+|,\ V=|W_-|.
\]
Two time derivatives give the unequal-time current contribution. For fixed \(t\ne t'\) it starts as
\[
 {\cal C}\eta^4\,\frac{4tt'(t-t')^2}{(t+t')^5}+O(|\eta|^5).
 \tag{38}
\]
Indeed the mixed derivative replaces the minima by \(UV[\delta(Ut-Vt')+\delta(Vt-Ut')]\). Interchange \(U,V\) if necessary, then at \(k=b_*|\eta|x\) they are \(M b_*|\eta|(1\mp x)+O(\eta^2)\) on the common sector, with the same accuracy for derivatives in \(x\) on its interior. One delta has a simple root at \(x=|t-t'|/(t+t')+O(|\eta|)\) and the other has none. The root stays in the interior for fixed positive distinct times. Substitution gives (38). The self terms are on the time diagonal. The sign in (38) differs from the estimate in [Horváth, Doyon & Ruggiero, (55)–(61)](https://doi.org/10.1103/gds2-l18d). The exact linear response of the integrated current has the factors \(H_\pm I_{W_\pm}\). Replacing density fluctuations by filling fluctuations while retaining bare current weights proportional to \(k,-k\) would give the opposite sign in this sector.

## 3. How a positive covariance becomes a negative sixth-cumulant difference

Here is a joint asymptotic comparison, with no inference of a higher derivative from a single biased variance. For \(0\le\beta\le\eta\) let \(F_{\rm B}(\beta|\eta)\) be (22) with preparation \(\eta\) and integration to \(\beta\), and \(F_c(\beta|\eta)\) be (20) with the same reservoirs and \(a=\beta+Kb\). Subscript \(c\) here denotes the first, central row of (35). Then
\[
 \begin{split}
 {\cal G}(\beta|\eta)-F_c(\beta|\eta)
    &=-\frac{{\cal C}}6\,\beta(\eta-\beta)^5+O(\eta^7),\\
 {\cal G}(\beta|\eta)-F_{\rm B}(\beta|\eta)
    &=\frac{{\cal C}\beta^2}{60}
      \left(5\eta^4-80\beta\eta^3+85\beta^2\eta^2
                   -44\beta^3\eta+9\beta^4\right)+O(\eta^7).
 \end{split}                                                           \tag{39}
\]
The polynomial is a simultaneous small-field result. Formula (36) gives the variance separately without needing to differentiate the remainder. Setting \(\beta=\eta\) gives exactly the coefficient in (25) with opposite sign for the reversed subtraction.

**Proof for the pair term.** With the central \(a,b\), write \(d_-\) for the change in the first coefficient from row one to row three in (35), \(d_+\) for the change in the second coefficient from row one to row two. By (12) the objective minus \(F_c\) equals
\[
 {\cal P}(y)-E_*,\qquad
 {\cal P}(y)=\langle d_- \min(y_+,0)+d_+\max(y_-,0)\rangle_+ ,
 \quad E_*=\left\langle\int {\cal D}(f\Vert f_y)\,du\right\rangle_+ ,
 \tag{40}
\]
where \(f_y=N(\operatorname{logit}f^0+\psi)\) with \(\psi\) from (35). Uniformly
\[
 a=\beta h+O(\eta^2),\quad
 d_-=2\chi h^2\beta(\eta-\beta)+O(\chi\eta^3),\qquad
 d_+=-2\chi h^2\beta(\eta-\beta)+O(\chi\eta^3).
\]
For example \(d_-=\Phi_L(\delta-a_-)-\Phi_L(\delta-a_+-a_-)-\Phi_L(a_+)\), whose leading term is \(\chi a_+(\delta-a_+-a_-)\).

There is an admissible \(y^*\) with \(E_*=0\), solving the displacement equation with \(f=f_y\). This is the same contraction as in the lower bound for (16), with two moving steps and two fixed reservoirs. In particular \(y^*=w+O(\eta)\). Let \(m_c=N(l_S+S a)\), using preparation \(\eta\) in \(l_S\). On opposite-sign segments \(q(k)=m_c(k)y^*(k)\). The same-sign exception has width \(O(\eta)\) near zero and lengths \(O(\eta)\), with filling errors \(O(\eta\chi)\). Thus after convolution its contribution is \(O(\eta^5)\), and
\[
 y^*=(1-Km_c)^{-1}v+O(\eta^5)
    =Mk-\Gamma(\eta-\beta)+O(\eta^2)\quad\text{on } |k|=O(\eta).
 \tag{41}
\]
For the last equality the first change of \(m_c\) is
\(\chi h(2\eta{\bf1}_{k<0}+\beta S)\), so use the dressing difference identity of §2 in [stationary.md](stationary.md).

It suffices to evaluate (40) at this trial to the claimed precision. Indeed
\(\|y-y^*\|_\infty\le C(\sqrt{E_*}+E_*)\) by using (37) relative to \(f_y\), with the contraction for \(y\mapsto v+K\int I_y f_y\) to compare to \(y^*\). Finite initial cost implies finite \(E_*\) by (12) and the first moment bound on the reference profiles. The global Lipschitz bound for \({\cal P}\) is \(O(\eta^2)\). For a competitor at least as good as \(y^*\), (40) therefore forces \(E_*=O(\eta^4)\). Both displacements can then contribute in (40) only on \(k=O(\eta)\), where the integrated Lipschitz coefficient is \(O(\eta^5)\) by (5). It follows that the improvement over the trial is at most
\(C\eta^5(\sqrt{E_*}+E_*)-E_*\le C'\eta^{10}\).
Using (41) in (40) now gives
\(-2{\cal C}\beta(\eta-\beta)\int_0^{\eta-\beta}x^2(\eta-\beta-x)\,dx\)
to error \(O(\eta^7)\), the first line of (39).

**Proof for the flowing sign.** Repeat (27)–(30) with preparation \(\eta\), using the actual flow field \(u\in[0,\beta]\). The zero is \(b_*(\eta-u)+O(\eta^2)\). At \(k=b_*x\), \(0<x<\eta\), the mismatch is \(2H_0\max(x,\eta-u)+O(\eta^2)\), up to endpoint regions of width \(O(\eta^2)\). The transposed velocity in (28) is given by (41) to \(O(\eta^2)\), since the residual has \(L^1\) norm \(O(\eta^5)\) as before. Writing \(r=\eta-\beta\) gives
\[
 F_{\rm B}-F_c=2{\cal C}\int_0^\eta x^2(x-r)\int_r^\eta\max(x,u)\,du\,dx+O(\eta^7).
\]
The inner integral is \((\eta^2-r^2)/2\) below \(x=r\), and increases by \((x-r)^2/2\) above it. Direct integration and subtraction from the pair result give (39).
