# The swept low-rapidity sector

**Status.** Proved comparison of the paired Euler slope (20) with the stationary BFT equations. These are statements about two specified predictions. Their use for the corresponding quantum limits inherits the hypotheses of the theories. The proof also compares a fixed-sign current formula as a mathematical functional. See [protocol.md](protocol.md) on the quantum ordering.

## 1. The benchmark

Use [Horváth, Doyon & Ruggiero, (6)–(8), (21)–(23)](https://doi.org/10.1103/gds2-l18d) at the left end. The other end is its reflection with reversed current bias. The reservoirs are \(n_L=n\) and \(n_R\) of (4). Denote the flow by its log odds \(l_t\), \(m_t=N(l_t)\), with \(t\in[0,1]\) parameterizing the BFT field \(\beta=\lambda t\). This \(t\) is independent of the physical time \(T\). Let
\[
 h_t=(1-Km_t)^{-1}1,\qquad W_t=(1-Km_t)^{-1}v,\qquad
 R_t=(1-Km_t)^{-1}K,\qquad s_t=\operatorname{sgn}W_t .
\]
Thus \(s_t\) is the sign of the effective velocity. The prescribed BFT result is
\[
 \begin{split}
 l_0&=\ell+\delta\,{\bf1}_{s_0<0},\qquad
 l_t=l_0+\lambda\int_0^t s_u h_u\,du,\\
 f_{\rm dyn}&=\lambda\int_0^1 \langle v m_t h_t\rangle\,dt .
 \end{split}                                                           \tag{22}
\]
In particular \(\delta=\ell_R-\ell_L\) stays fixed during this flow. Both reservoir selection and the tilt involve a dressed sign. For later use also define \(f_{\rm fixed}\) by keeping the same \(l_0\) as in (22) and using \(S=\operatorname{sgn} k\) in place of \(s_u\) only under the flow integral. This is the fixed bare sign starting from the true zero-ray state. Equations (20) correspond to making **both** signs bare. To check the latter statement, for a fixed sign integrate \(m_t s_t\) against \(dl_t\), or use the identity in §3 below.

The following four numbers depend only on the unbiased gas. In addition to \(h_0^{\rm eq}=h(0)\), abbreviated \(H_0\), use
\[
 \alpha=\lim_{k\to0}\chi(k)/k^2,\qquad M=w'(0),\qquad
 \Gamma=\big[R(\chi h |w|)\big]\!(0),\qquad b_*=\Gamma/M .
 \tag{23}
\]
They are finite and strictly positive by [thermodynamics.md](thermodynamics.md). Define
\[
 {\cal C}(c,d)=\frac{\alpha H_0^2 M b_*^4}{2\pi}
              =\frac{\alpha H_0^2\Gamma^4}{2\pi M^3}.
 \tag{24}
\]
The claim is
\[
 \boxed{\displaystyle
 f_{\rm dyn}-g=\frac5{12}{\cal C}\lambda^6+O(|\lambda|^7),\qquad
 f_{\rm fixed}-g=\frac12{\cal C}\lambda^6+O(|\lambda|^7).}
 \tag{25}
\]
In particular \((g-f_{\rm dyn})^{(6)}(0)=-300{\cal C}\). In units of \(d^2\) take \(d=1,c=c/d\) in (24), by scaling \(k\) by \(d\). The result is for the slope divided by \(2T\), with no extra edge factor.

## 2. Location and motion of the velocity zero

For small fields \(\|l_t-\ell\|_\infty=O(|\lambda|)\) uniformly. This follows at \(t=0\) from (4) for any splicing, and throughout the path by the uniform dressing bound in a fixed small ball of shifts and continuation. Hence \(W_t=w+O(|\lambda|)\), also in first and second rapidity derivatives after subtracting the common bare input. Since \(w\) is odd with \(w(k)\ge2k\) on \(k>0\) and \(w'(0)=M>0\), there is one simple zero \(\kappa(t)=O(|\lambda|)\). Thus \(s_t(k)=\operatorname{sgn}(k-\kappa(t))\). Existence, uniqueness and sufficient regularity of the small branch are justified in §5.

For the initial splice, \(W_0-w=R((m_0-n)W_0)\) and
\[
 m_0-n=(2\lambda\chi h+O(\lambda^2\chi)){\bf1}_{k<\kappa(0)} .
\]
In the first-order term evaluated at zero one may replace \(\kappa(0)\) by zero since the swept interval has length \(O(|\lambda|)\). The even kernel \(R(0,k)\) and odd \(w\) then give
\(W_0(0)=-\lambda\Gamma+O(\lambda^2)\).
For (22) the moving zero satisfies
\[
 \partial_t W_t=\lambda R_t\big(m_t(1-m_t)h_t |W_t|\big),\qquad
 \kappa'(t)=-\frac{\partial_t W_t(\kappa(t))}{\partial_k W_t(\kappa(t))}
            =-\lambda b_*+O(\lambda^2).
\]
There is no derivative of the initial discontinuity here. It stays at \(\kappa(0)\) in the log odds. Consequently
\[
 \kappa(t)=b_*\lambda(1-t)+O(\lambda^2).                                \tag{26}
\]
The contraction estimates give uniform remainders, using
\(R_t-R=R((m_t-n)R_t)\) in operator notation. For the fixed-sign comparison only the initial zero is needed.

## 3. Comparing at the same integrated dressed charge

Expanding just the modes that change direction in the current would miss their effect on the dressed charge at all other rapidities. The following exact step accounts for that effect. Write
\[
 A_t=\lambda\int_0^t h_u\,du,\qquad B=\lambda\int_0^1 m_t h_t\,dt,\qquad
 A_1=\lambda+K B.
\]
Set \(l_S=\ell+\delta{\bf1}_{k<0}\), and
\[
 P_k(a)=S(k)\,[p(l_S(k)+S(k)a)-p(l_S(k))].
\]
Then (20) reads \(b=P(a)\), \(a=\lambda+K b\). The residual of the other path at its **own** integrated charge is
\[
 r=B-P(A_1)=\lambda\int_0^1 h_t\left[m_t-N(l_S+S A_t)\right]dt.          \tag{27}
\]
This follows by the chain rule and holds for either comparison. When both signs are bare the residual is identically zero. In (22) it is supported inside \(|k|\le C|\lambda|\) by (26). The log-odds mismatch there is \(O(|\lambda|)\), so \(r=O(\lambda^2\chi(k))\) on its support and \(\langle|r|\rangle=O(|\lambda|^5)\).

Let \(\bar m\) be the secant derivative of \(P_k\) between \(a\) and \(A_1\), using the derivative at coincident arguments. Exactly
\[
 B-b=\bar m K(B-b)+r,\qquad
 f_{\rm dyn}-g=\langle\bar W r\rangle,\qquad
 \bar W=(1-K\bar m)^{-1}v .                                             \tag{28}
\]
The same holds for \(f_{\rm fixed}\) using its path. The transposition is justified as in (17). Since \(\|K r\|_\infty=O(|\lambda|^5)\), on subtracting the equations for \(A_1,a\) one obtains \(\|A_1-a\|_\infty=O(|\lambda|^5)\) by contraction. Thus
\[
 \bar m=P_k'(a)+O(|\lambda|^5\chi),\qquad
 P_k'(a)=N(l_S+S a).
\]
Crucially \(P_k'(a)\) is **even** because \(a_++a_-=\delta\). Its dressed \(v\) is odd and has derivative \(M+O(|\lambda|)\) at zero. The dressing estimates now give
\[
 \bar W(k)=Mk+O(\lambda^2)\qquad (|k|\le C|\lambda|).                    \tag{29}
\]
Replacing the transposed weight in (28) by the instantaneous velocity numerator of (22) would give a spurious contribution of leading order.

## 4. Integration over the swept interval

Take \(\epsilon=|\lambda|\), \(\sigma=\operatorname{sgn}\lambda\), and \(k=b_*\lambda x\). Up to intervals of total length \(O(\epsilon^2)\) in \(k\), the support in (27) lies in \(0<x<1\). On this interval the log-odds difference is
\[
 \begin{split}
 l_t-l_S-S A_t
 &=\delta({\bf1}_{k<\kappa(0)}-{\bf1}_{k<0})
       +\lambda\int_0^t(s_u-S)h_u\,du\\
 &=2\epsilon H_0\,\max(x,1-t)+O(\epsilon^2).                            \tag{30}
 \end{split}
\]
Indeed the initial mismatch is \(2\epsilon H_0\) to leading order for **either** sign of \(\lambda\). The sign difference is \(-2\sigma\) up to \(u=1-x\) and zero afterward to leading order. By (26) the error in this duration is \(O(\epsilon)\), uniformly in \(x\). The initial step may be off by \(O(\epsilon^2)\) in \(k\) near the endpoint, already allowed above. For \(f_{\rm fixed}\) the maximum in (30) is replaced by 1. The exceptional intervals contribute only \(O(\epsilon^7)\) to (28) by the bounds on \(r,\bar W\).

Taking the logistic difference in (27) multiplies (30) by
\(\chi(k)(1+O(\epsilon))\), with \(\chi(k)=\alpha k^2+O(k^4)\).
Using (29) and \(dk\) with positive orientation yields
\[
 \begin{split}
 f_{\rm dyn}-g
 &=2{\cal C}\epsilon^6
  \int_0^1 x^3\,dx\int_0^1\max(x,1-t)\,dt+O(\epsilon^7)\\
 &=2{\cal C}\epsilon^6
  \int_0^1 x^3(1+x^2)/2\,dx+O(\epsilon^7).
 \end{split}
\]
The last integral is \(5/24\), or \(1/4\) with the inner factor 1 in the fixed-sign case. This proves (25). The six powers come from the two field factors in (27) and (30), one power from the width, one from (29), and two from the susceptibility. This compares full generators with all bias dependences included.

## 5. Regularity at zero field

This section rules out a branch ambiguity or a mere formal expansion in the comparison. We prove one-sided analytic extensions of (22) at zero. Together with (25) they imply ordinary two-sided derivatives through order six. Analyticity of \(g\) itself follows directly from (15) with order zero everywhere.

All paths in (22) are understood as continuous integral-equation paths in the log-odds shift. On a small ball, the real dressing estimates imply uniform Lipschitz bounds in \(t\) for the shift, \(h_t,W_t-v\), and then \(\kappa(t)\) by simplicity of the zero. Any small solution has continuous \(t\) derivatives of the dressed functions. In detail, the integrand in the log-odds equation is continuous in \(t\) at fixed \(t_0\) for almost every rapidity, the possible exception being \(\kappa(t_0)\). The difference quotient of \(m_t\) is bounded by \(C|\lambda|\chi\). Apply the dressing difference identity used in §2 and dominated convergence under \(K\) to obtain the derivative there, and the corresponding derivative of \(h_t\). Continuity follows in the same way. These estimates hold on a fixed narrow complex strip of the **output** rapidity by differentiating the convolution kernel there, with all input rapidities still real. They imply (26) and strict monotonicity of \(\kappa(t)\) for every small solution with \(\lambda\ne0\).

For existence and uniqueness fix the sign \(\sigma\) of \(\lambda\). Eliminate \(l_t\) in the two dressing equations by using the following parametrization of their input integrals. For a sign \(e\) write \(l^{+}=\ell_L,\ l^{-}=\ell_R\). The two tails are \(q=\kappa(0)+\sigma u\) and \(q=\kappa(1)-\sigma u\), \(u>0\), with respective signs \(e=\sigma,-\sigma\) and measure \(du/(2\pi)\). On each use
\[
 m_t(q)=N\left(l^e(q)+e\lambda\int_0^t h_s(q)\,ds\right).
\]
On the middle piece \(q=\kappa(z)\), \(0<z<1\), use measure \(-\sigma\kappa'(z)\,dz/(2\pi)\) and
\[
 m_t(q)=N\left(l^{-\sigma}(q)+\sigma\lambda
 \left[\int_0^t h_s(q)\,ds-2\int_0^{\min(t,z)}h_s(q)\,ds\right]\right).
\]
For analytic continuation of these expressions use
\(N(l^e+b)=n_e e^b/(1-n_e+n_e e^b)\), with \(n_e=N(l^e)\).
Thus there is no logarithmic singularity. By (2), the \(n_e\) are bounded holomorphic functions with \(O(|q|^{-4})\) tails on a sufficiently narrow strip, uniformly for small complex \(\lambda\). Indeed the rational series there has nonvanishing real-axis denominator after removing the pole at zero, and the tail estimate is uniform.

Solve for \(h_t,W_t-v\) in \(C^1([0,1],H^\infty)\) on a strip of half-width less than \(c/4\), and \(\kappa\) in \(C^1[0,1]\), with equations given by the two dressings and \(W_t(\kappa(t))=0\). Here \(H^\infty\) denotes bounded holomorphic functions on the strip. The split integrals just described define analytic maps in a neighborhood of \((h,w-v,0;\lambda=0)\). To detail the norm control, shifted input contours lie in the inner half-strip, where evaluation and its derivatives obey Cauchy bounds. The kernel stays bounded, and the tail integrands including a \(t\) derivative have a uniform integrable majorant \(C(1+u)^{-3}\). On the compact middle piece a \(t\) derivative of the minimum introduces a step at \(z=t\), independent of the unknowns. Integration gives continuity in \(t\), with the same bounds for the Taylor series in a smaller ball by Cauchy estimates. The evaluation in the zero equation is analytic by the same inner-strip argument.

At \(\lambda=0\) the filling is the same \(n\) on all three pieces, independent of the unknown \(h_t\). The change of the two endpoint integrals under a variation of \(\kappa\) cancels the change of the middle measure, since together they integrate the same function across the whole line. This can also be seen by deforming the contours in the strip. Thus the linearized residual is block triangular with diagonal \(1-Kn,1-Kn,M\). These operators are invertible. For the first two solve on the real axis and extend the convolution to the strip, giving a bounded inverse there. The analytic implicit function theorem produces a unique small solution for the split system. Reality follows by conjugation. Differentiating this system to first order in \(\lambda\) gives (26) also in \(C^1\): at order one the endpoint variations cancel as above and the filling variation on the unshifted line is
\(\chi h[2{\bf1}_{k<0}+t S]\).
Hence the required ordering and monotonicity hold on the indicated side. This proves the split solution solves (22). Conversely, the bounds in the first paragraph put any small solution in this same neighborhood, where monotonicity makes its splitting exact. Integrating the current with these same three pieces gives the asserted one-sided analyticity. For \(f_{\rm fixed}\), use the same initial zero and split at zero and at \(\kappa(0)\), using a constant sign on each piece. The finite middle piece is parametrized by \(q=z\kappa(0)\) with positive length \(\sigma\kappa(0)\). The same argument applies, or one can use (20) with \(n_S\) changed to the initial splice in (22).

## 6. There is a nonanalytic term one order later

**Proved.** The two stationary prescriptions at the bias tied to the counting field are \(C^6\) but have different one-sided seventh derivatives. Set \(d_m=d e^{\lambda/2}\). In the following display **only**, \(H_0\) and \({\cal C}\) are evaluated at \(c,d_m\):
\[
 \boxed{\begin{aligned}
 f_{\rm dyn}-g&={\cal C}\left(\tfrac5{12}\lambda^6-\tfrac{H_0}{7}|\lambda|^7\right)+O(\lambda^8),\\
 f_{\rm fixed}-g&={\cal C}\left(\tfrac12\lambda^6-\tfrac{H_0}{4}|\lambda|^7\right)+O(\lambda^8).
 \end{aligned}}                                                       \tag{P1}
\]
For fixed original \(d\), expanding \({\cal C}(c,d_m)\) adds an ordinary analytic seventh power. It cannot remove either absolute power. In particular the right minus left seventh derivative of \(f_{\rm dyn}\) at zero is \(-1440\,{\cal C}(c,d)h(0)\). The paired interval slope is real analytic. This comparison concerns the composite function with the reservoir bias changing along with the counting field.

**Proof.** Temporarily hold the geometric mean density \(d_m\) fixed and take reservoir densities \(d_m e^{\mp\lambda/2}\). Use unadorned equilibrium symbols for the gas at the mean. Reflection and interchange of reservoirs make the integrated generators even at fixed mean, so let \(\lambda>0\). Consider the reference path starting from \(l_S\) and using sign \(S\) at every step. Denote its dressed charge and velocity numerator by \(\hat h_t,\hat W_t\). At a given \(t\) this fixed-sign construction is analytic in the field, uniformly on \(0\le t\le1\), by the same fixed-point equation as (20) with the source \(\lambda t\) and the reservoirs kept at their specified densities. Under \((k,\lambda)\mapsto(-k,-\lambda)\), \(\hat h_t\) is invariant and \(\hat W_t\) changes sign. They are analytic also in the output \(k\) by convolution. The first-order filling change is \(-\lambda(1-t)S\chi h\), hence
\[
 \hat h_t(k)=H_0+O(\lambda^2),\qquad
 \hat W_t(k)=Mk-\lambda\Gamma(1-t)+O(\lambda^3)
 \quad (|k|\le C\lambda).
\]

For either actual path the signs and initial splice differ from these reference rules only in \(|k|\le C\lambda\). Let \(e_h=\sup_t\|h_t-\hat h_t\|_\infty\). The difference in the fillings is bounded by \(C'\chi\lambda({\bf1}_{|k|\le C\lambda}+e_h)\). Thus \(e_h\le C''(\lambda^4+\lambda e_h)\) by the dressing identity. In the difference of the velocity numerators the strip term has the additional \(\hat W_t=O(\lambda)\) factor, giving \(O(\lambda^5)\) overall. In particular (26) for the flowing zero improves to error \(O(\lambda^3)\) at fixed mean, including the initial splice of the fixed prescription. Equation (29) improves to \(\bar W=Mk+O(\lambda^3)\) on this strip, by comparison with \(\hat W_1\) using (28).

Write \(u=1-t,\ k=b_*\lambda x,\ 0<x<1\), and put \(D=\max(x,u)\) for the flowing prescription, \(D=1\) for the fixed one. The mismatch in (30) is \(2\lambda H_0 D+O(\lambda^3)\), since \(\delta=2\lambda H_0+O(\lambda^3)\) there and switching times are accurate to \(O(\lambda^2)\). Endpoint errors now have width \(O(\lambda^3)\) in \(k\), costing \(O(\lambda^8)\) in (28). The reference log odds \(l_S+S A_t\) in (27) are \(\ell-\lambda H_0 u+O(\lambda^2)\) here. Taylor expansion of the logistic difference to second order, using \(N''(\ell)=\chi(1-2n)=\chi(-1+O(\lambda^2))\), gives
\[
 m_t-N(l_S+S A_t)
   =\chi\left[2\lambda H_0 D-2\lambda^2 H_0^2 D(D-u)+O(\lambda^3)\right].
\]
All other ingredients in (27)–(29) have no relative first-order correction in the scaled integral. The new integral is
\[
 2\int_0^1x^3\,dx\int_0^1 D(D-u)\,du
 =\begin{cases} 1/7,&D=\max(x,u),\\ 1/4,&D=1.\end{cases}
\]
This proves (P1) by evenness at fixed mean. The expansion is uniform for mean densities on compact subsets of the positive axis by the contraction estimates. Substitute \(d_m=d e^{\lambda/2}\) to recover the original convention. Section 5 ensures the one-sided derivatives are ordinary derivatives of analytic branches.
