# Direct solution of the forward and backward equations

**Status.** Proved check of the maximizing profiles against [Horváth & Bertini, (61)–(69)](https://arxiv.org/pdf/2609.09139) at finite \(X,T>0\), in the jump convention specified here by smooth interpolation of the counting steps. The proof of optimality in [interval.md](interval.md) works directly with the action and does not rely on a choice of weak adjoint equation.

## 1. Transporting a multiplier

Translate the final interval to \([0,X]\). Denote the backward multiplier by \({\cal H}\) to distinguish it from the height primitive \(H\) in (8). Write \(\beta=-\operatorname{logit}m+Kp(\operatorname{logit}m)\) for the chemical potential of the local filling. This \(\beta\) is a rapidity field, unrelated to the scalar current tilt of [stationary.md](stationary.md). The required equations are
\[
 \begin{aligned}
 \rho_t+\partial_x j&=0,\qquad
 {\cal H}_t+{\cal A}^*{\cal H}_x=0,\qquad {\cal A}=\frac{\delta j}{\delta\rho},\\
 \beta(x,0)&=\mu-\tfrac12(1+J){\cal H}(x,0),\qquad
 {\cal H}(x,T)=2\lambda\,{\bf1}_{0<x<X}.
 \end{aligned}                                                         \tag{A1}
\]
The initial density is even. By \(\rho=m h_m,\ j=m w_m\), variations obey
\((1-mK)\,d\rho=h_m\,dm\), \((1-mK)\,dj=w_m\,dm\). Consequently with \(u=w_m/h_m\) acting by multiplication,
\[
 {\cal A}^*=(1-Km)\,u\,(1-Km)^{-1}.
\]

For any differentiable rapidity-dependent profiles \(\xi_k(y)\), let
\[
 C_k(y)=\int_{-\infty}^y f_k(z)\xi_k'(z)\,dz,\qquad
 {\cal H}=\xi(Y)-K C(Y).
 \tag{A2}
\]
Assume integrable derivatives in \(y\) as below. Then
\({\cal H}_x=(1-Km)[\xi'(Y)h_m]\),
\({\cal H}_t=-(1-Km)[\xi'(Y)w_m]\) by (8). This solves the backward equation. It allows the individual transported profiles to be different on the two signs.

## 2. The two boundary conditions

Choose a maximizer of (D1) and the saturating endpoints from the proof of (16). The actual order agrees with its chosen order by §1 of [cutoff.md](cutoff.md). Set
\[
 \begin{split}
 \xi_k(y)&=2a(k){\bf1}_{y>A(k)}-2a(-k){\bf1}_{y>B(k)},\\
 f_k(y)&=N\big(\ell(k)+\tfrac12(\xi_k(y)+\xi_{-k}(y))\big),\\
 C_k(y)&=2b(k){\bf1}_{y>A(k)}-2b(-k){\bf1}_{y>B(k)} .
 \end{split}                                                           \tag{A3}
\]
Here \(a,b\) solve (13), (15). In particular \((\xi_k+\xi_{-k})/2=\psi_k\) at a common argument. The last line is (A2) evaluated through a step by changing variables to its continuous log-odds interpolation. At the two own steps of the component the change in \(C_k\) is twice the change in pressure. At a partner step \(\xi_k\) is constant. The two interleavings give precisely (13)–(14). The only possible coincidences are at \(k=0\) and \(k=\pm q\), of zero rapidity measure.

At time zero \(Y_k=Y_{-k}\), so
\[
 \tfrac12(1+J){\cal H}=\psi(Y)-K\Phi(\psi(Y))=\mu-\beta.
\]
Indeed the primitives \(C_k,C_{-k}\) sum to twice the local change in pressure. This gives the first boundary condition, including the response of the state density. At \(T\), \(Y_k(x,T)>A(k)\) iff \(x>0\), and \(Y_k(x,T)>B(k)\) iff \(x>X\). Thus (A2) gives
\[
 {\cal H}(x,T)=2(a-Kb){\bf1}_{x>0}-2J(a-Kb){\bf1}_{x>X}
             =2\lambda{\bf1}_{0<x<X}.
\]
This is the second condition. Substituting the profile into the action gives (D1) by (12). The factor of two in the terminal field is essential to the equality of the half-sum with the actual log-odds change.

## 3. A precise interpolation through the jumps

For each \(k>0\) outside the exceptional set, choose a width
\(\epsilon_k=\epsilon_{-k}\) equal to the smaller of \(\epsilon\) and a quarter of the minimum spacing of the four ends. Replace each step at \(a_0\) in the first line of (A3) by the same smooth nondecreasing interpolation of \((y-a_0)/\epsilon_k\), zero below \(-1\) and one above 1. Form \(f\) by the second line, and use the integral (A2). Solve (8) for this smoothed profile. This prescription is smooth in the trajectory variable. Rapidity discontinuities of the width have no role in the equations. No interpolation intervals overlap for a given pair.

For every \(\epsilon\) the forward and backward equations hold almost everywhere, with the initial condition exact. In fact the half-sum of \(C_k,C_{-k}\) is identically the local pressure change at common argument by the chain rule. The spatial and temporal derivatives of (A2) are justified also for widths approaching zero as \(k\) varies. Each component has total variation of \(\xi_k\) bounded by \(4\|a\|_\infty\), \(\partial_xY=h_m\ge1\), \(|\partial_tY|\le C(1+|k|)\). Thus the derivatives entering \(K C(Y)\) are integrable over space and rapidity by a bound \(C(1+|k|)\nu(k)\) after integrating over space, with \(\nu=N(\ell+4\|a\|_\infty)\). For almost every \(x,t\) the vector \(\xi'(Y)h_m\) is integrable with weight \((1+|k|)\nu\). The inverse applied to \({\cal H}_x\) in (A1) is valid on this class. Indeed application of \(Km\) to a \(\nu\)-integrable vector gives a bounded function and subsequent powers contract on bounded functions. This verifies (A1) in the indicated derivative sense without a uniform lower bound on the widths.

The smoothed heights differ by at most \(C\epsilon\nu(k)\) at any argument from the sharp ones, so contraction in (8) gives \(\|Y^\epsilon-Y\|_\infty\le C'\epsilon\). The original endpoints are kept as interpolation centers. At time \(T\) outside \(|x|\le C''\epsilon\) and \(|x-X|\le C''\epsilon\) every interpolation has finished or has yet to begin, by \(\partial_xY\ge1\). All completed pressure increments are exact, so the terminal condition is satisfied there identically. In the two narrow layers the multiplier is uniformly bounded. It thus converges to the prescribed terminal field in spatial \(L^1\) uniformly in rapidity. The initial cost and final count converge by the same height estimate and the cost bound on the four interpolation intervals. At intermediate times the fields converge locally almost everywhere by the strict spatial increase of each \(Y_k\), and under the kernels by domination. In particular the adjoint equation has the weak meaning obtained by this explicit sequence. No microscopic viscosity prescription is assumed. This check avoids identifying a product of a delta function with an unspecified value of a jumping filling.
