# A preparation theorem for the focusing NLS soliton gas

**Status: proof.** All limits here concern the exact reflectionless field. The finite transmitter and readout tests are separate. In particular the theorem makes no numerical resolution assumption and does not require identifying peaks in the waveform.

For a shorter proof with the improved error scale $O(\sqrt{N\log(2+N)})$, see §3 of the [paper](paper/main.pdf) or its [source](paper/measurement.tex). This longer proof supplies conventions and estimates used in several supplements. See [exact-drive.md](exact-drive.md) for a correction imposing the individual discrete data on a finite interpolant.

## 1. Statement and prescription

Use
\[
 i q_t+q_{xx}+2|q|^2q=0,\quad X=x/L,\quad T=t/L,\quad
 z=\xi+i\eta\in\mathbb H=\{\eta>0\},\quad v(z)=-4\xi.
\]
Write \(dA\) for planar Lebesgue measure. Define the half-plane Green kernel and two integral operators (the same letter denotes a kernel and its integral operator)
\[
 G(z,w)=\log\left|\frac{z-\bar w}{z-w}\right|,\qquad
 Gg(z)=\int G(z,w)g(w)\,dA(w),\qquad K g(z)=Gg(z)/\eta .
\]
In particular \(-\Delta Gg=2\pi g\). For bounded real densities of compact support in the open half-plane,
\(\int gGg\ge0\), by integration by parts with zero Dirichlet data, giving \(\int |\nabla Gg|^2/(2\pi)\). The same holds for finite signed combinations of uniform measures on disjoint circles in the half-plane. This follows by smoothing or by integration by parts on the disks and their exterior, since each potential is continuous with a jump of its normal derivative. The boundary term at infinity vanishes by the reflected logarithm.

Let \(f_0(X,z)\ge0\) be bounded, compactly supported in \(\mathbb R\times S\), with \(S\Subset\mathbb H\) compact, measurable in spectrum and continuously differentiable in space with uniformly bounded spatial derivative. Zero extensions are understood. Set
\[
 F_0(X,z)=\int_{-\infty}^X f_0(u,z)\,du,\qquad m(z)=F_0(\infty,z),\qquad
 M=\int m\,dA>0.
\]
Require \(1-K f_0(X,\cdot)(z)\ge c_0>0\) on \(S\) for all \(X\). This is strict subcriticality, with spectral scaling \(\sigma=\eta(1-K f_0)/f_0\) on the occupied set. Our class excludes arbitrarily wide solitons and the condensate. No small-density expansion is used.

1. Use \(L=N/M\). Draw \((U_j,z_j)\) independently with joint density \(f_0/M\) in \(du\,dA\). To couple targets of equal \(m\), draw the same \(z_j\) with density \(m/M\), then the positions from the appropriate conditional CDFs. With probability one all poles are distinct.
2. Assign the scaled dressing positions
\[
 Y_j=h_0(U_j,z_j),\qquad h_0(X,z)=X-K[F_0(X,\cdot)-m/2](z).                 \tag{1}
\]
Thus a pole to the left contributes with negative half shift in the map from physical to dressing positions. The half in (1) fixes the convention at the two ends.
3. Independently for each pole let \(\zeta_j\) be uniform in area on \(1/2<|\zeta|<2\). Set \(b_j=\zeta_j\exp(2\eta_j L Y_j)\). The Darboux kernel at \(z_j\) is spanned by
\[
 v_j=\binom{e^{-i z_j x-2i z_j^2 t}}{b_j e^{i z_j x+2i z_j^2 t}}.        \tag{2}
\]
This is our definition of norming data. Below, the decaying left and right Jost solutions normalized in space at time zero have proportionality constant \(-b_j\) at the zero, so the usual residue in that convention is \(-b_j/a'(z_j)\). The annulus adds a bounded microscopic displacement to a uniform phase. The same distribution works for every profile.

Here is the **target-only prediction**. Push forward \(f_0(U,z)\,dU\) by \(h_0(\cdot,z)\) at fixed \(z\), and denote the resulting cumulative by \(H(y,z)\). For each \((X,T)\), solve
\[
 h=X-K[F-m/2],\qquad F(X,T,z)=H(h(X,T,z)-v(z)T,z),\qquad f=F_X .        \tag{3}
\]
In §2 we show this is well defined for all times and solves
\[
 f_T+(s f)_X=0,\qquad s=v+s Kf-K(sf),\qquad f(X,0,z)=f_0(X,z).         \tag{4}
\]

**Theorem.** Let \(q_N\) be the single reflectionless field constructed by (2) and §3. At \(t=LT\), retain the field on \([LA,LB]\) and put zero elsewhere. Write \(\ell=L(B-A)\), and denote by \(a_{AB}\) its ordinary Zakharov–Shabat transmission coefficient analytic in \(\mathbb H\), equal to 1 for vacuum. For fixed compact \(D\Subset\mathbb H\), let \(E_N=\sqrt N\log^2 N\). For deterministic bounded \(A,B,T\), possibly varying with \(N\), with \(\ell/E_N\to\infty\), for any fixed \(P>0\), except with probability \(O(N^{-P})\),
\[
 \left\|\log|a_{AB}|+L G[F(B,T,\cdot)-F(A,T,\cdot)]\right\|_{L^1(D)}
       \le C E_N ,                                                       \tag{5}
\]
\[
 \left|\int_{LA}^{LB}|q_N(x,LT)|^2\,dx
  -4L\int \eta [F(B,T,z)-F(A,T,z)]\,dA(z)\right|\le C E_N .             \tag{6}
\]
Constants can depend on the target, compacts and \(P\). They are independent of the window sequence, once \(\ell/E_N\) is sufficiently large. In particular the bounds allow simultaneous tests on polynomially many prescribed cells, propagation times and coupled draws by a union bound.

The measurement in (5) uses **only the complex field on the cell**. For any \(\phi\in C^2_c(\mathbb H)\) supported inside \(D\), (5) implies
\[
 \left|\sum_{a_{AB}(w)=0,\ w\in\mathbb H}\phi(w)
       - L\int\phi(z)[F(B,T,z)-F(A,T,z)]\,dA(z)\right|
 \le C E_N\|\Delta\phi\|_\infty/(2\pi),                                \tag{7}
\]
counting multiplicities. Indeed \(\Delta\log|a|\) counts zeros with weight \(2\pi\). Dividing (6),(7) by \(\ell\) gives cell averages. Taking also \(\ell/L\to0\) gives the local DOS and mean intensity \(4\int\eta f\,dA\) at the center, with additional error \(O(\ell/L)\) for fixed tests. Vague convergence implies convergence in bounded spectral bins compactly inside the half-plane with null-area boundaries, by positive smooth majorants and minorants. No count of all arbitrarily shallow cut-induced zeros is claimed. The result holds almost surely along a prescribed sequence by summability. The sufficient window size in the theorem is not a claim of sharpness.

## 2. The continuum coordinate and global flow

The derivative of (1) is bounded below on \(S\), so \(H_y\) exists and equals \(f_0/h_{0X}\) at the inverse point. It is uniformly bounded and Lipschitz in its argument. In (3) the map of \(h\) on the right is continuous and compact in \(C(S)\). Indeed the logarithmic potential maps a uniformly bounded family of densities on \(S\) to uniformly bounded equicontinuous functions, by truncating the logarithm and bounding its discarded integral uniformly. The image is contained in a fixed ball for fixed \(X,T\). Schauder's theorem gives existence. For two solutions write \(d=h_1-h_2\) and \(F_1-F_2=p d\), with \(p\) a bounded nonnegative secant. Multiplication of \(\eta d+G(pd)=0\) by \(pd\) and integration proves \(pd=0\), hence \(d=0\). The same argument and the Fredholm alternative invert \(I+Kp\), where \(Kp\) here denotes composition with multiplication by \(p\). Continuous differentiability in \(X,T\) follows by the implicit function theorem in \(C(S)\), using the uniform Lipschitz bound on \(H_y\). The derivatives are locally Lipschitz, with bounds uniform on compact parameter sets. Extend \(h\) off \(S\) by (3).

Put \(p(z)=H_y(h-vT,z)\). For \(u(z)=\eta h_X(z)\) we have
\[
 u=\eta-G[(p/\eta)u],\qquad
 (-\Delta+2\pi p/\eta)u=0\quad\text{in }\mathbb H .
\]
The coefficient is zero off \(S\), bounded and nonnegative. On the real line \(u=0\), and \(u/\eta\to1\) at infinity uniformly, since \(G(z,w)\le 2\eta\,\operatorname{Im}w/|z-w|^2\) there. The weak maximum principle on half disks and the interior strong maximum principle (or Harnack inequality for bounded potentials) give \(u>0\) in \(\mathbb H\). Then \(u\le\eta\) by the integral equation. The potential is a weak solution with locally bounded forcing, sufficient for these principles. Consequently
\[
 0<h_X=1-K f\le1,\quad f=p h_X,\quad
 J=-F_T=p(v-h_T),\quad h_T=KJ .
\]
The lower bound on \(h_X\) is uniform on compact probe and parameter sets by continuity. Set \(s=(v-h_T)/h_X\), also giving a trial velocity where \(p=0\). Then \(J=f s\) and (4) follows, with the continuity equation interpreted distributionally. At \(T=0\) uniqueness gives (1). For bounded times \(F\) equals 0 or \(m\) beyond fixed spatial bounds since \(|h-X|\le Km/2\) and the input has compact support. This proves the flow assertions without a contraction or a dilute approximation.

Conversely for any sufficiently smooth compactly supported subcritical solution of (4), integrate the continuity equation from the left. The same identities for \(h_X,h_T\) imply \(h_T+s h_X=v\) and \(F_T+s F_X=0\). Following characteristics gives (3), proving uniqueness in this class.

## 3. Finite identities and the measured field

Write \(Z=\operatorname{diag}(z_j)\), \(V=(v_1,\ldots,v_N)\) from (2), \(k_z(r)=e^{izr}\) on \(0<r<\infty\), and \(\mathcal H=L^2(0,\infty;\mathbb C^2)\). Put
\[
 C_{jk}=\frac{i}{z_k-\bar z_j},\quad
 Q_{jk}=C_{jk}v_j^*v_k,\quad
 D(z)=I-iVQ^{-1}(z-Z^*)^{-1}V^*,\qquad q=2(VQ^{-1}V^*)_{12}.            \tag{8}
\]
An asterisk means adjoint. The Gram matrix \(Q\) of \(v_j k_{z_j}\) is positive definite by independence of the exponentials. Column scalings by nonzero scalars leave \(D,q\) unchanged. The identity \(QZ-Z^*Q=iV^*V\) and the determinant lemma give
\[
 D(z_j)v_j=0,\quad \det D(z)=B(z)=\prod_j\beta_j(z),\qquad
 \beta_j(z)=\frac{z-z_j}{z-\bar z_j}.
\]
Indeed \(Q-i(z-Z^*)^{-1}V^*V=(z-Z^*)^{-1}Q(z-Z)\). Direct multiplication gives
\[
 D(w)^*D(z)=I+i(z-\bar w)V(\bar w-Z)^{-1}Q^{-1}(z-Z^*)^{-1}V^* .
\]
Thus \(D\) is unitary for real arguments, \(D(\bar z)^*=D(z)^{-1}\) as rational functions and \(\|D(z)\|\le1\) for \(z\in\mathbb H\). For the exterior product \(W=\bigwedge_{j=1}^N(v_j k_{z_j})\), the Schur complement with one more vector gives
\[
 \|W\|^2=\det Q,\qquad
 \|D(z)e_a\|=\frac{\|W\wedge(e_a k_z)\|}{\|W\|\,\|k_z\|},\quad a=1,2 .   \tag{9}
\]
Indeed the squared distance from the added vector to the span, divided by its squared norm, is the corresponding diagonal entry of \(D(z)^*D(z)\).

We also use one-step dressing. If \(D_-\) omits label \(j\), then
\[
 D(z)=[I+(\beta_j(z)-1)P_y]D_-(z),\quad
 y=D_-(z_j)v_j,\qquad P_y=yy^*/\|y\|^2.                                  \tag{10}
\]
The right side has the same kernels, determinant, adjoint symmetry and value at infinity. Its quotient on the right by \(D\) has removable poles at the upper zeros by the kernel condition and simplicity. The inverse quotient has the same property, so symmetry removes the lower poles as well. This proves (10) and gives a direct finite synthesis algorithm. Each step adds \(4\eta_j(P_y)_{12}\) to \(q\).

For clarity, these formulas have the following Lax normalization. Let \(\sigma_3=\operatorname{diag}(1,-1)\), \(D=I+D_1/z+O(z^{-2})\), and \(\Psi=D\exp[-i(zx+2z^2t)\sigma_3]\). The logarithmic derivatives \(\Psi_x\Psi^{-1}\), \(\Psi_t\Psi^{-1}\) have no finite poles. At upper zeros the kernel of \(\Psi(z_j)\) is constant in space and time by (2), so the potential simple pole cancels. The symmetry removes the conjugate poles. Expansion at infinity gives
\[
 U=\Psi_x\Psi^{-1}=-iz\sigma_3+R,\quad
 R=i[\sigma_3,D_1]=\begin{pmatrix}0&q\\-\bar q&0\end{pmatrix},
 \qquad \Psi_t\Psi^{-1}=2zU-2D_{1x}.
\]
Here \(-2D_{1x}=i\sigma_3(R_x-R^2)\), by the off-diagonal formula for \(R\) and the diagonal part of \(D_{1x}=R D_1-i[\sigma_3,D_2]\), with \(D_2\) the second coefficient. Substituting in compatibility yields the stated NLS. As \(x\to-\infty,+\infty\), scaling each column to its dominant component gives pure second, respectively first, channel, so \(D\to\operatorname{diag}(1,B),\operatorname{diag}(B,1)\) exponentially (for fixed finite data). This proves the full-line reflectionless and norming claims by taking the appropriate decaying columns. In particular the two targets with the same poles are exactly isospectral at all times.

Scale each \(v_j\) from now on to have second component 1. Then \(Q_x=2V_1^*V_1\), with \(V_1\) the first row. Consequently
\[
 (\log\det Q)_x=2i(D_1)_{11}=\int_{-\infty}^x |q(u,t)|^2\,du ,            \tag{11}
\]
by the derivative identity above and the left limit. In particular the log determinant is convex in space and the total intensity is \(4\sum_j\eta_j\).

For the window the transfer matrix on the cell solves \(U\) with initial identity. Its 11 entry multiplied by \(e^{iz\ell}\) is \(a_{AB}\), by matching to vacuum at both ends. If \(D_A,D_B\) are (8) at the two cuts, it follows exactly that
\[
 a_{AB}=\frac{(D_B)_{11}(D_A)_{22}
         -e^{2iz\ell}(D_B)_{12}(D_A)_{21}}{B(z)}.                        \tag{12}
\]
The apparent singularities are removable by the initial value problem. The field-only definition gives an entire function and
\[
 \log |a_{AB}(z)|\le 2\ell\max(0,-\operatorname{Im} z)                    \tag{13}
\]
because \(R\) is anti-Hermitian. Zeros in the upper half-plane give the decaying-at-both-ends solutions. Formula (12) is used for the proof, independently of how direct scattering is numerically implemented.

## 4. Channel weights, concentration and a random-phase inequality

We detail estimates at one cut \((X,T)\) and a deterministic probe \(z\) in a fixed compact subset of \(\mathbb H\). All high-probability statements below allow failure \(O(N^{-P})\) for any prescribed fixed \(P\), by changing constants, uniformly for parameters in the specified compacts. Write \(r_N=\sqrt N\log N\), \(E_N=r_N\log N\). Define
\[
 d_i=h(X,T,z_i)-Y_i-v(z_i)T,\quad
 S_1=\{i:d_i>0\},\quad S_2=S_1^c,\quad
 a_i=\log |(v_i)_1|=2\eta_i L(X-Y_i-v(z_i)T)-\log|\zeta_i|.
\]
The signs use only the sampled macroscopic data, independent of the annular variables. The spectral law with the first sign has density \(F(X,T,\cdot)/M\), with the second \((m-F)/M\), directly by (3). The unconditional law of \(d_i\) has bounded density, since \(H_y\) is bounded with compact spectral support.

Expand \(W\) by the choice \(I\) of labels going to channel one. The norm of term \(I\), up to \(\prod_i (2\eta_i)^{-1/2}\), is \(w_I\) given by
\[
 \log w_I=\sum_{i\in I} a_i-\sum_{i<j:\ 1_I(i)=1_I(j)}G(z_i,z_j).        \tag{14}
\]
This follows from orthogonality of the two channels and the scalar Cauchy determinant \(\det C_J=\prod_{j\in J}(2\eta_j)^{-1}\prod_{i<j\in J}|\beta_j(z_i)|^2\). The latter also follows from (9) applied successively to a single channel. No orthogonality between different assignments is assumed.

We use these elementary estimates on the macroscopic samples.

* With high probability all mutual distances, and distances to the probe, exceed \(N^{-b}\) for sufficiently large fixed \(b=b(P)\), by bounded areal density and a union bound. Thus the individual Green entries used below are at most \(C\log N\).
* Except for error \(O(r_N)\) the sums of \(G(z,z_i)\) over each \(S_a\) are respectively \(L GF(z)\), \(L G(m-F)(z)\). This also holds simultaneously with probe \(z_i\) and label \(i\) omitted, for all \(i\). Indeed \(G\) has a uniform exponential tail under the sampling law (a large value requires distance \(O(e^{-G})\)). Thus the centered variables have moment generating functions bounded by \(e^{C\theta^2}\) for small \(|\theta|\), by the Taylor remainder with uniform exponential moment. Exponential Markov bounds at \(|\theta|\asymp r_N/N\) give failure \(O(e^{-c\log^2 N})\). For a sample probe condition on that sample first, changing the mean by only \(O(1)\). The corresponding bounded-weight statement holds for sums of \(\eta_i\).
* For all \(s\ge0\), \(\#\{i:|d_i|\le s\}\le C Ns+C r_N\) with high probability. Apply the bounded-variable estimate to the empirical counts on a mesh of size \(1/N\) covering the bounded range and use monotonicity. Hence the sum of \(|d_i|\) over any \(k\) indices is at least \(c k^2/N\) when \(k\ge C' r_N\).
* For \(\delta_i\in\{0,1,-1\}\) supported on \(k\) labels,
\[
 \sum_{i\ne j}\delta_i\delta_j G(z_i,z_j)\ge-C k\log N.
\]
Replace each charge by a circle of radius \(N^{-b}/4\) about the point. Disjointness and the mean value property preserve the cross energies. Each self energy is \(\log(2\eta_i/(N^{-b}/4))\) by the logarithmic circle mean. Apply positivity from §1.

Set \(\delta_i=1_I(i)-1_{S_1}(i)\), \(k=|I\triangle S_1|\). Expanding (14) gives
\[
 \log(w_I/w_{S_1})=
 \sum_i\delta_i\left[a_i-\sum_{j\ne i}(2\,1_{S_1}(j)-1)G(z_i,z_j)\right]
 -\sum_{i\ne j}\delta_i\delta_j G(z_i,z_j).
\]
By (3) the bracket is \(2\eta_i L d_i+O(r_N)\), uniformly in the allowed radii. Consequently
\[
 \log(w_I/w_{S_1})\le-2\eta_{\min} L\sum_{\delta_i\ne0}|d_i|+C r_N k,
 \qquad \log(w_I/w_{S_1})\le-c k^2\quad(k\ge C' r_N).                 \tag{15}
\]
Here \(\eta_{\min}=\min_{S}\eta>0\). All these estimates survive deleting one label, retaining the original scales, signs on the remaining labels, and continuum integrals. The omitted term costs at most \(C\log N\). In particular for \(w_*=\max_I w_I\) and any fixed \(c_1\ge0\),
\[
 0\le\log(w_*/w_{S_1})\le C r_N^2,\qquad
 \sum_I w_I\exp(c_1 k\log N)\le w_*\exp(C E_N).                        \tag{16}
\]
For the second estimate count at most \(N^k\) terms with a given \(k\). Below the cutoff use \(w_*\), above it the Gaussian tail in (15).

**Phase bound.** Conditional on the positions, spectra and radii, with high probability
\[
 \log\|W\|\ge \log\bigg(w_*\prod_i(2\eta_i)^{-1/2}\bigg)-C r_N .         \tag{17}
\]
To see this, factor out a unimodular monomial so that the maximizing term is the constant coefficient. Invert circle variables where appropriate. The remaining vector polynomial is multiaffine with independent uniform circle arguments, since (2) has one angular factor per first component. Set the variables initially to zero, then restore them one by one. At a step from \(a\ne0\) to \(a+e^{i\theta}b\), projection on \(a\) bounds the log norm increment below by \(\log|1+u e^{i\theta}|\), with \(u=\langle a,b\rangle/\|a\|^2\). Subtract \(\log^+|u|\) from this lower bound. The result has conditional mean zero by the circle mean formula, is bounded above by \(\log 2\), and has uniform negative tail \(\Pr(<-s)\le C e^{-s}\) by arc length (divide by \(|u|\) if it exceeds 1). Vanishing intermediate vectors have probability zero. The conditional exponential moment of its negative is bounded by \(e^{C\theta'^2}\) for sufficiently small \(\theta'>0\). Iteration and exponential Markov give (17), with failure \(O(e^{-c\log^2 N})\). This argument holds for the full wedge and all one-label deletions by a union bound.

## 5. From a column norm to a scalar transmission amplitude

Put \(g_a(z)=\sum_{i\in S_a}G(z,z_i)\). We first have
\[
 \log\|D(z)e_a\|=-g_a(z)+O(E_N).                                         \tag{18}
\]
Indeed for each term of the numerator in (9), adding the probe multiplies its norm by \(\|k_z\|\) times the product of \(|\beta_i(z)|\) over labels assigned to channel \(a\) in that term. This product is at most \(\exp[-g_a(z)+C k\log N]\). Apply the triangle inequality, (16) and (17). The reverse bound follows because the product of both norms is at least \(|\det D|=\exp(-g_1-g_2)\). The same proof applies to the matrices with label \(j\) deleted, also at the probe \(z_j\) with that label omitted from the sums.

**Scalar claim.** For both channels,
\[
 \log|D_{aa}(z)|=-g_a(z)+O(E_N) .                                        \tag{19}
\]
The upper bound follows from (18). A column could, in principle, point away from the measured component. The following argument rules out exponential suppression at the required scale.

First suppose there is some \(j\) with \(|d_j|\le C_0 r_N/L\), for a large fixed \(C_0\) chosen below. Select the first such index using only the macroscopic samples. Condition on all variables except \(\zeta_j\). On the high-probability event for the deleted data, set
\[
 p=D_-(z)e_a,\qquad A=D_-(z_j)
 \operatorname{diag}\left(e^{-iz_j x-2iz_j^2t},
 e^{2\eta_j L Y_j+iz_j x+2iz_j^2t}\right).
\]
Then \(y=A(1,\zeta_j)^t\) in (10). The log ratio of the two column norms of \(A\) equals
\[
 2\eta_j L(X-Y_j-v(z_j)T)
 -\sum_{i\ne j}(2\,1_{S_1}(i)-1)G(z_j,z_i)+O(E_N)
 =2\eta_j Ld_j+O(E_N).
\]
Their determinant in modulus divided by their norm product is at least \(\exp(-C E_N)\) by (18) and the known determinant. Hence the condition number of \(A\) is at most \(\exp(C E_N)\), using the product of its two singular values. This is why one chooses a label at the interface in the channel assignment.

Multiply \(D_{aa}\) in (10) by \(\|y\|^2\). The result is
\[
 (1,\zeta_j)^* A^* T_a A(1,\zeta_j)^t,\qquad
 T_a=p_a I+(\beta_j(z)-1)p e_a^*,                                        \tag{20}
\]
where the expression means the quadratic form evaluated on the column \((1,\zeta_j)^t\). Its matrix satisfies
\[
 \|T_a\|\ge c\|p\|,\qquad
 \|A^* T_a A\|\ge s_{\min}(A)^2\|T_a\| .
\]
Indeed the other diagonal entry is \(p_a\), and the off-diagonal entry in column \(a\) is \((\beta_j-1)p_{3-a}\), with \(|\beta_j-1|\) bounded below on the compacts. The four functions \(1,\zeta,\bar\zeta,|\zeta|^2\) are linearly independent on the annulus. Therefore at least one real or imaginary polynomial coefficient in the two real coordinates has modulus at least a constant times \(\|A^* T_a A\|\).

For completeness, a real polynomial of degree at most two in each coordinate with a coefficient of modulus at least 1 has area \(O(\epsilon^{1/4})\) where its modulus is below \(\epsilon\) in \([-2,2]^2\). In one variable, three points in a set of length \(s>0\) can be chosen with successive gaps at least \(s/4\). Quadratic interpolation bounds all coefficients by \(C\epsilon/s^2\). In two variables apply this first to the coefficient polynomial in one coordinate with threshold \(\sqrt\epsilon\), then in the other coordinate on each remaining slice with relative threshold \(\sqrt\epsilon\). This proves the area estimate. The annular law has bounded density. With \(\epsilon=e^{-E_N}\), and \(\|y\|^2\le5\|A\|^2\), (20) thus gives \(|D_{aa}|\ge\|p\| e^{-C E_N}\) with high probability. Use (18) for \(p\), noting that one omitted probe term is \(O(\log N)\). Conditioning here only uses good events for data independent of \(\zeta_j\), then the full-data good events can be intersected by a union bound.

If no such \(j\) exists, (15) with \(C_0\) sufficiently large gives \(w_I/w_{S_1}\le\exp(-c r_N k)\) for every change. We give the scalar detail since the absolute error from simply approximating \(D\) by a diagonal matrix could exceed the signal. By the determinant lemma the numerator of \(D_{aa}\), with denominator \(\det Q\), is
\[
 \det\big[Q-i(z-Z^*)^{-1}V_a^*V_a\big].
\]
This multiplies the \(jk\) entry of the channel-\(a\) Gram summand by \((z-z_k)/(z-\bar z_j)\) and leaves the other summand unchanged. Expand with channel-one column set \(I\) and row set \(J\), \(|I|=|J|\), by complementary minors. Before multiplication the summand is the inner product of the corresponding two wedge terms, bounded by \(w_I w_J\prod_i(2\eta_i)^{-1}\). After multiplication the factor is the product of \(z-z_k\) over channel-\(a\) columns divided by the product of \(z-\bar z_j\) over channel-\(a\) rows. For \(I=J=S_1\) this is \(\prod_{i\in S_a}\beta_i(z)\). Relative to this term the other factors cost at most \(\exp[C\log N(|I\triangle S_1|+|J\triangle S_1|)]\), by separation. Summing as in (16), the total relative error tends to zero, both here and in the unmodified determinant. This proves (19) also in a gap.

## 6. The measured spectrum

Write \(F_B-F_A=\delta F\). For fixed probe \(z\), (19) and the concentration bounds give the first term in (12), including the denominator, log modulus
\[
 -L G\delta F(z)+O(E_N).
\]
For the second term (18) bounds the log modulus above by
\[
 -2\eta\ell+L G\delta F(z)+O(E_N).
\]
The difference of the leading exponents, in favor of the first, is
\[
 2\eta L[h(B,T,z)-h(A,T,z)]\ge c_D \ell .                               \tag{21}
\]
This is the *propagation* role of subcriticality. The second term is exponentially smaller. We get the claimed pointwise log estimate with arbitrarily high polynomial probability, uniformly in the choice of a fixed probe on the compact. It is important that this is not a uniform-in-probe lower bound. The measured coefficient has zeros.

Here is a detailed passage to (5). Enlarge \(D\) by a fixed disk inside the upper half-plane if necessary. By Fubini and Markov the area in the enlarged compact where the pointwise estimate fails is at most \(N^{-6}\) with failure probability \(O(N^{-P})\), by starting with \(P+7\). Thus there is a good point \(z_0\) in the disk with \(\log|a_{AB}(z_0)|\ge-C\ell\) (use \(G\delta F\le\eta(B-A)\)). On a fixed disk of radius \(4R\) about this point (13) bounds the log above by \(C_R\ell\). Choose \(R\) so the disk of radius \(R\) contains \(D\), for every possible center. Jensen's formula gives \(O(\ell)\) zeros in radius \(3R\). Take a circle of radius \(r\in(2R,3R)\) free of zeros and remove the zeros inside it by disk Blaschke factors. The remaining log modulus is harmonic, bounded above by \(C_R\ell\), and at the center is at least \(-C\ell\). Harnack applied to its difference from the upper bound gives an absolute \(O(\ell)\) bound in radius \(R\). Each removed log factor has uniformly bounded \(L^2\) norm there, since after shifting the center its only possible singularity is \(\log|z-w|\) and its nonsingular denominator \(|r^2-\bar w z|\) is bounded away from zero. Thus the original log has \(L^2(D)\) norm \(O(\ell)\). The exceptional set contributes \(O(\ell N^{-3})\) to the \(L^1\) error by Cauchy–Schwarz, proving (5). This deals with cut-induced radiation and spurious zeros at the level of the stated tests without assuming either vanishes identically.

## 7. Intensity

At the cut, (16),(17) and the triangle inequality give
\[
 \log\det Q=2\log w_{S_1}-\sum_i\log(2\eta_i)+O(r_N^2).                \tag{22}
\]
Keep this *same assignment* in the affine expression on the right as \(x\) changes to \(x\pm r_N\) at fixed time. It remains accurate to \(O(r_N^2)\) at the two new points. Indeed (15) for any competing term changes by at most \(2\eta_{\max} r_N k\), as follows directly from (14). Enlarge the cutoff constant and repeat (16),(17) at those two points. The affine slope in (22) is \(4\sum_{i\in S_1}\eta_i\). By convexity (11) traps the cumulative intensity between the two secant slopes, so
\[
 \int_{-\infty}^{LX}|q_N(x,LT)|^2dx
 =4\sum_{i\in S_1}\eta_i+O(r_N)
 =4 L\int\eta F(X,T,z)\,dA(z)+O(r_N).
\]
Subtracting proves (6), even with \(r_N\) in place of \(E_N\). This completes the proof.

### What the randomization does

The macroscopic coordinate (1) is suggested by the usual free-coordinate form of kinetic theory. The proof does not assume this form describes an NLS field. Its signed shift appears in the linear cost of changing a channel in (14). Green positivity prevents large rearrangements from defeating that cost. Random phases control the smallness of the resulting wedge, and bounded radial randomness together with phase makes one last Darboux step a two-real-variable polynomial test. Without the last step, column norms alone would describe a different observable. Equations (12),(19),(21) are what allow *ordinary windowed scattering* in a gas with a two-dimensional spectrum.
