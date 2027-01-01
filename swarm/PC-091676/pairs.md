# A phase-controlled exception for nearly coincident poles

**Status. Proof, including an exact counterexample.** A phase change tending to zero exponentially fast can move a macroscopic population between regions of the train. This happens for exponentially close pairs of poles, outside the logarithmic hypothesis of [inverse.md](inverse.md) and the random sampling hypothesis of [phases.md](phases.md). The example uses exact reflectionless fields. It is a conditioning warning. It would demand exponential precision as a transmitter design.

[Koch and Tataru, §9](https://arxiv.org/pdf/2008.13352#page=66) already derive the logarithmic sensitivity for the positions of peaks of an isolated two-soliton. Here the number of nearly coincident pairs grows proportionally to the length. We compute their collective effect on local scattering spectra and on transport.

## 1. Statement and an explicit contrast

Take a bounded density \(p(Y,z)\) of compact support in \(\mathbb R\times D,\ D\Subset\mathbb H\), nonnegative with positive integral \(M\), \(C^1\) with bounded derivative in \(Y\). Put \(m=\int p\,dY\). For \(N=2n,\ L=N/M\), sample \(n\) independent centers \((Y,z)\) with density \(p/M\). From each center use two simple poles and the two normings
\[
 \begin{split}
  z_1&=z,\quad z_2=z+\alpha,\qquad \alpha=e^{-2\eta L d},\quad d>0,\\
  b_1&=e^{2\eta L Y},\qquad b_2=b_1 e^{i\theta},\qquad
            \theta=e^{-2\eta L k},\quad k\ge0 .                        \tag{P1}
 \end{split}
\]
We allow \(\theta=0\) as \(k=\infty\). The spectral displacements are **real**. The normings are the ratios in the paper. Generate one \(N\)-soliton. Optional common factors of unit modulus within each pair may be chosen arbitrarily.

**Theorem.** Almost surely, the effective law for the macroscopic spectral counts and intensities of the cut field is the one with
\[
      s=(d-k)_+,\qquad
      p_s(y,z)=\tfrac12[p(y+s,z)+p(y-s,z)] .                            \tag{P2}
\]
Precisely put \(H_s(y,z)=\int_{-\infty}^y p_s(v,z)\,dv\), and solve
\[
       h=X-K(F-m/2),\qquad F=H_s(h-v(z)T,z),\qquad v(z)=-4\Re z .       \tag{P3}
\]
For macroscopic windows and bounded slow times the conclusions (R3)–(R4) of [transfer.md](transfer.md) hold for this \(F\), including the scalar scattering zeros. Thus the effective log coordinates are \(Y-s,Y+s\) even though the actual two coordinates are **both \(Y\)**. A finite number of choices of \(k\) may use the very same sample.

**Example.** Take \(D=\{|z-i|\le1/4\}\), \(m=16\,1_D/\pi\), \(p=m(15/16)(1-Y^2)_+^2\), \(M=1\), \(d=20\). Compare \(\theta=0\) and \(k=2\). Every eigenvalue and norming magnitude agrees, and the largest relative change of a complex norming is at most \(e^{-3L}\). All the leading energy is measured in \([-8L,8L]\) in the first case, and none in that interval in the second, for **every \(|T|\le1\)**. The two limiting mean intensities there are \(1/4\) and zero.

Indeed \(0\le K m\le(16/3)(\log5+1/2)<12\) on \(D\), by integrating \(\log((5/2)/|u|)\) over \(|u|\le1/2\) with density \(16/\pi\) and dividing by at least \(3/4\). Hence \(|X-h|<6\) and \(|v|\le1\). Points contributing to \(F_X\) in the unsplit case satisfy \(|X|<8\). In the split case \(s=18\), so \(|X|>10\). Integrate \(4\eta m\) and divide by 16. In particular (I2) of [inverse.md](inverse.md) for the unsplit target also holds for the second sequence, although its spectrum and transport correspond to a different target. Conversely the second sequence prepares the split target without satisfying (I2) for it. Thus dropping the clustering condition without a replacement loses both directions of that theorem.

## 2. Reduction to two columns at launch

The solution of (P3) exists and is unique by exactly the argument of §2 of the [paper](paper/main.tex). That argument only uses a bounded, nonnegative, spatially Lipschitz \(H_y\) on a fixed compact spectrum and the stated total mass. In detail, the map for \(h\) is compact by truncation of the Green logarithm and takes a ball to itself. The difference equation \(\eta u+G(a u)=0\) for a bounded nonnegative secant slope \(a\) gives \(u=0\) by Green energy. The same calculation gives invertibility of the linearization by Fredholm. Differentiating gives \(h_X=1-K(p_s(h-vT)h_X)>0\) by the maximum principle for \(\eta h_X\) as in the paper, with \(h_X\le1\). Differentiation once more in \(X\) gives a bounded continuous spatial derivative of the density at each \(z\), uniformly bounded by the equation, compactness of the relevant \(X\) range and the stated bounds on \(p\). The spatial derivative of \(p\) need only be continuous in \(Y\) for each \(z\), since dominated convergence suffices after applying \(K\). At launch the resulting target \(F_X(X,0,z)\) has compact spatial support because \(h-X\) is bounded on \(D\). Its gap \(h_X\) is bounded below on that support by compactness and continuity. At zero time changing coordinates by \(h\) pushes this target to \(p_s\), so (P3) indeed gives its evolution in [transfer.md](transfer.md).

Fix a rational launch cut \(x=LU\), writing \(h=h(U,0,z),\ F=F(U,0,\cdot)\). Assign sign \(+\) to pole 1 if \(h>Y-s\), and to pole 2 if \(h>Y+s\), using the **center** \(z\) in both tests. Other signs are \(-\). Thus the two signs can be equal, or \(+,-\) in that order. Their positive empirical measure divided by \(L\) converges to \(F\,dA\) and the negative one to \((m-F)\,dA\). The full-line energy and full determinant log already have the required limits by reflectionlessness, weak convergence on a compact and local integrability of the Green kernel.

Here are the other almost sure estimates needed at this cut. Different centers are separated by at least \(L^{-4}\) eventually. Uniformly at the centers, with the **whole pair** of that center omitted, the signed potential of the other poles satisfies
\[
        \sum_{\rm other\ pairs}\sum_{j=1}^2 s_j G(z,z_j)
                      = L G(2F-m)(z)+o(L),\qquad s_j\in\{1,-1\}.       \tag{P4}
\]
Indeed the separation failure costs \(O(L^2L^{-8})\) by bounded planar density. For the signed sum with unshifted center locations, condition on the omitted center. Contributions of the other centers are independent with uniformly bounded exponential moment at a small positive argument in absolute value, since each costs at most \(2G\). Exponential Markov applied to centered sums gives exponentially small failure for each fixed positive tolerance in the normalized sum, allowing a union bound. The expectation has the stated normalization since \(n=LM/2\). The displacements of all second poles change this sum by \(o(1)\) by separation and exponential smallness. Borel–Cantelli and a countable choice of tolerances, test functions and cuts give the assertions, using bounded summands for weak convergence. The estimate extends to each disk \(|w-z|\le 2\rho,\ \rho=L^{-8}\), with the same right side. In fact the log derivatives of the products over other pairs are \(O(L^5)\) there by separation.

Let \(J\) include both poles of every pair with \(\min(|h-Y+s|,|h-Y-s|)\le\delta\), for a fixed positive rational \(\delta\). By the bounded density and concentration \(\limsup |J|/L\le C\delta\). For the normalized Jost columns \(l,r\) at the cut, write
\[
        W=B_J(l/B_+,r/B_-),\quad B_\pm=\prod_{j:\pm}\beta_j,\quad
        \beta_j(w)=\frac{w-z_j}{w-\bar z_j},\quad B_J=\prod_{j\in J}\beta_j .
\]
It suffices to bound both columns of \(W\) by two outside the disks of radius \(2\rho\) about the remaining centers for all large \(L\). For then the negative log of each original column norm divided by \(L\) is bounded below there by its assigned potential divided by \(L\), minus the similarly scaled potential of \(J\) and \(L^{-1}\log 2\). On the union of disks the negative logs are nonnegative, and the desired limiting potentials bounded. The disk area goes to zero. The assigned potentials after scaling converge in local \(L^1\) by weak convergence, and the exceptional potential costs \(O(\delta)\) in this norm. Send \(\delta\) to zero. The determinant then forces (R2) as in [inverse.md §3](inverse.md), finishing the proof by transfer.



## 3. The local pair calculation

Split off the two factors of the current pair from \(B_\pm\), calling the remaining products \(A_\pm\), and put
\[
      T(w)=-b_1 e^{2iwLU}\frac{A_-(w)}{A_+(w)},\qquad D_0=h-Y .
\]
Here \(T(w)\) is a local coefficient, distinct from slow time. Uniformly on \(|w-z|\le2\rho\)
\[
       \log |T(w)|=-2\eta L D_0+o(L),\qquad
       |T'(w)/T(w)|=O(L^5).
\]
The sign in the first formula follows from (P4), since the log of the exterior product ratio has leading term \(L G(2F-m)\). In particular \(T(z_1)/T(z_2)=1+O(L^5\alpha)\).

For each nonexceptional pair let \(P_*(w)\) be the two-column sum of its upper-half-plane principal parts in \(W\) and put \(H_*=W-P_*\), analytic in that pair's disk. Norms in the rest of the proof are the maximum of the two column norms. We show, uniformly over such pairs,
\[
 \sup_{|w-z|\ge2\rho,\ \Im w>0}\|P_*(w)\|
    \ \le\ e^{-c_\delta L}\sup_{|w-z|\le 2\rho}\|H_*(w)\| .            \tag{P5}
\]
All \(o(L)\) terms below are uniform as in (P4), and the heights lie in a fixed compact subset of \((0,\infty)\).

**Case \(+,+\).** Then \(D_0>s+\delta\). The second column is regular. The residue in column one at \(z_j\) is the residue there of
\[
       \frac{T(w)\,[1+(e^{i\theta}-1)(w-z_1)/\alpha]}
                   {\beta_1(w)\beta_2(w)}\,H_{*,2}(w).
\]
Indeed the linear factor equals \(b_j/b_1\) at the two poles and the proportionality relation for \(l,r\) gives the identity. On \(|w-z|=\rho\), the reciprocal Blaschke product costs \(O(\rho^{-2})\), and the linear factor costs at most \(1+\rho e^{2\eta L(d-k)}\le 2e^{2\eta Ls}\), also valid at zero phase. Thus this vector has norm at most \(e^{-2\eta L\delta+o(L)}\sup\|H_*\|\) on that circle. To recover the exterior principal parts at \(w\), integrate the vector at \(u\) times \(du/[2\pi i(w-u)]\) around the circle. This proves (P5). The case \(-,-\) has \(D_0<-s-\delta\). Exchange columns and use \(1/T(w)\) and \(e^{-i\theta}\) in the same formula. In particular the cancellation between close poles in this case is accounted for before taking absolute values.

**Case \(+,-\).** This requires \(|D_0|<s-\delta\), so \(s=d-k>\delta\). Column one has principal part \(R_1/(w-z_1)\), column two \(R_2/(w-z_2)\). Set \(\Delta=z_1-z_2=-\alpha\). Direct evaluation gives
\[
 \begin{split}
 R_1&=c_1\{H_{*,2}(z_1)+R_2/\Delta\},&
 c_1&=2i\eta\, T(z_1)\beta_2(z_1),\\
 R_2&=c_2\{H_{*,1}(z_2)-R_1/\Delta\},&
 c_2&=2i\eta\, e^{-i\theta}\beta_1(z_2)/T(z_2).
 \end{split}                                                          \tag{P6}
\]
Here \(i\) in \(2i\eta\) is the imaginary unit. The common denominator of the solved system is
\[
  1+c_1c_2/\Delta^2
    =1-e^{-i\theta}\frac{T(z_1)}{T(z_2)}
                         \frac{4\eta^2}{4\eta^2+\alpha^2}.
\]
Its modulus is bounded below by \(c e^{-2\eta L k}\), since \(|1-e^{-i\theta}|\ge c'\theta\) on \([0,1]\) and \(L^5\alpha=o(e^{-2\eta L k})\) uniformly in this case. The solved numerators are bounded by \(\sup\|H_*\|\) times
\[
  |c_1|+|c_2|+|c_1c_2|/\alpha
        \le \exp[-2\eta L(d-|D_0|)+o(L)] .
\]
After division this costs at most \(\exp[-2\eta L\delta+o(L)]\), and the exterior denominators cost \(O(1/\rho)\). This proves (P5). In particular treating each pole separately by its absolute residue omits the denominator carrying the phase dependence.

**Putting the pairs together.** Let \(B\) be the maximum of the left sides in (P5), zero for an empty list. The matrix \(H=W-\sum P_*\) is analytic upstairs, and each column has norm at most \(1+nB\) there by the maximum principle. Indeed \(W\) is rational and bounded by one in column norms on the real line and at infinity, by unitarity. On any one disk the other pairs' principal parts are bounded by \(B\) each, so \(\|H_*\|\le 1+2n B\) there. Then \(B\le e^{-c_\delta L}(1+2nB)\). Thus \(W\) has column norms at most two outside the disks for large \(L\), as required. This finishes the proof.

## 4. The precision issue

For each member of a pair the other contributes \(2\eta Ld+O(1)\) to its Green row. Condition (I1) fails even though the unmarked spectrum has a smooth weak limit in the interior of the example disk. For fixed \(d\), the threshold in (P2) is the exponential scale of the pole splitting itself. The formula also allows \(k=0\), a finite phase difference. The sensitivity is to the **scattering data**. There is no assertion that the two physical inputs differ by an exponentially small field perturbation. In the example their limiting spatial intensity distributions are different already at launch.


## 5. Finite verification at 32 and 128 poles

**Computer-assisted proof.** A nonrandom pair illustrates this mechanism without taking any limit. In (P1) set \(N=L=2g^2\), \(g=4,8\). With \(j=0,\ldots,g^2-1\), the centers and log positions are
\[
 z=i+\frac{2(j\bmod g)-g+1+i(2\lfloor j/g\rfloor-g+1)}{6g},\quad
 Y=\frac{2((13j+5)\bmod g^2)-g^2+1}{g^2}.
\]
Use \(d=20\), compare \(\theta=0\) and \(k=2\) as above. For a central cut \([-8L,8L]\) at **each** of \(T=0,1\), the following bounds and counts hold. Count zeros of the ordinary cut transmission in \(|w-i|<1/2\).

| Poles | Upper bound on maximum relative change of normings | Energy, equal phases | Energy, changed phases | Band counts |
|---:|---:|---:|---:|---:|
|32|\(e^{-96}\)|\(128\pm 2^{-320}\)|\([0,2^{-320}]\)|32, 0|
|128|\(e^{-384}\)|\(512\pm 2^{-1280}\)|\([0,2^{-1280}]\)|128, 0|

Here the errors are deterministic bounds. The full-line energies equal \(4N\) exactly by the symmetric height grid. The verifier is [doublets.py](code/doublets.py), with outputs for [32](results/doublets_32.json) and [128](results/doublets_128.json). Run

~~~sh
python3 submission/code/doublets.py
python3 submission/code/doublets.py --g 8
~~~

It only requires python-flint and the standard library. All tests are strict comparisons of balls with the declared thresholds. The centers, phases and separations are specified by the formulas, including the dependence \(w=z+\alpha\). When intervals for \(z,w\) overlap, \(\alpha>0\) proves distinctness within the pair. The other pairs are checked separately. The two heights within each pair are identical, and symmetry of the grid gives mean height one.

**Verification of energy.** At each of the two spatial endpoints perform successive rank-one Darboux insertions, in grid order with paired poles adjacent. The left energy is \(\sum_j4\eta_j(P_j)_{11}\), where \(P_j\) are the successive projectors, by the first Laurent coefficient of the dressing product in the paper. The difference of endpoint values gives the enclosed energy.

To avoid loss of precision at a close pair \(z,w=z+\alpha\), start with the first kernel column \(u=(1,f)^{\mathsf t}\), \(f=\exp(2\eta LY+2i(zx+2z^2t))\). Represent the second one by \(u+\alpha D\), initializing
\[
 D=(0,\ f\,\operatorname{expm1}(i[\theta+2\alpha(x+2(z+w)t)])/\alpha)^{\mathsf t}.
\]
Keep also \(r=\det(u,D)\). For every already inserted pole \(v\), denote its projector by \(P\) and write
\[
 b=-2i\Im v,\quad z_0=z-\bar v,\quad w_0=w-\bar v,\quad
 B(q)=I+\frac{bP}{q-\bar v},\quad \gamma=-b/(z_0w_0).
\]
The new variables are
\[
 u'=B(z)u,\qquad D'=B(w)D+\gamma Pu,\qquad
 r'=(1+b/z_0)r+\gamma\det(u,P(u+\alpha D)).
\]
The last formula follows by writing \(D'=B(z)D+\gamma P(u+\alpha D)\) and using the rank-one image of \(P\). Now insert \(z\) with projector onto \(u\) after all these updates. For the second insertion use the vector
\[
     \frac{r}{\|u\|^2}(-\bar u_2,\bar u_1)^{\mathsf t}
                +\frac{u+\alpha P_z D}{w-\bar z}.
\]
Indeed this is \(B_z(w)(u+\alpha D)/\alpha\), since the perpendicular projection of \(D\) is the first summand. A direct subtraction of nearly parallel vectors gave inconclusive enclosures at 128 poles even on raising the precision. Carrying the determinant separately permits both proofs at 4,096 bits.

**From energy to the count.** In the changed case any zero inside the indicated disk would cost more than 2 units of energy, by the log budget (R5)–(R6) for even a single Blaschke factor. In the equal-phase case each outer tail has energy at most \(\epsilon=2^{-10N}\). On the spectral boundary \(\eta\ge1/2\), a left normalized column at the start differs from \(e_1\) in norm by at most \(\epsilon/(2\eta)+\sqrt{\epsilon/(4\eta)}\). For its second component integrate the decaying kernel against \(\bar q l_1\) and use Cauchy–Schwarz. For the first component integrate \(q l_2\), bounding the \(L^2\) norm of \(l_2\) by \(\|q\|_2/(2\eta)\) by convolution. The same holds for the right column and \(e_2\). Propagate the left column through the cut by the contractive normalized transfer. Its determinant with the right column is the full transmission, while the determinant with both tail inputs replaced by \(e_1,e_2\) is the ordinary cut transmission. Hence the modulus of their difference is at most \(2(\epsilon+\sqrt\epsilon)\). The full Blaschke product on that boundary has modulus at least \(11^{-N}\), since every pole is within \(1/4\) of \(i\). The code verifies the strict inequality needed for Rouché's theorem. This certifies the count for the true cut field.

