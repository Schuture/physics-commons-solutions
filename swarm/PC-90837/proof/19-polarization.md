# XIX. A strict twist sign at every spin

**Proved.** This result uses the bilinear Hamiltonian and holds down to spin \(1/2\), independently of the large-spin analysis. It needs only the elementary strand stability argument of XIII.1 and ground-state facts of XII.2. It concerns the twist of [NT, (2)–(5)], including the finite-size sign for the actual Heisenberg ground state. The related valence-bond calculation is [NT, (7)–(10), (15)]. The polynomial method is related to the Lee–Yang contraction principle in [BG, §2, Definition 2 and Facts 1–3]. We give a direct proof. In particular we do not use a gap assumption, even to select the sign.

Let \(\Omega\) be the unit ground vector on an even ring of \(n\ge4\) sites numbered from 0, and set \(s_x=(-1)^x\). For \(k\in\mathbb Z\), \(q=2\pi k/n\), define
\[
   Z_k(u)=\left\langle\Omega,\exp\left(-i\sum_{x=0}^{n-1}
                          (q x+s_x u)S_x^z\right)\Omega\right\rangle .
\]
Then
\[
 \boxed{\begin{array}{ll}
 (-1)^{kS} Z_k(0)>0, & kS\in\mathbb Z,\\
 Z_k(0)=0,\quad Z'_k(0)\ne0,& kS\in\tfrac12+\mathbb Z .
 \end{array}}                                                \tag{XIX.1}
\]
The nonvanishing in the first case is strict at **each** finite size. The zero in the second case follows already from translation. We include the multiplicity assertion since the same argument proves both.

## XIX.1 Angular stability

Work on the \(2S\) strands per site and use the signed basis of XII.2 on them, multiplying by \(-1\) for each down strand at an even site. Associate to a strand vector \(f\) its polynomial
\[
                       f(z)=\sum_A f_A z^A
\]
indexed now by the set \(A\) of **down** strands. The signed ground vector is real stable. Indeed XIII.1 applies also with up and down interchanged. Extract a column of the signed heat symbol at a zero-magnetization input, divide by the top eigenvalue of the heat matrix, and take the large-time limit. The column limit is a nonzero multiple of the embedded ground state by simplicity and strict positivity on the middle slice. All finite columns used in this argument are stable by coefficient extraction as proved in XIII.1.

Call a real strand vector admissible here if it has a nonzero stable polynomial in this basis. For an adjacent pair \(i,j\) of strands (at neighboring sites) put, in physical notation,
\[
 B_{ij}=2\Pi_{{\rm singlet},ij}
             =\tfrac12(1-\boldsymbol\sigma_i\cdot\boldsymbol\sigma_j).
\]
The operator \(1+\epsilon B_{ij}\) preserves admissibility for \(\epsilon\ge0\) by the pair symbol in XIII.1 and contraction via the intermediate variables. In fact its pair symbol has \(c=\epsilon\) there. It is invertible. We can work on unsymmetrized strands for this operation. Any single-strand real rotation about \(y\) also preserves admissibility. Its signed matrix is a planar rotation or its inverse, and the action on the polynomial is a real fractional-linear change of the corresponding variable preserving the upper half-plane, multiplied by its denominator.

For admissible \(f,g\) and real site angles \(\theta_x\) consider
\[
 {\cal F}(v)=\langle f,\mathcal R(v)g\rangle,\qquad
 \mathcal R(v)=\bigotimes_i
 e^{-i(\theta_{x(i)}+s_{x(i)} v_i)\sigma_i^y/2}              \tag{XIX.2}
\]
in physical notation. The function is nonzero when every \(v_i\) has positive imaginary part. To see this, in the signed basis the rotation at \(i\) has matrix
\(\left(\begin{smallmatrix}c&-s\\s&c\end{smallmatrix}\right)\)
with \(c=\cos a,\ s=\sin a,\ a=(-s_{x(i)}\theta_{x(i)}-v_i)/2\).
It replaces \(z\) by \((zc-s)/(c+zs)\), multiplying by \(c+zs\). For \(\operatorname{Im}a<0\) this transformation maps the closed upper half-plane, including infinity, strictly into the upper half-plane. For example \((1+iz)/(1-iz)\) maps it to the closed disk and the rotation acts there by multiplication by \(e^{-2ia}\). The denominator does not vanish there, with its homogeneous interpretation at infinity. Thus the transformed polynomial \(h=\mathcal R(v)g\) has no zeros on that product of closed half-planes including infinity. In particular its top monomial coefficient is nonzero. By compactness the assertion persists if the boundary lines are moved down by some common \(\delta>0\).

Write \(f^\vee(x)=\sum_A f_A x^{A^c}\). It is stable since inversion sends all upper arguments to lower arguments and \(f\) is real. The coefficient of \(\prod_i x_i\) in \(h(x+y) f^\vee(x)\) is a stable polynomial of \(y\) on \(\operatorname{Im} y_i>-\delta\), by coefficient extraction in the \(x\)'s (or zero identically). It cannot vanish identically. In the formula \(\sum_A f_A \partial_A h(y)\), choose any nonzero \(f_A\) of smallest degree. The coefficient of \(y^{A^c}\) at that maximal output degree is \(f_A\) times the top coefficient of \(h\). Evaluation at \(y=0\) proves the assertion for (XIX.2). In particular its restriction to \(v_i=u\) has only real zeros as a function of \(u\), by reality on the real axis.

## XIX.2 Leading form at a real zero

Suppose \({\cal F}(0)=0\) and let \(P\) be the first nonzero homogeneous Taylor term of degree \(r\). It is real stable, by taking the limit of \(\lambda^{-r}{\cal F}(\lambda v)\) as \(\lambda\downarrow0\) (the line argument of XIII.1 applies to uniform convergence on small circles). It is multiaffine, because \(\partial_i^2 {\cal F}=-{\cal F}/4\). Indeed a lowest term with two powers at one site would require a nonzero term two degrees lower. All nonzero coefficients of \(P\) have the same sign. On the strictly positive real orthant \(P\) has constant strict sign since \(P(ix)=i^rP(x)\ne0\). Isolate an individual monomial by setting the other variables to zero by a limit. Hence \(P({\bf1})\ne0\), and the order on the uniform line is exactly \(r\).

Take \(f=g=\Omega,\ \theta_x=qx\). This rotation axis is equivalent to the one in (XIX.1) by the singlet property. The nonzero support of \(P\) uses **every strand**. Permutations at one site and simultaneous cyclic translation of the sites are transitive on the strands. The former leave \({\cal F}\) invariant. The latter act, up to a sign, by also negating all \(v_i\), since the added uniform rotation is trivial on a singlet and the single wrap introduces only a scalar sign. The phases from translating the ground vectors cancel by simplicity. Consequently the leading monomials have a transitive union of supports.

Here is a fact used below. In such a \(P\) of degree \(r\ge2\), if no monomial contains both \(i,j\), and none contains both \(j,k'\), then no monomial contains both \(i,k'\) for distinct indices. Choose the overall sign positive. Stability implies \((\partial_iP)(\partial_{k'}P)\ge P\partial_i\partial_{k'}P\) at real arguments, by specializing to two variables. For \(a+bx+cy+dxy\) the necessary inequality \(bc-ad\ge0\) follows by solving for \(y\) with \(x\) upper. Now put all arguments other than \(j\) equal to one and let that argument grow to \(+\infty\). The two left derivatives and the mixed derivative are constant in it, while \(P\) grows linearly. This proves the fact. In particular the forbidden pairs cannot include all the edges of a connected graph, since \(P\) has a nonzero monomial of degree at least two.

## XIX.3 How the Hamiltonian excludes multiplicity

Suppose \(r\ge2\). For a neighboring pair \(i,j\), let \(B_{ij}(\phi)\) be \(B_{ij}\) conjugated by a rotation of strand \(i\) through \(\phi\) about \(y\). Put \(F(u)={\cal F}(u{\bf1})\) and
\[
   G_{ij,\phi}(u)=\langle\Omega,\mathcal R(u{\bf1})
                                   B_{ij}(\phi)\Omega\rangle .
\]
By XIX.1, \(F+\epsilon G_{ij,\phi}\) has only real zeros for every \(\epsilon>0\). Thus \(G_{ij,\phi}\) vanishes through degrees less than \(r-2\), and its coefficient at degree \(r-2\) divided by \(P({\bf1})\) is nonpositive. In detail, if \(G\) has order \(a<r\) with leading coefficient \(b\), rescale \(u=\epsilon^{1/(r-a)}v\) and divide by \(\epsilon^{r/(r-a)}\). The limit \(P({\bf1})v^r+bv^a\) would have a nonreal zero for \(r-a>2\), or for \(r-a=2,\ b/P({\bf1})>0\). A small circle about the nonreal root contradicts real-rootedness. The identically zero case causes no difficulty.

Denote the resulting nonpositive coefficient ratio by \(h_{ij}(\phi)\). The sum over adjacent strand pairs of \(B_{ij}(0)\) is \(n(2S)^2/2-2H_n\) on the physical subspace. Consequently \(\sum_{ij} G_{ij,0}\) is a scalar times \(F\). Thus \(h_{ij}(0)=0\) on every pair. Apply the same eigenvector equation on the **bra** side. Moving its \(B_{ij}\) through \(\mathcal R\) changes it to \(B_{ij}(\theta_{x(j)}-\theta_{x(i)}+(s_{x(j)}-s_{x(i)})u)\) by invariance under simultaneous rotations. Its coefficient ratio is \(h_{ij}(\theta_{x(j)}-\theta_{x(i)})\), since the lower coefficients vanish identically as functions of \(\phi\). Hence the latter number also vanishes on every pair.

In \(\phi\) the function \(h_{ij}\) is a real trigonometric polynomial in \(1,\cos\phi,\sin\phi\), by the Pauli product formula. A nonpositive such function with zeros at two distinct angles modulo \(2\pi\) is identically zero. If \(q=0\bmod 2\pi\) the original twist is a scalar and there is no zero to study. Otherwise the two angles just obtained are distinct on **all** neighboring pairs. The constant Fourier component of \(B_{ij}(\phi)\) is \((1-\sigma_i^y\sigma_j^y)/2\). Since \(s_{x(i)}s_{x(j)}=-1\), the matrix element with \(\sigma_i^y\sigma_j^y\) is \(4\partial_i\partial_j{\cal F}\). We conclude
\[
                         \partial_i\partial_j P({\bf1})=0
                     \qquad(i,j\text{ on neighboring sites}).
\]
There is no cancellation among the coefficients of \(P\). Thus all edges of the connected graph of adjacent strand pairs are forbidden, contradicting XIX.2. This proves simplicity of a zero at \(u=0\).

## XIX.4 Sign

Let \(b=2S,\ N=bn/2\) here and write \(j_x=S-S_x^z\) for the down occupations. The Néel configuration has \(j_x^0=b\,1_{\{x\ {\rm odd}\}}\). Write \(p(j)\) for the ground probabilities in this basis and \(d(j)=\sum_{x\ {\rm even}}j_x\). The support has \(\sum j_x=N\). Thus
\[
 \begin{split}
 Z_k(u)&=e^{i\pi k S}e^{-i N u}\,P_k(e^{2iu}),\\
 P_k(z)&=\sum_j p(j)\exp\!\left(i q\sum_x x(j_x-j_x^0)\right) z^{d(j)} .
 \end{split}                                                  \tag{XIX.3}
\]
For the prefactor use \(\sum_x x s_x=-n/2\). Reflection \(x\mapsto-x\) makes each coefficient real. This uses the ground-state simplicity, integer occupations and \(qn=2\pi k\). Spin reversal sends \(d\) to \(N-d\), and yields the reversed polynomial with sign \((-1)^{kb}\). Its constant coefficient is strictly positive by XII.2 and its top coefficient is nonzero. All roots lie on the unit circle by XIX.1. Thus \(P_k(1)\ge0\), by pairing conjugate roots in its factorization with positive constant coefficient. The univariate \(Z_k\) is even for \(kb\) even and odd for \(kb\) odd by reversal. Simplicity of any zero at zero proves (XIX.1).

In particular the finite-volume expectation in (XIX.1) has the same sign as the symmetric valence-bond prediction for \(k=1,\ S\) integer, without needing an interpolation of Hamiltonians. The sign does not measure the magnitude. For example, the elementary twist variational inequality here is
\[
             \gamma_n(1-|Z_k(0)|^2)
                    \le -\tfrac23 E_0(n)(1-\cos q).         \tag{XIX.4}
\]
Project the unitary twist of \(\Omega\) off \(\Omega\), and compute its energy by conjugating every bond, using equal diagonal components and vanishing off-diagonal components by rotations. This gives the displayed direction. It yields the half-odd-integer upper bound at \(k=1\). It does not supply the integer-spin lower bound.

