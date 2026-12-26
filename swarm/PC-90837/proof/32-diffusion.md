# XXXII. An obstruction to a real diffusion representation on compact blocks

**Proved.** This is an obstruction for the actual bilinear Hamiltonian for both parities. It concerns an attempt to transfer a classical rotation argument such as F–G directly to quantum spins. It does not require stability or the large-spin proof.

## XXXII.1 Statement and example

Partition the sites cyclically into at least three nonempty consecutive blocks. For each block take a nonempty compact smooth manifold \(M\) without boundary with a smooth \(SU(2)\) action. Allow a different such choice for each block. Send its complex block Hilbert space \(V\) linearly to scalar smooth functions by \(v\mapsto f_v\), with the following properties.

* The rule is rotation equivariant, \(f_{U(g)v}(gx)=f_v(x)\), where \(U(g)\) rotates the whole block.
* Some block vector \(\xi\) has \(f_\xi=1\).

Write \(T\) for the product of the maps, on the product manifold. Even allowing multiplication by any nowhere-zero smooth complex function \(h\) on the entire product, there is **no** complex-linear differential operator \(D\) of order at most two with real second-order coefficients in real coordinates such that
\[
                      D(hT v)=h T(H_n v)
                 \qquad\text{for every }v .                  \tag{XXXII.1}
\]
The lower-order coefficients may even be complex. In particular the same obstruction applies to \(-H_n\) with any scalar shift and to an attempt to use a Markov diffusion with a potential. The second condition can equivalently use a block singlet mapping to 1 by averaging over rotations. The theorem is limited to the stated form of the representation. It says nothing against nonlocal changes of states, noncompact auxiliary variables, a restriction to selected observables, or an identity for a trace alone.

Here is the direct example which prompted the general result. On a dimer identify \(u\otimes\Theta v\) with the matrix \(u v^*\), using spin time reversal \(\Theta\) as in XII. The two spins act by left multiplication by \(S^a\) and right multiplication by \(-S^a\). The coherent symbol of a matrix \(A\) is \(\langle q|A|q\rangle\), with \(|q\rangle\) the spin coherent state of I. The identity maps to one. The simultaneous generators act by sphere rotations times \(i\), up to a sign, so the intra-dimer bond is minus half the sphere Laplacian plus a constant. Indeed it is half the simultaneous Casimir minus \(S(S+1)\), and the sum of squares of the rotation vector fields is the sphere Laplacian by evaluating at the pole in orthonormal tangent directions and rotating.

On consecutive dimers take \(A=S^x/S,\ B=S^y/S\), with the other dimers the identity. Their symbols are \(q_x,q_y\), by I. At north poles the two symbols vanish and have real differentials. Every term except the bond between these two dimers vanishes there after applying the Hamiltonian and evaluating. This one term gives
\[
 -S^{-2}\sum_a\langle S^x S^a\rangle_{\rm north}
                   \langle S^a S^y\rangle_{\rm north}=-i/2 ,
\]
using the two raising and lowering matrices, since the \(x,x\) and \(y,y\) moments are \(S/2\) and the \(x,y\) moment is \(iS/2\). On the differential side only a real mixed second derivative can contribute after division by \(h\). This already rules out the coherent choice.

## XXXII.2 The mixed derivative test

Fix two consecutive blocks with one bond between them. Denote the spin on its first endpoint by \(A^\mu\) and on its second by \(B^\mu\). At arbitrary points \(x,y\) of their manifolds choose any \(v,w\) with
\[
                f_v(x)=f_w(y)=0,\qquad
                d f_v(x),d f_w(y)\ \text{real}.
\]
Use the corresponding product state with the other blocks set to their \(\xi\)'s. Its function has zero value and first differential on the specified slice of the product. Its second differential has only the real mixed term from the chosen blocks. Thus (XXXII.1) requires
\[
             \sum_{\mu=1}^3 f_{A^\mu v}(x) f_{B^\mu w}(y)
                                \in\mathbb R .                \tag{XXXII.2}
\]
Every other bond misses at least one chosen block. This is the use of three or more blocks.

Rotate the first point and vector together. Its triple in (XXXII.2) rotates by the associated real rotation by equivariance and the spin commutators. The real span of these rotation matrices contains all elementary matrices. For example the projector onto a coordinate axis is half the identity plus half a rotation through \(\pi\), and multiplication of this linear combination on the right by a suitable rotation gives any desired coordinate entry in that row. Consequently **every product of one entry from each triple** is real. If some allowed triple in the first block has a nonzero entry \(a\), then in the second block all allowed entries are real after multiplication by \(a\). If all first-block triples vanish, the assertion holds on the first block with \(a=1\). We have found a block, one spin \(S^\mu\) in it and a common \(a\in\mathbb C\setminus\{0\}\) such that, throughout its manifold,
\[
        a f_{S^\mu v}(x)\in\mathbb R
       \quad\text{whenever } f_v(x)=0,\ d f_v(x)\ \text{is real}.       \tag{XXXII.3}
\]

## XXXII.3 The induced flows

Let \(\ell(x)\in V^*\) denote evaluation of \(f_v\) at \(x\), with \(V^*\) the complex-linear dual. Its compact image \(C\) lies in \(\ell(\xi)=1\). Write \(W_x\) for the real image of \(d\ell_x\) on real tangent vectors. For \(A=aS^\mu\) put
\[
                    b_A(\ell)=\ell A-\ell(A\xi)\ell .
\]
Then \(b_A(\ell(x))\in W_x\). Indeed for every \(v\) on which all members of \(W_x\) have real values, apply (XXXII.3) to \(v-f_v(x)\xi\). The result is that \(b_A(\ell(x))(v)\) is real. This characterizes membership in the real subspace \(W_x\). Every real-linear functional on \(V^*\) is the imaginary part of evaluation on a suitable \(v\), so any vector outside \(W_x\) could be separated by such a functional vanishing on \(W_x\).

The flows of \(b_A\) preserve \(C\) in both time directions, even if the evaluation map is singular. To see this, through each \(\ell=\ell(x)\) there is a curve of points of \(C\) with initial velocity \(b_A(\ell)\), by taking any curve on \(M\) realizing the prescribed tangent. For a solution \(z(t)\) of the smooth vector field starting in \(C\), let \(d(t)\) be its distance from \(C\) in any Euclidean norm. At each \(t\) choose a nearest point of \(C\) and use such a curve there as comparison for a small positive time increment. This gives
\[
          \limsup_{h\downarrow0}(d(t+h)-d(t))/h\le c\, d(t)
\]
on bounded sets, where \(c\) is a Lipschitz bound for the field. The distance is Lipschitz on compact existence intervals, so integrating the almost-everywhere derivative of \(e^{-ct}d(t)\) gives \(d(t)=0\). Equivalently the same conclusion follows by a first upper-slope comparison with a strictly increasing linear function after the exponential rescaling. Compactness gives global existence. Use the negative velocity as well.

Projectively these are exactly the right actions of \(\exp(tA)\) on the row \(\ell\), by normalizing its value on \(\xi\). In particular the compact set \([C]\) of projective classes is preserved by those matrices. The generators of such actions are closed under real linear combinations and commutators. Explicitly use products of the exponentials at steps \(t/k\) raised to power \(k\) for sums, and
\[
 e^{hA}e^{hB}e^{-hA}e^{-hB}=1+h^2[A,B]+O(h^3)
\]
at \(h=\sqrt{t/k}\) raised to power \(k\) for commutators at \(t\ge0\), reversing \(A,B\) for negative times. Matrix norm convergence follows by telescoping against the exponential with the same leading term as in XII. The projective set is closed and the limiting matrices invertible. Therefore \([C]\) is invariant for generators \(aS^\mu\) and \(ia^2 S^\mu\) by the spin relations. If \(a\) is purely imaginary, \(iS^\mu\) already belongs to their real span. Otherwise the ratio \(ia\) is nonreal, so again \(iS^\mu\) is in that span.

## XXXII.4 Contradiction

Let \(\rho(g)\) rotate only this one spin, with \(g\in SU(2)\). Rotations about the three axes generate the group. For example left and right diagonal phase rotations adjust the phases of the two entries of the first row of an \(SU(2)\) matrix to those of a real \(y\)-rotation, and this row determines the matrix. Thus for any fixed \(\ell\in C\), the function
\[
                         z(g)=\ell\,\rho(g)\xi
\]
never vanishes. Otherwise a point \([\ell\rho(g)]\) of \([C]\) would have no representative of value 1 on \(\xi\).

This violates the common-zero property of [Gi, Theorem 1(1)] on the three-sphere. Here is a direct argument. Use the invariant vector fields \(X_\mu\) given by right multiplication by the three axis rotations at unit angular speed on \(SU(2)\). They span the tangent space, have zero divergence in the uniform probability measure on the sphere of unit quaternions, and \(\sum X_\mu^2 z=-S(S+1)z\) by I. If \(z=r e^{i\theta}\) never vanishes, \(r>0\) and there is a smooth global real argument \(\theta\). To see this on the complements of opposite poles, integrate the closed one-form \(\operatorname{Im}(dz/z)\) on straight radial segments in each stereographic chart. Differentiating the integrals and using closedness gives this form as their differential. Adjust the additive constants so they give arguments, then match the arguments on the connected overlap where they differ by a fixed multiple of \(2\pi\). Taking imaginary parts gives
\(\sum_\mu X_\mu(r^2 X_\mu\theta)=0\).
Multiply by \(\theta\) and integrate to conclude that all \(X_\mu\theta=0\). Thus the argument is constant, impossible since the eigenvalue equation gives \(\int z=0\). This finishes the obstruction.

**Numerical.** The checks of the dimer calculation, axis rotations and the normalized commutator are in `diagnostics/diffusion_checks.py`. No discretization or numerics is used in the proof.

