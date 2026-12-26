# Changing the full lattice of periods without losing the power

**Theorem 56 (proved).** Fix \(0<\delta\le1/2\) and any full-rank lattice in physical space. In either scalar dimension 2 or 3 and in Maxwell, the supremum in the question is unchanged if that lattice must be the **full group of periods** of the profile, up to equality a.e. This is true even if only the two endpoint material values may be used. In the scalar case one can impose in addition the smooth parallel graph condition of [Theorem 54](LAMELLA.md) with any given positive upper bound on slope. Band index is unrestricted.

Here is a quantitative version. Write a basis of the prescribed lattice as \(lB\), \(l>0,\ \|B\|=1\), and \(\sigma=1/\|B^{-1}\|\). Matrix norms are Euclidean operator norms. Start with an actual gap of width \(w\ge g>0\) for some profile with a period basis \(P\) **in the variables in which the centre is 1**. For \(0<t<1\), the new width can be at least \(w-tg\) with the prescribed basis of norm, in the new mid-gap wavelengths, at most
\[
                \frac{200 d}{\sigma t g}\ \frac{\|P\|}{2\pi}.       \tag{N56}
\]
The same applies if one requires a smooth profile instead of two materials. In particular take \(t=1/2\), the cell side and \(g=10^{-7}\delta^2/\log(2/\delta)\) from [Theorem 6](LADDER.md) in the scalar problems, or the cell side and \(g=e^{-101000}\delta^4/\log(2/\delta)\) from [Theorem 19](MIXED.md) in Maxwell.

**Theorem 57 (proved).** In scalar 3D fix the same full group of periods. Consider profiles satisfying
\[
    \|V(H\,\cdot)-U\|_\infty\le\delta,\qquad
      \|H-I\|\le\delta^2,\qquad |U|\le1
\]
for some sum \(U\) of a bounded periodic planar profile and a bounded periodic profile in the perpendicular coordinate. Do not restrict the periods of \(U\). The supremum of the widths in this class lies in
\[
       \left[5\cdot10^{-8}\delta^2/\log(2/\delta),\
                         (2\cdot10^5+130)\delta^2\right].           \tag{N57}
\]
One can require \(V\) smooth. The lower examples satisfy (N56) with the scalar choices above. Thus the square power on a class with arbitrarily slow structure persists even for prescribed primitive lattice shape and size. The small deformation is allowed so the construction can use a slightly oblique fine cell.

All arguments through §4 are **proved**.

## 1. Moving the weights of a first order system

Here and below, for one profile \(U\) let \(w_*(U)\) denote the supremum over its gaps with the zero convention of the question. Every gap has \(w\le1\). Indeed (L55) and the harmonic mean plane wave in [LAMELLA §1](LAMELLA.md) give \(w\le2\delta\) in scalar and \(w\le2\delta/(2+\delta)\) for Maxwell. There are positive spectral points arbitrarily close to zero and arbitrarily large for both.

We compare \(U\) in \(x\) with \(V\) in \(x'=Hx\). Use \(\rho=1+\delta U\) and the corresponding density for \(V\). Define
\[
    a=\|H-I\|,\qquad b=\|V(H\,\cdot)-U\|_\infty,\qquad
    \epsilon=10a+3\delta b.
\]
Then
\[
                  |w_*(U)-w_*(V)|\le 10\epsilon .                 \tag{N58}
\]
More precisely if \(\epsilon<.1\), each gap, normalized to centre 1, of either has the closed interval left by deleting \(5\epsilon\) from **each** end free of spectrum of the other whenever the interval is nonempty and \(\epsilon>0\). If \(\epsilon=0\) the spectra agree. The normalization dilates both profiles by the same factor. No regularity of either density is required.

To prove this, assume \(\epsilon<.1\), as otherwise (N58) follows from \(0\le w_*\le1\). Let \(D=-i\nabla\) from scalars to vectors, or \(D=\operatorname{curl}\) on vectors for Maxwell, each with maximal domain. Take the self-adjoint first order operator and weight
\[
   \mathcal D=\begin{pmatrix}0&D^*\\D&0\end{pmatrix},
                \qquad W=\operatorname{diag}(\rho,I).
\]
For self-adjointness use the definition of the adjoint and closedness of \(D\) by Fourier transform. By the argument of (4) in [NOTES §2](NOTES.md), \(W^{-1/2}\mathcal D W^{-1/2}\) is self-adjoint. Its positive spectrum consists precisely of square roots of the positive spectrum in the question. Its square has first block \(\rho^{-1/2}D^*D\rho^{-1/2}\), and second block with identical nonzero spectrum by polar decomposition. Changing sign on the second component reverses the sign of the first order operator, so the spectral theorem gives the assertion. In Maxwell also use the electric and magnetic equivalence in NOTES §2.

Put \(J=\det H>0\). In the new variables evaluate the two old components at \(x=H^{-1}x'\) and multiply them respectively by
\[
  1,\ H/J\quad\text{in scalar},\qquad
  H^{-\mathsf T},\ H^{-\mathsf T}\quad\text{in Maxwell}.
\]
This bounded invertible map \(S\) carries the domain of \(\mathcal D\) onto the new domain, and \(S^*\mathcal D' S=\mathcal D\). For the gradient use \(H^{-\mathsf T}\nabla\), for curl use
\((H^{-\mathsf T}u)\times(H^{-\mathsf T}v)=H(u\times v)/J\), proved by pairing with \(H^{-\mathsf T}z\) in the triple product. The factor in the integration measure is \(J\). These identities hold on maximal domains by Fourier transformation.

Writing \(\rho'=1+\delta V(Hx)\), the weight \(W'\) in the new variables pulls back to \(\widetilde W=S^* W' S\) given by
\[
 \operatorname{diag}(J\rho',H^{\mathsf T}H/J)
 \quad\text{or}\quad
 \operatorname{diag}(\rho' G,G),\qquad G=JH^{-1}H^{-\mathsf T},
\]
respectively. Thus the new problem is unitarily equivalent to that with weight \(\widetilde W\) and the old \(\mathcal D\) by the unitary \(W'^{1/2}S\widetilde W^{-1/2}\). Since \(a<.01\), all singular values of \(H\) lie between \(1-a\) and \(1+a\). Each scalar factor or eigenvalue of \(J,H^{\mathsf T}H/J,G\) lies between \(1-6a\) and \(1+6a\), by bounding the products of at most three singular values and two inverse singular values, or vice versa. Also \(|\rho'/\rho-1|\le2\delta b\). This gives
\[
       \|W^{-1/2}(\widetilde W-W)W^{-1/2}\|\le\epsilon .
\]
With the weights interchanged the bound is \(\epsilon/(1-\epsilon)\), by the two-sided form inequality.

At any positive frequency \(\omega\) in the new spectrum take unit approximate eigenvectors in the self-adjoint representation, equivalently vectors \(u\) with \(\|\widetilde W^{1/2}u\|=1\) and \(\|\widetilde W^{-1/2}(\mathcal D-\omega\widetilde W)u\|\to0\). Replacing \(\widetilde W\) by \(W\) in this residual and dividing by \(\|W^{1/2}u\|\) costs at most \(\epsilon\omega+o(1)\) by the preceding bound and bounded invertibility. Hence the old spectrum has a positive frequency within \(\epsilon\omega\). In reverse use \(\epsilon\omega/(1-\epsilon)\). At energies \(\omega^2\in[1/2,3/2]\) the squared frequencies move by at most
\[
            \tfrac32((1-\epsilon)^{-2}-1)\le4\epsilon.
\]
A spectral point in the claimed closed inner interval is therefore impossible. A spectral exclusion gives a gap at least as wide in relative terms by inclusion and the positive points on both sides. This proves (N58).

## 2. Fitting the lattice

Start in the stated normalized variables with \(P\) a period basis. Set
\[
  R=\frac{100d\|P\|}{\sigma t g},\qquad
  A=\operatorname{round}(R P^{-1}B)=R P^{-1}B+E ,
 \quad \|E\|\le d/2
\]
by rounding each entry. The matrix \(A\) is invertible since
\(\|P E B^{-1}/R\|\le tg/200\). Put
\[
  F=R B A^{-1},\qquad H=F P^{-1}=(I+P E B^{-1}/R)^{-1}.
\]
Then \(a<tg/100\) by the geometric series. The medium \(V(x')=U(H^{-1}x')\) has period basis \(F\) and all columns of \(R B=F A\) are periods. The only assertion here about \(F\) is that its integral span consists of periods. By (N58) with \(b=0\) the interval
\[
                 I=[1-(w-tg)/2,\ 1+(w-tg)/2]
\]
is strictly inside a gap, since \(50a<tg/2\). We will preserve the exclusion of \(I\), keeping \(R B\) as periods and making their integral span the entire period group.

Any gap containing \(I\) has centre at most 2 in these variables since it contains 1 and has width at most 1. Dilate the new medium by \(l/R\) to give physical periods \(l B\). The centre scales by the inverse square of the dilation, so the norm of this period basis in mid-gap wavelengths is at most \(\sqrt2 R/(2\pi)\). This implies (N56). The dilation commutes with \(H\) and has no effect on relative widths or the normalized profile error.

## 3. Prescribing all periods

For the cell with basis \(R B\) put \(q_j=2\pi (R B)^{-\mathsf T}e_j\). A profile whose coefficients at all these generators are nonzero has no additional periods. Indeed translation by any period \(z\) multiplies the coefficient by \(e^{iq_j\cdot z}\), forcing all the pairings to be in \(2\pi\mathbb Z\). The conditions are equivalent to \(z\in R B\mathbb Z^d\). Before further modification all those coefficients vanish since
\[
           |q_j|\le 2\pi/(R\sigma)<2\pi/\|F\|,
\]
the last quantity a lower bound on every nonzero reciprocal length for the fine lattice. The vanishing also follows by translating by each fine period.

For smooth \(U\), replace \(V\) by a convex combination of \(V\) with an arbitrarily small positive proportion of
\(d^{-1}\sum_j\cos(q_j\cdot x')\) in scalar, or of one half plus one half this function in Maxwell. This supplies the missing coefficients. The strict exclusion of \(I\) persists by (N58) and its proof applied to the original \(U\), since \(a<tg/100\) strictly. In particular the proportion can be chosen to give \(b\le\delta\).

For measurable \(U\), the transferred \(V\) can first be approximated on the cell by admissible smooth profiles in \(L^2\) using convolution as in [LAMELLA §3](LAMELLA.md), preserving its fine periods. The exclusion persists by the stability argument below. The same convex combination with sufficiently small proportion works, using the frequency comparison with \(H=I\) for this last change. In that comparison one need only retain a **fixed compact** subset of the open gap, since the residual estimate at bounded frequencies tends to zero.

Here is the stability argument for any fixed lattice. If admissible profiles converge in cell \(L^2\), every compact interval strictly inside a positive bounded gap of the limit is excluded eventually. In scalar use [LAMELLA §4](LAMELLA.md), since finitely many Fourier coefficients converge. In Maxwell use [CUBIC §1](CUBIC.md) with its (C56). To see (C56) in this simpler setting, write \(A_n,A\) for the dielectrics. For every finite \(R_0\),
\[
     \|(A_n-A)J_A P_{R_0}\|\longrightarrow0
\]
in the notation there. Indeed approximate \(J_A P_{R_0}\) in norm by a finite sum of operators with bounded output frequency support. This follows by truncating the inverse series and replacing factors \(A-1\) by trigonometric polynomials successively starting at the input, as in CUBIC §4. At each replacement the input has bounded Fourier support. Use the inequality with \(N_B\) there and arbitrarily small cell \(L^2\) error. The same inequality gives convergence after the finite approximation, whose error is uniform since \(\|A_n-A\|_\infty\le\delta\). Now
\[
            J_{A_n}-J_A=-J_{A_n}\Pi(A_n-A)J_A
\]
and \(\|J_{A_n}\|\le2\), so (C56) follows on expanding \(P_{R_0}(A_n J_{A_n}-A J_A)P_{R_0}\). This proves the stability assertion with no cell-uniform rate.

For the scalar binary version, apply [LAMELLA §4](LAMELLA.md) directly to the transferred profile, on the \(R B\) cell. Include the \(q_j\) in the list where the approximating polynomial is to be matched. After shrinking to strict supremum below 1, make an arbitrarily small addition of the displayed cosine sum to the polynomial so these coefficients are all nonzero. This keeps the finite approximation sufficiently close and the strict supremum bound. The resulting smooth binary layers match these coefficients exactly. The graph slope can be as small as desired by that proof.

For the Maxwell binary version apply [Theorem 55](CUBIC.md) on the \(R B\) cell. If any of the required coefficients still vanish, take a positive-measure set within a ball of arbitrarily small radius on the cell on which the value is one of the two phases. Such a set exists, for example by choosing the larger part in the ball. Switch this set to the other phase and repeat periodically. Each of the previously zero coefficients becomes nonzero, because after taking out the phase at the ball centre the real part of each character is positive throughout the ball. Previously nonzero coefficients remain so for small radius by convergence of the integrals. The stability assertion ensures that \(I\) remains excluded for a sufficiently small choice. This concludes the proof of (N56), and letting \(t\downarrow0\) proves equality of suprema, including the empty case by inclusion.

## 4. The class on each lattice

For the upper bound in (N57) apply (N58) with \(\epsilon\le13\delta^2\) and [Theorem 22](EVOLUTION.md). For the lower bound take the smooth product-coordinate construction of [Theorem 6](LADDER.md), \(t=1/2\) and the stated \(g\). The construction in §§2–3 gives \(a<g/200\le\delta^2\), \(b\le\delta\), with \(U\) still of the required type after dilation. It preserves a width of at least \(g/2\). This proves (N57).

## 5. Checks and limitations

**Numerical.** [period_transfer.py](scripts/period_transfer.py) tests the lattice rounding, weight and interval inequalities, paired gradient and curl transformations, and Fourier coefficients of a small patch. In 2D and 3D scalar and 3D Maxwell first order plane-wave pencils the eigenfrequencies on a sheared cell agreed within \(1.1\cdot10^{-14}\) with those obtained by moving just the weights. The largest sampled nearest relative frequency changes divided by \(\|H-I\|\) were less than 1. These tests concern stability, with no claim that these small pencils exhibit a complete gap. The fixed-cell \(L^2\) comparison is also checked in cubic_binary.py and shell_comparison.py as described in CUBIC and LAMELLA.

**Limitation.** The construction pays for the prescribed group of periods by increasing the normalized cell. An upper bound on band index could change the supremum. No claim about the necessary index for a given width or lattice follows from the transfer.
