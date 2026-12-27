# What can go wrong without the correction

**Proved, using the regular integer certificates.** The unmodified TM polygon can have TE spectrum throughout its certified TM gap on the scale of that gap. We prove this for two variants that keep the original chord weights. The first uses the seed's square rounding with independent continuous vertex phases. The second allows real signs or fourth roots, with small random perturbations in the rounding. This is a physical obstruction to a phase-independent transfer. The example does not settle every particular unmodified phase list. None of this appendix is needed for the matching bounds in [NOTES.md](NOTES.md).

## 1. Statement and parameters

The status **proved** applies through §6. Let \(N\to\infty\) through \(1\bmod4\). Use \(h=\pi/N,\ \kappa=.259,\ r=\sqrt{1+\kappa h^2}\), and the original \(g_l,t_m\) of [angles.md](angles.md), with **no** correction (3) of that file. Put
\[
 c=10^{-6},\qquad \gamma=\sigma_N h^2,\qquad
          \sigma_N=c/K_N,\qquad L=\log N.
\]
Take the lattice \(\Gamma=\gamma\mathbb Z^2\). In both variants \(v_{j+N}=-v_j,\ \eta_{j+N}=\overline{\eta_j}\) and the choices below are for \(0\le j<N\).

1. Use \(K_N=1\), round \(r e_j\) to the nearest lattice point (ties resolved deterministically), and take \(\eta_j\) independent uniform on the unit circle.
2. Take \(K_N=\lceil\exp(\sqrt L)\rceil\). Round \(r e_j\) to the nearest lattice point and add an independent random vector uniform on \(\gamma\{-k,\ldots,k\}^2,\ k=\lfloor K_N/4\rfloor\), for each vertex. Take independent uniform signs \(\eta_j\) or independent uniform fourth roots of unity, independent of the rounding.

Both satisfy \(|v_j-r e_j|\le c h^2\), by the half-diagonal bound on nearest-point error and the added \(\sqrt2 k\gamma\) in the second variant. Define
\[
 P=g_N+\sum_{\{j,l\}} g_{l-j}\eta_j\eta_l e^{i(v_j+v_l)\cdot X}
\]
as in [lower.md](lower.md), omitting antipodal pairs. Use the product \(Q\) of [product.md](product.md) with this \(P\), taking in \(H_a\) twice the real part of each term on the first semicircle instead of a real sign times a cosine. Define
\[
 \delta_N=10^8 N^{-3/2},\qquad a_N=1+\delta_N/2,\qquad
 \rho=1-h^2 Q,\qquad \varepsilon=a_N\rho,\qquad
 I=[-.003,.017].
\]

**Theorem R.** With probability tending to one the dielectric is admissible and, using spectra in the variable \(a_N\lambda\),
\[
 \begin{split}
     (1+h^2 I)\cap\sigma_{\rm TM}&=\varnothing,\\
 \sup_{\omega\in I}
       h^{-2}\operatorname{dist}(1+h^2\omega,\sigma_{\rm TE})
                          &\longrightarrow 0
                          \quad\text{in probability}.              \tag{R1}
 \end{split}
\]
Precisely, for each fixed tolerance \(a>0\) the probability of admissibility, the first assertion and the displayed supremum below \(a\) tends to one. This gives deterministic sequences by using tolerances \(1/j\) in succession. The period side in wavelengths at the physical TM gap midpoint is \(\sqrt{\lambda_{\rm mid}}/\gamma\), with the midpoint bounds of (2) of NOTES.md. In the first variant it is \(O(\delta_N^{-4/3})\) and in the second \(\delta_N^{-4/3+o(1)}\). Since \(h^2\) is a fixed positive multiple of \(\delta_N^{4/3}\), along the resulting sequences **every** subinterval of this TM interval avoiding both spectra has width \(o(\delta_N^{4/3})\). This is an assertion about the specified window only.

The proof will use the change of inertia at one offset identified in angles.md §8. One must still handle additional shifts acting between offsets. We use a reference matrix with a uniform inverse and estimate correlations between its four distinguished Fourier modes at different offsets. This shows why a zero eigenvalue in the angular problem is relevant to the physical spectrum in these examples.

## 2. Uniform estimates used below

All \(o(1)\) in deterministic norm estimates below are uniform in the fibers and phases, and in the allowable roundings, unless specified otherwise. We give the details of the changes to the previous lemmas.

**Amplitude and product error.** With probability tending to one,
\[
   \|Q\|_\infty\le2\cdot10^6\sqrt N,\qquad
   \sup_{k_0}\|J^{-1/2}\mathcal T_{Q-P}J^{-1/2}\|=o(1),             \tag{R2}
\]
using \(d(p)=(|p|^2-1)/h^2,\ J=1+|d|\) on the translates of \(\Gamma\). Indeed condition on the rounding and write every \(\eta_j\) on the first semicircle as a fixed unit complex number times an independent sign, conditioning also on the fixed numbers. This can be done in all three phase distributions by multiplying an independent sample from the desired law by the signs. The law is unchanged. Conjugacy on antipodes makes each block real, with the same coefficient magnitudes and sign-flip symmetry as in product.md. Every estimate of its §2 continues to hold. In the quadratic form for \(P_{\rm out}\) the four terms per sign pair still sum to a real coefficient, and the correction from \(g_l\) is zero. The number of mesh points is still at most \(N^{12}\), since the side is at most \(10^{12} K_N N^2\) and \(K_N\le N^{1/2}\) for large \(N\). The probabilities of failure before interpolation there tend to zero by the displayed exponential bounds times \(N^{12}\). The radius approximation used for the three-shift count there allows the present \(c h^2\) errors inside \(100 L^4/N^2\). In the one-lag count the addition in squared radius from rounding is \(<10^{-4}h^2\) in the small tolerance case, so the same \(2Th^2\) allowance applies. The rank bound in (13) there is unchanged since \((1+8N/\gamma)^2\le N^8\) eventually. The estimate (16) and Markov at \(N^{-1/8000}\) now give failure probability tending to zero. The final weight change for a reciprocal translate uses \(|k_0|\le\sqrt2 c h^2\), giving \(|J(p+k_0)-J(p)|\le10^{-5}(1+|p|)\le J(p)/2\) for large \(N\). This proves (R2). In particular \(h^2\|Q\|_\infty\le\delta_N/(2+\delta_N)\) eventually.

**Which parts of the lift are used.** We use the geometry, label cutoff and error estimates of lower.md with
\[
                      R_N=N^{1/20},\qquad Z_N=10^4 R_N
\]
in place of \(R,Z\) there. The estimates (4)–(6) there are unchanged, by the same \(2Th^2\) allowance. Inequality (7) becomes \(|D_j-d|\le4c\) and coverage and multiplicity are unchanged. The shared matrix for TM is the phase conjugate of \(G(t)\) since \(\eta_{l+N}=\overline{\eta_l}\). The TE matrix differs in norm by at most \(4h\) from the phase conjugate of \(G(t^{\rm raw})\), where
\[
        t^{\rm raw}_m=(t_{m-1}+t_{m+1})/2,\qquad
        t^{\rm ref}_m=t_{m+1}.                                   \tag{R3}
\]
The reverse nonshared term is still the conjugate term. In (9)–(11) of lower.md one only needs a rounding bound of \(2c h^2\) for a pair sum and \(4c h^2\) in the offset change, so those estimates hold as stated. In the sum of two ideal energies, the term \(4\gamma/h\) in the normalized offset error is now at most \(4ch\). The new error is at most \(8r c+500 Z_N^3 h+20Z_N R_N h<10^{-5}\) for all sufficiently large \(N\). Thus (5) of angles.md still holds with the ideal energies. All bounds in the patching and embedding errors (12),(15) of lower.md tend to zero. In (15) use exact shared matrices, with the outer coefficients of the embedding unchanged. These statements concern the algebra and size of the errors and require no prior angular invertibility.

**Regular comparison with a spectral shift.** In the regular boxes, (C1) of [chords.md](chords.md) uses \(b(y)=a_s+.00205|y|\) with \(a_+=.01705,\ a_-=.00305\). In §6 of angles.md take \(K'=|B|_{\rm ent}+b(sD)\) for each sign. Its proof gives the same positive dimensions with \(s(\mathcal R+B)>b(sD)\) on the respective test spaces. Thus after subtracting any \(\omega\in I\) from the central matrix, the weighted positive and negative margins are at least
\(5\cdot10^{-5}\), because \(b(sD)-s\omega\ge .00005(1+|D|)\). This applies to either \(G(t)\) or \(G(t^{\rm ref})\), in any diagonal phase gauge. Also, when all \(x\)'s are in the two first regular boxes at the origin we may replace one of these angular blocks at \(\xi=0\) by \(G(t^{\rm raw})\). Indeed \(D=\kappa I\) there, \(\|G(t^{\rm raw})\|\le .3\), the positive eigenvalues of this block plus \(D\) are at least .259, and the negative ones are \(-.041\). Thus the same two regular one-sided inverse bounds with \(u=.22,.0409\) and the same \(m\)'s apply. The negative dimension here is \(N-3\), compared to \(N-1\) for each reference block. The sign-by-sign proof keeps exactly these dimensions even with the extra chords. Passing to actual \(d,J\) by the two diagonal factors of lower.md §4 costs a relative \(4c\) and an additive \(4c\), so these weighted margins are still \(>3\cdot10^{-5}\).

In particular applying the regular comparisons on the whole TM lift gives its weighted bound for \(d-\omega+U_{\rm M}(P)\), uniformly on \(I\). For clarity, use only the regular cutoff vectors in lower.md §4 since the reference is already exact at small \(x\). This gives lower bound \(3\cdot10^{-5}-o(1)\) on the lift, then \((3\cdot10^{-5}-o(1))/\sqrt2\) on the low physical compression by (14)–(15) there. The high diagonal \((d-\omega)/J\) has modulus \(>1/2\) and the high weighted interaction tends to zero by (6) there. By (R2) replacing \(P\) by \((1+h^2\omega)Q\) has weighted cost \(o(1)\). This proves the TM assertion in (R1) by the inverse formula following (4) of NOTES.md, applied to the pencil at \(1+h^2\omega\).

## 3. A tail estimate independent of \(N\)

For the TE argument we need to pass from a weighted small residual to an ordinary one. The \(L=\log N\) in lower.md (6) would be inconvenient at a *fixed* high-energy cutoff. Write \(W=J^{-1/2}\) in this appendix. For any lifted nonshared matrix \(B\) as in lower.md, including a compression retaining any of the allowed edges with their reverses,
\[
       \| W |B|_{\rm ent} W\,{\bf1}_{\{J\ge S\}}\|
                           \le 10^8 S^{-1/8}\qquad(S\ge1).         \tag{R4}
\]
For the physical TE matrix this implies
\[
 \big\| W U_{\rm E}(P) W\,{\bf1}_{\{J\ge S\}}\big\|
                    \le 10^9 S^{-1/8}+o(1).                       \tag{R5}
\]
Here and below the modulus in an entrywise majorant may be taken before collecting terms.

To prove (R4), fix a row \(a\) and bound the mass of its nonshared terms going to \(J_b\le T\) by \(10^6\sqrt T\log(2T)\) for \(T\ge1\). Write \(M=|D_a|\) with the ideal energies of angles.md. If \(M\le10^8 T\), (5) there gives \(|(x-i)(x-l)|\le10^8 T\). Each index distance from \(x\) is at least .49, so one distance is at most \(10^4\sqrt T\) and the other at most \(3\cdot10^8 T\). Sum \(.191/|i-l|\) harmonically over the second index for each first index. There are at most \(2.1\cdot10^4\sqrt T\) first choices and the cost for each is at most \(.382(1+\log(5\cdot10^8 T))\), as required.

If \(M>10^8 T\), take the sign of \(D_a\) in chords.md §3 and use its estimate of the mass for \(-6\le t_{il}\le U\) with \(y=M-2T,\ U=4T\). Indeed \(t_{il}=sD_b+2T\) for an allowed error, and \(|D_b|\le T+4c\). Here \(y>2^{24}\), and \(R=\sqrt{(y-7)/2}>7000\sqrt T\) in that estimate. The two bounds including (C4) there give less than \(10^6\sqrt T\log(2T)\), using \(U+8\le12T\), \(\log(1+24T)\le6\log(2T)\) and the decrease of \((1+\log(2R))/R\) above \(\sqrt T\). In particular the row mass is at most \(3\cdot10^6 T^{3/4}\). Integration against \(T^{-2}dT\) from \(S\) gives at most \(1.2\cdot10^7 S^{-1/4}\) for the weighted row with \(1/J_b\) on \(J_b\ge S\). Using the transpose bound at 1 and the square-root argument of lower.md §2 proves (R4).

To get (R5), the physical part with either energy above \(R_N\) costs \(o(1)\) by lower.md (6). On the remaining compression apply the embedding \(\mathcal E\) there. Its (15) applies with only interactions since the diagonal intertwines exactly. Also \(\mathcal E\) commutes with energy cutoffs and has lower and upper norm bounds \(1,\sqrt2\). The shared interaction on the lift with input \(J\ge S\) costs at most \(.3/\sqrt S\). Apply (R4) to the rest to prove (R5).


## 4. A change of inertia at a single offset

Fix \(Y=10^{12}\) and \(M\ge 10Y\), independent of \(N\) for now. Write \(y=(s,0)\) for \(0\le s\le Y\) and take offsets
\[
          \xi_\ell=h^2(y+\ell),\qquad
          \ell\in\mathcal D_M=\{\ell\in\sigma_N\mathbb Z^2:|\ell|\le M\}.
\]
All \(p_{\ell,j}=v_j+\xi_\ell\) are distinct for large \(N\) by the order-\(h\) separation of the vertices. They belong to one physical fiber, with \(k_0=h^2 y\) modulo \(\Gamma\). They all lie in the low set of lower.md, and all their \(x=h|y+\ell|\) are in the first two regular boxes, meaning the first one for each sign. Use actual \(d,J\) at these momenta. Work in the gauge in which the shared matrices have no phases, conjugating by \(\operatorname{diag}(\eta)\) with its adjoint on the left.

Let \(B\) consist of the nonshared physical TE terms assigned by (10) of lower.md for pairs \(i,l\ne0\), \(i-l\) odd, \(|i|,|l|\le Z_M=10^6(M+1)\), when the assigned column stays in this list. For fixed \(M\), \(Z_M\le Z_N\) eventually. The assignment is
\[
 \begin{split}
  j'&=j+N+i+l,\qquad
  \ell'=\ell+(v_j+v_{j+i+l}-v_{j+i}-v_{j+l})/h^2,\\
  B_{(\ell,j),(\ell',j')}^{i,l}
     &=g_{l-i}\,(a(p_{\ell,j})\cdot a(p_{\ell',j'}))\,
        \overline{\eta_j}\eta_{j+i}\eta_{j+l}\overline{\eta_{j+i+l}} .
 \end{split}                                                       \tag{R6}
\]
Here \(a(p)=p/|p|\). The assignment and the cut on \(i,l\) are independent of \(s,\omega\), and reversal gives the conjugate entry. Thus the matrix depends continuously on \(s\).

Define the Hermitian reference on this finite space by
\[
 A=W\left(d-\omega+\bigoplus_\ell G(t^{\rm ref})+B\right) W.
\]
It is invertible with \(\|A^{-1}\|\le (3\cdot10^{-5})^{-1}\) by §2, for all \(s,\omega\) under consideration. The raw list in (R3) differs from the reference on just four indices \(m\), each difference \(\pm .3\). Let \(F_\ell\) be the four-column matrix of the corresponding normalized angular Fourier vectors on offset \(\ell\), multiplied on the left by \(W\). Write \(C\) for the diagonal matrix of those differences. Replacing the reference on just the central offset \(\ell=0\) gives
\[
                         A_0=A+ F_0 C F_0^*.
\]

At \(s=0\), §2 shows that \(A_0\) has two fewer negative eigenvalues than \(A\). At \(s=Y\) the counts coincide. Indeed for this last assertion
\[
 \|F_0 C F_0^*\|\le \frac{4\cdot.3}{2N}\sum_j J(p_{0,j})^{-1}
   \ \le\ 120\left(\frac{1+\log(2+Y)}{Y}+\frac1N\right)<10^{-5}     \tag{R7}
\]
for all sufficiently large \(N\). To see the harmonic bound, at the central offset \(d=\kappa+2rY\cos(jh)+h^2Y^2+e_j'\), with \(|e_j'|\le4c\). If \(v\le\pi/2\) is distance in angle to a cosine zero then \(J\ge1/2+4Yv/\pi\) for large \(N\). At most eight grid points occur for \(v\in[kh,(k+1)h)\). Sum the first term and the integral of this decreasing reciprocal. Thus at \(s=Y\) the whole interpolation of the central update is invertible. Since \(A\) is nonsingular throughout the segment, continuity forces some \(s_*\in[0,Y]\) with \(A_0\) singular. This holds for every \(\omega\in I\). For a unit null vector \(f\) there,
\[
                f=-A^{-1}F_0 C F_0^* f,\qquad
                       \|F_0^* f\|\ge10^{-4} .                    \tag{R8}
\]
The second bound uses \(\|F_0\|\le1,\ \|C\|=.3\). In particular the solution has appreciable weighted mass at the central offset, regardless of \(M\).

## 5. Do other offsets destroy the crossing?

We prove that, for each fixed \(M\), as \(N\to\infty\) in either variant,
\[
 \sup_{\substack{0\le s\le Y\\ \omega\in I}}
    \left(\sum_{\ell\ne0}
             \|F_\ell^* A^{-1} F_0\|_{\rm HS}^2\right)^{1/2}
                       \longrightarrow 0
                  \quad\text{in probability}.                    \tag{R9}
\]
This square sum is over \(\mathcal D_M\), even when its cardinality grows. All norms in (R9) are ordinary finite matrix norms, with HS the square root of the sum of squared entry moduli.

First we may replace \(A^{-1}\) by any sufficiently accurate fixed polynomial approximation on its spectrum. Indeed \(\|A\|\le D_M\) uniformly, for instance \(D_M=10(2Z_M+1)^2\), by the shared norm and the absolute row and column sums of \(B\). With \(b_0=3\cdot10^{-5}\) the polynomial
\[
        \frac{A}{D_M^2}\sum_{k=0}^{n}(1-A^2/D_M^2)^k
\]
has error at most \(b_0^{-1}(1-b_0^2/D_M^2)^{n+1}\). Placing an operator of norm \(a\) between the two families of Fourier columns in (R9) costs at most \(2a\) in the root square sum. This uses the disjoint supports for different \(\ell\) and four input columns of norm at most one.

Consider a single power \(A^m\) for fixed \(m\ge1\), and one of the 16 choices of the input and output Fourier indices. Expand each entry from (R9) for that power as paths of \(m\) steps. Equivalently take the adjoint and start with row offset zero. At each step keep the diagonal, a shared entry with specified angular displacement, or one particular pair in (R6). The start vertex and the choices of these steps determine every vertex and offset, including the final \(\ell\). Ignore paths leaving the chosen set. Each path carries a phase character \(\prod_{j<N}\eta_j^{\nu_j}\) for some integer vector \(\nu\), using conjugacy at antipodes. By (R6) its final offset satisfies the exact identity
\[
                      h^2\ell=-\sum_{j<N}\nu_j v_j.               \tag{R10}
\]
For diagonal and shared steps both the offset change and the exponents are zero. For a nonshared step the identity is just subtraction of the four vertices. Thus the only paths needed have \(\nu\ne0\).

Here is a bound on the absolute sums that holds without phases and before checking any offset restrictions. Each Fourier endpoint has modulus at most \(1/\sqrt{2N}\). For intermediate weights use \(W\le1\), for the diagonal use \(|d-\omega|/J\le2\), for shared entries use \(|g_l|\) indexed by the opposite displacement (the reference is a phase conjugate of \(G(t)\)), and for each nonshared choice use 1. Use these same nonnegative bounds whether a path is admissible or not. The sum of the step bounds at any vertex is at most
\[
                   H_N=10(2Z_M+1)^2+10\log N .
\]
Let \(b_\nu\) be the sum of these path bounds for exponent \(\nu\), over all starting vertices and choices, including the endpoint factors. It is independent of the rounding and of all phases and continuous parameters. Then
\[
            \sum_\nu b_\nu\le H_N^m,\qquad
            \max_{\nu\ne0} b_\nu\le\frac{8m}{2N}H_N^m.            \tag{R11}
\]
For the second assertion fix a nonzero coordinate of \(\nu\). Among the four labels of some nonshared step, this coordinate must occur modulo \(N\). For a fixed sequence of relative step choices each label is the starting vertex plus a specified index modulo \(2N\). Thus there are at most \(8m\) possible starting vertices instead of \(2N\). The path bounds for the specified choices are independent of that start. This proves (R11).

In variant 1, fix \(s,\omega\). The characters of the independent phases are orthogonal by scalar integration on each circle. By (R10) all paths of one character end at the same offset. Thus the expected sum of squares over the nonzero offsets for this entry is at most
\[
                        \sum_{\nu\ne0} b_\nu^2
                                  \le \frac{4m}{N} H_N^{2m}
                                  \longrightarrow0.              \tag{R12}
\]
To make this uniform, the matrix of all the quantities inside the norm in (R9), with \(A^m\) in place of \(A^{-1}\), is Lipschitz in \(s,\omega\) in the same root square norm, with a bound independent of \(N\) at fixed \(M,m\). In fact \(|p_{\ell,j}|\) lies in \([1/2,2]\) eventually, so \(d\) has \(s\)-derivative at most 4, \(W\) is 2-Lipschitz, and \(a(p_{\ell,j})\) has derivative bounded by \(2h^2\). The normalized diagonal \((d-\omega)/J\) is Lipschitz as well. Use the norm of the shared matrix, the fixed absolute row and column bounds for (R6), and telescope the power. For example \(100(m+1)D_M^{m+1}\) suffices after taking the four columns. A fixed finite mesh for each tolerance, Markov's inequality at those mesh points and the Lipschitz bound give the claimed uniform convergence for this power. The constant power gives zero off the central offset.

In variant 2 we can even take the supremum over phases. For two different exponent vectors, equality of their final offsets in (R10) forces one random vertex with a nonzero coefficient in their difference to take at most one value conditional on the others. The probability is at most \((2k+1)^{-2}\le16/K_N^2\). When expanding a sum of squares over noncentral offsets, only pairs reaching the same offset can occur. Take absolute bounds on each such pair **before** averaging, using their common offset condition and the deterministic \(b_\nu\)'s. Thus for the expectation of the supremum of this sum of squares we get the upper bound
\[
                  \left(\frac{4m}{N}+\frac{16}{K_N^2}\right)H_N^{2m}
                                \longrightarrow0 .                \tag{R13}
\]
The first term is for pairs with equal nonzero exponents. This estimate does not count paths with \(\nu=0\), which are excluded by the noncentral offset. The random rounding scale was chosen so that every fixed power of \(\log N\) is harmless. There is no conditioning on admissibility of any path in this probability calculation.

The 16 components, finite linear combinations and then the uniform approximation prove (R9). Combining with (R8), at the crossing the unit vector \(f\) has \(\sum_{\ell\ne0}\|F_\ell^* f\|^2=o(1)\) in probability, uniformly over all the possible crossings. Consequently it has residual \(o(1)\) for
\[
            A_{\rm all}= A+\sum_\ell F_\ell C F_\ell^*            \tag{R14}
\]
by disjoint supports. This is the raw angular matrix with the specified physical nonshared edges at every retained offset.


## 6. Returning to the physical spectrum

Let \(S\ge2\) be fixed and \(M\ge\max(10Y,1000S)\). In (R14) take a radial cutoff \(\chi(\ell)\) equal to 1 to radius \(M/4\), zero from \(M/2\), and linear in between. Its commutator with all but the \(B\) part is zero. The part of \(W B W\) touching \(J\ge S\) costs at most \(2\cdot10^8 S^{-1/8}\) by (R4) on both sides. On the other edges (5) of angles.md implies \(|il|\le 10 S\) since \(|x-i|\ge .49|i|\) and likewise for \(l\). The offset change in (R6) has modulus at most \(r|il|+4c\le 20S\) by the product identity in lower.md (11). Thus, using (R4) at 1 for the entrywise majorant,
\[
       \|[A_{\rm all},\chi]\|
                    \le 4\cdot10^8 S^{-1/8}+8\cdot10^9 S/M .
\]
Use \(\chi f\) as a physical vector \(z\), restoring the phases by multiplying by \(\eta_j\) and extending by zero. It has norm at most one and \(\|W z\|\ge10^{-4}\) by (R8).

We compare the action of (R14) on \(\chi f\) with that of the full physical \(W(d-\omega+U_{\rm E}(P))W\) on \(z\). After matching the coordinates and restoring the phases, the difference in norms of the outputs is at most \(5\cdot10^9 S^{-1/8}+o(1)\). Here are the details, also allowing output outside the selected offsets.

* The diagonals match. For the interactions, discard parts with \(J\ge S\) on either side by (R4), (R5), and the shared bound \(.3/\sqrt S\). This costs at most the stated first term.
* On the retained inputs the shared terms stay at the same offset, with all their destinations present. Their ideal TE replacement has norm error at most \(4h\). The nonshared terms with one index larger in magnitude than \(Z_N\) cost \(o(1)\) by the omitted-row estimate in lower.md §5, step 3, applied from the input side. Indeed the sum to low momenta per selected input is \(\le1000 Z_N^2/N\) and the other absolute sums are \(\le 2000 L\sqrt{R_N}\).
* For the remaining nonshared terms assign the destination by (10) of lower.md starting at the selected input. This has an offset of norm divided by \(h\) at most \(h(Y+M/2+2Z_N^2)=o(1)\). Thus the energy relation holds at the assigned label. As above \(|il|\le10S\), so the indices are within \(Z_M\) and the offset change divided by \(h^2\) is at most \(20S\). This places the destination inside \(\mathcal D_M\). All such terms occur in (R6), with the conjugate orientation on reversal. There are no missing exterior outputs of this type.

Combining these bounds, for each tolerance we may first take \(S\) large, then \(M\) large, and finally \(N\to\infty\). By (R9) and (R14), with probability tending to one we obtain for **every** \(\omega\in I\) a fiber and a vector \(z\) with \(\|z\|\le1,\ \|Wz\|\ge10^{-4}\) and arbitrarily small weighted residual. More precisely the residual norm is at most
\[
                10^{10}(S^{-1/8}+S/M)+o(1)
\]
in probability at each such fixed \(S,M\), uniformly in \(\omega\).

It remains to undo the weights. The actual TE pencil on the two vector components at energy \(1+h^2\omega\) is \(h^{-2}(DD^*-(1+h^2\omega)\rho)\) in the notation of NOTES.md. Split into parallel and perpendicular components as in its §3. The perpendicular block is negative invertible with inverse norm \(\le2h^2\) eventually on (R2), and the off-diagonal blocks have norms \(\le2\|Q\|_\infty\). The Schur complement \(H_p\) on the parallel component therefore satisfies
\[
            T_p:=W H_p W
                 =W(d-\omega+U_{\rm E}(P))W+o(1)
\]
in operator norm on the events (R2), since \(h^2\|Q\|_\infty^2=o(1)\). In particular \(\|T_p\|\le 2\cdot10^9\) eventually by (R5) at 1. Fix the cutoff \(S_0=10^{96}\), **independent** of the desired accuracy. On \(J\ge S_0\) the compression of \(T_p\) has inverse norm at most two, since its diagonal reference \((d-\omega)/J\) has modulus at least .99 there and the remaining terms are bounded by (R5) and the \(o(1)\).

If \(\|T_p z\|\le r_0\), subtract from \(z\) the high-block inverse applied to the high part of \(T_p z\), with zero extension. The resulting \(z'\) satisfies
\[
 \|z'-z\|\le2r_0,\qquad
 {\bf1}_{\{J\ge S_0\}}T_p z'=0,\qquad
 \|H_p Wz'\|\le\sqrt{S_0}(1+2\|T_p\|)r_0 .
\]
The last equation holds coordinatewise and shows \(Wz'\in D(d)\), since \(H_p-d\) is bounded at each \(N\). Also \(\|Wz'\|\ge10^{-4}-2r_0\). Complete \(Wz'\) by solving the perpendicular equation exactly. This produces a physical vector of at least that norm with the displayed residual bound for the scaled vector pencil. The mass conjugation of NOTES.md §2 changes the ratio by at most \(1/\inf\rho\le2\) after undoing the factor \(h^{-2}\). A possible added zero of \(TT^*\) is far from these energies. The tolerance \(r_0\) can be made arbitrarily small with probability tending to one as above. This proves (R1).

## 7. Scope and diagnostic tests

**Refuted.** A version of (R12) relying on exact orthogonality of all different exponent vectors under fourth-root phases would be incorrect. For example take the step \(i=1,l=2\) at vertex zero and follow it by a shared return to vertex zero (lag \(-3\) relative to the opposite vertex). Repeat this pattern four times. The total exponents on vertices \(0,1,2,3\) are \((-4,4,4,-4)\), so the character is constant on fourth roots. The displacement is \(4(v_0+v_3-v_1-v_2)\), nonzero by the product formula and the rounding bound. This is why the two variants are separated. The assertion about the physical gap is for the two specified random ensembles and the deterministic sequences extracted from them. With both the original nearest rounding and the original fixed four-phase prescription, the TE spectrum of that specific medium is left open. In [discrete.md](discrete.md) I prove that even (R9) itself fails with the original nearest rounding and independent uniform fourth roots. The proof exhibits a nonvanishing contribution of degree eight after summing the paths and gives a criterion for independent identically distributed mean-zero phases. A different, deterministic obstruction for finer rounding is in [rotation.md](rotation.md). For the corrected transfer with prescribed phases on the original grid see [clipping.md](clipping.md).

**Numerical.** [raw_flow.py](scripts/raw_flow.py) checks the single-offset change of inertia, the residual comparison and the other projections for small rounded polygons with a finite sample of five offsets, as well as row, harmonic and high-block estimates ([output](output/raw_flow.txt)). [raw_paths.py](scripts/raw_paths.py) tests (R6), (R10)–(R13) for path expansions through degree three with a finite step set, and checks complex phases in the product on all 512 sign vectors of a small block example ([output](output/raw_paths.txt)). An initial test of the loose rounding error bound with \(Z_N=10^4N^{1/20}\) failed for \(h\) around \(10^{-21}\). It is used here only as \(N\to\infty\), where \(Z_N^3h\) tends to zero. The recorded rounding comparison runs from \(10^{-90}\) to \(10^{-30}\). The tests supply no assumption of a gap in the small polygons.

