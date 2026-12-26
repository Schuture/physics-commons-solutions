# The obstruction for many nearly antipodal gratings

**Proved.** This part strengthens the bounded-mode obstruction in a different direction. It treats the scaling of the proposed many-grating mechanism, with no bound on the number of modes. It applies when the Fourier support and the gap center obey the hypotheses below. It does not assume separation. Section references to the main notes are to `NOTES.md`.

## 1. Theorem and units

**Theorem 3 (proved).** Consider any gap, of width \(w\) in relative units, in the two-dimensional problem. Let \(b=1+\delta\widehat V(0)\). Use scaled reciprocal coordinates
\[
        q=q_{\rm original}/\sqrt{b\lambda_{\rm mid}},\qquad
        a_q=-\delta\widehat V(q_{\rm original})/b
        \quad(q\ne0),\qquad a_0=0.
\]
Let \(0<h\le1\). Suppose
* \(a_q\ne0\) implies \(\big||q|-2\big|\le h^2\).
* On **every arc of directions of length \(h\) radians** the sum of the \(|a_q|\) with those directions is at most \(h^2\).

Then, for \(0<\delta\le1/2\), uniformly in the lattice, its size and the phases,
\[
             w\ \le\ 3\cdot10^8\, h^3\log_2(2/h).                 \tag{S1}
\]
In particular \(h=C\delta^{2/3}\) with fixed \(C\) gives \(O_C(\delta^2\log(1/\delta))\). For example, if the radial error is at most \(A\delta^{4/3}\), the angular separation at least \(c\delta^{2/3}\), and each \(|a_q|\le B\delta^{4/3}\), take \(C\ge\max(1,\sqrt A, 2B/c,\sqrt{2B})\), requiring \(C\delta^{2/3}\le1\). The number in an arc is at most \(1+C/c\). Thus the obstruction applies to the usual roughly \(\delta^{-2/3}\) evenly spread Fourier gratings with coefficients of order \(\delta^{1/3}\) in \(V\), tested at the proposed backscattering radius. Even within the two bullet assumptions there can be arbitrarily many atoms if appropriately weighted. The assumptions concern the actual support. Nonlinear clipping of a grating sum can introduce other frequencies.

The proof uses an angular winding forced by the free disk of momenta, and the fact that a scattering by a vector of length 2 preserves the *unoriented* direction of two momenta exactly on the unit circle. Using just a two-wave truncation would miss the winding constraint.

## 2. Winding lemma (proved)

On a translate \(k+\Lambda\) of a full rank reciprocal lattice in the plane use \(\ell^2\) coordinates indexed by \(\xi\in\Lambda\), writing \(p=k+\xi\). Put \(D_p=|p|^2-1\), a multiplication operator. Suppose
\[
               F(k)=D+T(k),\qquad T=T^*,
\]
where \(T\) is continuous in the matrix entries, covariant under relabeling by \(k\mapsto k+\xi'\), and \(T_{pp'}\) vanishes unless both \(\big|D_p\big|,\big|D_{p'}\big|\le 1/4\). On compact sets of \(k\), this is a perturbation on a common finite set of coordinates. Suppose \(\operatorname{dist}(0,\sigma(F(k)))\ge g>0\) for all \(k\). Let \(U\) be diagonal with entries
\[
 U_p=(p_1+i p_2)^2/|p|^2\qquad (p\ne0),
\]
and use \(U_0=1\). Then
\[
              2g\le\sup_{k\notin\Lambda}\|[T(k),U]\|.            \tag{S2}
\]

*Proof.* Let \(P(k)\) be the negative projection of \(F(k)\). It is finite rank, covariant, and continuous since locally one can restrict to finitely many coordinates containing the perturbation and the negative disk, and since the gap separates the negative eigenvalues. For example a contour integral of the finite matrix resolvent enclosing the negative part gives the projection by diagonalization. For \(k\notin\Lambda\) form
\[
                    Z(k)=\det(I-P+PUP).
\]
Take any finite set containing the range of \(P\) in its coordinate span. Adding identity coordinates does not change the determinant. It is continuous and periodic off the lattice, by relabeling. If the compression \(PUP\) on \({\rm ran}\,P\) has a kernel then some unit \(f=Pf\) satisfies \(PUf=0\). In that case
\[
     2g\le \langle Uf,FUf\rangle-\langle f,Ff\rangle
                    \le\|[F,U]\|=\|[T,U]\|.
\]
The first inequality follows by the two spectral subspaces. If the right side of (S2) were less than \(2g\), this argument would give no kernel and also a uniform lower bound on the smallest singular value of the compression. Indeed on a fixed compact set of \(k\)'s, the norm of \(F\) restricted to the negative subspace is bounded by a constant \(M\) and the same difference for any unit \(f=Pf\) is at least \(2g-(M+g)\|PUf\|^2\).

Near \(k=0\) the coordinate \(\xi=0\) is a decoupled negative eigenvector, so \(Z(k)=U_k Z_1(k)\), where \(Z_1\) on the remaining coordinates extends continuously across zero and is nonzero there by the uniform lower bound. A small positively oriented loop around zero has winding 2 under \(Z\). On the other hand the boundary of a fundamental parallelogram centered at zero has winding 0, since opposite sides give the same values in reversed order. These windings must agree if \(Z\) has no zero on the intervening annulus. Explicitly, normalize by the modulus and radially interpolate between the loops. The total change of argument divided by \(2\pi\) is an integer for each loop. It is continuous under this interpolation, as seen by subdividing finely enough that the ratios along the subarcs stay within distance 1 of 1 and taking their continuous principal arguments. This is the contradiction proving (S2).

## 3. Counting and elimination (proved)

For \(h>1/512\) the estimate (S1) holds by \(w\le1\), since \(h^3\log_2(2/h)\) is increasing on \((0,1]\). Assume \(h\le1/512\). All Fourier supports are finite for any one lattice. With \(p\in k+\Lambda\), define \(W_{pp'}=a_{p-p'}\). The scaled operator on a fiber is \(H(k)=D+W\). The residual estimate in §1.1 of the main notes and scaling by \(\sqrt{b\lambda_{\rm mid}}\) give
\[
              \|H(k)f\|\ge d\|f\|,\qquad
              d=\frac{1-\delta}{2b} w\ge w/6.                     \tag{S3}
\]
Indeed on physical space the equation at the midpoint becomes \((-\Delta-1+\sum a_q e^{iqx})u=0\) after division by \(b\lambda_{\rm mid}\). Apply the residual inequality to expanding cutoffs times each finite sum of plane waves of momenta \(k+\xi\). Orthogonality in the cell gives (S3) for finitely supported \(f\), then for the diagonal domain by truncation. Self-adjointness follows from boundedness and symmetry of \(W\), so \(\|H(k)^{-1}\|\le1/d\). This uses no uniform band-count estimate or genericity in \(k\).

Write \(s_p=\min(1,\sqrt{|D_p|})\). Two geometric estimates will be used,
\[
 \begin{split}
   \sum_{q:\ s_{p-q}\le t}|a_q| &\le 16 ht\qquad(t\ge h),\\
   |U_p-U_{p-q}| &\le 6(s_p+s_{p-q}+h)\qquad(a_q\ne0).
 \end{split}                                                     \tag{S4}
\]
For the first, if \(t\ge1/2\) use total mass at most \(7h\) by arc covering. Otherwise a contributing \(q\) implies \(|p|>.8\), and, with \(\hat q=q/|q|\),
\[
        \big||p-2\hat q|^2-1\big|
        \le t^2+2\sqrt{1+t^2}h^2+h^4\le4t^2.
\]
So the cosine of the angle from \(p\) lies in an interval of length at most \(8t^2/(4|p|)\le 2.5t^2\). By the elementary cosine bound in (21) of the main notes (mass at most the square root of half the interval length), this selects at most two arcs of total length at most \(8t\). Cover them by at most \(8t/h+2\) arcs of length \(h\).
For the second, if one \(s\ge1/2\) it is immediate. Otherwise with \(p'=p-q\),
\[
       |p+p'|^2=2D_p+2D_{p'}+4-|q|^2
              \le2s_p^2+2s_{p'}^2+4h^2.
\]
The difference of the squares of the two unit phases is bounded by \(2|p+p'|/\sqrt{|p||p'|}\) as one sees by factoring out the sum of the two unit phases and expanding its squared modulus. Since both lengths exceed \(\sqrt{3}/2\), this proves (S4).

Set \(r=128h\le1/4\). Take a real continuous diagonal multiplier \(\chi\in[0,1]\) equal to 1 for \(s_p\le r\), 0 for \(s_p\ge2r\), with linear interpolation. Define \(S=(1-\chi^2)/D\), set to zero where the numerator vanishes. Thus \(\|S\|\le r^{-2}\). With absolute row sums, (S4) gives
\[
 \begin{split}
   \sup_p\sum_{p'}|W_{pp'}|\chi_{p'}&\le A:=32hr,\\
   \sup_p\sum_{p'}|W_{pp'} S_{p'}|&\le L:=64h/r=1/2,\\
   \sup_p\sum_{p'}|W_{pp'} S_{p'}|s_{p'}&\le B:=32h\log_2(2/r).
 \end{split}                                                     \tag{S5}
\]
For the last two, group \(s_{p'}\ge r\) by \(2^j r\le s_{p'}<2^{j+1}r\), \(j\ge0\). The mass is at most \(32h\,2^j r\) per group and \(|S|\le s^{-2}\). The number of groups is at most \(1+\log_2(1/r)\).

Put
\[
      C=(1+WS)^{-1} W,\qquad T=\chi C\chi,\qquad F=D+T.
\]
To justify the inverse in \(\ell^2\), the series \(C=\sum_{j\ge0}(-WS)^j W\) converges in absolute row sums by (S5) and total mass, and also in column sums since each term is self-adjoint. Thus it converges in operator norm by Cauchy-Schwarz applied row by row. Then \(I-CS\) is a two-sided bounded inverse of \(I+WS\), by multiplication using \(C=W-WSC=W-CSW\). This also proves the required entry continuity of \(T\) by uniform convergence of continuous terms. Covariance and the support restriction for (S2) hold. The exact inverse identity is
\[
                        F^{-1}=\chi H(k)^{-1}\chi+ S.            \tag{S6}
\]
Indeed \(D+C\chi^2=(1+WS)^{-1}(D+W)\) since \(SD=1-\chi^2\). Multiplying \(F\) times the right side of (S6) therefore gives
\(\chi(I-CS)\chi+1-\chi^2+\chi C\chi S=I\). Both terms on the right of (S6) take values in the diagonal domain since \(\chi\) has finite support and \(DS\) is bounded. Self-adjointness finishes the verification.

The row sum of \(T\) is at most \(A/(1-L)=64hr=r^2/2\), which also bounds the operator norm. There is some fiber containing a momentum with \(|p|=1\), since \(k\) varies freely. Testing on its coordinate gives \(\operatorname{dist}(0,\sigma(F))\le r^2/2\) there. But (S6) shows every fiber has distance at least \((1/d+1/r^2)^{-1}\). Hence \(d\le r^2\) and the uniform gap parameter \(g\) in (S2) can be taken equal to \(d/2\).

## 4. Summing angular motion (proved)

In the term \(\chi(-WS)^{n-1} W\chi\) there are \(n\ge1\) scattering steps \(p_0,\ldots,p_n\). Along any path of nonzero weight, (S4) and telescoping give
\[
      |U_{p_0}-U_{p_n}|\le6(4r+nh+2\sum_{j=1}^{n-1}s_{p_j}).
\]
In an absolute row sum the total weight is at most \(A L^{n-1}\). With an inserted \(s_{p_j}\) for a specified intermediate point the bound becomes \(A B L^{n-2}\), by applying (S5) at that step. Summing yields
\[
 \|[T,U]\|\le6A\left(\frac{4r}{1-L}
          +\frac{h}{(1-L)^2}+\frac{2B}{(1-L)^2}\right)
          \le 4\cdot10^7 h^3\log_2(2/h).
\]
The absolute entries of the commutator are symmetric since \(T\) is self-adjoint, so the row estimate suffices. Combine this with (S2), (S3) and \(g=d/2\) to get (S1).

**Numerical checks.** `scripts/winding.py` tests the determinant on a continuously varying covariant rank-one projection. It has winding \(2\) on the inner loop and 0 on the boundary, and a zero of winding \(-2\) in the remaining region where the commutator bound is attained. The same script checks (S4)–(S6) in small examples, including zero entries of \(D\), and the path constants. See `output/winding.txt`. All proofs here are by hand.

**Scope and gaps.** The uniform local Fourier mass condition can be much stronger than the bound on the sum of squared coefficients from the contrast. Directions with concentrated amplitudes and mixed scales of scattering remain outside (S1). The gap must be tested at the actual midpoint, so the result does not by itself control a different gap of the same medium far away in energy.

## 5. An estimate without angular density control (proved)

**Theorem 4 (proved).** In the same scaled coordinates suppose just that every nonzero coefficient satisfies either \(|q|\le t\) or \(\big||q|-2\big|\le t^2\), \(0<t\le1\). Write \(\eta=\delta\|V-\widehat V(0)\|_\infty/b\le4\delta\). Then
\[
                  w\le 9000\eta(2\sqrt\eta+t).                     \tag{S7}
\]
For example this is \(O(\delta^{3/2})\) at \(t=O(\sqrt\delta)\), even with arbitrarily many slow modes and no local Fourier mass hypothesis. It rules out a lower bound of order \(\delta^{4/3}\) for that class, while leaving room for some other powers below 2.

*Proof.* The case \(\eta=0\) is a constant medium, and \(\eta>1/64\) is trivial by \(w\le 1\). Let \(r=2\sqrt\eta\le1/4\) and define \(\chi,S\) using this \(r\). The fiber multiplier \(W\) has norm at most \(\eta\), by the cell \(L^2\) norm of multiplication. Thus \(\|WS\|\le 1/4\), so \(C=(1+WS)^{-1}W\) is well defined by its norm series, with \(\|C\|\le4\eta/3\). The proof of (S6) applies verbatim. Since \(\|T\|\le4\eta/3<r^2/2\), again \(d\le r^2\) and (S2) applies with \(g=d/2\).

The geometric part of (S4) holds with \(t\) in place of \(h\) for all allowed edges. For the short edges use \(2|p-p'|/\sqrt{|p||p'|}\) when both \(s\)'s are less than \(1/2\). We need the following operator version of this entry restriction. If a block of a matrix \(M\) between coordinate subspaces has entries zero for \(|U_p-U_{p'}|>\epsilon\), the commutator on the block has norm at most \(8\epsilon\) times the norm of the block. For each real component of \(U\) round down to multiples of \(\epsilon>0\). The commutator with the rounding error costs at most \(2\epsilon\|M\|\). For the rounded multiplier, only the two adjacent block diagonals can contribute. Each block diagonal of \(M\) has norm at most \(\|M\|\) by orthogonality, and the differences of rounded values on them are \(\pm\epsilon\). This proves the claim, including the two real components by addition.

Set \(J=\chi(I-CS)\). Multiplication of the inverse identities gives
\[
                 [T,U]=J[W,U]J^*.
\]
Let \(\Pi_0\) select \(s_p\le 2r\), and for \(j\ge1\) let \(\Pi_j\) select \(2^j r<s_p\le 2^{j+1}r\). Put \(v_j=2^{j+1}r,\ m_j=\|J\Pi_j\|\). Then
\[
    m_0\le 4/3,\qquad m_j\le 4^{-j}/3\ (j\ge1),\qquad
    \sum m_j\le2,\qquad\sum v_j m_j\le4r.
\]
This uses \(\chi\Pi_j=0\) for \(j\ge1\) and \(\|S\Pi_j\|\le(2^jr)^{-2}\) there. Insert these partitions on both sides of \([W,U]\) and apply the block estimate with \(\epsilon=6(v_i+v_j+t)\). The result is
\[
             \|[T,U]\|\le48\eta\sum_{i,j}m_i m_j(v_i+v_j+t)
                           \le1500\eta(r+t).
\]
Now (S2) and (S3) yield (S7). Numerical checks of this extension are in `scripts/shell_norm.py` and `output/shell_norm.txt`.
