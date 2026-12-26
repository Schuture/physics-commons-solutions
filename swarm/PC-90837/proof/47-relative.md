# XLVII. Relative estimates in the checkerboard approximation

**Proved.** Use XXVI at fixed spin, on even rings. We need polynomially many steps for quantities as small as \(e^{-C n}\). We prove the requisite estimates by comparing ordered words. The number of steps is used quantitatively in XXV and XXVIII, so an unspecified Trotter limit would be inadequate.

Use an integer \(R\to\infty\), with
\[
 4\le n\le C R,\qquad c_*\le T\le C R^2,\qquad
                J=R^{12},\quad \tau=T/J,\quad c_*>0
\]
for fixed constants. A superscript \(J\) denotes the checkerboard approximation and \(Z=Z(n,T;0)\). Write \(Z_I\) for any sum of the unnormalized spatial-flux Fourier coefficients of \(Z(n,T;\phi)\) over a set \(I\) of integer charges. All these coefficients are nonnegative, by XLI.2. Uniformly in \(I\),
\[
 \left|Z_I^J-Z_I\right|
        \le O(R^{-4})\, Z_I+e^{-R^3} Z .                    \tag{XLVII.1}
\]
The same holds with each coefficient weighted by the square of the charge (using the weighted \(Z_I\) in the first term and the original unweighted \(Z\) in the second). In particular \(Z^J/Z=1+O(R^{-4})\).

On the \(m=2bJ\) bits of \(K\), let \(X_i\) change bit \(i\) from 0 to 1, giving zero if full. For even \(a\) with \(2\le a\le n-2\),
\[
 \frac{\operatorname{tr}(X_i K^{a/2} X_i^T K^{(n-a)/2})}{Z^J}
      \ \le\ R^{C'}\max_{l=a-1,a,a+1} c_{n,T}(l)+e^{-R^3} ,    \tag{XLVII.2}
\]
where \(c_{n,T}(l)=|\langle S^z_0 S^z_l\rangle_{n,T}|\) is the ordinary equal-time correlation. The positive exponent \(C'\) may depend on the fixed parameters. These estimates only concern large \(R\).

## XLVII.1 Counting the ties in time

Work in signed coordinates and take the scalar \(e^{-n T S^2}\) outside both sums. Write
\(P_e=S^2-\mathbf S_x\cdot\mathbf S_{x+1}\)
in these coordinates, without rotation. This has nonnegative entries. In the unrestricted strand space it can be computed on the symmetric subspace by \(\frac12\sum_{a,c} B_{a,c}\) with the signed \(B\)'s of XXVI. This unrestricted sum preserves the physical space.

The coefficient of \(\tau^h\) without the scalar in (XXVI.1), in the physical basis, is bounded entrywise by
\[
                 C_b^{h-1} P_e^h\quad (1\le h\le b),
            \qquad C_b=\max(2,b^4).
\]
At \(h=1\) there is equality by compression. For larger \(h\), expand in subsets of the paired strands. Their products of \(B\)'s each occur in the unrestricted \(h\)-th power above before the common compression, with all entries nonnegative. The isometry and its transpose have nonnegative entries too. The coefficient ratio for a single ordered word costs \(b^h\le C_b^{h-1}\), and one can take distinct words for distinct subsets. The zeroth coefficient is identity. At a seam with flux the same comparisons hold for each net count of transfers by recording the change of occupation on the endpoint, since the conjugations telescope. In the whole trace group by the net count at the seam.

Expand in words of total degree \(h\), in the fixed chronological order of the two layers, using some fixed order on disjoint gates. Terms with \(h\) distinct time steps give exactly the continuous word sum of degree \(h\) multiplied by
\(\prod_{j=0}^{h-1}(1-j/J)\)
for \(h\le J\). Here the continuous coefficient is \(T^h/h!\), and the comparison holds for each charge. For an upper bound replace each gate coefficient of degree \(p>0\) by the power bound. For a specified ordered word of \(h>0\) elementary bonds, \(s\) distinct time steps give at most \(\binom Js\binom{h-1}{s-1}\) choices of assignments. Indeed on each step the word must respect the layer order, and all identical letters from a single gate are grouped. The penalty is at most \(C_b^{h-s}\). Consequently the upper ratio to the continuous coefficient is at most
\[
      \frac{h!}{J^h}\sum_{s=1}^{\min(h,J)}
                 \binom Js\binom{h-1}{s-1} C_b^{h-s}
                  \ \le\ (1+C_b h/J)^{h-1}.                 \tag{XLVII.3}
\]
Use \(\binom Js\le J^s/s!,\ h!/s!\le h^{h-s}\). Through \(h=R^4\) the lower and upper ratios are both \(1+O(R^{-4})\), by the sum of \(j/J\) and the exponential bound.

At degree \(h>R^4\), even including a weight \(h^2\) to bound the squared charge, both sums are at most
\[
   (b+1)^n (1+h)^2
         \left[C_b' nT(1/h+C_b/J)\right]^h
\]
before the common scalar. Indeed sum absolute entries of the traces at zero flux, use the operator norm bound on the \(P_e\)'s and \(h!\ge(h/e)^h\) by integrating log. The bracket is \(O(1/R)\). The tails are \(o(e^{-2R^3})\), whereas \(Z\) before the scalar is at least one by positivity of the expansion. This proves (XLVII.1).

## XLVII.2 Two marks on equal time slices

The two copies of the single-bit operator in (XLVII.2) are on the same bit of the same type of cut \(E\) of XXVI. Opening the spatial trace therefore changes \(E E^T\) into \(E X_i E^T\) and \(E X_i^T E^T\) on two even bonds a distance \(a\) apart. In time the two modifications are on the *same* even layer, each replacing just one physical gate. On one paired strand the changed realigned gate is \(R_0^{1/2} X_i R_0^{1/2}\) or the transposed version, where \(R_0=\psi\psi^T+c1\) as in XXVI, with the bit operator extended by identity on its partner. The other pairs are unchanged. All entries stay nonnegative. Under the inverse realignment, the difference between row and column occupations in space is exactly the change of *total* occupation in time. Indeed in the notation of XXVI this difference is \(a'+1-d'-(1-b'+e')=a'+b'-d'-e'\). Thus, apart from the scalar, the two changed physical gates have uniformly bounded nonnegative entries and change the pair occupation by \(+1\) and \(-1\). This calculation remains valid with on-site symmetrizers because they preserve the group occupations.

Write \(U_i\) for the nonnegative one-site ladder matrix **adding** one unit of down occupation (with the usual spin matrix elements), and \(U_i^T\) for its transpose. On a bond \(e=(x,y)\) the modified gate adding a unit is bounded entrywise, after removing the usual scalar, by
\[
                  C_b''(1+P_e)^b(U_x+U_y).
\]
Indeed for any possible change one may add a unit at an endpoint with room, then reach the target using at most \(b\) exchanges on this bond. All those moves have positive entries bounded below at fixed \(b\). Thus every allowed entry has a fixed positive majorant after increasing the constant. Use the transposed ladders in the same formula for the opposite change. Boundedness of the modified gate follows directly from the two-dimensional strand matrices with \(0<c\le1\) and the fixed finite compression.

The marks are disjoint. Use cyclicity so that these two modified gates, placed last among the disjoint gates of their layer, give the two ladder operators at an end of the time word, preceded by at most \(2b\) additional \(P_e\)'s on that side of the word. The remaining ordinary gates, of total degree \(h\), still satisfy the **upper** word count of (XLVII.3), allowing the omission of two gates. One may start the chronological list at an odd layer and end with this even layer. The additional powers can be sorted in one fixed order at the cut. Thus at \(h\le R^4\) the result is bounded by the corresponding continuous trace with just the two ladder insertions, up to a polynomial factor. In detail for \(p\le2b\) additional letters, replacing \(T^h/h!\) by the continuous coefficient \(T^{h+p}/(h+p)!\) costs at most \(((h+2b)/T)^p\) in the bound. The number of choices of additional powers and positions on the marked bonds depends only on \(b\). All enlarged words occur in the continuous expansion with those insertions. At \(h>R^4\) bound the marked gates by their fixed norms and use the same tail estimate. The continuous two-ladder trace divided by \(Z\) is \(2 c_{n,T}(l)\) with \(l=a,a\pm1\), by rotations and the Marshall signs. With (XLVII.1) this proves (XLVII.2).

We also record a short comparison allowing a one-site change of separation at polynomial cost. For \(j\) and \(j+1\) both different from the first site,
\[
                 c_{n,T}(j)\le R^{C'}c_{n,T}(j+1)+e^{-R^3}    \tag{XLVII.4}
\]
and the reverse inequality holds with the same convention. Indeed for \(e=(j,j+1)\),
\[
            U_j\le_{\rm entries}
                   C_b'''(P_e U_{j+1}+U_{j+1}P_e).
\]
When \(j+1\) has room, add there and move one unit to \(j\). When it is full, move one to \(j\) first. This is a valid path whenever the desired move is possible, with a uniform positive entry at fixed spin. The other insertion commutes with this bond. Apply the same word estimate to the one additional letter, now in the continuous trace, at either end by cyclicity. Exchange endpoints for the reverse bound. At zero temperature one can instead use
\[
   c_{n,\infty}(j)\le C_S n c_{n,\infty}(j+1)                 \tag{XLVII.5}
\]
and the reverse bound, where \(\infty\) denotes the unique ground vector. Indeed majorize \(P_e\) entrywise by \(\sum P_{e'}\), acting directly on the signed ground vector at one end or the other with eigenvalue \(nS^2-E_0(n)\). The signs of both ground vectors agree.

**Numerical.** `diagnostics/relative.py` checks gate powers, word counts, matrix order, the single-bit marks in both orientations and the spatial formula against the temporal one. It also samples Fourier ratios at increasing numbers of steps. The finite Fourier grid there is used only for a numerical comparison.
