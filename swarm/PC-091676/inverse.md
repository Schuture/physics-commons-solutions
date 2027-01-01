# Which log normings can produce the measured launch?

**Status. Proof.** Under a logarithmic condition on the global poles the joint law in the launch recipe is necessary and sufficient. This gives a deterministic inverse characterization. It allows completely dependent phases, deterministic placements, a continuous scattering component and even extra eigenvalues within the energy budget. The necessity concerns the limiting **joint measure** of spectral points and real log normings. It does not identify the phases, the matching between two lists or the subleading shifts.

## 1. Hypotheses and result

Use the bounded subcritical target of [transfer.md](transfer.md), with energy per \(L\) equal to \(E_*=4\int\eta m\,dA\), and \(V=Gm,\ \Phi_U=G F_0(U)\). Let \(q_L\) be any sequence of square-integrable fields with
\[
      \limsup L^{-1}\int|q_L|^2\le E_* .
\]
On each full line select a list of **distinct simple eigenvalues** \(z_i\) in a fixed compact \(D\Subset\mathbb H\), not necessarily all the eigenvalues. Suppose
\[
 \mu_L=L^{-1}\sum_i\delta_{z_i}\ \Longrightarrow\ m\,dA,\qquad
 \lim_{R\to\infty}\limsup_{L\to\infty}
 \frac1L\#\left\{i:\ \frac1L\sum_{j\ne i}(G(z_i,z_j)-R)_+>\epsilon\right\}=0
                    \quad(\epsilon>0).                                 \tag{I1}
\]
The second condition excludes a nonnegligible fraction of poles with an extensive excess of near-neighbor logarithms. One sufficient test is convergence of the off-diagonal Green energy divided by \(L^2\) to \(\int mGm\). Indeed the energy with \(G\) truncated at \(R\) converges by continuity and \(O(L)\) diagonal terms cost \(O(R/L)\) after scaling. Apply Markov to the difference, then monotone convergence.

Use the normalized Jost columns \(l,r\) of [transfer.md §1](transfer.md) at launch. Define \(b_i\) and \(Y_i\) by
\[
     l(x,z_i)=-b_i e^{2iz_i x}r(x,z_i),\qquad
     Y_i=\frac{\log|b_i|}{2\eta_i L}.
\]
The vanishing determinant, nonzero columns and spatial equations give such a unique nonzero \(b_i\), independent of \(x\). Write \(h_U(z)=U-(\Phi_U(z)-V(z)/2)/\eta\).

**Theorem.** The following conditions are equivalent.

1. The scalar spectra of the nested launch cuts in [prefix.md (Y1)](prefix.md) converge as specified there.
2. The measured spectra and intensities converge on every macroscopic interval and at every bounded slow time as in [transfer.md (R3)–(R4)](transfer.md), including the indicated limits for bounded varying parameters.
3. The empirical global scattering data obey
\[
   \boxed{\quad L^{-1}\sum_i\delta_{(z_i,Y_i)}
           \ \Longrightarrow\ 
        [(z,U)\mapsto(z,h_U(z))]_\#\big[f_0(U,z)\,dA(z)\,dU\big].\quad} \tag{I2}
\]

The arrow denotes weak convergence of finite measures, with no prior bound on the \(Y_i\). Both implications between 1 and 2 follow from [prefix.md](prefix.md) and restriction to \(T=0\). We prove \(3\Rightarrow 2\) and \(2\Rightarrow 3\). For the latter we may invoke the column conclusions of the one-ended theorem even when condition 2 is taken to concern only bounded-interval observations.

## 2. Two estimates independent of placements

First, the full transmission satisfies \(-L^{-1}\log|a_\infty|\to V\) locally in \(L^1\) and the energy divided by \(L\) tends to \(E_*\). Indeed division by the selected finite Blaschke product leaves a bounded analytic function of modulus at most one. This follows by division one factor at a time using the disk Schwarz lemma. The product's negative scaled log tends to \(V\) locally in \(L^1\) by continuity of \(G(\cdot,w)\) into that space. Apply the budget (R5) and compactness of [transfer.md §§2–3](transfer.md) to the nonnegative superharmonic remainder. On every fixed horizontal strip strictly above \(D\) the product alone uses the full limiting integral budget, by (R6) and (I1). Thus energy converges and any subsequential remainder vanishes there. The minimum principle gives zero throughout.

Second, choose a sequence \(R_L\to\infty\) sufficiently slowly and remove \(o(L)\) exceptional **rows** so that for every remaining \(i\)
\[
             L^{-1}\sum_{j\ne i}(G(z_i,z_j)-R_L)_+=o(1)               \tag{I3}
\]
uniformly. For each of finitely many given subsets of the labels whose scaled counting measures converge weakly to \(p\,dA\), also require
\[
   \sup_{z\in D}\left|L^{-1}\sum_{j\ {\rm in\ subset}}
                      \min(G(z,z_j),R_L)-Gp(z)\right|=o(1).            \tag{I4}
\]
To choose the sequence, take successively \(\epsilon=1/k\), then increasing fixed truncations large enough that the exceptional fractions in (I1) are eventually below \(2/k\). For each truncation the truncated integrals converge uniformly by a finite net and continuity, and the limiting truncation error tends uniformly to zero since \(0\le p\le m\) is bounded. Increase the lower thresholds for \(L\) so \(R_L=o(L)\). This proves both statements. Hence each untruncated row sum over a subset, omitting the self term, divided by \(L\), tends uniformly on good rows to \(Gp(z_i)\). Distances from a good pole to any other selected pole are at least \(\exp[-o(L)]\), by (I3) and compactness in the open half-plane. Here and below this type of bound means uniform subexponential loss. Exceptional rows remain in the sums.

## 3. From global normings to cut-field spectra

Fix a rational launch cut \(x=LU\). Give a pole sign \(+\) if \(Y_i<h_U(z_i)\) and sign \(-\) otherwise. The proposed limiting measure gives zero mass to equality since \(h_U\) has strictly positive spatial derivative. By (I2) the two scaled pole measures converge to \(F_0(U)\,dA\) and \((m-F_0(U))\,dA\). Apply (I3)–(I4) to these subsets. Put
\[
       \beta_i(z)=\frac{z-z_i}{z-\bar z_i},\qquad
       B_\pm=\prod_{i:\pm}\beta_i,\qquad
       E=(l/B_+,r/B_-).
\]
As in the residue identity in the paper, at a selected pole only the corresponding column has a possible pole. Its residue equals \(c_i\) times the other column evaluated there. In modulus,
\[
 |c_i|=2\eta_i\exp\left[-s_i
       \left(2\eta_i L(U-Y_i)-\sum_{j\ne i}s_jG(z_i,z_j)\right)\right],
       \qquad s_i=\pm1 .
\]
This follows immediately from the definition of \(b_i\) and \(\beta_i'(z_i)=1/(2i\eta_i)\), with the imaginary unit in that denominator. The signed row sum divided by \(L\) is \(2\Phi_U(z_i)-V(z_i)+o(1)\) uniformly on good rows. Thus on good rows \(\log(|c_i|/(2\eta_i))=-2\eta_i L|h_U(z_i)-Y_i|+o(L)\).

Fix \(\delta>0\). Let \(J\) consist of the exceptional rows and all rows with \(|h_U(z_i)-Y_i|\le\delta\). Then \(\limsup |J|/L\le C\delta\) since the limiting pushforward has bounded density in \(Y\), and its boundaries have zero mass. The unchanged residue identity at every remaining pole holds for the matrix \(W=B_J E\), with \(B_J=\prod_{i\in J}\beta_i\). The other poles have been canceled. On the remaining list \(|c_i|\le e^{-c_\delta L}\) for large \(L\).

Here is a bound which needs no reflectionless representation. Let \(M_L\) be the largest norm of a **regular opposite column** of \(W\) at a remaining pole, or zero for an empty list. Subtract from each column its remaining simple principal parts. The analytic columns left over have sup norm at most
\[
                         1+C L e^{-c_\delta L} M_L .
\]
Indeed for fixed \(L\), near the real line and at infinity in the upper half-plane the moduli of the finite products tend uniformly to one. The initial columns have norms at most one, and each subtracted residue has norm at most \(e^{-c_\delta L}M_L\) with height bounded below. Apply the maximum principle first on truncated half-disks bounded away from the real line, then take limits. Evaluating a regular column at a pole and adding its principal parts back costs at most a further \(C L e^{-c_\delta L+o(L)}M_L\) by the good-row separation. Thus \(M_L\le 2\) eventually. On any fixed compact the \(L^1\) norms of \(\log^+\) of the two column norms of \(W\) tend to zero, by the preceding estimate and the uniform local area integrability of \(1/|z-z_i|\).

For instance \(-L^{-1}\log\|l\|\) is at least
\[
      \frac1L\sum_{i:+}G(\cdot,z_i)
      -\frac1L\sum_{i\in J}G(\cdot,z_i)
      -\frac1L\log^+\|W e_1\| .
\]
The first term tends to \(\Phi_U\) in local \(L^1\), and the second has limiting upper bound \(C_D'\delta\) in that norm on any specified compact. The analogous estimate for \(r\) uses \(V-\Phi_U\). Send \(\delta\) to zero. By the determinant and §2 these are matching limits, proving (R2). The [transfer theorem](transfer.md) gives condition 2.



## 4. From cut spectra back to global normings

Take any subsequence and pass to a limit \(\nu\) of the empirical joint measures on \(D\times[-\infty,\infty]\) using the compactified real line. Its spectral marginal is \(m\,dA\). At a fixed launch cut \(U\), the column and scalar log limits in (R3) are
\[
 \begin{array}{ll}
 L^{-1}\log\|l\|,\quad L^{-1}\log|l_1|\ \longrightarrow\ -\Phi_U,\\
 L^{-1}\log\|r\|,\quad L^{-1}\log|r_2|\ \longrightarrow\ -(V-\Phi_U).
 \end{array}                                                          \tag{I5}
\]
In particular the two norm logs divided by \(L\) are **at most** the corresponding right sides plus \(o(1)\) uniformly on \(D\). This follows by taking small fixed disk means, using the submean inequality, local \(L^1\) convergence and continuity of the limits. At a pole with \(Y_i<h_U(z_i)-\delta\), the exact norm ratio consequently gives
\[
     L^{-1}\log|l_1(z_i)|\le -\Phi_U(z_i)-2\eta_i\delta+o(1).            \tag{I6}
\]
At \(Y_i>h_U(z_i)+\delta\) the analogous strict loss holds for \(r_2\). Turning (I6) into a lower bound on *zero mass* requires controlling the possible reuse of the same zero by many poles.

### Interpolating exponentially small values

Here is the detailed argument. Write \(g_L=l_1\) and \(P=\Phi_U\), or \(g_L=r_2\) and \(P=V-\Phi_U\). Suppose a subset of the poles has scaled measure converging to \(\omega\) and
\[
           L^{-1}\log|g_L(z_i)|\le-P(z_i)-a
\]
on this subset for some fixed \(a>0\) eventually. We claim \(-\Delta P/(2\pi)\ge\omega\) on the open half-plane. Use (I3)–(I4) for the entire selected pole list. Discard the exceptional rows from the subset, which leaves \(\omega\) unchanged.

For all sufficiently small fixed disks \(B\) centered in \(D\), the following three properties hold once \(L\) is large.

* The diameter is less than one, the closure lies in the upper half-plane and the oscillation of \(P\) in \(B\) is less than \(a/4\).
* Uniformly for good \(z_i\in B\),
\[
           L^{-1}\sum_{j\ne i,\ z_j\in B}\log(1/|z_i-z_j|)<a/4.         \tag{I7}
\]
* The restriction of the subset measure to \(B\) converges there, since \(\omega\le m\,dA\) and the boundary circle has zero area.

To verify (I7), fix a large constant \(R\). By subtracting the row sums truncated at this fixed \(R\) from the good full row sums in §2, the limsup of the normalized excess is at most \(\sup_{z\in D}\int(G(z,w)-R)_+m(w)dA(w)\), which tends to zero. Each summand of (I7) is bounded by \((G-R)_++R+C_D\). The normalized number in a small closed disk has limsup at most its limiting mass by weak convergence. Choose \(R\) first, then the radius. These choices suffice at each center.

On \(B\) subtract from \(g_L\) the polynomial \(p_L\) interpolating its values at all the retained subset nodes in \(B\), of degree less than their number (use zero for an empty set). For each Lagrange basis polynomial the numerator is bounded by one and the reciprocal denominator by \(e^{aL/4}\) by (I7). There are \(O(L)\) summands. Therefore
\[
           \sup_B |p_L|\le O(L)e^{-L(\inf_B P+3a/4)} .
\]
The analytic function \(g_L-p_L\) vanishes at all these nodes. Its scaled log modulus still tends to \(-P\) in local \(L^1(B)\). Indeed the original logs converge in measure, and outside a set of vanishing area \(|g_L|\ge e^{-L(P+a/8)}\), exponentially larger than \(|p_L|\). Hence the new logs have the same limit in measure and the functions are not identically zero for large \(L\). They are bounded above by two in modulus. Apply the local compactness argument of [transfer.md §3(a)](transfer.md) to \(L^{-1}\log(2/|g_L-p_L|)\) on \(B\), excluding divergence by convergence in measure. This gives the asserted local \(L^1\) convergence. Apply the distributional Laplacian and test on nonnegative smooth functions supported inside \(B\). Every retained interpolation node contributes at least one zero, proving the claim locally. The disks cover \(D\) and \(\omega\) is supported on \(D\), which proves the claim globally.

### Recovering the full joint measure

Use the claim with subsets cut out by the strict inequalities in (I6) and its counterpart, taking \(\delta\downarrow0\) through values giving \(\nu\)-null boundaries. Such values exist by countability of the atoms of a finite measure on a line. The resulting inequalities of spectral measures, using \(\pi(z,Y)=z\), are
\[
 \pi_\#(\nu|_{Y<h_U(z)})\le F_0(U)\,dA,\qquad
 \pi_\#(\nu|_{Y>h_U(z)})\le (m-F_0(U))\,dA .
\]
The two measures on the right exhaust the marginal. Consequently \(F_0(U)\,dA\) is between the strict and the non-strict cumulative on the left. Apply the first inequality at \(U+\epsilon\), then send \(\epsilon\downarrow0\). Strict increase of \(h_U\) and continuity of \(F_0\) give equality for the non-strict cumulative. The same argument from below gives equality for the strict one. As \(U\to\pm\infty\) this excludes atoms at either infinite end of the compactification.

Now change variables from \(Y\) to the unique real \(U\) solving \(h_U(z)=Y\). The map and its inverse are continuous on finite coordinates. The resulting measure gives \(F_0(U)\,dA\) on each left half-line in the spatial variable, tested against arbitrary spectral sets. Such rectangles determine it uniquely. This is (I2), and the limit is independent of subsequence. The absence of mass at infinity gives ordinary weak convergence, completing the proof.

## 5. A consequence for design

**Proved.** In particular the independent pole sampling of the main theorem almost surely satisfies (I1). Here is a direct check. For fixed integer \(R\), condition on one row point. The other truncated excesses have an exponential moment uniformly bounded in that point, by bounded areal density. Their centered moment generating functions are at most \(\exp(Ct^2)\) for small \(|t|\), by Taylor expansion. Exponential Markov and a union bound give almost sure convergence of the maximum normalized row deviation from its conditional mean to zero, first for each positive rational tolerance and then simultaneously for all integers \(R\). The conditional mean is bounded by \(\sup_z\int(G(z,w)-R)_+m(w)dA(w)\), which tends to zero. Weak convergence follows by the same concentration argument on a countable dense family of continuous tests. This proof works with fresh samples at every size.

One may thus keep any successful pole sequence satisfying (I1), change the log coordinates by any rearrangement preserving (I2) in the limit, and synthesize with any phases. The resulting reflectionless waves have the same macroscopic measurements. Conversely, even a launch designed by a different method and allowed the stated radiation budget must realize this same pushforward if its scalar scan succeeds. This characterization is macroscopic. Rates, cells of shrinking slow width and actual waveform statistics still require separate estimates.

