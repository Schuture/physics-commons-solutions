# The modulus of the spin mean and the radial spectrum of a local twist

**Proved in the stated regimes.** The comparison in RESONANCE extends to the *operator modulus* of the spin mean in operator norm. The leading deficit of its mean absolute value after dephasing is \(2g/\pi\), whereas the deficit of the mean square \(1-\mathbb E\mathcal M_j\) has leading term \(\sin g\). We also verify the annulus condition of NOTES §3 in a fully kicked interacting family, including a bound uniform over the finite volumes. For ordinary bounded bonds we prove a sharp estimate down to a specified nonzero radial resolution, and an implication from the polynomial interval hypothesis in LONG_TIME to the annulus bound. No all-scale annulus hypothesis for ordinary iid disorder is assumed in the finite-resolution estimate.

## 1. The modulus law — **proved**

Use uniform \(g>0\), small, and iid uniform angles \(h_j\) as in [RESONANCE](RESONANCE.md). In finite volume or on the infinite line let
\[
 S_N=N^{-1}\sum_{n<N}\alpha^n(Z_j),\quad
 b_N(z)=N^{-1}\sum_{n<N}z^n,\quad |S_N|=(S_N^2)^{1/2}.
\]
When included, \(S_\infty\) denotes the norm time limit. Use \(w,\theta,\Omega\) from RESONANCE §A. View the neighbor signs as commuting operators \(Z_{j-1},Z_{j+1}\), with the same missing-neighbor convention. Define the positive diagonal operator
\[
     H_N=\sqrt{1-w(\theta)\big(1-|b_N(e^{2i\Omega})|^2\big)},
            \qquad H_\infty=\sqrt{1-w(\theta)} .                  \tag{V20}
\]
In operator norm we obtain
\[
       \mathbb E\sup_N \big\|\, |S_N|-H_N\big\|
                                             \le C g^{1+1/50}.    \tag{V21}
\]
The choices of averaging lengths are the following.

* For arbitrary bounded bonds independent of the fields, use \(1\le N\le\exp(g^{-1/500})\). For chains contained within radius \(\lfloor g^{-1/500}\rfloor\) of \(j\), use **all** \(N\), including infinity. These statements do not require DHH.
* In the bond version of **Theorem P** with (P1) use all \(N\) including infinity in the original two-layer model.
* For arbitrary bounded bonds satisfying (T1), use \(1\le N\le N_{\rm long}\) of (T2), or all \(N\) including infinity under the conditional input in LONG_TIME. Also use all \(N\) including infinity for the variant of **Theorem G** of SMOOTH. These last extensions use the spatial results in INTERVALS as in the indicated theorems.

In particular in the all-time cases
\[
                \mathbb E\tau|T_j|=1-2g/\pi+O(g^{1+1/50}),        \tag{V22}
\]
where \(T_j=S_\infty\). Indeed the integral of \(H_\infty\) over one uniform field period is independent of the neighbor signs and bonds. It is
\[
       \frac2\pi\int_0^{\pi/2}
         \frac{\cos g\,\sin\theta}{\sqrt{1-\cos^2g\cos^2\theta}}\,d\theta
              =\frac{2}{\pi}\arcsin(\cos g)=1-2g/\pi .
\]
For simple finite spectra (V22) is an assertion about the mean absolute longitudinal-field velocity, by (P6). It is a different moment of the time average from \(\tau T_j^2\).

### 1.1. Reduction near and away from the resonance

Let \(S_N^0\) use a period with the kick only at \(j\). The other spins are then spectators in the basis of longitudinal signs. In each sector the single-spin rotation axis has squared longitudinal component \(1-w\). A time average of the Pauli vector preserves that component and multiplies the length of its perpendicular component by \(|b_N(e^{2i\Omega})|\), by decomposition in the two eigenlines. Since the square of a Pauli vector is scalar, \(|S_N^0|=H_N\).

We give the operator estimates. For positive contractions the inequality
\[
      \|\sqrt A-\sqrt B\|\le\sqrt{\|A-B\|}
\]
follows by monotonicity of the square root. Indeed for \(t>0\) the map \(A\mapsto A(t+A)^{-1}=1-t(t+A)^{-1}\) preserves the positive order, since inversion of positive definite matrices reverses it by conjugation with a square root and diagonalization. Integrating against \(t^{-1/2}dt/\pi\) gives \(\sqrt A\) by scalar integration. The formula also applies to bounded positive matrices beyond contractions. Apply monotonicity to \(A\le B+\|A-B\|1\) and use the scalar square-root inequality in the \(B\) basis, then reverse the roles. In particular for Hermitian contractions
\[
     \|\,|A|-|B|\,\|\le\sqrt{2\|A-B\|}.                           \tag{V23}
\]
The inequalities pass to the norm closure by approximation, which also defines the absolute value there. For \(S_N\) another useful estimate is
\[
  0\le 1-|S_N|\le 1-S_N^2
       =N^{-1}\sum_{n<N}(\alpha^n Z_j-S_N)^2
       \le N^{-1}\sum_{n<N}(\alpha^n Z_j-Z_j)^2,
\]
since the last expression differs from the preceding one by the positive square \((S_N-Z_j)^2\).

Put \(w_*=\max_{\text{neighbor signs}} w(\theta)\), and let \(\mathcal E=\{w_*\ge g^{1/5}\}\). Uniformly in the bonds,
\[
     \Pr(\mathcal E)\le Cg^{9/10},\qquad
               \mathbb E\,{\bf1}_{\mathcal E^c} w_*\le Cg^{11/10}.       \tag{V24}
\]
Indeed \(w=\sin^2g/(\sin^2g+\cos^2g\sin^2\theta)\). Its threshold requires \(|\sin\theta|\le Cg^{9/10}\), with at most four sign choices. Off the event each sign has \(|\sin\theta|\ge c g^{9/10}\), giving an integral at most \(Cg^2/g^{9/10}\) for each of the four upper bounds.

We prove a second estimate for all ranges of (V21), again with constants uniform in the volume,
\[
     \Pr\left\{\sup_N\|S_N-S_N^0\|> C g^{.32}\right\}
                                         \le C g^{1.03}.          \tag{V25}
\]
Start with the first range of §1, including all lengths for the indicated short volumes. Use exactly the scalar success, trigger selection, and discards of RESONANCE §C. In particular the probability of the discarded samples is \(O(g^{1.03})\), and the trigger probability is bounded by \(C g^{p_0}\) with \(p_0>.4406\), even conditional on the bonds.

* On scalar success the individual spin orbits differ from \(Z_j\) in **operator norm** by \(O(g^{.538})\) by (4) and telescoping (\(1-a-d_0=.538\)), including all times for the short volumes. The frozen-spin orbit differs by at most \(2\sqrt{w_*}\le Cg^{.54}\) by the singleton check.
* On a retained trigger, the proof of (B9) gives individual spin orbits within \(O(g^{.378})\) in operator norm of the orbits for \(R_K\) in the averaging window. Indeed the initial and final frame changes cost at most \(4\sum\|A_k\|\), and omitting \(V_K\), truncating marked terms and estimating the conjugated boundary gates cost at most \(C N(\|V_K\|+e^{-\kappa_K R/2})\), smaller than every power of \(g\). If \(j\notin S\), the \(R_K\) spin orbit is constant. If \(j\in S\), apply (D1) of RESONANCE in each exterior block. The change of the matched internal basis matrix in operator norm is at most its unnormalized Hilbert–Schmidt change
\[
             C\sqrt{D_S}\,g^{.326}
              \le Cg^{.326-(\log2)/160}\le C g^{.32}.
\]
  The direct sum over exterior signs takes the **maximum** of these norms. Changing the basis matrices, keeping the phases, thus costs \(O(g^{.32})\) on the spin orbits for every time, by telescoping the two basis factors in each power and its adjoint. In the reference basis, the spin is diagonal unless the trigger direction is \(\pm e_j\). For a different direction the frozen spin differs from \(Z_j\) by at most \(C g^{.38}\) at each time by the extra singleton check. For direction \(\pm e_j\) the only off-diagonal entries of the reference spin are within disjoint two-state groups, with modulus \(\sqrt{w(\theta)}\) there. Thus changing the phases arbitrarily can move this spin by at most \(2\sqrt{w_*}\) from its initial value. These bounds give on every retained trigger a displacement from \(Z_j\) at individual times bounded by \(C(g^{.32}+\sqrt{w_*})\).

For the comparison of the *means* when the trigger direction is \(\pm e_j\), the two-dimensional reference is precisely the frozen-spin evolution in the corresponding sector. The complex filter obeys
\[
      |b_N(z)-b_N(z')|\le 2 |z-z'|/|1-z|
                        \qquad (|z|=|z'|=1,\ z\ne1) .            \tag{V26}
\]
Use the geometric-sum proof of (W18) before taking real parts. The same holds in the limit. By (D1) of RESONANCE each changed quotient incurs error at most \(C g^{1.376}\) and its initial distance to one is at least \(g^{1.05}\) for the nontrivial entries. There is at most one such entry in each row and column. Thus the operator-norm cost of changing phases in the means is at most \(C g^{.326}\). This proves the comparison needed in (V25).

For short volumes, to get both the stated displacement bound at **arbitrary** times and the mean comparison at all lengths, include \(V_K\) by the final matching at the end of RESONANCE §D. In detail, the full gap before restoration is at least \(\min(g^{1.05}/2,\rho b^{-2|B|})\) there, with the symbols of that proof. The change of eigenvectors in operator norm costs less than any power by (19) of NOTES, and does so also for the coefficients of the time averages by (V26), even after summing over \(2^{2|B|}\) pairs because \(\|V_K\|\le e^{-c t R}\) and \(|B|\le 2R+1\). At individual times the eigenvalue shifts need no bound for the displacement estimate, which used arbitrary phases in the reference basis. The frame changes cost the same as before. This proves (V25) in the first range.

On \(\mathcal E\) use (V23) with (V25) and the trivial error two on failure. This costs \(O(g^{.9+.16}+g^{1.03})\) in expected supremum. Off \(\mathcal E\), use the triangle inequality through the identity, \(\|1-H_N\|\le w_*\), and the positive-square estimate following (V23). The orbit bounds therefore give a total expected supremum there of at most
\[
            C\big(g^{1.076}+g^{p_0+2(.32)}+g^{11/10}+g^{1.03}\big).
\]
This also covers \(N=\infty\) by norm convergence when claimed. It proves (V21) in the first range.

### 1.2. Longer times

For all averaging lengths in the bond version of Theorem P, use (P12) with the short radius in CURVATURE §5. The frozen mean can change from omitting small incident bonds. Its change is at most \(C a_R/\sin g\) by the two-dimensional spectral projection comparison and (V26), since the two one-spin periods in each neighbor sector differ by at most \(2C_J a_R\) and have gaps at least \(2\sin g\). All these errors including failure probabilities are smaller than every power of \(g\). Use the short-box estimate before restricting to the comparison events, as in CURVATURE §5.

For (T2) and its conditional strengthening, (T12) with the smaller initial radius and the final use of (T9) control the means in operator norm to errors and failure probabilities smaller than every power. In SMOOTH §7 passing to its short two-layer box likewise works, now using \(N_0=\lceil e^{16T}\rceil\) in (P9). Its expectation bound for the supremum of the norm difference is
\(C(2r+1)e^{-14T}+C 2^{2r+1}e^{-8T}=o(g^{5/2})\)
for \(r\le T/10\) and \(g\) comparable to \(\gamma^3\). Thus in all cases the comparison preserves (V25) by Markov and (V21) by (V23) and Cauchy–Schwarz. The neighbor signs for these last comparisons are the same in both volumes.

## 2. What small imaginary fields measure — **proved**

Return to (21)–(22) of NOTES, in finite physical volumes. Use \(U=U_\Lambda,\ Z=Z_j,\ h_j\) uniform, \(D=2^{|\Lambda|}\). At fixed real fields let \(\ell_i(s)=\log|\lambda_i(Ue^{sZ})|\) with eigenvalues counted with multiplicity. Since the determinant has modulus one, (29) gives
\[
  \Phi_\Lambda(s):=\int(1-r/s)_+\,d\mu_\Lambda(r)
             =\mathbb E\,D^{-1}\sum_i |\ell_i(s)|/s,\qquad s>0.    \tag{V27}
\]
In particular at finite volume
\[
                    \mu_\Lambda(\{0\})=\mathbb E\,\tau|S_\infty|. \tag{V28}
\]
For a simple eigenvalue, differentiating the eigenvalue in \(s\) at zero gives \(z_i\langle i|Z|i\rangle\), so that \(\ell_i'(0)=\langle i|Z|i\rangle\). At a multiple eigenvalue the same derivatives as a multiset of first-order increments are the eigenvalues of the compression of \(Z\). To see this, use the fixed spectral projector onto the cluster at zero and its analytic continuation by the resolvent integral. Applying the continued projector to a fixed basis of its initial range gives an analytic basis near zero. In that basis the reduced matrix is \(z(1+sPZP)+O(s^2)\) on the initial range, since the basis derivatives cancel for the scalar initial matrix. Subtract \(z\), divide by \(s z\), and use continuity of roots. This is the same compression kept by \(S_\infty\). The norm and inverse norm bounds on the deformed matrix give \(|\ell_i(s)|\le s\), so bounded convergence proves (V28).

A quantitative version at nonzero \(s\) will avoid any derivative at an unknown small physical spacing. The next statement is deterministic and independent of the full dimension.

**Lemma.** Suppose \(x\) is sufficiently large, \(N=\lceil e^{x/6}\rceil\), and a Hermitian contraction \(T\) has at most \(d\le e^{x/200}\) distinct eigenvalues and satisfies
\[
                \|S_N-T\|\le e^{-x/24},\qquad
                        \|[U,T]\|\le e^{-8x}.                     \tag{V29}
\]
For every \(s\in[e^{-2x},e^{-x/2}]\) the ordered real numbers \(\ell_i(s)/s\) differ from the ordered eigenvalues of \(T\) by at most \(e^{-x/32}\), including multiplicities.

**Proof.** Put
\[
                 X=\sum_{l<N}\big(1-(l+1)/N\big)\alpha^l(Z).
\]
Then \(\|X\|\le N\), and \(Z+\alpha(X)-X=S_N\) by telescoping. The similarity
\[
                  Y=e^{sX} U e^{sZ}e^{-sX}
\]
obeys
\[
     \|Y-U e^{sS_N}\|
              \le (s(2N+1))^2 e^{s(2N+1)}.                       \tag{V30}
\]
Both series through degree one agree, and the two tails are bounded by the stated scalar exponential remainder. Replacing \(S_N\) by \(T\) on the right costs at most \(s e^s e^{-x/24}\) by the integral difference of exponentials. The first error divided by \(s\) is at most \(C e^{-x/6}\).

Group the \(d\) distinct real levels of \(T\) in order, merging across all adjacent gaps below \(e^{-x}\). Each group has diameter at most \(d e^{-x}\). Replace \(T\) on each group by its lowest value to form \(T'\). Delete all entries of \(U\) between different groups in this decomposition, obtaining \(V\). For each pair of distinct levels in different groups with projections \(P_i,P_j\),
\[
                 \|P_i U P_j\|\le e^x\|[U,T]\|\le e^{-7x}.
\]
Thus \(\|U-V\|\le d^2 e^{-7x}\). Its polar unitary \(U_*\) commutes with \(T'\), and is within \(2d^2 e^{-7x}\) of \(U\), since all singular values of \(V\) are within \(d^2 e^{-7x}\) of one. The additional costs are bounded by \(e^s(s d e^{-x}+2d^2e^{-7x})\). We have proved
\[
                    \|Y-U_* e^{sT'}\|\le C s e^{-x/24}.
\]
The comparison matrix is normal. On the entire straight-line path from it to \(Y\), all eigenvalues lie within this distance of its spectrum by expanding unit eigenvectors in the original normal basis. Taking logarithms of the moduli and dividing by \(s\), the values lie within \(C' e^{-x/24}\) of the at most \(d\) levels of \(T'\). In each connected component of this union of closed real intervals the count stays fixed by continuity of eigenvalues. Its diameter is at most \(2C' d e^{-x/24}\). Matching in increasing order and allowing \(d e^{-x}\) for the first grouping proves the lemma, since \(1/24-1/200>1/32\). The proof incurs no factor from the multiplicities of the approximate levels. \(\square\)

Suppose (V29) is available in a finite physical volume, with failure probability at most \(q(x)\). The operator \(T\) can be a function of all the fields and can be set to zero on failure. From (V27) and the lemma,
\[
 \sup_{e^{-2x}\le s\le e^{-x/2}}
       \left|\Phi_\Lambda(s)-\mathbb E[\tau(|T|)]\right|\le e^{-x/32}+2q(x).
                                                                    \tag{V31}
\]
Here the absolute value on the left is applied to the difference of \(\Phi_\Lambda(s)\) and \(\mathbb E[\tau(|T|)]\). Subtract the two tents at the endpoints. Their nonnegative difference is at least \(1-e^{-x/2}\) on \([e^{-2x},e^{-x}]\), so
\[
          \mu_\Lambda([e^{-2x},e^{-x}])
                         \le C(e^{-x/32}+q(x)).                   \tag{V32}
\]
Also
\[
     \Phi_\Lambda(e^{-2x})\le\mu_\Lambda([0,e^{-x}])
                       \le \Phi_\Lambda(e^{-x/2})/(1-e^{-x/2}).   \tag{V33}
\]
These estimates separate the atom, the unresolved mass and the mass in the tested annulus.

## 3. The annulus bound for the interacting two-layer model — **proved**

**Weak links.** Under Theorem P in the original two layers, for the transfer construction with uniform tagged field, \(1<b<1/\alpha\) as in CURVATURE, and \(x\) sufficiently large, uniformly in the physical volume,
\[
              \mu_\Lambda((0,e^{-x}])
                     \le C\exp\big(-c x^{1/b-\alpha}\big).         \tag{V34}
\]
The constants may use \(g_{\max}<\pi/2\), the mark bound and the amplitude bounds. This includes the uniform nonzero kick in the iid example of (Z1) in PARAMETERS and the site-mark version without fixing the kick strengths after sampling the marks. Thus the form of (26) holds in these interacting ensembles. The constant in (V34) need not be uniform if the tail bound deteriorates.

To prove this take the first dyadic \(R\ge(30x)^{1/b}\), with the original physical cuts of CURVATURE §4, at \(e^{-(2R)^b}\). On the length test \(T=T_{j,R}\) is an exact invariant for the cut chain. It acts on at most \(R+2\) sites, with at most \(2^{R+2}\le e^{x/200}\) distinct eigenvalues eventually. If \(j\) is a wall take \(T=Z_j\). We have
\[
 \|[U,T]\|\le C e^{-(2R)^b},\qquad
                  \|S_N-S_{j,N,R}\|\le C N e^{-(2R)^b}.
\]
For bond cuts in one step one need only restore the two neighboring boundary gates. For site cuts one need only restore the kicks on the at most two controlling walls or the wall at \(j\). To check the latter, the cut orbit of \(Z_j\) stays on the extended component at all times. The restored wall kicks outside it commute with the orbit at the input of a Heisenberg step and with the other kicks. The same applies to \(T\). Telescoping proves the two bounds. With \(N\) from (V29), (P5) on the component in each of at most four sectors shows that the cut mean differs from \(T\) by at most \(\tfrac12 e^{-x/24}\), except with probability
\[
                 C\,4^R e^{2x/24-x/6}\le C e^{-x/20}
\]
for large \(x\). A frozen probe uses no probability estimate. Add the probability \(C\exp(-cR^{1-\alpha b})\) of length failure. This proves (V29) with \(q(x)\le C\exp(-c x^{1/b-\alpha})\). Equations (V32) at \(2^l x\), \(l\ge0\), now give (V34) by a geometric-tail bound.

Moreover, for any exhaustion by centered boxes,
\[
 \lim_{\Lambda\uparrow\mathbb Z}\mu_\Lambda(\{0\})
   =\lim_{s\downarrow0}\limsup_{\Lambda\uparrow\mathbb Z}\mu_\Lambda([0,s])
   =\lim_{s\downarrow0}\liminf_{\Lambda\uparrow\mathbb Z}\mu_\Lambda([0,s])
   =\mathbb E\,\tau|T_j|.                                         \tag{V35}
\]
In (V28) the finite mean converges to the infinite one in expected operator norm under the natural common sampling. Indeed approximate both by their cut means at a fixed large scale using (P12) and the uniform failure probability, then use equality of the cut means eventually in the exhaustion since their component is finite almost surely. Let the fixed scale grow. Equation (V23) proves convergence of the absolute traces, and (V34) proves the other equalities. For uniform fields and uniform kick in the bond case the last quantity is given by (V22).

**Ordinary bonds.** Use (T1), \(T_\gamma=\log(1/\gamma)\), and \(f\) in (L1). Assume the uniform tagged field needed for (V27). For \(x\) large enough and sufficiently small \(g\), uniformly in the finite physical volume,
\[
 \mu_\Lambda([e^{-2x},e^{-x}])
     \le C e^{-x/32}+C\gamma^{c f(x)}
                         + C x\,\gamma^{c f(T_\gamma)}.            \tag{V36}
\]
Under the conditional treatment assumption of LONG_TIME the last term can be omitted at all scales. In this case the same remaining bound with adjusted constants holds for \((0,e^{-x}]\), giving (26) and (V35). Indeed summing \(\gamma^{c f(2^l x)}\) costs a bounded geometric factor for small \(\gamma\), by (L1). The convergence of finite spin means to the thermodynamic \(T_j\) in expected operator norm follows as in (V35) by the uniform conditional comparisons (T9) and (D1), summing over doublings from a fixed initial radius in both finite and infinite volumes. At any fixed initial radius the two initial boxes agree eventually.

Here is the proof of (V36). Set \(r=\lfloor x/500\rfloor\), \(B=\Lambda\cap[j-r,j+r]\) and \(T=S_{B,\infty}(Z_j)\). Then \(2^{2r+1}\le e^{x/200}\). Use (T9) with its constant \(b\) chosen at least \(20000\) and \(a_0=20+8b\) there. It compares orbits to error at most \(e^{-10x}\) through time \(N'=\lceil e^{20x}\rceil\) outside the failures (T10). We have \(r\ge x/600\) eventually, so by (L1) their bound is absorbed by the last two terms in (V36), with the specified omission in the conditional case. If \(B=\Lambda\), no orbit comparison is needed.

Independently of success in this orbit estimate, (P5) in the physical \(B\) at the two averaging lengths \(N\) from (V29) and \(N'\) gives
\[
  \|S_{B,N}-T\|\le\tfrac12 e^{-x/24},\qquad
  \|S_{B,N'}-T\|\le e^{-9x}
\]
except with probability at most \(C e^{-x/20}\). The two exponents in the Markov bounds are at most \(x(2/200+2/24-1/6)\) and \(x(2/200+18-20)\). The first estimate transfers to (V29), and the second gives
\[
                \|[U,T]\|\le 2/N'+2(e^{-9x}+e^{-10x})
                                 \le e^{-8x}
\]
by telescoping the ambient mean at \(N'\). Thus (V32) proves (V36). The use of two different averaging lengths is important. The shorter one keeps the similarity (V30) under control. The longer one gives the approximate commutation at much smaller scales.

**Sharp finite-resolution formula.** For uniform fields and kicks under (T1) with arbitrary allowed bonds,
\[
      \mu_\Lambda([0,e^{-x}])=1-2g/\pi+O(g^{1+1/50}),
             \qquad 100t\le x\le\exp(t\sqrt{\log t}),
                    \qquad t=\log(1/g),                           \tag{V37}
\]
unconditionally, uniformly in the physical volume. The conditional version has no upper bound on \(x\), including the atom at zero. In fact (V31) and (V33) identify the left side to the required accuracy with \(\mathbb E\tau|T|\) for \(B\) above. The first exponential error and the second term of (V36) are \(o(g^{1+1/50})\) since \(f(100t)\to\infty\) and \(T_\gamma\ge\mu t\). The same holds for the last term in the stated window by \(f(T_\gamma)=1+\eta\log T_\gamma\) with \(\eta>0\). For this \(B\), the short-box all-time formula (V22) applies directly if \(r\le r_0=\lfloor g^{-1/500}\rfloor\). Otherwise apply (T12) with ambient volume \(B\) to pass from radius \(r_0\) to the entire box at infinite averaging length, using (V23). In the unconditional window the ending radius in (T12) exceeds \(r\) for small \(g\) by the estimate on \(\log R_*\) there, so no final comparison at infinite averaging length across an untested boundary is necessary. The conditional case uses all doublings. The resulting error is smaller than every power of \(g\). This proves (V37).

**Numerical.** verify_modulus.py tests the modulus and absolute-value comparisons, resonance split, one-spin integrals, triangular sums, similarity, block polar estimate, radial matching with multiplicities, tents and exponent choices. The checks of (29) and the finite-volume transfer pencil are also in verify_transfer.py. The annulus bounds use the analytical inequalities and do not resolve exponentially close pairs numerically.

**Unresolved.** The last term in (V36) can grow large at fixed \(g\). Thus even a large amount of spectral weight in (V37) does not prove a positive atom or a nonzero right side of (24) for ordinary product disorder. The implication to (26) at *all* radial scales in that case still uses a physical spectral hypothesis.

## 4. Independent conserved signs past the first resonances — **proved**

This section strengthens the density conclusion for the uniform-field, uniform-kick examples. The signs need no longer be close to the original axes at every retained site.

**Statement.** In the two-layer bond example of Theorem P with iid bond marks and angles as in (Z1) of PARAMETERS, and also in the all-time cases of (V21) from LONG_TIME and SMOOTH with independent spatial inputs, almost surely there is a set \(G'\) of sites of lower density at least
\[
                        1-Cg^{1.03}                               \tag{V38}
\]
on which \(Q_i={\rm sgn}\,T_i\) are independent commuting, quasi-local, invariant involutions. Here independence is the trace identity for every product on a finite nonempty set of distinct sites. The site exclusion probability is at most \(C g^{1.03}\). On the retained sites
\[
          \tau(Z_i Q_i)=\tau|T_i|\ge c g^{.04}.
\]
The signs are within \(C g^{.2}\) of a family given by one bounded-range change of basis. This reference change of basis differs from the identity on the longitudinal spins only at a set of upper density at most \(C g^{.8}\). For the bond example of Theorem P a single quasi-local automorphism sends the \(Z_i\)'s exactly to the signs on \(G'\), with the tail estimate of (P4) beyond radius \(C g^{-1/500}\). These density and alignment conclusions for that example apply also with the simultaneous quantifier of Theorem Z. The probability bound at a specified site concerns a fixed parameter.

Here is also a sharp probability test at a fixed operator-norm threshold. In any all-time case of (V25), for fixed \(0<q<1\), let the shifts from the available neighbor signs be \(\xi_k\) as in PEAKS §3. Write \({\rm length}_\pi\) for length on the circle of circumference \(\pi\). Then
\[
 \Pr\{\|Z_j-T_j\|\ge q\}
    =\frac{1}{\pi}\,\mathbb E\,{\rm length}_\pi
        \bigcup_k[-\xi_k-r_q,-\xi_k+r_q]+O_q(g^{1.03}),
 \qquad
 r_q=\arcsin\!\left(\tan g\,\frac{\sqrt{1-q^2}}{q}\right).         \tag{V39}
\]
Indeed the frozen mean \(T_j^0=S_\infty^0\) has, in each sector, Pauli vector the projection of the original axis onto the rotation axis. Hence \(\|Z_j-T_j^0\|=\sqrt{w_*}\). The event \(\sqrt{w_*}\ge q\) gives precisely the union above, by the formula for \(w\). Changing the threshold by \(Cg^{.32}\) changes the radii by \(O_q(g^{1.32})\) by differentiation on a fixed compact interval about \(q\). Use (V25) and uniformity in the base field. In particular for iid fixed atomless bonds and two neighbors the leading term is \(8g\sqrt{1-q^2}/(\pi q)\) with error \(o_q(g)\), since the four centers are distinct modulo \(\pi\) almost surely and the length divided by \(g\) is bounded. Formula (V39) itself allows coincidences and \(g\)-dependent bonds.

### 4.1. The selection in an initial box

In the bond example take \(R_0\) the largest dyadic number at most \(\lfloor g^{-1/500}\rfloor\). Require the initial length test in CURVATURE, followed by its length and comparison tests (P11) on all later scales. On the initial component at \(i\) use the all-time short-chain comparison (V25), hence the test
\[
                     \|T_{i,R_0}-T_i^0\|\le C g^{.32},             \tag{V40}
\]
where in this subsection the frozen mean uses the initial component only. The test fails with probability \(O(g^{1.03})\) on the successful length event, by conditioning on the component and bond choices, without requiring the later tests in that probability calculation. The other failures are smaller than every power of \(g\). For the other all-time models use the whole-chain frozen spin, and take as initial comparison box the one of radius \(r_0=\lfloor g^{-1/500}\rfloor\) in LONG_TIME, or the one of radius \(r\) in SMOOTH §7. Use the short-box version of (V25), including the removal comparison in §1.2 here at error \(g^{.32}\) in SMOOTH. Impose the subsequent local mean comparisons used in the respective proofs of (T12) or (B30). Their summed failure bounds are smaller than any power of \(g\). In all models the same comparison as (V40) holds at **every** subsequent successful scale with a slightly larger constant, and hence in the limit.

Let \(d_i\) be the minimum absolute eigenvalue of \(T_i^0\), so \(d_i=\sqrt{1-w_*}\) at \(i\). Drop sites with \(d_i<4g^{.04}\). Call a site active for this paragraph if \(\sqrt{w_*}\ge g^{.2}\), and drop active sites with any active nearest neighbor. On unavailable initial boxes a site can be declared inactive and dropped. Uniformly in the bond data,
\[
 \Pr\{d_i<4g^{.04}\}\le Cg^{1.04},\qquad
 \Pr\{\text{active at }i\}\le Cg^{.8}.
\]
Indeed the first event requires \(|\sin\theta|\le C g^{1.04}\) for some signs and the second \(|\sin\theta|\le C g^{.8}\). The activity decisions at two neighboring sites use independent fields conditional on the bond data, so their joint probability is at most \(C g^{1.6}\). The tests exclude a specified site with probability at most \(C g^{1.03}\).

The same bounds hold for upper densities almost surely. For precision, the indicator of an initial failure, including a neighboring activity test, uses independent spatial inputs on a fixed bounded neighborhood at fixed \(g\). The later comparison failures use inputs on neighborhoods of size \(O(R)\) at successive doubled radii \(R\). In Theorem P count a length failure before testing any fields, as in CURVATURE §5. In LONG_TIME one may directly use the test on the two box means, with failure probability bounded by (T10) without the last term plus \(C e^{-5bR}\). In SMOOTH use the two finite box means as well, with failure probability \(C R^2\gamma^{c(1+\log R)}\) by §7 there. Means are measurable, by taking the countable family of finite lengths. In each case the probability bounds \(p_R\) sum to the claimed order and \(\sum_R\sqrt{R p_R}<\infty\) for fixed sufficiently small \(g\). The variance and interpolation argument of CURVATURE §5 therefore applies. This proves (V38) as a count of selected sites and the upper density bound for the active sites.

### 4.2. Signs and independence

For Hermitian contractions with spectral distance at least \(a>0\) from zero the sign map has Lipschitz constant \(1/a\). Indeed integrate the resolvent \((M-it)^{-1}\) over \([-L,L]\) divided by \(\pi\). In a spectral representation the scalar integrals tend uniformly to the sign as \(L\to\infty\) on this set of eigenvalues. The difference of two integrands is bounded by \(\|M-M'\|/(a^2+t^2)\). This proves the assertion also for the norm limits here, by applying it to approximating matrices. On successful sites at every required scale we have spectral distance at least \(2g^{.04}\) by (V40) and the subsequent comparison bounds. The limiting signs are invariant, and commute because the \(T_j\)'s commute. The trace identity in the statement follows by pairing \(Z_i\) with its invariant sign and taking its mean in the pairing.

For an active retained site use \(P_i={\rm sgn}\,T_i^0\) as reference. For an inactive one put \(P_i=Z_i\). On inactive sites \(\|{\rm sgn}\,T_i^0-Z_i\|=\sqrt{2-2d_i}\le\sqrt{2}\,g^{.2}\), by the sector axis calculation of (V39). On all kept sites (V40) thus gives
\[
                  \|{\rm sgn}\,T_i-P_i\|\le C g^{.2},             \tag{V41}
\]
and likewise for the finite means at the indicated successful scales. The \(P_i\)'s are images of the \(Z_i\)'s by one range-bounded change of basis. On each active retained site choose a rotation to the signed axis separately for each sector of its neighbors, who serve as diagonal controls. These unitaries commute since there are no adjacent rotation targets. They fix the other longitudinal spins. Products act by conjugation on local operators by using only the rotations meeting their supports, and similarly for the inverse. In the bond version one can use the active sites retained at the **initial** step for this construction within each component, as no required control is outside the initial component.

In Theorem P align these reference spins simultaneously to the signs at the initial scale by the polar construction of CURVATURE §6. Its cost per component is at most \(C R_0 g^{.2}=o(1)\). At further joins align only the sites still kept. The cost is at most \(C R g^{-.04}e_R\) at scale \(R\), by (P11) and the sign estimate. The proof of both tails and convergence of the common automorphism in CURVATURE §6 applies without change except for starting with the range-bounded rotations. This proves the independence assertions in this case.

For the other models we give a direct independence argument since the successive comparison boxes can overlap. Denote by \(X_i'\) the image of \(X_i\) under the reference change of basis, now using the final active retained set. It is supported within distance two of \(i\), anticommutes with \(P_i\) and commutes with every other \(P_j\) under consideration. Put \(\epsilon_j=-1\) for \(j=i\), \(+1\) otherwise. We have for sufficiently small \(g\), uniformly in the retained \(i\),
\[
             \tfrac12\sum_{j\in G'}\|Q_j X_i' Q_j-\epsilon_j X_i'\|
                         <1 .                                     \tag{V42}
\]
Indeed write \(R_0\) here for the initial comparison radius of the respective proof. For distance at most \(4R_0+10\) use twice (V41) before the prefactor, a total \(O(R_0 g^{.2})\). For larger distances \(l\) take the largest radius in the doubling sequence below \(l/2\), at least \(l/4\). The sign of the finite mean there commutes with \(X_i'\) by disjointness and differs from \(Q_j\) by at most \(C g^{-.04}e^{-c l}\) in LONG_TIME or \(C g^{-.04}e^{-c T l}\) in SMOOTH, by summing the successful comparison bounds. These tails sum to \(o(1)\), since the initial radii are respectively of order \(g^{-1/500}\) and \(T=\log(1/\gamma)\). They also establish the claimed quasi-locality.

For any finite set of retained indices containing \(i\), apply the commuting contractive maps \(Y\mapsto (Y+\epsilon_j Q_j Y Q_j)/2\) for those indices to \(X_i'\). By telescoping and (V42) the answer is within distance strictly less than one of a unitary, hence invertible by the geometric series. It conjugates every \(Q_j\) in this finite set to \(\epsilon_j Q_j\) by the defining projections. The trace of the product is therefore its own negative. This gives the required independence for every finite nonempty set.

### 4.3. Simultaneous variation

For the examples (Z1)–(Z2), the selection can be performed with the same simultaneous conclusion as in PARAMETERS. Use its bins \(u/2\le g\le u\) but start at the largest dyadic \(R_0\le(2u)^{-1/500}\) and take \(u\) in place of \(g\) in the thresholds. The rational approximants use a common kick at scale \(R_0\) between \(u/4\) and \(2u\), and uniform fields on the circle even after adding their approximated biases. Use (V40) there with the corresponding frozen mean. Implement its norm test by the power trace in (Z15), replacing \(Z_i\) by that frozen mean and using threshold \(C_0 u^{.32}\), allowing the factor \(\sqrt2\) as there. The frozen mean is rational in the input approximants by the two-dimensional form of (Z10) in each of the at most four sectors. The two single-spin levels are simple at these nonzero small kicks. Activity and the lower bound on \(d_i\) are polynomial sign tests by taking squared sector lengths, which are half the trace of the squared two-dimensional frozen mean. All resulting degrees are still at most \(e^{C R_0}\). The proof of (Z16)–(Z17) now uses the uniform failure bound \(C u^{1.03}\) from §4.1 here, enlarging the independence range by two sites if needed. Use the same counting argument also on the active indicator alone with its \(C u^{.8}\) bound. For later scales (Z12) suffices for the polar alignment. This proves the simultaneous version of (V38) and its stated consequences after a countable enlargement of the dimension-\((d-1)\) exceptional bound. No simultaneous assertion is needed about the probability formula (V39).

**Numerical.** verify_signs.py and its output test the operator bounds in §1, the one-spin sign and threshold identities, conditional rotations, joint alignment, the finite projection calculation of (V42), and the exponent comparisons. The estimates here are analytical.
