# From finite propagation estimates to exact local memory

**Proved.** The only probability estimate used here from another appendix is CURVATURE (P5), proved there for arbitrary finite unitaries \(V e^{-ih A}\). This consequence can be used with different mechanisms for slow propagation. It does not require a spacing assumption.

## 1. Comparing two physical boxes — **proved**

Write \(S_{D,N}(A)=N^{-1}\sum_{l<N}\alpha_D^l(A)\) in a finite interval \(D\), with \(\infty\) allowed for the norm Cesàro limit. Embed local operators by tensoring with identities. Let \(A\) be a Hermitian local contraction. Suppose that in the two physical volumes \(D,D'\) containing its support, the respective unitaries have the form \(V_D e^{-ihA}, V_{D'} e^{-ihA}\), with \(h\) independent of \(V_D,V_{D'}\) and density and support bounds \(M,H\). The \(V\)'s can be correlated. For \(r\ge1\) suppose \(\max(|D|,|D'|)\le d r\), \(d\ge1\). Choose \(b\ge1\), \(a\ge 2d+8b\) and \(N_0=\lceil e^{a r}\rceil\). Put
\[
       E=\sup_{0\le n<N_0}\|\alpha_D^n(A)-\alpha_{D'}^n(A)\|.
\]
Except with probability \(C_{H,M}e^{-5b r}\), one has
\[
   \sup_{1\le N\le\infty}\|S_{D,N}(A)-S_{D',N}(A)\|
                                    \le E+2e^{-b r}.              \tag{D1}
\]
Indeed up to \(N_0\) this follows immediately by averaging. At longer averaging times use (P5) in each volume and Markov's inequality. The probability that either mean ever differs from its own \(N_0\) value by more than \(e^{-br}\) is at most
\[
            2C_{H,M}\exp[(2d\log2-a+2b)r].
\]
No independence between the early- and late-time estimates is needed. In particular one can use (D1) even if control of \(E\) was proved only on an event depending on \(h\), by counting the two failure probabilities separately. In this statement the boxes are prescribed independently of \(h\) and the estimates for the two volumes use the unconditioned \(h\) law.

## 2. An infinite-volume criterion — **proved as an implication**

Let \(D_k\) exhaust the line, each containing the support of \(A\), with \(|D_k|,|D_{k+1}|\le d r_k\) and \(r_{k+1}\ge q r_k\) for fixed \(q>1\). Assume local dynamics has the fixed-time thermodynamic limit of these boxes. Use the comparison hypotheses in §1 at all sufficiently large \(k\) and suppose
\[
 \sup_{0\le n< \lceil e^{a r_k}\rceil}
      \|\alpha_{D_k}^n(A)-\alpha_{D_{k+1}}^n(A)\|\le e^{-b r_k}    \tag{D2}
\]
except with summable probabilities. For all sufficiently large \(k\), almost surely,
\[
   \sup_{1\le N\le\infty}
       \|S_N(A)-S_{D_k,N}(A)\|\le 6e^{-b r_k},                     \tag{D3}
\]
where \(S_N\) refers to the infinite system. In particular the norm limit \(T(A)=S_\infty(A)\) exists. To see this, sum (D1) from \(k\) on. With probability one only finitely many tests fail by summing the tail probabilities. The sum of \(3 e^{-b r_l}\) for \(l\ge k\) is at most \(6e^{-b r_k}\) for large \(k\). The means converge uniformly in \(N\), including the infinities in the finite boxes. The limit at each finite \(N\) is the physical one, so the limiting mean at infinity is the operator-norm limit of those physical means. This also gives (D3) with failure probability at most the sum of all the relevant test probabilities from \(k\) on.

If the ratios \(r_{k+1}/r_k\) are bounded, these are exponential tails in distance at any fixed site of the original support, with a possibly random onset. The limit commutes with the dynamics in the sense of being invariant, by telescoping. If for some \(u>0,C_1\ge1\) one also has
\[
   \mathbb E|\tau_{D_k}(U_{D_k} A)|^{-u}\le C_1^{|D_k|},
                \qquad b>2d\log C_1/u,                            \tag{D4}
\]
then almost surely
\[
           \tau(T(A) A)=\|T(A)\|_{2,\tau}^2>0 .                    \tag{D5}
\]
Indeed, outside a summable set of failures the trace in (D4) has modulus at least \(e^{-b r_k/2}\) by Markov's inequality. It is bounded above by \(\|S_{D_k,\infty}(A)\|_{2,\tau_{D_k}}\), since averaging preserves the pairing with the period unitary. Now use (D3) and the tracial projection formula from NOTES §1. The trace test can be applied to arbitrarily long physical chains and uses no eigenvectors. In the original kicked Ising model with independent fields it holds by (P10) for \(A=Z_j\) and \(u=1/4\), with the exponential constant independent of the box and of sufficiently small kicks.

All these statements hold simultaneously for a countable family with the given estimates. If the finite periods have simple spectra almost surely and one uses common boxes eventually for each pair of observables, then the \(T(A)\)'s commute, by the finite eigenbasis description and (D3). The same conclusion holds if one can take a common subsequence of boxes for each pair, or obtain (D3) for the same means on larger boxes.

## 3. Stability of the propagation test under a local change — **proved**

A useful sufficient bound for the early-time part is as follows. Let a further unitary \(F\) be inserted on the left of the period, in both volumes, with support in their intersection. Denote the new steps by hats. Then for a contraction \(A\),
\[
 \|\widehat\alpha_D^n(A)-\widehat\alpha_{D'}^n(A)\|
 \le \|\alpha_D^n(A)-\alpha_{D'}^n(A)\|
          +2\sum_{l=1}^n\|\alpha_D^l(F)-\alpha_{D'}^l(F)\| .        \tag{D6}
\]
In fact \((FU)^n=U^n\alpha^n(F)\cdots\alpha(F)\). Telescope the two products in the conjugations. This also works when \(F\) is a product of many unitaries over an interior subinterval.

For example, suppose the unperturbed physical boxes satisfy (D2) for both \(A\) and such an \(F\), with the same time horizon and error \(e^{-(a+2b+2)r_k}\). Then (D6) gives (D2) for the changed step for all sufficiently large \(k\). If \(F\) is independent of the varied field, (D1) applies to the changed step. Thus even arbitrarily strong fixed local gates preserve norm convergence in this regime. Strict positivity via (D4) still requires the inserted trace to pass that test. An arbitrary gate can cancel or flip a spin. For the independent additional gate angles described in WEAK_LINKS §7, (D4) follows by setting those angles to zero in the coefficient bound and iterating the single-variable estimate, as in (P10).

**Comparison.** Toniolo and Bose, [arXiv:2405.05958v3](https://arxiv.org/pdf/2405.05958v3), Theorem 1, Eqs. (3)–(7), treat stability of slow Hamiltonian propagation under perturbations with a suitable unperturbed region. Here (D6) is an elementary stroboscopic estimate. The extra assertion in §§1–2 is passage from a finite-time propagation bound through an exponential in length to norm convergence and, with the trace test, memory.

**Numerical.** verify_propagation.py checks the short and long averaging comparisons, the insertion identity and inequality, and the dimension and time balances. See verify_curvature.py for checks of (P5).
