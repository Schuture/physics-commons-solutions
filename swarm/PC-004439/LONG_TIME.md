# A longer unconditional window for arbitrary bounded bonds, and a sharp conditional all-time result

**Proved.** This appendix combines the interval construction with the short-chain estimates of NOTES and RESONANCE. For small kicks and arbitrary bounded bond angles, we get an unconditional time window longer than \(\exp(g^{-p})\) for **every fixed** \(p>0\) as \(g\downarrow0\). The estimate is uniform in the volume. Under an explicit additional spectral hypothesis we remove the time restriction, including for the leading memory loss. In this appendix “unconditional” means no level-statistics or non-resonance assumption. The proof invokes the deterministic spatial and counting results in DHH specified in INTERVALS §§3–7. DHH denotes De Roeck, Hannani and Huveneers, [arXiv:2612.37679v1](https://arxiv.org/pdf/2612.37679v1). We replace their last spatial probability argument by LANDSCAPES.

## 1. Results — **proved, with the stated conditional strengthening**

Use the same independence and bounded longitudinal density and support as in INTERVALS. Fix \(0<\mu<1/3\). Let
\[
   \max_x |g_x|\le g,\qquad 2g\le\gamma^3,\qquad\gamma\le g^\mu,\qquad
                  \max_x |J_x|\le J_{\max} .                       \tag{T1}
\]
For example take \(\gamma=(2g)^{1/3}\). This includes the ray \(J_x=g_x=g\) and open ranges of nonzero couplings around it, allowing independent disorder. The choices of \(\gamma,g\) are deterministic bounds. Set \(t=\log(1/g)\) and for sufficiently small \(g\) put
\[
               N_{\rm long}=\left\lfloor
                     \exp\!\left(\exp(t\sqrt{\log t})\right)
                                    \right\rfloor .                 \tag{T2}
\]
At every tagged site \(j\), uniformly in all ambient finite open chains and on the infinite line,
\[
 \Pr\left\{\sup_{0\le n\le N_{\rm long}}(1-C_j(n))
                  > C g^{5/4}\right\}
               \le C(1+t)g^{1/8}.                                  \tag{T3}
\]
For uniform positive kicks \(g\) and independent uniform fields on \([-\pi,\pi]\), take \(L_N,F_N,A_j\) as in RESONANCE §A. Then also
\[
           \mathbb E\sup_{1\le N\le N_{\rm long}}|L_N-F_N|
                                            \le C g^{1+1/50} .      \tag{T4}
\]
Thus the crossover formula (A2) and the first estimate of (A3) there hold throughout (T2). For example
\[
      \mathbb E L_N=\sin g+O(g^{1+1/50}+1/N).
\]
Constants and the smallness threshold can depend on \(\mu,H,M,J_{\max}\). This is an asymptotic result. The thresholds obtained by the proof need not be useful at accessible values of \(g\).

**Conditional strengthening.** If for every prescribed metaspin of creation scale \(i\) at every size the probability of failure of (I17) is bounded by \(\gamma^{b f(L_i)}\) for a fixed \(b>0\) and \(f\) from (L1), then (T3) and (T4) hold with **no upper limit on time**. This hypothesis follows from S in INTERVALS. A sufficient test is to use \(m_*\) from INTERVALS §1, that is, (I1) including optional omission of either or both endpoint kicks, on every free interval of length \(n\) with threshold \(\gamma^{p n}\), \(p=s_* a/(2K)\) as in §2, and assume failure probability at most \(\gamma^{b'(1+\log n)}\) with fixed \(b'>0\). The constants in this strengthening may depend on the spectral bound. In particular
\[
      \mathbb E|1-\mathcal M_j-A_j|\le Cg^{1+1/50},\qquad
              \mathbb E\mathcal M_j=1-\sin g+O(g^{1+1/50})           \tag{T5}
\]
under that input and the uniform distributions of (T4). We have no proof of this input at all sizes. The comparison uses [PROPAGATION](PROPAGATION.md), hence the curvature bound of [CURVATURE §2](CURVATURE.md). The conditional theorem also gives almost sure **operator-norm** convergence of the stroboscopic means of \(Z_j\) and strictly positive memory at every site in the infinite chain. These conclusions allow different kick angles within (T1).

## 2. Diagonalizing boxes to a larger length scale — **proved**

Use the choices in INTERVALS §4 including \(a=1/(10^4 K)\), \(\varepsilon=\gamma^{s_*}\) and the full history tests, with no assumption of (I2). Write \(T=\log(1/\gamma)\), so \(\mu t\le T\le t\). For any prescribed treatment at scale \(i\) either tested interval has length \(2L_i\le n\le K L_i\). For small enough \(\gamma\),
\[
       \gamma^{p n}\ge 2\varepsilon^{a L_i},\qquad
                        p=s_* a/(2K).
\]
Apply CLUSTERS (C1) with this fixed \(p\), using its constant \(c_1\), to each of the at most four endpoint choices. The estimate allows arbitrary fixed bonds and zero kicks. Stop requiring a probability estimate on treatments at the first scale \(k_*\) with
\[
                         L_{k_*}\ge c_1 T/(2K).
\]
At all earlier scales (C1) and a union bound for the two boxes give input 2 of LANDSCAPES with a fixed \(b>0\). Input 1 holds by (I31). Crucially, (I31) at **any** scale is unconditional. Its proof bounds the probability of the *intersection* of a current failure with the preceding local good event, including all previous successes. It uses the numerical thresholds of (I17), never an upper bound on their failure probability. The latter enters only when controlling the actual spatial history.

Run the actual history in a box of length \(l\) up through integer step \(k_*\), unless terminated. Set aside the termination event. Also discard an active spot anywhere at integer step \(k_*\), or any event \(\mathcal B_k(Q)\) anywhere in this box at \(k\ge k_*\). By LANDSCAPES and (I31), the total probability set aside is at most
\[
            C\gamma^{c f(l)}+C l\gamma^{c f(T)}                    \tag{T6}
\]
for some \(c>0\). Here \(L_{k_*}\) is between fixed positive multiples of \(T\), and \(\sum_{k\ge k_*}\gamma^{bL_k}\le C\gamma^{bL_{k_*}}\). On the remaining event there will be no more activations or treatments by the actual-history argument in INTERVALS §7, (I31). The convergent perturbative iteration gives an **exact** diagonalizer \(W\) as in INTERVALS §8. Use the exceptional set \(\mathcal R\) of the steps before the cutoff from LANDSCAPES. All metaspins are included. Its coverage estimate (L2) is under the original law. We take intersections and union bounds and never assert that (L2) holds after conditioning on the discarded set.

In the conditional strengthening we run all steps with the assumed estimate, using LANDSCAPES at all scales. Only the termination term of (T6) is needed. In either case, for any interval \(I\), both conjugations by \(W\) of an observable \(O\) on \(I\) have an interval decomposition of cost at most \(C\|O\|\) in weight
\[
                e^{\lambda|J\setminus(I\cup\mathcal R)|},
                \qquad \lambda=\kappa T,\qquad \kappa=1/(8K),        \tag{T7}
\]
by (I33) and INTERVALS §8.1.

We record two more features of that exact diagonalization. In the diagonal basis the period is \(e^{-iD}\), with
\[
 D=\sum_q E(q)+D_{\rm nn}+\sum_f D_f,\qquad
   \sup_x\sum_{f:\,x\in I(f)} e^{\lambda |I(f)|}\|D_f\|\le C.       \tag{T8}
\]
The first sum is over the final partition and each non-singleton support is contained in a metaspin. The extra term \(D_{\rm nn}\) is the sum of the remaining bare nearest-neighbor bonds. The last sum consists of the integrals of the surviving extracted diagonal profiles, taking Hermitian parts with the same domains. For the bound, \(e^{\lambda|I(f)|} B(f)\le \gamma^{|f|/2}\delta^{\|f\|}/f!\) by (I11) and \(\gamma/(\delta\varepsilon)\le\gamma^{3/4}\). Sum by last modification as in (I20). After the last treatment the extracted set only increases, so at fixed volume this gives an absolutely convergent limit of the diagonal terms. The error from the perturbation tends to zero by §8 of INTERVALS. A diagonal profile has period given by exponentiating its integral, proving (T8).

## 3. Control through an exponential in the box radius — **proved**

Write \(B_r=\Lambda\cap[j-r,j+r]\). Choose a constant \(b\ge1\) sufficient for (D4) in PROPAGATION with \(d=10\), \(u=1/4\) and \(C_1\) from (P10), and choose \(a_0=20+8b\). These are fixed as \(g\to0\). We use \(a_0\) for the time exponent in (D1), unrelated to the threshold parameter \(a\) in (I17). For \(r\) sufficiently large we claim
\[
 \sup_{0\le n<\lceil e^{a_0r}\rceil}
       \|\alpha_{B_r}^n(Z_j)-\alpha_{\Lambda}^n(Z_j)\|
                                \le e^{-b r},                     \tag{T9}
\]
except with probability at most
\[
                C\gamma^{c f(r)}+C r\gamma^{c f(T)} .             \tag{T10}
\]
The second term is omitted under the conditional input. Positive constants in exponents can be decreased. The same event works if the ambient interval is replaced by **any** intermediate interval containing \(B_r\). This statement is trivial if \(B_r=\Lambda\), so assume \(r+1\le|B_r|\le2r+1\).

Apply (T6)–(T8) in \(B_r\). Set \(m=\lfloor r/4\rfloor\) and \(I_q=B_r\cap[j-qm,j+qm]\) for \(q=1,2,3\). On each side require the half-coverage bound (L2) in each of the three successive segments of length \(m\) starting just outside \(j\), whenever that whole segment is present. The failure probability adds at most \(6\gamma^{c' f(m)}\), absorbed in (T10) since \(m\ge r/5\) for large \(r\). We obtain an approximant on \(I_3\) to the free orbit at time \(n\) with norm error at most
\[
                  C e^{-\lambda m/2}+C n m e^{-\lambda m}.        \tag{T11}
\]
First apply (T7) to \(W^* Z_j W\), discarding contributions outside \(I_1\) at cost \(C e^{-\lambda m/2}\). In evolving the retained operator by (T8), all diagonal gates commute, so one may omit every term disjoint from \(I_1\) exactly. Of the terms meeting \(I_1\), no partition support extends beyond \(I_2\), since that would cover a whole second segment by a metaspin. No term in \(D_{\rm nn}\) meeting \(I_1\) extends beyond \(I_2\), by range alone. Other terms extending beyond \(I_2\) have total norm at most \(C m e^{-\lambda m}\) by (T8). Omitting these in the conjugation costs at most \(C n m e^{-\lambda m}\) by integration. The result has support in \(I_2\) and bounded norm. Conjugate back by \(W\), using (T7) and now the third segments to truncate to \(I_3\). On a side with a partially missing segment no term can exit the corresponding radius in the box on that side.

As in NOTES §2.5, \(U_\Lambda=(U_{B_r}\otimes U_{\Lambda\setminus B_r})E\), where the crossing gates \(E\) are disjoint from \(I_3\). In comparing the two Heisenberg orbits by telescoping, the term from the free orbit at each step has norm bounded by its commutator norm with \(E\), hence twice (T11). The total error through time \(n\) is at most
\[
                  C n e^{-\lambda m/2}+ C n^2 m e^{-\lambda m}.
\]
Since \(\lambda=\kappa T\to\infty\), taking for example \(\lambda\ge300a_0\) proves (T9) for all large \(r\). The estimate only uses the two crossing bonds, so holds also for the infinite ambient line and for all intermediate intervals.

## 4. Using the curvature estimate for longer averaging times — **proved**

For either of the initial radii \(r_0=\lfloor g^{-1/8}\rfloor\) and \(r_0=\lfloor g^{-1/500}\rfloor\), take the sequence \(r_k=2^k r_0\). In the unconditional case use the last such radius \(r_{\rm end}\) at most
\[
                    R_*=\lfloor \gamma^{-c f(T)/4}\rfloor ,
\]
where \(c\) is a common positive exponent in (T10). In the conditional case use the whole sequence. Observe
\[
             \frac{\log R_*}{t\sqrt{\log t}}\longrightarrow\infty
\]
since \(T\ge\mu t\) and \(f(T)\ge\eta\log T\). Hence \(R_*\ge2 r_0\) and \(N_{\rm long}\le e^{r_{\rm end}}\) for sufficiently small \(g\). If a box already fills the ambient interval all later comparisons are identities.

Apply (D1) between \(B_r\) and \(B_{2r}\) for every consecutive pair in the chosen sequence. Their lengths are at most \(4r+1\le10r\). The dependence on \(h_j\) is exactly \(V e^{-ih_j Z_j}\) with \(V\) independent of this field. By (T9) and (D1), outside (T10) and a further probability \(C e^{-5b r}\), the operator means (including their limits) differ by at most \(3e^{-b r}\) simultaneously for all \(N\). We do **not** condition on (T9) to use (D1).

The total failure probability over the chosen sequence, including (T9) at \(r_{\rm end}\) if applicable, is smaller than any power of \(g\). Indeed \(\sum_{k\ge0}\gamma^{c f(r_k)}\le 2\gamma^{c f(r_0)}\) for small \(\gamma\), and \(f(r_0)\) grows at least linearly in \(t\). In the unconditional case the second terms in (T10) sum to at most \(2 C R_*\gamma^{c f(T)}\) with \(f(T)\to\infty\). Summing the norm errors now gives, except with that total probability,
\[
 \sup_{1\le N\le\infty}
    \|S_{B_{r_0},N}(Z_j)-S_{B_{r_{\rm end}},N}(Z_j)\|
                                  \le 6e^{-b r_0}.                  \tag{T12}
\]
For the conditional case replace \(B_{r_{\rm end}}\) by \(\Lambda\), including the infinite line by (D3). In that case (T10) is summable at fixed sufficiently small \(g\) also. Thus almost surely, irrespective of failures at earlier radii, the norm limit of the spin means exists on the line and has exponential tails in distance. It is nonzero by (D4)–(D5) and (P10). This holds simultaneously for all sites. For example one may instead center the growing boxes at the origin, taking \(r\) large enough that the fixed \(j\) is within \(r/4\) of zero and reducing \(m\) in §3 to \(\lfloor r/6\rfloor\). Then all means converge along common boxes and mutually commute by simplicity, which also follows from (W10)–(W11).

## 5. Conclusion and checks

**Proved.** For (T3) take the larger initial radius. In \(B_{r_0}\) the exact conclusion of NOTES §2.5 for \(a=1/8\) there gives a conserved involution within \(C g^{5/8}\) of \(Z_j\), except with probability \(C(1+t)g^{1/8}\). Its distance to the time mean is no larger, since averaging is contractive. By (T12) the same \(O(g^{5/8})\) norm closeness to \(Z_j\) holds for the limiting spin mean in the last box, including the conditional infinite-volume case. The change of \(Z_j\) under any number of steps there has norm at most twice its distance to this invariant mean. In the unconditional case use (T9) in the last box for the required times to transfer the conclusion to \(\Lambda\). Apply NOTES (1) to prove (T3).

For (T4) take the smaller initial radius. Use RESONANCE (A1) for the entire short chain \(B_{r_0}\) with all averaging times. The comparator \(F_N\) is unchanged since the available neighbors of \(j\) are the same in that box and in \(\Lambda\). By (T12) and the final application of (T9) where needed, the cost of comparing the autocorrelation averages is smaller than any power of \(g\) in expected supremum over the indicated times. Indeed a spin mean error in operator norm bounds the tracial pairing error, and one can use the trivial error 2 on the discarded events. This proves (T4). Letting \(N\to\infty\) in the conditional case and using \(\mathbb E A_j=\sin g\) gives (T5).

**Numerical.** verify_longtime.py tests locality truncations and telescoping behind (T11) and the asymptotic comparison of scales. It also retains tests of an earlier way of controlling long averages by restricting the exact diagonal energies and using short-box spacings. The proof here instead uses verify_curvature.py and verify_propagation.py for checks of (P5), (D1) and the time and dimension balances. Scale examples use illustrative constants and do not identify a permissible coupling threshold.

**Unresolved.** At fixed nonzero kick the second term of (T10) eventually precludes this unconditional argument on larger boxes. The small-cluster proof of (C1) uses that the number of bare configurations grows at most exponentially in \(T\) with small coefficient in the exponent. Neither the large-time conclusion at fixed coupling nor the infinite-volume spectral hypothesis follows unconditionally from these estimates for ordinary homogeneous interactions.
