# Research process excerpt

- Agent: Codex CLI (0.177.3), model gpt-6.3-astra, reasoning effort "max"
- Run start 2027-01-01 04:45:22Z, end 2027-01-01 06:46:17Z (UTC; 2.02 h wall clock)
- Each entry: UTC timestamp, elapsed time since run start, then the item.
- Legend: **MSG** agent progress message · **CMD** command run (exit code, duration) with `→` output excerpt · **WEB** literature search/page open · **PATCH** file edit · **IMG** image viewed

**2027-01-01T04:45:30Z** (+0:00:08) **MSG**

> I’ll start by reading Appendix K alongside the repair and reviews, then trace the claims it needs from the other appendices. I’ll keep the paper local and record the verdicts, proof changes, and numerical checks in the run directory.

**2027-01-01T04:46:35Z** (+0:01:13) **MSG**

> I found three counts that need separate bounds. They cover all regular roots, roots that could pass the numerical tests, and localized roots used in the window proof. I’ll make those distinctions explicit and check where each bound enters the Haar integral.

**2027-01-01T04:46:35Z** (+0:01:13) **CMD** (exit 0)

```
[wrote file NOTES.md, 16 lines]
 date; df -h .; du -sh .; command -v kpsewhich; kpsewhich revtex4-2.cls; kpsewhich amsmath.sty; ls -al .tmp
```
First lines of `NOTES.md` (16 lines):
```
# W1 working verdicts
| Claim | Current status as of 23:46 EST |
|---|---|
| T1–T3 | Checking scalar density, determinant and reference exponents |
| restricted divergence | Checking signs, complex trace and conditional quantifiers |
| T5–T6 | Prospective pass for localized roots. Separate count for possibly accepted roots on bad data |
| T7a, T7 | Checking full Leibniz graph, support and power bounds, K10 |
| T8 | Checking K12, relative order of mass, record, geometry and image tolerances |
| T4, T9, joint E | Checking admissible vs selected, band and precision costs, P3 interface |
## Read and planned
- Read Appendix K, F7, F9–F14 interfaces, W2/W3 and W10/W11, E/P3 and access, repair discussion at lines 1854–2117, review2 part (b), external priorities. Do not infer a bound conditioned on a selected record or a single
[1 line(s) removed]
```
→
```
Thu Dec 31 23:46:35 EST 2026
Filesystem                                                                      Size  Used Avail Use% Mounted on
<host>:   20T   11T  9.1T  55%
43M	.
<path>
total 15
drwxr-xr-x 2 2 Dec 31 23:45 .
drwxr-xr-x 8 11 Dec 31 23:46 ..
[1 line(s) removed]
```

**2027-01-01T04:46:41Z** (+0:01:19) **CMD** (exit 0)

```
date; type -a tectonic; tectonic --version; tectonic --help | head -90; ls -lah ~/.cache/Tectonic* ~/.cache/tectonic* ~/.config/Tectonic* 2>/dev/null; env | grep -Ei 'tex|home=|cache_home'; head -30 files/paper/appendix.tex; cat files/paper …
```
→
```
Thu Dec 31 23:46:41 EST 2026
tectonic is <path>
tectonic 0.15.0Tectonic 0.15.0
Tectonic 0.15.0
Process a (La)TeX document
USAGE:
    tectonic [FLAGS] [OPTIONS] <input>
[… 105 lines omitted …]
263:Listing the entries of a logarithmic-degree tensor could cost $m^{O(\log m)}$. Lemma~\ref{lem:W11} controls the norm of a sum of corrected Gaussian expressions before extracting coefficients. Only a fixed number of s …
265:\section{Transferring the estimate to the actual circuit}\label{sec:transfer-main}
275:Appendix~\ref{app:transfer} proves this estimate by counting every eligible root. For fixed mask and grid value, the field equations can be solved locally for the field or for a set of circuit coordinates. Changing b …
277:The two smooth windows pose a second difficulty. Their number operators commute with one another before detection, but the threshold projector need not commute with them. Lemma~\ref{lem:T7} controls the projected \em …
279:Lemma~\ref{lem:T8} finds a root with the required margins on typical true records. \hyperref[lem:T9]{T9} bounds the cost of \emph{any} passing selection, made before the weight estimator draws its coins. The lower bo …
284:At a circuit with click distribution $\pi$, start from a mask and either stay or flip a uniformly chosen bit with equal probabilities. Given the intermediate mask $t$, redraw from $t$ and its neighbors with weights $ …
291:The reduction \hyperref[lem:P3]{P3} caps each attempt at $m^5$ steps and uses at most $m^4$ independent attempts, followed on success by $m^2$ horizontal steps. The joint version in Appendix~\ref{sec:joint} evaluates …
```

**2027-01-01T04:49:24Z** (+0:04:02) **MSG**

> The root density calculation gives an exact scalar Jacobian. Its \(m^{-2}\) factor cancels the three polynomial prefactors from the Dirichlet, cosine, and sphere densities. I’ll include that calculation and use a shorter induction for freezing coefficients that keeps the derivative order visible.

**2027-01-01T04:49:28Z** (+0:04:06) **CMD** (exit 0)

```
date; ls -l files/python; ./files/python - [inline script, 2 lines]
cat files/paper/main.tex | tail -20; cat /sys/fs/cgroup/cpuset.cpus.effective 2>/dev/null; git status --short; mkdir -p .tmp/cache .tmp/home .tmp/build; cp -a ~/.cache/Tectonic .tmp/cache/
```
→
```
Thu Dec 31 23:49:24 EST 2026
lrwxrwxrwx 1 36 Dec 31 23:45 files/python -> <path>
2.4.6 1.17.1 1.14.0
\clearpage
\onecolumngrid
\input{guide}
\clearpage
[… 10 lines omitted …]
  \let\@input@\@gobble
\fi
\bibliography{refs}
\ifdefined\savedBibInput\let\@input@\savedBibInput\fi
\makeatother
\end{document}
?? NOTES.md
```

**2027-01-01T04:50:09Z** (+0:04:47) **CMD** (exit 0)

```
date; uname -m; ls -lah .tmp; grep -n 'ref\({lem:T\|{eq:T\|{eq:phase-\|{sec:div\|{eq:all-images\|{sec:frozen\|{sec:slack\|{sec:thresholds\|{lem:rootint\|{lem:window\)' files/paper/*.tex | grep -v transfer.tex | cut -c1-120
```
→
```
Thu Dec 31 23:50:09 EST 2026
x86_64
total 16K
drwxr-xr-x 5 5 Dec 31 23:49 .
drwxr-xr-x 8 11 Dec 31 23:46 ..
drwxr-xr-x 2 2 Dec 31 23:49 build
drwxr-xr-x 3 3 Dec 31 23:49 cache
drwxr-xr-x 2 2 Dec 31 23:49 home
files/paper/app_status.tex:7:W8 combines trial \eqref{eq:trial}, the identities in Appendix~\ref{sec:cancel} and two cha
files/paper/app_status.tex:19:\item Begin with T5--T9 in Appendix~\ref{app:transfer}, especially the ordered contraction
files/paper/main.tex:275:Appendix~\ref{app:transfer} proves this estimate by counting every eligible root. For fixed mas
files/paper/main.tex:277:The two smooth windows pose a second difficulty. Their number operators commute with one anothe
files/paper/main.tex:279:Lemma~\ref{lem:T8} finds a root with the required margins on typical true records. \hyperref[le
```

**2027-01-01T04:50:42Z** (+0:05:20) **MSG**

> I’ll test the mixed-word identity two ways on small Fock spaces. One calculation will follow a fitted root through successive circuit perturbations. The other will enumerate which derivatives hit later coefficients. Comparing them should catch ordering errors, including any accidental move of the threshold projector.

**2027-01-01T04:50:43Z** (+0:05:21) **CMD** (exit 0)

```
[wrote file .tmp/env, 3 lines]
[wrote file submission/code/jets.py, 169 lines]
source .tmp/env
./files/python - [inline script, 5 lines]
```
→
```
[1.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00
 0.00000000e+00 0.00000000e+00 0.00000000e+00 1.11022302e-15] [ 1.00000000e+00  0.00000000e+00  0.00000000e+00  4.44089210e-16
  0.00000000e+00  4.44089210e-16  4.44089210e-16 -1.77635684e-15]
```

**2027-01-01T04:51:35Z** (+0:06:13) **CMD** (exit 0)

```
[wrote file submission/code/root.py, 187 lines]
source .tmp/env
./files/python submission/code/root.py; date
```
→
```
5 2 pivot (0.34940298743031034-0.0005945191512500254j) centers [np.complex128(0.45342+0.00356j), np.complex128(0.05419+0.0181j), np.complex128(-0.02765+0.00046j)]
6 33 pivot (-0.03742665141873129+0.04337576248158651j) centers [np.complex128(-0.20932-0.18353j), np.complex128(-0.20612-0.14036j), np.complex128(0.50767-0.36259j)]
7 9 pivot (-0.02434982375432304+0.014084670239350363j) centers [np.complex128(-0.38854-0.17145j), np.complex128(-0.36839-0.01715j), np.complex128(-0.8331+0.65471j)]
8 1 pivot (0.02214690103454421+0.00416773586568278j) centers [np.complex128(0.46365-0.17625j), np.complex128(0.1657+0.02833j), np.complex128(0.10635-0.11031j)]
9 1 pivot (0.10792853690263395+0.0007678810833812305j) centers [np.complex128(0.51135-0.04608j), np.complex128(0.26776-0.09423j), np.complex128(0.06038-0.0593j)]
10 2 pivot (0.10041440580348744-0.004859056239837268j) centers [np.complex128(0.21022+0.01045j), np.complex128(-0.30542-0.00706j), np.complex128(0.24914+0.00304j)]
Thu Dec 31 23:51:35 EST 2026
```

**2027-01-01T04:51:42Z** (+0:06:20) **CMD** (exit 0)

```
date; source .tmp/env; ./files/python - [inline script, 9 lines]
```
→
```
Thu Dec 31 23:51:42 EST 2026
direction 6 7.15749512893306e-16
direction 8 5.560735856740271e-16
```

**2027-01-01T04:52:30Z** (+0:07:08) **MSG**

> The first planted-root checks passed for 5 through 10 modes. I also compared the field and frame derivatives from two independent calculations at 6 and 8 modes. They agreed within \(8\times10^{-16}\). These are finite algebra checks. The uniform probability estimates still need the analytic proof.

**2027-01-01T04:52:32Z** (+0:07:10) **CMD** (exit 0)

```
[wrote file submission/code/fock.py, 79 lines]
[wrote file submission/code/words.py, 130 lines]
source .tmp/env
./files/python submission/code/words.py; date
```
→
```
m= 8 n=4 word=P                 1 forests      1 distinct  |unfrozen|=2.3636e-02 |edge sum|=0.0000e+00 err/L1=2.34e-16 0.00s
m= 8 n=4 word=33                2 forests      2 distinct  |unfrozen|=1.1144e-03 |edge sum|=1.2737e-03 err/L1=3.44e-16 0.01s
m= 8 n=4 word=yx1               6 forests      6 distinct  |unfrozen|=3.8510e-04 |edge sum|=3.7677e-04 err/L1=3.25e-16 0.03s
m= 8 n=4 word=123               6 forests      6 distinct  |unfrozen|=7.1708e-02 |edge sum|=7.1183e-02 err/L1=2.3e-16 0.03s
m= 8 n=4 word=PPPP             24 forests     14 distinct  |unfrozen|=1.1477e-02 |edge sum|=9.9257e-04 err/L1=1.6e-15 0.06s
m= 8 n=4 word=3x12             24 forests     24 distinct  |unfrozen|=3.2034e-02 |edge sum|=3.2035e-02 err/L1=7.75e-16 0.09s
m= 8 n=4 word=x2s13           120 forests    120 distinct  |unfrozen|=5.4133e-03 |edge sum|=5.4136e-03 err/L1=1.26e-16 0.42s
m= 8 n=4 word=PPPPPP          720 forests    132 distinct  |unfrozen|=7.3580e-03 |edge sum|=1.1397e-03 err/L1=5.11e-15 0.48s
Thu Dec 31 23:52:32 EST 2026
```

**2027-01-01T04:54:01Z** (+0:08:39) **CMD** (exit 0)

```
[wrote file submission/code/finite.py, 189 lines]
source .tmp/env; ./files/python submission/code/finite.py | tee .tmp/finite.log; date
```
→
```
m 5 n 4 attempts 2
Traceback (most recent call last):
  File "submission/code/finite.py", line 189, in <module>
    main()
  File "submission/code/finite.py", line 176, in main
    a, b, c, d, e, slopes = differential(ref,args.n)
                            ^^^^^^^^^^^^^^^^^^^^^^^^
  File "submission/code/finite.py", line 51, in differential
    assert_small(norm(eta-h.eta.a[0]), 2e-6)
  File "submission/code/finite.py", line 16, in assert_small
    assert np.isfinite(x) and x < tol, (x, tol)
           ^^^^^^^^^^^^^^^^^^^^^^^^^^
AssertionError: (np.float64(3.7065339840246225), 2e-06)
Thu Dec 31 23:54:01 EST 2026
```

**2027-01-01T04:54:11Z** (+0:08:49) **CMD** (exit 0)

```
source .tmp/env; ./files/python - [inline script, 11 lines]
date; tail .tmp/test_words*.log
```
→
```
0.7509690437373857 2.8305244335018383e-16
[-4.81482486e-34-2.63099727e-17j  3.74266514e-02+4.33757625e-02j
  2.08081664e-01-2.17069839e-03j  1.24422843e-01+3.46435329e-03j
 -2.03540025e-01-4.50289901e-02j]
Thu Dec 31 23:54:11 EST 2026
==> .tmp/test_words10.log <==
m=10 n=4 word=PPPPPPPP      40320 forests   1430 distinct  |unfrozen|=1.1552e-06 |edge sum|=1.1778e-06 err/L1=2.77e-15 9.37s
[… 5 lines omitted …]
m= 8 n=4 word=yx1               6 forests      6 distinct  |unfrozen|=3.8510e-04 |edge sum|=3.7677e-04 err/L1=3.25e-16 0.03s
m= 8 n=4 word=123               6 forests      6 distinct  |unfrozen|=7.1708e-02 |edge sum|=7.1183e-02 err/L1=2.3e-16 0.03s
m= 8 n=4 word=PPPP             24 forests     14 distinct  |unfrozen|=1.1477e-02 |edge sum|=9.9257e-04 err/L1=1.6e-15 0.07s
m= 8 n=4 word=3x12             24 forests     24 distinct  |unfrozen|=3.2034e-02 |edge sum|=3.2035e-02 err/L1=7.75e-16 0.09s
m= 8 n=4 word=x2s13           120 forests    120 distinct  |unfrozen|=5.4133e-03 |edge sum|=5.4136e-03 err/L1=1.26e-16 0.44s
m= 8 n=4 word=PPPPPP          720 forests    132 distinct  |unfrozen|=7.3580e-03 |edge sum|=1.1397e-03 err/L1=5.11e-15 0.51s
m= 8 n=4 word=3333333        5040 forests    429 distinct  |unfrozen|=3.7726e-04 |edge sum|=3.7867e-04 err/L1=7.01e-15 1.81s
```

**2027-01-01T04:54:17Z** (+0:08:55) **CMD** (exit 0)

```
date; source .tmp/env
./files/python submission/code/words.py --m 8 --n 4 --words P 33 yx1 123 PPPP 3x12 x2s13 PPPPPP 3333333 123xy123 3333333333 PPPPPPPPPP > .tmp/test_words8.log 2>&1 &
a=$!
./files/python submission/code/words.py --m 6 --n 6 --words 123xy123x > .tmp/test_words6.log 2>&1 &
b=$!
./files/python submission/code/words.py --m 10 --n 4 --words PPPPPPPP 33333333 32sy1xP21 > .tmp/test_words10.log 2>&1 &
c=$!
wait $a; wait $b; wait $c
cat .tmp/test_words*.log; date
```
→
```
Thu Dec 31 23:52:48 EST 2026
m=10 n=4 word=PPPPPPPP      40320 forests   1430 distinct  |unfrozen|=1.1552e-06 |edge sum|=1.1778e-06 err/L1=2.77e-15 9.37s
m=10 n=4 word=33333333      40320 forests   1430 distinct  |unfrozen|=8.1604e-07 |edge sum|=9.3712e-07 err/L1=7.95e-16 9.27s
m= 8 n=4 word=P                 1 forests      1 distinct  |unfrozen|=2.3636e-02 |edge sum|=0.0000e+00 err/L1=2.34e-16 0.00s
m= 8 n=4 word=33                2 forests      2 distinct  |unfrozen|=1.1144e-03 |edge sum|=1.2737e-03 err/L1=3.44e-16 0.01s
m= 8 n=4 word=yx1               6 forests      6 distinct  |unfrozen|=3.8510e-04 |edge sum|=3.7677e-04 err/L1=3.25e-16 0.03s
m= 8 n=4 word=123               6 forests      6 distinct  |unfrozen|=7.1708e-02 |edge sum|=7.1183e-02 err/L1=2.3e-16 0.03s
m= 8 n=4 word=PPPP             24 forests     14 distinct  |unfrozen|=1.1477e-02 |edge sum|=9.9257e-04 err/L1=1.6e-15 0.07s
m= 8 n=4 word=3x12             24 forests     24 distinct  |unfrozen|=3.2034e-02 |edge sum|=3.2035e-02 err/L1=7.75e-16 0.09s
m= 8 n=4 word=x2s13           120 forests    120 distinct  |unfrozen|=5.4133e-03 |edge sum|=5.4136e-03 err/L1=1.26e-16 0.44s
m= 8 n=4 word=PPPPPP          720 forests    132 distinct  |unfrozen|=7.3580e-03 |edge sum|=1.1397e-03 err/L1=5.11e-15 0.51s
m= 8 n=4 word=3333333        5040 forests    429 distinct  |unfrozen|=3.7726e-04 |edge sum|=3.7867e-04 err/L1=7.01e-15 1.81s
Thu Dec 31 23:54:17 EST 2026
```

**2027-01-01T04:54:19Z** (+0:08:57) **CMD** (exit 0)

```
source .tmp/env; ps -p 455,456,457 -o pid,cmd
for test_pid in 455 456 457; do if ps -p "$test_pid" -o args= | grep -q '^./files/python submission/code/words.py'; then kill -TERM "$test_pid"; fi; done
sed -i 's/T = (R.H - R)\/m/T = (R.H - R).T\/m  # eta(C_i C_j*) = (conj R_ij - R_ji)\/m/' submission/code/root.py
./files/python submission/code/finite.py | tee .tmp/finite.log; date
```
→
```
    PID CMD
    455 ./files/python submission/code/words.py --m 8 --n 4 --words P 33 yx1 123 PPPP 3x12 x2s13 PPPPPP 3333333 123xy123 3333333333 PPPPPPPPPP
    456 ./files/python submission/code/words.py --m 6 --n 6 --words 123xy123x
    457 ./files/python submission/code/words.py --m 10 --n 4 --words PPPPPPPP 33333333 32sy1xP21
m 5 n 4 attempts 2
  ket, column, eta derivative errors 2.62e-11 4.89e-10 1.68e-10
  log density ratio -0.0151308  abs Jacobian log error 1.11e-10
[… 34 lines omitted …]
  log density ratio 0.0438095  abs Jacobian log error 4.52e-11
  center slopes at 1e-3, 1e-5, 1e-7 0.0828167 0.0826704 0.0826689
  null, D residual 3.82e-18 1.41e-17  projector commutator 0.00531
  adjoint residual 1.29e-21 omitted divergence 4.02e-06  localized residual 1.72e-21 boundary 2.04e-06
  Fourier error 1.23e-16 swapped center error 0.0028 target 0.00343
elapsed 1.88s
Thu Dec 31 23:54:19 EST 2026
```

**2027-01-01T04:55:40Z** (+0:10:18) **MSG**

> A finite-difference check caught a transpose in my test code for the divergence. I corrected it and restarted the higher-order tests. With the correction, Fourier inversion at the original center agreed with direct Fock calculation within \(1.3\times10^{-16}\). Substituting the shifted center while keeping the original quotient gave visible errors in all six cases.

**2027-01-01T04:55:40Z** (+0:10:18) **MSG**

> I found a way to simplify T8. Smoothing the mask likelihood and using the paper’s single-bit variance bound gives an upper-tail estimate smaller than every inverse power. That lets me charge failures over all roots at the final circuit, avoiding the need to carry shifted pilot vectors through a change of mask. I’ll check the moment and conditioning steps in detail.

**2027-01-01T04:57:15Z** (+0:11:53) **MSG**

> The likelihood argument now gives an explicit bound of order \(\exp(-c\sqrt m/\log m)\) at fixed slack. It uses the mean limit from F2 and the variance inequality from S1. I’ll use it to check the alignment derivative at every deterministic grid root, then control the derivative between grid points.

**2027-01-01T04:57:15Z** (+0:11:53) **CMD** (exit 0)

```
[appended to file NOTES.md, 9 lines]
[wrote file progress.md, 3 lines]
date
```
First lines of `NOTES.md` (9 lines):
```
## 23:57 EST — technical findings
- T1 scalar map (p+,p-,cos) to complex parallel coordinate and squared perpendicular radius has absolute determinant ||Bcal||^4 sqrt(p+p-) |L+-L-| |Vand(L)|. The m^-2 cancels O(m), O(sqrt m), O(sqrt m) from Dirichlet, co
- eta(uv*/m) by skew basis = m^-2 sum[(dv)*Xu-(Xv)*du]. Verified finite signs of trace and seven limiting combinations by hand. At limiting root p0=d q Z0 positive, omega123~mu, omega3~0. F7 after finite rank removal (in
- T6 counts all localized roots <=2, shifted <=2(1+2/eps)^13, fixed S,v,theta. Geometric candidates without sparse test have an exponential packing bound by site max separation. Can force <=2 possible accepted roots acro
- T7a: use arbitrary variable prefix times a frozen suffix. Move first frozen derivative into prefix, subtract each one-hit modified later coefficient. Each hit removes <=2 designations and one suffix position, supplies 
- **New T8/K12 proof**. Set hflip=1/(m+1). B=log(P^h/R), log(P/R)<=B+1, E g(U)=E B<=E log(P/R) by KL. g Lipschitz O(m log m) by circuit speed and P^h>=e^-1 P. Haar yields exp(-c m/log^2 m) upper at fixed slack. B has bit
- Pin: W3 scalar test m^-3/2 after W2; g_r/D_r(m-3) has bounded prefactor by Stirling, c_L²~pi L. Can take m^-3 W_* for W3. Determinant lower loses m, reference integral <=6m^4 per grid. T4 m^(2-D1); grid <=3m² and <=9 i
- Numerical scripts jets, root, fock, words, finite in submission/code. First test implementation used transposed eta in root.py. Independent central difference caught it, fixed, all initial runs with old code discarded.
```
→
```
Thu Dec 31 23:57:15 EST 2026
```

**2027-01-01T04:59:00Z** (+0:13:38) **CMD** (exit 0)

```
[wrote file submission/writeup.tex, 267 lines]
date
```
→
```
Thu Dec 31 23:59:00 EST 2026
```

**2027-01-01T05:00:10Z** (+0:14:48) **MSG**

> The order-eight mixed word passed all 40,320 derivative assignments. The order-ten third-mode power also passed, with a discrepancy of \(2\times10^{-13}\) relative to the sum of term norms. I’m writing out the reference measure and keeping the band, image, and base tests separate so their quantifiers can be checked independently.

**2027-01-01T05:00:10Z** (+0:14:48) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 175 lines]
date
```
→
```
Fri Jan  1 00:00:10 EST 2027
```

**2027-01-01T05:01:29Z** (+0:16:07) **MSG**

> The reference measure section is drafted. It keeps the third image unrestricted through T1–T3 and proves the clipped determinant estimate for every third image. I’ll now spell out the conditional inverse and divergence estimates needed to place both window centers.

**2027-01-01T05:01:29Z** (+0:16:07) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 232 lines]
date
```
→
```
Fri Jan  1 00:01:29 EST 2027
```

**2027-01-01T05:01:33Z** (+0:16:11) **CMD** (exit 0)

```
date; tail -n 2 .tmp/test_words*.log; wc -c submission/writeup.tex; grep -n 'x_\\circ\|mathfrak T' submission/writeup.tex; ls -la .tmp/build
```
→
```
Fri Jan  1 00:01:33 EST 2027
==> .tmp/test_words10.log <==
m=10 n=4 word=PPPPPPPP      40320 forests   1430 distinct  |unfrozen|=5.9426e-05 |edge sum|=3.2939e-05 err/L1=2.36e-15 9.05s
m=10 n=4 word=33333333      40320 forests   1430 distinct  |unfrozen|=3.1677e-06 |edge sum|=1.6508e-06 err/L1=2.82e-16 8.90s
==> .tmp/test_words6.log <==
==> .tmp/test_words8.log <==
m= 8 n=4 word=3333333333  3628800 forests  16796 distinct  |unfrozen|=2.4430e-03 |edge sum|=2.4311e-03 err/L1=1.96e-13 113.31s
[… 7 lines omitted …]
224:as in \Kdep{lem:W2}{W2}. Let $\mathfrak T$ be the integer band
229: P_{{\rm w},n}=\one_{\mathfrak T}(n)\|\Pi_S W\Psi_n\|^2,\qquad
406:$-\tfrac\alpha2\log(1+\nu)+f_0(x_\circ)-x_\circ\log a-\log t+
408:$\Ent(c,x_\circ)=-c\log t-x_\circ\log a$ and $d=t\gamma$.
total 15
drwxr-xr-x 2 2 Dec 31 23:49 .
drwxr-xr-x 5 11 Dec 31 23:57 ..
```

**2027-01-01T05:03:15Z** (+0:17:53) **MSG**

> The divergence calculation gives the positive limiting pivot \(d q Z_0\). I’ve included the finite antilinear correction and the derivatives of the moving frame coefficients. Next I’ll separate the deterministic counting argument from the probability that a root satisfies its hypotheses.

**2027-01-01T05:03:16Z** (+0:17:54) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 300 lines]
sed -i 's/The \\*\\*inner pilot test\\*\\*/The \\emph{inner pilot test}/' submission/writeup.tex
date
```
→
```
Fri Jan  1 00:03:16 EST 2027
```

**2027-01-01T05:05:19Z** (+0:19:57) **MSG**

> The counting proof now uses one unshifted witness to bound a single real spectral subspace of dimension at most 13. All shifted preimages use that same subspace. I’ll next give the mixed-word proof with an explicit count of cutoff margins and coefficient derivatives for each fixed word length.

**2027-01-01T05:05:19Z** (+0:19:57) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 319 lines]
date
```
→
```
Fri Jan  1 00:05:19 EST 2027
```

**2027-01-01T05:05:25Z** (+0:20:03) **CMD** (exit 0)

```
date; tail -n 2 .tmp/test_words*.log; wc -w submission/writeup.tex; grep 'label{thm:gap}' files/paper/app_sampling.tex; python3 - [inline script, 3 lines]
```
→
```
Fri Jan  1 00:05:25 EST 2027
==> .tmp/test_words10.log <==
m=10 n=4 word=PPPPPPPP      40320 forests   1430 distinct  |unfrozen|=5.9426e-05 |edge sum|=3.2939e-05 err/L1=2.36e-15 9.05s
m=10 n=4 word=33333333      40320 forests   1430 distinct  |unfrozen|=3.1677e-06 |edge sum|=1.6508e-06 err/L1=2.82e-16 8.90s
==> .tmp/test_words6.log <==
==> .tmp/test_words8.log <==
m= 8 n=4 word=3333333333  3628800 forests  16796 distinct  |unfrozen|=2.4430e-03 |edge sum|=2.4311e-03 err/L1=1.96e-13 113.31s
m= 8 n=4 word=PPPPPPPPPP  3628800 forests  16796 distinct  |unfrozen|=2.2198e-01 |edge sum|=3.4127e-02 err/L1=5.99e-15 117.93s
8821 submission/writeup.tex
\begin{theorem}[F12(a,b) and S1, local chain]\label{thm:gap}\label{lem:S1}
```

**2027-01-01T05:06:37Z** (+0:21:15) **MSG**

> The mixed-word proof is drafted. Each derivative that hits a coefficient removes at most two designated factors and contributes \(m^{-1/2}\). That pays for the loss and leaves the required \(m^{-j/4}\) amplitude bound. Both integrations by parts use only one derivative of a cutoff, and the projector stays to the left of all number operators.

**2027-01-01T05:06:37Z** (+0:21:15) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 218 lines]
date
```
→
```
Fri Jan  1 00:06:37 EST 2027
```

**2027-01-01T05:07:42Z** (+0:22:20) **MSG**

> The Fourier proof now tracks the square root of the determinant ratio through the high-frequency integral. Splitting each frequency at \(\pi m\) gives the factor \(\pi^{1/3}m^{-1/6}\) in the exponent. The remaining tail decays like \(\exp(-c_jm^{1/6})\), including later periods.

**2027-01-01T05:07:42Z** (+0:22:20) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 191 lines]
date
```
→
```
Fri Jan  1 00:07:42 EST 2027
```

**2027-01-01T05:09:36Z** (+0:24:14) **MSG**

> The all-images estimate now takes the union over grid values and exact roots before testing the third image or selecting a candidate. The order-nine mixed-word check at six modes also passed. I’ll finish the argument that a passing rounded point represents an exact root, including the guard bits needed when two readings follow different numerical paths.

**2027-01-01T05:09:37Z** (+0:24:15) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 327 lines]
date
```
→
```
Fri Jan  1 00:09:37 EST 2027
```

**2027-01-01T05:11:19Z** (+0:25:57) **MSG**

> T8 now separates the \(O(1/m)\) alignment test from the exponentially small numerical residual. It also gives a uniform two-root bound across all readings for a fixed-length guarded Newton search. For T9 I’ll check the pinned packet’s normalization explicitly, including the case where the pinned total falls outside the sampled band.

**2027-01-01T05:11:20Z** (+0:25:58) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 227 lines]
date
```
→
```
Fri Jan  1 00:11:20 EST 2027
```

**2027-01-01T05:12:42Z** (+0:27:20) **MSG**

> At the pinned split, the two dimension factors cancel to constant order. The matched-sector prefactor contributes \(m\), and the squared scalar test contributes \(m^{-3}\). This gives a lower bound of \(c\,m^{-2}W_*\) under the stated packet hypotheses. I’ll use the weaker \(m^{-3}W_*\) bound to keep the transfer budget explicit.

**2027-01-01T05:12:42Z** (+0:27:20) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 194 lines]
date
```
→
```
Fri Jan  1 00:12:42 EST 2027
```

**2027-01-01T05:13:55Z** (+0:28:33) **MSG**

> The T9 normalization bound is now \(6m^4\) per grid value with the conservative pinned exponent. The proof sums over at most \(3m^2\) trials and nine possible integer bands, and it keeps the estimator coins independent of the choice. I’ll connect that budget to the fresh total draw and the final \(\epsilon\delta\) target.

**2027-01-01T05:13:58Z** (+0:28:36) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 211 lines]
source .tmp/env; tectonic -C --keep-logs -k -o .tmp/build submission/writeup.tex > .tmp/tex.out 2>&1; tail -40 .tmp/tex.out; date
```
→
```
note: using only cached resource files
note: Running TeX ...
warning: writeup.tex:261: Overfull \hbox (11.84872pt too wide) in paragraph at lines 249--261
warning: writeup.tex:724: Overfull \hbox (20.34644pt too wide) detected at line 724
warning: writeup.tex:874: Overfull \hbox (12.6017pt too wide) detected at line 874
warning: writeup.tex:2120: Overfull \hbox (2.55205pt too wide) in paragraph at lines 2111--2120
warning: writeup.tex:2551: Underfull \hbox (badness 3138) in paragraph at lines 2548--2551
[… 14 lines omitted …]
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `.tmp/build/writeup.aux` (6.68 KiB)
note: Writing `.tmp/build/writeup.log` (16.47 KiB)
note: Writing `.tmp/build/writeup.out` (3.01 KiB)
note: Writing `.tmp/build/writeup.pdf` (303.60 KiB)
Fri Jan  1 00:13:58 EST 2027
```

**2027-01-01T05:14:12Z** (+0:28:50) **CMD** (exit 0)

```
date; source .tmp/env; cp -r files/paper .tmp/paper; cp submission/writeup.tex .tmp/paper/app_transfer.tex; mkdir -p .tmp/dropbuild; tectonic -C -k --keep-logs -o .tmp/dropbuild .tmp/paper/main.tex > .tmp/drop.out 2>&1; tail -25 .tmp/drop.o …
```
→
```
Fri Jan  1 00:14:07 EST 2027
warning: app_transfer:2587: Underfull \hbox (badness 3460) in paragraph at lines 2581--2587
warning: app_cert:268: Underfull \hbox (badness 10000) in paragraph at lines 268--268
warning: app_status:36: Underfull \hbox (badness 1158) in paragraph at lines 35--36
warning: app_status:40: Underfull \hbox (badness 4913) in paragraph at lines 40--40
warning: app_status:46: Underfull \hbox (badness 5260) in paragraph at lines 46--46
note: Rerunning TeX because "main.aux" changed ...
[… 13 lines omitted …]
note: Writing `.tmp/dropbuild/main.out` (22.17 KiB)
note: Writing `.tmp/dropbuild/main.aux` (54.19 KiB)
note: Writing `.tmp/dropbuild/main.bbl` (49.38 KiB)
note: Writing `.tmp/dropbuild/main.log` (21.24 KiB)
note: Writing `.tmp/dropbuild/mainNotes.bib` (104 B)
note: Writing `.tmp/dropbuild/main.pdf` (929.01 KiB)
Fri Jan  1 00:14:12 EST 2027
```

**2027-01-01T05:14:57Z** (+0:29:35) **CMD** (exit 0)

```
date; grep -n 'mathcal O\|eq:spin' files/paper/app_spin.tex | head -10; grep -nE 'newlabel\{(lem:T|eq:T|eq:phase-|eq:all-images|tab:transfer-order|sec:transfer|app:transfer|lem:Klike)' .tmp/dropbuild/main.aux | cut -c1-160; grep -nE 'undefi …
```
→
```
Fri Jan  1 00:14:57 EST 2027
8:Here $\varpi_i$ is from W1, and the maximum is after the site expectation. Define the parameter region $\mathcal O$ by the following strict test, in addition to $\beta>1$. For every $0<y\le x$ there must exist $\sigma\ …
11: \label{eq:spin}
21:The region $\mathcal O$ is open in the positive physical parameter plane. For every point on $\alpha(3+\rho)=2$ at finite positive $\nu$, some neighborhood on its $\beta>1$ side is contained in $\mathcal O$.
54:Every fixed point with $\beta>1$ belongs to $\mathcal O$.\end{plemma}
59:Assume membership in $\mathcal O$ for the rest of the weight analysis. The notation $x_0$ will mean the limiting $x$ in W7, while $x$ in a count window is the actual record value. All estimates are uniform for suffici …
160:A small positive fixed tilt gives an exponential bound on $|p_J|$ by itself at every spin ratio bounded away from zero for sufficiently small $D/\sqrt m$. Combining \eqref{eq:centralspin} with W7 for small spins and  …
[… 19 lines omitted …]
434:\newlabel{lem:Klike}{{K-A}{67}{}{plem.35}{}}
437:\newlabel{eq:all-images}{{K12}{68}{}{equation.K.12}{}}
442:\newlabel{lem:T8}{{T8}{69}{}{plem.36}{}}
458:\newlabel{lem:T4}{{T4}{74}{}{plem.37}{}}
460:\newlabel{lem:T9}{{10}{75}{T9, transfer at fitted roots}{theorem.10}{}}
463:\newlabel{tab:transfer-order}{{II}{76}{Order of choices for transfer. The success, numerical and candidate inequalities have strict gaps. The shifted condit
m=10 n=4 word=33333333      40320 forests   1430 distinct  |unfrozen|=3.1677e-06 |edge sum|=1.6508e-06 err/L1=2.82e-16 8.90s
```

**2027-01-01T05:15:23Z** (+0:30:01) **MSG**

> The replacement compiles both as a standalone PDF and inside a temporary copy of the RevTeX paper. The integrated build preserves K1–K12, including K10 for the original center and K12 for all images. I’ll check the standalone layout and add an independent finite calculation of the pinned normalization.

**2027-01-01T05:15:24Z** (+0:30:02) **CMD** (exit 0)

```
source .tmp/env; ./files/python - [inline script, 6 lines]
date; tail -1 .tmp/test_words10.log; nl -ba submission/writeup.tex | sed -n '244,262p;719,726p;869,877p;2107,2121p'
```
→
```
0 1.423497 2.653012
1 2.535919 1.027887
2 1.606635 2.209127
3 1.73349 2.053232
4 1.510245 2.18791
5 1.740732 1.978182
6 2.260331 1.444834
[… 47 lines omitted …]
  2115	The fixed shifts in the two shape parameters cost bounded
  2116	ratios, by the gamma recurrence and the positive densities.
  2117	Also $c_L^2\sim\pi L$.
  2118	The scalar outside the norm is therefore between constant multiples
  2119	of $m W_*$, since the two roundings cost $O(1)$ in the log.
  2120
  2121	\paragraph*{No cancellation of the pinned test.}
```

**2027-01-01T05:15:55Z** (+0:30:33) **CMD** (exit 0)

```
date; sed -i 's/seed=8759, trial=0):/seed=8759, trial=0, k=None):/;s/^    k = m\/\/2$/    k = m\/\/2 if k is None else k/' submission/code/root.py
source .tmp/env; ./files/python - [inline script, 9 lines]
date; tail -1 .tmp/test_words10.log
```
→
```
Fri Jan  1 00:15:54 EST 2027
m 6 min (1.013, 2.871, 8770) max (2.922, 0.553, 8775) max_mu (1.013, 2.871, 8770) max n 4
m 7 min (0.789, 3.259, 8759) max (2.358, 1.298, 8771) max_mu (0.913, 3.75, 8770) max n 6
m 8 min (0.604, 3.635, 8769) max (2.844, 0.641, 8778) max_mu (0.842, 3.973, 8770) max n 4
m 9 min (0.767, 3.552, 8774) max (2.621, 0.883, 8771) max_mu (0.767, 3.552, 8774) max n 4
m 10 min (0.766, 3.527, 8761) max (2.787, 0.703, 8771) max_mu (0.766, 3.527, 8761) max n 6
Fri Jan  1 00:15:55 EST 2027
m=10 n=4 word=33333333      40320 forests   1430 distinct  |unfrozen|=3.1677e-06 |edge sum|=1.6508e-06 err/L1=2.82e-16 8.90s
```

**2027-01-01T05:16:02Z** (+0:30:40) **CMD** (exit 0)

```
source .tmp/env; ./files/python - [inline script, 8 lines]
date; tail -1 .tmp/test_words10.log
```
→
```
6 8955 1.0748959632792217 3.1804954338796754
7 8765 1.0251066096162682 3.3078153617201163
8 8882 1.0372787897071807 3.0647151779173347
9 8792 1.0629389140735044 3.040306309604219
Fri Jan  1 00:16:02 EST 2027
m=10 n=4 word=33333333      40320 forests   1430 distinct  |unfrozen|=3.1677e-06 |edge sum|=1.6508e-06 err/L1=2.82e-16 8.90s
```

**2027-01-01T05:17:11Z** (+0:31:49) **CMD** (exit 0)

```
[wrote file submission/code/pinned.py, 247 lines]
source .tmp/env; ./files/python submission/code/pinned.py | tee .tmp/pin6.log; date; tail -1 .tmp/test_words10.log
```
→
```
m 6 seed 8955 mx, m_mu 1.0748959632792217 3.1804954338796754 rounded 2 4 W* 0.004525606061757262
dephased terms [(0, 7.932690542521593e-05), (2, 0.00016600166301545093), (4, 0.000274912966305463), (6, 3.8645147489092315e-07)] max matched packet coefficient error 3.1031676915590914e-17
integrating 5488 sphere directions, each with 49 phase pairs
direct 0.0005206279862210207 approx sd 0.0006388603767122893 count 5488 relative error 0.0
pinned split/W* 0.036680537534677427 all splits/W* 0.11504050045815618
elapsed 0.13s
Fri Jan  1 00:17:11 EST 2027
m=10 n=4 word=33333333      40320 forests   1430 distinct  |unfrozen|=3.1677e-06 |edge sum|=1.6508e-06 err/L1=2.82e-16 8.90s
```

**2027-01-01T05:19:07Z** (+0:33:45) **MSG**

> The pinned-weight calculation now agrees with a direct integration over the residual sphere and both window phases for six through eight modes. The largest relative difference was \(2.9\times10^{-15}\). I’ll check the nine-mode run and audit the proof’s constants, especially where the normalization cost enters the TV bound.

**2027-01-01T05:20:01Z** (+0:34:39) **CMD** (exit 0)

```
source .tmp/env; date; wc -l submission/code/*; cat submission/code/finite.py; cat submission/code/pinned.py
```
→
```
Fri Jan  1 00:20:01 EST 2027
  189 submission/code/finite.py
   79 submission/code/fock.py
  169 submission/code/jets.py
  247 submission/code/pinned.py
  187 submission/code/root.py
  130 submission/code/words.py
[… 389 lines omitted …]
          "sphere directions, each with",(n+1)**2,"phase pairs",flush=True)
    avg, count, approx_sd = direct(ref,n,w0,w3,a.block)
    rel = abs(avg - sum(terms.values()))/avg
    print("direct",avg,"approx sd",approx_sd,"count",count, "relative error",rel)
    print("pinned split/W*",terms[r]/W,"all splits/W*",avg/W)
    assert rel<1e-9 and 0 < terms[r] <= avg*(1+1e-9)
    print("elapsed %.2fs"%(monotonic()-start))
```

**2027-01-01T05:20:17Z** (+0:34:55) **MSG**

> I’ve rechecked the link between the conditional pinned mean and the selected estimator. The proof gets a reference-mass bound of \(6m^4\) per grid value before selection. It then sums over at most \(3m^2\) trials and nine rounded bands. I’ll make the hypotheses for that calculation explicit in the replacement and the verdict table.

**2027-01-01T05:20:39Z** (+0:35:17) **CMD** (exit 0)

```
source .tmp/env
date
./files/python submission/code/words.py --m 8 --n 4 --words P 33 yx1 123 PPPP 3x12 x2s13 PPPPPP 3333333 123xy123 3333333333 PPPPPPPPPP > .tmp/test_words8.log 2>&1 &
a=$!
./files/python submission/code/words.py --m 6 --n 6 --words 123xy123x > .tmp/test_words6.log 2>&1 &
b=$!
./files/python submission/code/words.py --m 10 --n 4 --words PPPPPPPP 33333333 32sy1xP21 > .tmp/test_words10.log 2>&1 &
c=$!
wait $a && wait $b && wait $c
cat .tmp/test_words*.log; date
```
→
```
Thu Dec 31 23:54:30 EST 2026
m=10 n=4 word=PPPPPPPP      40320 forests   1430 distinct  |unfrozen|=5.9426e-05 |edge sum|=3.2939e-05 err/L1=2.36e-15 9.05s
m=10 n=4 word=33333333      40320 forests   1430 distinct  |unfrozen|=3.1677e-06 |edge sum|=1.6508e-06 err/L1=2.82e-16 8.90s
m=10 n=4 word=32sy1xP21    362880 forests 362880 distinct  |unfrozen|=5.8669e-09 |edge sum|=5.0377e-09 err/L1=1.52e-17 1550.16s
m= 6 n=6 word=123xy123x    362880 forests 357120 distinct  |unfrozen|=4.4764e-01 |edge sum|=4.4764e-01 err/L1=1.07e-16 757.83s
m= 8 n=4 word=P                 1 forests      1 distinct  |unfrozen|=3.6190e-02 |edge sum|=0.0000e+00 err/L1=3.01e-16 0.00s
m= 8 n=4 word=33                2 forests      2 distinct  |unfrozen|=3.6162e-03 |edge sum|=1.2737e-03 err/L1=2.37e-16 0.01s
[… 4 lines omitted …]
m= 8 n=4 word=x2s13           120 forests    120 distinct  |unfrozen|=5.2309e-03 |edge sum|=5.2291e-03 err/L1=1.21e-16 0.41s
m= 8 n=4 word=PPPPPP          720 forests    132 distinct  |unfrozen|=8.9132e-02 |edge sum|=5.4026e-03 err/L1=1.83e-15 0.48s
m= 8 n=4 word=3333333        5040 forests    429 distinct  |unfrozen|=3.6826e-04 |edge sum|=4.2678e-04 err/L1=4.5e-15 1.77s
m= 8 n=4 word=123xy123      40320 forests  40176 distinct  |unfrozen|=1.4299e+00 |edge sum|=1.4299e+00 err/L1=2.73e-16 120.02s
m= 8 n=4 word=3333333333  3628800 forests  16796 distinct  |unfrozen|=2.4430e-03 |edge sum|=2.4311e-03 err/L1=1.96e-13 113.31s
m= 8 n=4 word=PPPPPPPPPP  3628800 forests  16796 distinct  |unfrozen|=2.2198e-01 |edge sum|=3.4127e-02 err/L1=5.99e-15 117.93s
Fri Jan  1 00:20:39 EST 2027
```

**2027-01-01T05:21:12Z** (+0:35:50) **CMD** (exit 0)

```
[wrote file submission/code/identities.py, 106 lines]
./files/python submission/code/identities.py | tee .tmp/identities.log; date
```
→
```
K1 squared scalar Jacobian verified. Signed Jacobian = -h**2*sqrt(u)*sqrt(v)*(ln - lp)**2*(ln - lz)*(lp - lz)
K4 all seven listed contractions, the pivot and Y pairings verified.
K12 click formula for B_* and radial x-gradient verified.
Complex skew-basis covariances verified exactly in dimensions 1 through 5.
elapsed 0.40s
Fri Jan  1 00:21:12 EST 2027
```

**2027-01-01T05:21:33Z** (+0:36:11) **MSG**

> The ninth-order mixed-word run finished for ten modes. It enumerated all 362,880 ordered contraction patterns and agreed with direct differentiation to \(1.6\times10^{-17}\) on the chosen error scale. Symbolic checks also reproduced the scalar Jacobian, the seven divergence contractions, and the alignment gradient. I’ll keep those checks separate from the asymptotic proof.

**2027-01-01T05:22:31Z** (+0:37:09) **CMD** (exit 0)

```
[wrote file .tmp/revise1.py, 115 lines]
./files/python .tmp/revise1.py; date
```
→
```
Fri Jan  1 00:22:31 EST 2027
```

**2027-01-01T05:22:38Z** (+0:37:16) **CMD** (exit 0)

```
source .tmp/env; date; tectonic -C --keep-logs -k -o .tmp/build submission/writeup.tex > .tmp/tex.out 2>&1; tail -n 12 .tmp/tex.out; grep -A1 'Overfull' .tmp/build/writeup.log || true; pdfinfo .tmp/build/writeup.pdf | grep Pages; sed -n '1, …
```
→
```
Fri Jan  1 00:22:36 EST 2027
note: Rerunning TeX because "writeup.aux" changed ...
warning: writeup.tex:2592: Underfull \hbox (badness 3138) in paragraph at lines 2589--2592
warning: writeup.tex:2596: Underfull \hbox (badness 1558) in paragraph at lines 2593--2596
warning: writeup.tex:2596: Underfull \hbox (badness 1496) in paragraph at lines 2593--2596
warning: writeup.tex:2604: Underfull \hbox (badness 4621) in paragraph at lines 2604--2604
warning: writeup.tex:2609: Underfull \hbox (badness 10000) in paragraph at lines 2605--2609
[… 47 lines omitted …]
        g = g.extend(1j * G @ g / ref.m)
        weight = (-1j*weight).extend(weight*b)
    return np.array([(weight * amp).a[-1,0,0] for amp in amplitudes(g, ref, n)])
def forests(word):
    """Each vertex chooses one later parent, or the state (the slot j)."""
    j = len(word)
    for parents in product(*(range(i+1,j+1) for i in range(j))):
```

**2027-01-01T05:23:23Z** (+0:38:01) **CMD** (exit 0)

```
[wrote file submission/code/likelihood.py, 114 lines]
./files/python submission/code/likelihood.py > .tmp/likelihood.log 2>&1; tail -n 5 .tmp/likelihood.log; date
```
→
```
Fri Jan  1 00:23:20 EST 2027
m=12 k=6 nu=0.3 diagonal gdot error=1.82e-09 edge/L=0.078 KL loss=0.5552 |dP|_1=0 g=0.2848
m=12 k=6 nu=0.3 mixed    gdot error=6.48e-13 edge/L=0.282 KL loss=0.3401 |dP|_1=0.2616 g=0.1817
m=12 k=6 nu=1.0 diagonal gdot error=1.58e-08 edge/L=0.334 KL loss=0.4944 |dP|_1=0 g=1.961
m=12 k=6 nu=1.0 mixed    gdot error=6.43e-11 edge/L=0.393 KL loss=0.1493 |dP|_1=0.4289 g=0.6298
elapsed 2.47s
Fri Jan  1 00:23:23 EST 2027
```

**2027-01-01T05:23:27Z** (+0:38:05) **CMD** (exit 0)

```
source .tmp/env; date; cat submission/code/words.py; tail -n 12 .tmp/finite.log; cat .tmp/pin9.log; sed -n '1,90p' submission/code/jets.py
```
→
```
Fri Jan  1 00:23:27 EST 2027
"""Numerical regression of T7a at planted regular roots.
Route A uses a chronological moving flow in the algebra of square-free
polynomials. Route B sums Leibniz forests of ordered constant-direction
derivatives of the moving coefficients, and acts on the full ket via
creation and annihilation before imposing the threshold. The two routes
also use different algorithms for computing the sector amplitudes.
[… 189 lines omitted …]
        step = max(1, 2**19 // (self.a[0].size + other.a[0].size))
        parts = []
        i = 0
        while i < self.n:
            j = max(i+1, np.searchsorted(starts, starts[i] + step, side="right") - 1)
            sl = slice(starts[i], starts[j])
            terms = op(self.a[left[sl]], other.a[right[sl]])
```

**2027-01-01T05:23:53Z** (+0:38:31) **MSG**

> The smoothing argument that strengthens K12 passed a separate check on full mask distributions through twelve modes, including circuits with zero-probability masks. I’m extending the operator tests to non-Hermitian directions and partially frozen words, where an outer derivative can still hit a frozen coefficient.

**2027-01-01T05:24:38Z** (+0:39:16) **CMD** (exit 0)

```
[wrote file submission/code/suffixes.py, 161 lines]
./files/python submission/code/suffixes.py > .tmp/suffshort.log 2>&1; cat .tmp/suffshort.log; date
```
→
```
m=7 n=4 word=a3x2 start
  direct 0.10s
  prefix length, allowed forests, direct norm, abs error, error/term L1
   0         1 1.1631e-04 4.68e-20 4.03e-16
   1         4 6.6228e-03 4.81e-18 5.32e-16
   2        12 8.4772e-03 3.1e-18 2.31e-16
   3        24 6.1948e-01 1.8e-16 2.29e-16
[… 25 lines omitted …]
   0         1 2.3791e-06 2.93e-21 1.23e-15
   1         4 2.2112e-06 2.69e-21 6.17e-16
   2        12 1.2424e-05 1.32e-20 5.03e-16
   3        24 1.8363e-20 1.32e-20 2.66e-16
   4        24 1.8363e-20 1.32e-20 2.66e-16
  nodes=24 elapsed 0.26s
Fri Jan  1 00:24:38 EST 2027
```

**2027-01-01T05:24:53Z** (+0:39:31) **CMD** (exit 0)

```
date; cat .tmp/suff8.log .tmp/suff10.log; du -sh .tmp/ submission/; grep -n -i -E 'transfer|root|T[5-9]|W10|exponential|S1|angular|pilot|window|frozen|K1[02]' files/paper/app_status.tex files/paper/guide.tex files/paper/main.tex | cut -c1-3 …
```
→
```
Fri Jan  1 00:24:53 EST 2027
m=8 n=6 word=1aP3b2sxC start
m=10 n=4 word=aP1x3B2yc start
56M	.tmp/
194K	submission/
files/paper/app_status.tex:12:The first independent assessment identified 39 issues. We withdrew or replaced 16 false assertions, including the claim for arbitrary real squeezing from circuit digits alone. The arguments  …
files/paper/app_status.tex:14:On the informative side, stability tolerances, pilot depths, rational margins, polynomial powers, the size switch and the finite cover of a compact set are existential. On the closed branch  …
[… 65 lines omitted …]
2069:\subsection{The pinned normalizer}\label{sec:Kpin}
2298:\subsection{Estimator error and normalization}\label{sec:Kcharge}
2348:\begin{plemma}{T4}{conditional charging}\label{lem:T4}
2390:\begin{theorem}[T9, transfer at fitted roots]\label{lem:T9}
2493:\subsection{Limit order and the sampling budget}\label{sec:Kbudget}
2509:\caption{\label{tab:transfer-order}Order of choices for transfer.
2566:\caption{\label{tab:Kpowers}Powers for $m\to\infty$ after the choices
```

**2027-01-01T05:25:06Z** (+0:39:44) **CMD** (exit 0)

```
source .tmp/env; date; sed -n '265,280p' files/paper/main.tex; sed -n '1,4p;18,27p' files/paper/guide.tex; cat files/paper/app_status.tex | head -23; sed -n '1,20p' .tmp/finite.log; grep -oE '\\newlabel\{(eq:|lem:|sec:|tab:)[^}]+\}\{\{[^}]+ …
```
→
```
Fri Jan  1 00:25:06 EST 2027
\section{Transferring the estimate to the actual circuit}\label{sec:transfer-main}
A fit depends on both the circuit and the observed pattern. Averaging a measurement operator over a fresh rotation while holding that fit fixed would change the law. We need a stronger statement than accuracy on patterns …
\begin{equation}
 \E_U\sum_S\E_{\rm coins}
     |\widehat P_U(S)-P_U(S)|\le m^{-B}
 \label{eq:mass-main}
[… 85 lines omitted …]
\newlabel{sec:Kpin}{{K.9}
\newlabel{sec:Kcharge}{{K.10}
\newlabel{lem:T4}{{T4}
\newlabel{lem:T9}{{1}
\newlabel{sec:Kbudget}{{K.11}
\newlabel{tab:transfer-order}{{K1}
\newlabel{tab:Kpowers}{{K2}
```

**2027-01-01T05:25:47Z** (+0:40:25) **CMD** (exit 0)

```
[wrote file .tmp/revise2.py, 39 lines]
./files/python .tmp/revise2.py
tectonic -C --keep-logs -k -o .tmp/build submission/writeup.tex > .tmp/tex.out 2>&1; tail -n 12 .tmp/tex.out; cp submission/writeup.tex .tmp/paper/app_transfer.tex; tectonic -C -k --keep-logs -o .tmp/dropbuild .tmp/paper/main.tex >.tmp/drop …
```
→
```
Fri Jan  1 00:25:41 EST 2027
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "writeup.out" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/build/writeup.log` (13.14 KiB)
note: Writing `.tmp/build/writeup.aux` (6.68 KiB)
[… 8 lines omitted …]
note: Writing `.tmp/dropbuild/mainNotes.bib` (104 B)
note: Writing `.tmp/dropbuild/main.log` (20.78 KiB)
note: Writing `.tmp/dropbuild/main.aux` (54.20 KiB)
note: Writing `.tmp/dropbuild/main.bbl` (49.38 KiB)
note: Writing `.tmp/dropbuild/main.blg` (934 B)
note: Writing `.tmp/dropbuild/main.pdf` (931.46 KiB)
Fri Jan  1 00:25:47 EST 2027
```

**2027-01-01T05:25:47Z** (+0:40:25) **MSG**

> The short tests for complex directions and every possible frozen suffix passed. The longer ninth-order runs are underway. I also expanded the clipped-determinant proof so the clipping threshold can be fixed before the requested log accuracy, which matters for the later normalization bound.

**2027-01-01T05:26:50Z** (+0:41:28) **CMD** (exit 0)

```
source .tmp/env; source <path> date; cp -r <path> .tmp/lean; cd .tmp/lean; cat Challenge.lean; lean --version; lake env printenv LEAN_PATH > ../leanpath; wc -c ../leanpath; head -c 330 ../leanpath; printf '\n'; tail -n 2 ../pin9.log; date
```
→
```
Fri Jan  1 00:26:43 EST 2027
import Mathlib
import Physlib.ClassicalMechanics.HarmonicOscillator.Basic
open ClassicalMechanics
theorem amgm_two (a b : ℝ) : 2 * a * b ≤ a ^ 2 + b ^ 2 := by sorry
theorem gauss_sum_100 : ∑ i ∈ Finset.range 101, i = 5050 := by sorry
theorem ho_omega_sq_mul_m (S : HarmonicOscillator) : S.ω ^ 2 * S.m = S.k := by sorry
Lean (version 4.35.0, x86_64-unknown-linux-gnu, commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc, Release)
925 ../leanpath
<path>
dephased terms [(0, 1.759179881248633e-05), (2, 4.05735379730434e-05), (4, 4.980558735770934e-05), (6, 8.220731659467247e-07)] max matched packet coefficient error 4.3885418357208765e-17
integrating 120472576 sphere directions, each with 49 phase pairs
Fri Jan  1 00:26:50 EST 2027
```

**2027-01-01T05:27:00Z** (+0:41:38) **MSG**

> I’m formalizing the finite algebra behind freezing in Lean. The check will cover the order of noncommuting derivatives and the induction on the frozen suffix. The analytic coefficient estimates and integration by parts will stay in the written proof.

**2027-01-01T05:27:10Z** (+0:41:48) **CMD** (exit 0)

```
[wrote file .tmp/leanenv, 3 lines]
[wrote file .tmp/Probe.lean, 26 lines]
time lean -j 2 .tmp/Probe.lean > .tmp/leanprobe.log 2>&1; cat .tmp/leanprobe.log
```
→
```
Fri Jan  1 00:27:00 EST 2027
real	0m9.912s
.tmp/Probe.lean:3:0: warning:
'Mathlib.Data.Real.Basic' has been deprecated: please replace this import by
import Mathlib.Basic.Real.Basic
Finset.mul_sum.{u_1, u_4} {ι : Type u_1} {R : Type u_4} [NonUnitalNonAssocSemiring R] (s : Finset ι) (f : ι → R)
  (a : R) : a * ∑ i ∈ s, f i = ∑ i ∈ s, a * f i
[… 22 lines omitted …]
List.sum_map_zero.{u_1, u_2} {ι : Type u_1} {M : Type u_2} [AddZeroClass M] {l : List ι} :
  (List.map (fun x => 0) l).sum = 0
List.sum_cons.{u} {α : Type u} [Add α] [Zero α] {a : α} {l : List α} : (a :: l).sum = a + l.sum
mul_le_mul_of_nonneg_left.{u_1} {α : Type u_1} [Mul α] [Zero α] [Preorder α] {a b c : α} [PosMulMono α] (hbc : b ≤ c)
  (ha : 0 ≤ a) : a * b ≤ a * c
List.map_map.{u_1, u_2, u_3} {β : Type u_1} {γ : Type u_2} {α : Type u_3} {g : β → γ} {f : α → β} {l : List α} :
  List.map g (List.map f l) = List.map (g ∘ f) l
```

**2027-01-01T05:27:18Z** (+0:41:56) **CMD** (exit 0)

```
date; source .tmp/leanenv; cd <path> grep -R -n 'theorem prod_comm\|lemma prod_comm' Algebra/BigOperators/Group/Finset | head; ls Basic/Real/
```
→
```
Fri Jan  1 00:27:18 EST 2027
Algebra/BigOperators/Group/Finset/Sigma.lean:107:theorem prod_comm' {s : Finset γ} {t : γ → Finset α} {t' : Finset α} {s' : α → Finset γ}
Algebra/BigOperators/Group/Finset/Sigma.lean:121:theorem prod_comm {s : Finset γ} {t : Finset α} {f : γ → α → β} :
Algebra/BigOperators/Group/Finset/Sigma.lean:127:theorem prod_comm_cycle {s : Finset γ} {t : Finset α} {u : Finset κ} {f : γ → α → κ → β} :
Basic.lean
ConjExponents.lean
ENatENNReal.lean
Embedding.lean
Pointwise.lean
Sign.lean
Star.lean
```

**2027-01-01T05:27:58Z** (+0:42:36) **CMD** (exit 0)

```
[wrote file submission/code/Freeze.lean, 105 lines]
time lean -j 2 submission/code/Freeze.lean > .tmp/lean1.log 2>&1; cat .tmp/lean1.log; date
```
→
```
Fri Jan  1 00:27:48 EST 2027
real	0m9.814s
submission/code/Freeze.lean:84:8: error: Invalid rewrite argument: Expected an equality or iff proof or definition name, but `fr F (F.hit u v :: R)
  ?a✝` is a value of type
  A
submission/code/Freeze.lean:102:12: error: Invalid rewrite argument: Expected an equality or iff proof or definition name, but `fr F (u :: R)
  ?a✝` is a value of type
  A
Fri Jan  1 00:27:58 EST 2027
```

**2027-01-01T05:28:08Z** (+0:42:46) **CMD** (exit 0)

```
source .tmp/leanenv; sed -i 's/rw \[fr F (F.hit u v :: R)\]/rw [fr.eq_2 F (F.hit u v) R]/; s/Finset.mul_sum, fr F (v :: R)/Finset.mul_sum, fr.eq_2/; s/rw \[push, fr F (u :: R)\]/rw [push, fr.eq_2 F u R]/' submission/code/Freeze.lean; time l …
```
→
```
real	0m4.289s
submission/code/Freeze.lean:84:18: error: Application type mismatch: The argument
  F.hit u v
has type
  W
of sort `Type u_4` but is expected to have type
  A
[… 17 lines omitted …]
inst✝ : Ring A
F : Frame I C A W
u : W
R : List W
⊢ ∑ i, F.ι (F.code u i) * fr F R (F.d i * 1) + (List.map (fun Y => fr F Y 1) (hits F u R)).sum =
    fr F (u :: R) 1 + (List.map (fun Y => fr F Y 1) (hits F u R)).sum
Fri Jan  1 00:28:08 EST 2027
```

**2027-01-01T05:28:23Z** (+0:43:01) **CMD** (exit 0)

```
source .tmp/leanenv; sed -i 's/fr.eq_2 F (F.hit/fr.eq_2 F a (F.hit/; s/fr.eq_2 F u R/fr.eq_2 F 1 u R/' submission/code/Freeze.lean; time lean -j 2 submission/code/Freeze.lean > .tmp/lean3.log 2>&1; cat .tmp/lean3.log; date
```
→
```
real	0m9.748s
submission/code/Freeze.lean:89:6: error: Tactic `rfl` failed: equality lhs
  ∑ x, F.ι (F.code v x) * (List.map (fun Y => fr F Y (a * F.d x)) (hits F u R)).sum +
    (∑ x, F.ι (F.code (F.hit u v) x) * fr F R (a * F.d x) + ∑ x, F.ι (F.code u x) * fr F (v :: R) (F.d x * a))
is not definitionally equal to rhs
  ∑ x, F.ι (F.code u x) * fr F (v :: R) (F.d x * a) +
    (∑ x, F.ι (F.code v x) * (List.map (fun Y => fr F Y (a * F.d x)) (hits F u R)).sum +
[… 17 lines omitted …]
    ∑ i, F.ι (F.code u i) * fr F (v :: R) (F.d i * a)
⊢ ∑ x, F.ι (F.code v x) * (List.map (fun Y => fr F Y (a * F.d x)) (hits F u R)).sum +
      (∑ x, F.ι (F.code (F.hit u v) x) * fr F R (a * F.d x) + ∑ x, F.ι (F.code u x) * fr F (v :: R) (F.d x * a)) =
    ∑ x, F.ι (F.code u x) * fr F (v :: R) (F.d x * a) +
      (∑ x, F.ι (F.code v x) * (List.map (fun Y => fr F Y (a * F.d x)) (hits F u R)).sum +
        ∑ x, F.ι (F.code (F.hit u v) x) * fr F R (a * F.d x))
Fri Jan  1 00:28:23 EST 2027
```

**2027-01-01T05:29:00Z** (+0:43:38) **CMD** (exit 0)

```
[appended to file submission/code/Freeze.lean, 80 lines]
time lean -j 2 submission/code/Freeze.lean > .tmp/lean4.log 2>&1; head -n 40 .tmp/lean4.log; date
```
→
```
real	0m8.920s
submission/code/Freeze.lean:126:18: error: Application type mismatch: The argument
  h x List.mem_cons_self
has type
  N.n (f x) ≤ M
but is expected to have type
  N.n (List.map f xs).sum ≤ ↑xs.length * M
in the application
  add_le_add (h x List.mem_cons_self)
Fri Jan  1 00:29:00 EST 2027
```

**2027-01-01T05:29:30Z** (+0:44:08) **MSG**

> Lean has checked the one-hit identity without assuming that the derivative operators commute. I’m now checking the bound for an arbitrary moving prefix. That’s the case where a later differentiation can act on a contraction formed in an earlier step.

**2027-01-01T05:29:36Z** (+0:44:14) **CMD** (exit 0)

```
[appended to file submission/code/Freeze.lean, 66 lines]
time lean -j 2 submission/code/Freeze.lean > .tmp/lean5.log 2>&1; head -n 45 .tmp/lean5.log; date
```
→
```
real	0m10.286s
'Frozen.one_hit' depends on axioms: [propext, Classical.choice, Quot.sound]
'Frozen.suffix' depends on axioms: [propext, Classical.choice, Quot.sound]
Fri Jan  1 00:29:36 EST 2027
```

**2027-01-01T05:30:11Z** (+0:44:49) **CMD** (exit 0)

```
source .tmp/leanenv; sed -i '/^#print axioms one_hit/,$d' submission/code/Freeze.lean
[appended to file submission/code/Freeze.lean, 39 lines]
time lean -j 2 submission/code/Freeze.lean > .tmp/lean6.log 2>&1; head -n 25 .tmp/lean6.log; date
```
→
```
real	0m9.405s
'Frozen.one_hit' depends on axioms: [propext, Classical.choice, Quot.sound]
'Frozen.suffix' depends on axioms: [propext, Classical.choice, Quot.sound]
'Frozen.pay' depends on axioms: [propext, Classical.choice, Quot.sound]
'Frozen.tagged' depends on axioms: [propext, Classical.choice, Quot.sound]
Fri Jan  1 00:30:11 EST 2027
```

**2027-01-01T05:30:30Z** (+0:45:08) **CMD** (exit 0)

```
source .tmp/env; date; cp .tmp/build/writeup.pdf submission/writeup.pdf; tail -n 2 .tmp/pin9.log; grep 'label{\(thm:\|prop:\)' files/paper/main.tex
```
→
```
Fri Jan  1 00:30:30 EST 2027
dephased terms [(0, 1.759179881248633e-05), (2, 4.05735379730434e-05), (4, 4.980558735770934e-05), (6, 8.220731659467247e-07)] max matched packet coefficient error 4.3885418357208765e-17
integrating 120472576 sphere directions, each with 49 phase pairs
\begin{theorem}[Classical sampling on finite strings]\label{thm:main}
\begin{proposition}[Degree and size threshold]\label{prop:degree}
\begin{proposition}[Precision and local uniformity]\label{prop:access}
[1 line(s) removed]
```

**2027-01-01T05:31:39Z** (+0:46:17) **MSG**

> Lean checked the arbitrary-length suffix bound and the arithmetic for losing up to two designated factors per hit. The file reports only the usual Lean foundations for all four results. I’ll document how those hypotheses match the operators in the proof and which analytic steps still need human review.

**2027-01-01T05:31:39Z** (+0:46:17) **CMD** (exit 0)

```
[wrote file submission/verdicts.md, 52 lines]
wc -c submission/verdicts.md; date
```
→
```
12676 submission/verdicts.md
Fri Jan  1 00:31:39 EST 2027
```

**2027-01-01T05:31:43Z** (+0:46:21) **CMD** (exit 0)

```
source .tmp/env; date; grep -n 'overfull\|app_transfer:' .tmp/drop.out | tail -4; tail -n 2 .tmp/pin9.log; tail -n 3 .tmp/suff{8,10}.log
```
→
```
Fri Jan  1 00:31:43 EST 2027
5:warning: app_transfer:1132: Underfull \hbox (badness 1014) in paragraph at lines 1118--1132
15:warning: app_transfer:1132: Underfull \hbox (badness 1014) in paragraph at lines 1118--1132
24:warning: app_transfer:1132: Underfull \hbox (badness 1014) in paragraph at lines 1118--1132
dephased terms [(0, 1.759179881248633e-05), (2, 4.05735379730434e-05), (4, 4.980558735770934e-05), (6, 8.220731659467247e-07)] max matched packet coefficient error 4.3885418357208765e-17
integrating 120472576 sphere directions, each with 49 phase pairs
==> .tmp/suff8.log <==
m=8 n=6 word=1aP3b2sxC start
  direct 18.55s
==> .tmp/suff10.log <==
m=10 n=4 word=aP1x3B2yc start
  direct 25.84s
[1 line(s) removed]
```

**2027-01-01T05:31:50Z** (+0:46:28) **MSG**

> The verdict table now covers every numbered equation in K, the T-lemmas, and the interfaces to W3, W10, W11 and joint sampling. My current assessment is that the transfer holds at the stated strength. The replacement makes the conditional inputs explicit, including the separate fixed-total estimate needed for joint TV.

**2027-01-01T05:31:50Z** (+0:46:28) **CMD** (exit 0)

```
source .tmp/env; date; sed -n '135,152p' files/paper/main.tex; nl -ba files/paper/app_cost.tex | sed -n '114,140p'; grep -n -E 'depend|polynomial|T7' files/paper/guide.tex | head -10; grep -n 'eq:all-images\|tab:transfer-order\|lem:T4\|lem: …
```
→
```
Fri Jan  1 00:31:50 EST 2027
\begin{proposition}[Degree and size threshold]\label{prop:degree}
In \eqref{eq:closed}, for fixed tolerances and every fixed $0<\tau_0<\epsilon\delta/20$, eventually at most
$\lceil 2m\log(1/\tau_0)\rceil$ online containment series suffice. One bit complexity exponent suffices for all such points and fixed tolerances. Apart from reading tolerances and procuring data, arithmetic and bit degre …
On the informative branch the degree can depend on $\alpha,\nu,a$. For fixed tolerances it can be chosen independently of their values. Rational constants and an integer size switch exist for each fixed specification, wi …
\end{proposition}
\subsection{Input precision and data acquisition}
[… 33 lines omitted …]
   138	\item[\textbf{3.}] For each outer sample draw the two angles and two phases independently and uniformly on the circle. Apply the W2 shifts $i\kappa D_0(r/m-x)$ and $i\kappa D_0(s/m-x)$ to the angles and use the co …
   139	\item[\textbf{4.}] For each inner draw form the measurement expression through $\zeta$ degree $k_0$ by enumerating subsets of corrected sites. Use only the record, auxiliary draws and ambient site variables in thi …
   140	\item[\textbf{5.}] Multiply the inner average by $c(r,L;\theta_1,\varphi_1)\overline{c(s,L';\theta_2,\varphi_2)}$ and the outer tapers. Add the outer average to $z_n$. Repeat with independent samples for each orde …
10: & Page & Argument & Main objects and dependencies\\
31:\ref{app:status} & \pageref{app:status} & Verification & Analytic dependencies and coverage of the finite computations.\\
files/paper/app_status.tex:19:\item Begin with T5--T9 in Appendix~\ref{app:transfer}, especially the ordered contractions and nested supports of Lemma~\ref{lem:frozen}. For the two occupation powers,
files/paper/main.tex:279:Lemma~\ref{lem:T8} finds a root with the required margins on typical true records. \hyperref[lem:T9]{T9} bounds the cost of \emph{any} passing selection, made before the weigh
```

**2027-01-01T05:32:41Z** (+0:47:19) **CMD** (exit 0)

```
[wrote file submission/paper_changes.md, 43 lines]
date; wc -c submission/paper_changes.md
```
→
```
Fri Jan  1 00:32:41 EST 2027
Fri Jan  1 00:32:41 EST 2027
8918 submission/paper_changes.md
```

**2027-01-01T05:32:46Z** (+0:47:24) **CMD** (exit 0)

```
source .tmp/env; date; sed -n '269,275p' files/paper/app_weight.tex; tail -n 1 .tmp/pin9.log; cat .tmp/suff8.log | tail -3; ls -l submission/code; cat .tmp/likelihood.log | head -5; git status --short 2>/dev/null | head -25
```
→
```
Fri Jan  1 00:32:46 EST 2027
% TODO(review): Verify angular localization and the nonzero pinned overlap after both windows in W3.
\begin{plemma}{W3}{pinned split lower bound}\label{lem:W3}
Uniformly at sufficiently small fixed record tolerance with alignment,
$\E_V\Pb\ge m^{-C}W_*$.
\end{plemma}
\pf Common phase of $V$ removes cross terms between different $r$ even with both windows. Keep the rounded split defining the pinned total. The first window equals one, and W2 permits replacing the angular integral by it …
[… 16 lines omitted …]
m= 5 k=2 nu=1.0 diagonal gdot error=2.78e-12 edge/L=0.140 KL loss=0.5683 |dP|_1=0 g=0.4414
m= 5 k=2 nu=1.0 mixed    gdot error=4.42e-11 edge/L=0.253 KL loss=0.332 |dP|_1=0.3804 g=0.2069
m= 6 k=3 nu=0.3 diagonal gdot error=3.19e-11 edge/L=0.101 KL loss=0.5752 |dP|_1=0 g=-0.1551
?? NOTES.md
?? progress.md
?? submission/
[1 line(s) removed]
```

**2027-01-01T05:33:06Z** (+0:47:44) **CMD** (exit 0)

```
source .tmp/env; date; ./files/python - [inline script, 15 lines]
[appended to file NOTES.md, 5 lines]
[appended to file progress.md, 3 lines]
date
```
First lines of `NOTES.md` (5 lines):
```
## 00:33 EST — first full draft and formal check
Replacement standalone and inside the temporary paper copy both build with original equation numbering K1–K12 and all original identifiers. Added K-A and explicit power table. T2 fixes kappa first via F7 inverse disk, tr
Python tests finite.py, words.py, likelihood.py, identities.py, pinned.py up to m=8 and suffixes.py short all pass. m=8 tenth powers 3628800 ordered forests, m=10 mixed 9th 362880 terms pass. Ongoing m=9 rounded split in
```
→
```
Fri Jan  1 00:33:06 EST 2027
Fri Jan  1 00:33:06 EST 2027
```

**2027-01-01T05:33:30Z** (+0:48:08) **CMD** (exit 0)

```
source .tmp/env; date; sed -n '221,257p' files/paper/app_weight.tex; tail -n 1 .tmp/pin9.log; ls -l .tmp/suff*.log
```
→
```
Fri Jan  1 00:33:29 EST 2027
 \label{eq:localgauss}
\end{equation}
Here $\theta$ on the right denotes the real angle. The shifted contours are used only after inserting the windows.
\end{plemma}
\pf First use the limiting empirical calculation. The real phase $\varphi$ can be suppressed by using the same scalar phase on $h$ as on $\zeta$. At $v=a$ the concave function $\log(t^{-1}e^{ts}-1)$ has derivative $t/(1- …
\begin{equation}
[… 24 lines omitted …]
            \sigma\cos\theta\,H_1 ,
\]
where $H_1=h_{\rm stat}'(0)-l'M/(2\mu)$. Restore $e^{i\varphi}$ in the two long vectors. At $\theta=0,l=\mu+l'\sigma$ this trial matches the stationary derivative. Moreover $\re\sum g_j^2=l$ exactly. In coordinates $\sig …
integrating 120472576 sphere directions, each with 49 phase pairs
-rw-r--r-- 1 46 Jan  1 00:25 .tmp/suff10.log
-rw-r--r-- 1 45 Jan  1 00:25 .tmp/suff8.log
-rw-r--r-- 1 1507 Jan  1 00:24 .tmp/suffshort.log
```

**2027-01-01T05:33:37Z** (+0:48:15) **CMD** (exit 0)

```
source .tmp/env; date; sed -n '1,22p' .tmp/build/writeup.aux; grep -n 'newlabel{eq:T' .tmp/dropbuild/main.aux | cut -c1-145; grep -i 'undefined\|multiply defined' .tmp/drop*.out | head -6; cat .tmp/env; ls -la .tmp | head -45
```
→
```
Fri Jan  1 00:33:37 EST 2027
\relax
\providecommand\hyper@newdestlabel[2]{}
\providecommand\HyperFirstAtBeginDocument{\AtBeginDocument}
\HyperFirstAtBeginDocument{\ifx\hyper@anchor\@undefined
\global\let\oldcontentsline\contentsline
\gdef\contentsline#1#2#3#4{\oldcontentsline{#1}{#2}{#3}}
[… 56 lines omitted …]
-rw-r--r-- 1 46 Jan  1 00:25 suff10.log
-rw-r--r-- 1 45 Jan  1 00:25 suff8.log
-rw-r--r-- 1 1507 Jan  1 00:24 suffshort.log
-rw-r--r-- 1 378 Jan  1 00:20 test_words10.log
-rw-r--r-- 1 127 Jan  1 00:07 test_words6.log
-rw-r--r-- 1 1505 Jan  1 00:00 test_words8.log
-rw-r--r-- 1 346 Jan  1 00:25 tex.out
```

**2027-01-01T05:33:51Z** (+0:48:29) **CMD** (exit 0)

```
[wrote file submission/code/check_tex.py, 35 lines]
mkdir -p submission/code/logs
./files/python submission/code/check_tex.py .tmp/build/writeup.aux .tmp/dropbuild/main.aux | tee submission/code/logs/labels.txt
for name in identities finite likelihood pin6 pin7 pin8 test_words6 test_words8 test_words10 suffshort; do cp .tmp/$name.log submission/code/logs/$name.txt; done
cp .tmp/lean6.log submission/code/logs/lean.txt; ./files/python - [inline script, 2 lines]
date; tail -3 .tmp/pin9.log
```
→
```
Fri Jan  1 00:33:50 EST 2027
32 original labels retained.
Added lem:Klike sec:Kbudget sec:Kcharge sec:Kinputs sec:Kmeasure sec:Kpin sec:Kprob tab:Kpowers
External links 39
K1=eq:T1 K2=eq:T3 K3=eq:T2 K4=eq:div K5=eq:shift-witness K6=eq:phase-centers K7=eq:word-support K8=eq:mixed-word K9=eq:T7 K10=eq:T7shift K11=eq:phase-cost K12=eq:all-images
writeup.aux compiled label check passed.
main.aux compiled label check passed.
3.12.16 | packaged by Anaconda, Inc. | (main, Oct 26 2026, 20:21:38) [GCC 14.3.0] 2.4.6 1.17.1 1.14.0
Fri Jan  1 00:33:51 EST 2027
m 9 seed 8792 mx, m_mu 1.0629389140735044 3.040306309604219 rounded 2 4 W* 0.0023439337708109644
dephased terms [(0, 1.759179881248633e-05), (2, 4.05735379730434e-05), (4, 4.980558735770934e-05), (6, 8.220731659467247e-07)] max matched packet coefficient error 4.3885418357208765e-17
integrating 120472576 sphere directions, each with 49 phase pairs
```

**2027-01-01T05:34:00Z** (+0:48:38) **MSG**

> The compiled-paper check found all 32 original Appendix K labels and resolved all 39 external links in the replacement. The twelve equation numbers are unchanged. I’ve also drafted the integration edits, including wording that limits the constant multiplicity claim to localized roots and their phase images.

**2027-01-01T05:34:00Z** (+0:48:38) **CMD** (exit 0)

```
source .tmp/env; date; cat .tmp/finite.log; tail -n 4 .tmp/pin9.log; grep -n 'DIRECTION\|unfrozen' .tmp/test_words8.log | tail -3; tectonic --version; sed -n '22,25p' files/paper/app_access.tex; ls -al $XDG_CACHE_HOME
```
→
```
Fri Jan  1 00:34:00 EST 2027
m 5 n 4 attempts 2
  ket, column, eta derivative errors 2.62e-11 4.89e-10 1.68e-10
  log density ratio -0.0151308  abs Jacobian log error 1.11e-10
  center slopes at 1e-3, 1e-5, 1e-7 0.0474709 0.0474879 0.047488
  null, D residual 2.22e-17 4.51e-17  projector commutator 0.0266
  adjoint residual 3.79e-20 omitted divergence 6.71e-05  localized residual 1.69e-20 boundary 6.84e-05
[… 44 lines omitted …]
$|k_j/j-k_m/m|\le1/j$.
Hence all layers above one fixed size have the required uniform mean accuracy. Earlier layers can use just the positive floor. The constants in the overlap and gap are common by a bound on $\nu$. The reversal proof and t …
For a compact subset of the informative region use finitely many rational open rectangles whose closures lie in such neighborhoods, with smaller rectangles still covering the compact set, by compactness and density of ra …
total 29
drwxr-xr-x 3 3 Dec 31 23:49 .
drwxr-xr-x 8 38 Jan  1 00:30 ..
drwxr-xr-x 8 8 Mar 22  2026 Tectonic
```

**2027-01-01T05:34:27Z** (+0:49:05) **CMD** (exit 0)

```
source .tmp/env; date
./files/python submission/code/pinned.py --m 7 --seed 8765 > .tmp/pin7.log 2>&1 &
a=$!
./files/python submission/code/pinned.py --m 8 --seed 8882 > .tmp/pin8.log 2>&1 &
b=$!
./files/python submission/code/pinned.py --m 9 --seed 8792 > .tmp/pin9.log 2>&1 &
c=$!
wait $a && wait $b && wait $c
cat .tmp/pin{7,8,9}.log; date
```
→
```
Fri Jan  1 00:17:19 EST 2027
m 7 seed 8765 mx, m_mu 1.0251066096162682 3.3078153617201163 rounded 2 4 W* 0.0046307795677385955
dephased terms [(0, 0.00029341431524606475), (2, 9.902836921334508e-05), (4, 4.832979403614826e-05), (6, 7.514513678733386e-10)] max matched packet coefficient error 1.2794688166302258e-16
integrating 153664 sphere directions, each with 49 phase pairs
direct 0.0004407732299469262 approx sd 0.00027837359868364384 count 153664 relative error 4.919546373612817e-16
pinned split/W* 0.02138481604765843 all splits/W* 0.09518337539054451
elapsed 2.53s
[… 6 lines omitted …]
m 9 seed 8792 mx, m_mu 1.0629389140735044 3.040306309604219 rounded 2 4 W* 0.0023439337708109644
dephased terms [(0, 1.759179881248633e-05), (2, 4.05735379730434e-05), (4, 4.980558735770934e-05), (6, 8.220731659467247e-07)] max matched packet coefficient error 4.3885418357208765e-17
integrating 120472576 sphere directions, each with 49 phase pairs
direct 0.00010879299730918204 approx sd 0.00016208744195195688 count 120472576 relative error 3.4630928851788747e-14
pinned split/W* 0.017310018942645118 all splits/W* 0.04641470619348659
elapsed 1028.22s
Fri Jan  1 00:34:27 EST 2027
```

**2027-01-01T05:35:10Z** (+0:49:48) **CMD** (exit 0)

```
[wrote file submission/code/README.md, 103 lines]
date; tail -n 3 .tmp/pin9.log; wc -c submission/code/README.md
```
First lines of `submission/code/README.md` (103 lines):
```
# W1 independent checks
All commands here start in the run directory. No network or extra packages are needed with the supplied environment. Captured outputs are under `submission/code/logs`. Runtimes are approximate wall seconds per process on
'''bash
mkdir -p .tmp
export TMPDIR="$PWD/.tmp" PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
./files/python submission/code/identities.py
./files/python submission/code/finite.py
./files/python submission/code/likelihood.py
./files/python submission/code/words.py
./files/python submission/code/suffixes.py
```
→
```
Fri Jan  1 00:35:10 EST 2027
direct 0.00010879299730918204 approx sd 0.00016208744195195688 count 120472576 relative error 3.4630928851788747e-14
pinned split/W* 0.017310018942645118 all splits/W* 0.04641470619348659
elapsed 1028.22s
11487 submission/code/README.md
```

**2027-01-01T05:35:18Z** (+0:49:56) **CMD** (exit 0)

```
source .tmp/env; date; cp .tmp/pin9.log submission/code/logs/pin9.txt; ./files/python - [inline script, 7 lines]
ls -lh .tmp/suff*.log; grep -n 'Runs of' submission/code/README.md
```
→
```
Fri Jan  1 00:35:17 EST 2027
-rw-r--r-- 1 46 Jan  1 00:25 .tmp/suff10.log
-rw-r--r-- 1 45 Jan  1 00:25 .tmp/suff8.log
-rw-r--r-- 1 1.5K Jan  1 00:24 .tmp/suffshort.log
87:Runs of 0.13, 2.53, 36.78 and 1028.22 s gave relative differences of \(0,4.92\cdot10^{-16},2.82\cdot10^{-15},3.46\cdot10^{-14}\). See `logs/pin6.txt` through `logs/pin9.txt`. The last case had 120,472,576 directions w …
```

**2027-01-01T05:35:29Z** (+0:50:07) **MSG**

> The nine-mode pinned check finished. Direct integration over 120,472,576 residual directions, with 49 phase pairs each, agreed with the dephased Hilbert–Schmidt sum to \(3.5\times10^{-14}\) relative error. This checks the finite normalization identity. The uniform lower bound comes from the separate analytic argument.

**2027-01-01T05:36:44Z** (+0:51:22) **CMD** (exit 0)

```
source .tmp/env; date; sed -i 's/^\*\*Verdict: airtight/**Airtight/' submission/report.md; cp submission/report.md report.md
[wrote file submission/result.json, 50 lines]
 ls -l submission; du -sh submission/; date
```
First lines of `submission/result.json` (50 lines):
```
{
  "workstream": "W1",
  "verdict": "airtight",
  "summary": "The Appendix K transfer implication holds with the replacement proofs and its stated inputs from other workstreams. The mixed-word proof uses a variable prefix and a frozen suffix, and the translated ket re
  "lemmas": {
    "lem:rootint": "verified",
    "lem:T1": "verified",
    "eq:T1": "verified",
    "lem:T2": "verified",
    "eq:T2": "verified",
    "lem:T3": "verified",
    "eq:T3": "verified",
```
→
```
Fri Jan  1 00:36:43 EST 2027
total 469
drwxr-xr-x 3 15 Jan  1 00:35 code
-rw-r--r-- 1 8918 Jan  1 00:32 paper_changes.md
-rw-r--r-- 1 10794 Jan  1 00:36 report.md
-rw-r--r-- 1 2058 Jan  1 00:36 result.json
-rw-r--r-- 1 12676 Jan  1 00:31 verdicts.md
-rw-r--r-- 1 313051 Jan  1 00:30 writeup.pdf
-rw-r--r-- 1 136720 Jan  1 00:25 writeup.tex
707K	submission/
Fri Jan  1 00:36:44 EST 2027
[1 line(s) removed]
```

**2027-01-01T05:37:44Z** (+0:52:22) **MSG**

> I’m checking one more part of T7a formally. In an adjoint step, the comparison with the null derivative uses the next larger support at the same tag count. I’ll encode that support index explicitly so the induction can’t quietly reuse a bound outside its domain.

**2027-01-01T05:37:53Z** (+0:52:31) **CMD** (exit 0)

```
[wrote file .tmp/TagProbe.lean, 16 lines]
time lean -j 2 .tmp/TagProbe.lean > .tmp/tagprobe.log 2>&1; cat .tmp/tagprobe.log
```
→
```
Fri Jan  1 00:37:39 EST 2027
real	0m13.964s
List.Perm.swap.{u} {α : Type u} (x y : α) (l : List α) : (y :: x :: l).Perm (x :: y :: l)
List.Perm.append_left.{u_1} {α : Type u_1} {t₁ t₂ : List α} (l : List α) : t₁.Perm t₂ → (l ++ t₁).Perm (l ++ t₂)
.tmp/TagProbe.lean:7:7: error(lean.unknownIdentifier): Unknown constant `List.reverseRecOn`
List.append_cons.{u} {α : Type u} (as : List α) (b : α) (bs : List α) : as ++ b :: bs = as ++ [b] ++ bs
List.append_assoc.{u} {α : Type u} (as bs cs : List α) : as ++ bs ++ cs = as ++ (bs ++ cs)
[… 2 lines omitted …]
  {m n : ℕ} : ↑m ≤ ↑n ↔ m ≤ n
Nat.cast_add.{u_1} {R : Type u_1} [AddMonoidWithOne R] (m n : ℕ) : ↑(m + n) = ↑m + ↑n
Nat.strong_induction_on {p : ℕ → Prop} (n : ℕ) (h : ∀ (n : ℕ), (∀ m < n, p m) → p n) : p n
Nat.le_of_lt_succ {m n : ℕ} : m < n.succ → m ≤ n
pow_succ.{u_2} {M : Type u_2} [Monoid M] (a : M) (n : ℕ) : a ^ (n + 1) = a ^ n * a
mul_le_mul_of_nonneg_left.{u_1} {α : Type u_1} [Mul α] [Zero α] [Preorder α] {a b c : α} [PosMulMono α] (hbc : b ≤ c)
  (ha : 0 ≤ a) : a * b ≤ a * c
```

**2027-01-01T05:38:39Z** (+0:53:17) **CMD** (exit 0)

```
[wrote file submission/code/Tags.lean, 101 lines]
time lean -j 2 submission/code/Tags.lean > .tmp/lean_tags1.log 2>&1; cat .tmp/lean_tags1.log; date
```
→
```
Fri Jan  1 00:38:29 EST 2027
real	0m10.368s
Fri Jan  1 00:38:39 EST 2027
```

**2027-01-01T05:39:13Z** (+0:53:51) **CMD** (exit 0)

```
[appended to file submission/code/Tags.lean, 68 lines]
time lean -j 2 submission/code/Tags.lean > .tmp/lean_tags2.log 2>&1; head -n 60 .tmp/lean_tags2.log; date
```
→
```
real	0m7.771s
Fri Jan  1 00:39:13 EST 2027
```

**2027-01-01T05:39:31Z** (+0:54:09) **CMD** (exit 0)

```
[appended to file submission/code/Tags.lean, 37 lines]
time lean -j 2 submission/code/Tags.lean > .tmp/lean_tags3.log 2>&1; head -n 45 .tmp/lean_tags3.log; date
```
→
```
real	0m3.463s
'LocalTags.absorb' depends on axioms: [propext, Classical.choice, Quot.sound]
'LocalTags.goRight' depends on axioms: [propext, Classical.choice, Quot.sound]
'LocalTags.goLeft' depends on axioms: [propext, Classical.choice, Quot.sound]
'LocalTags.all_tags' depends on axioms: [propext, Classical.choice, Quot.sound]
Fri Jan  1 00:39:31 EST 2027
```

**2027-01-01T05:39:58Z** (+0:54:36) **MSG**

> The support-index check passed. Lean verifies that the rightward commutation argument can use one extra support because every error term has already lost a tag. The adjoint comparison then closes on the smaller support. The written proof still supplies the local analytic inequalities that the formal check assumes.

**2027-01-01T05:40:02Z** (+0:54:40) **CMD** (exit 0)

```
source .tmp/leanenv; date; ./files/python - [inline script, 26 lines]
time lean -j 2 submission/code/Tags.lean > .tmp/lean_tags4.log 2>&1; cat .tmp/lean_tags4.log; date
```
→
```
Fri Jan  1 00:39:58 EST 2027
real	0m3.616s
'LocalTags.boundary' depends on axioms: [propext, Classical.choice, Quot.sound]
'LocalTags.absorb' depends on axioms: [propext, Classical.choice, Quot.sound]
'LocalTags.goRight' depends on axioms: [propext, Classical.choice, Quot.sound]
'LocalTags.goLeft' depends on axioms: [propext, Classical.choice, Quot.sound]
'LocalTags.all_tags' depends on axioms: [propext, Classical.choice, Quot.sound]
Fri Jan  1 00:40:02 EST 2027
```

**2027-01-01T05:41:42Z** (+0:56:20) **MSG**

> I’m adding a stress test at the paper’s actual limiting field parameters. The earlier planted examples check exact identities at regular roots. This test will sample the conditional completion and compare the computed centers and alignment derivative with their predicted values as the dimension increases.

**2027-01-01T05:41:44Z** (+0:56:22) **CMD** (exit 0)

```
[wrote file submission/code/conditional.py, 225 lines]
./files/python submission/code/conditional.py | tee .tmp/conditionalquick.log; date
```
→
```
Fri Jan  1 00:41:43 EST 2027
direct small-size check errors p0, omega vector, xprime (abs, scaled) [3.88578800e-16 8.78848168e-15 1.72755385e-08 1.15320329e-08]
scalar data namespace(alpha=0.25, nu=2.0, rho=0.5, d=0.6666666666666666, lam=0.816496580927726, q=0.24449878159570507, z=0.44581243333144344, c=0.5541875666685565, t=0.882416401756099, a=0.11758359824390097, x=0.07384650 …
m feasible/attempts positive slopes/trials | median abs errors p0, omega123-mu, omega3, x, mu | median slope, logdet/m, RMS inverse | sec
32 5/6 4/5 0.031452 0.37825 0.19209 0.014026 0.070348 0.18853 0.059571 1.2565 0.02s
64 5/6 5/5 0.015496 0.87282 0.15078 0.014299 0.060263 0.054461 -0.0033828 1.4632 0.03s
128 5/8 5/5 0.027946 1.3429 0.35658 0.0070075 0.032578 0.10252 0.0085846 1.1687 0.13s
256 5/7 5/5 0.030032 0.51837 0.0062292 0.013184 0.043302 0.21389 -0.0023964 1.5581 0.71s
elapsed 0.93s
Fri Jan  1 00:41:44 EST 2027
```

**2027-01-01T05:42:21Z** (+0:56:59) **MSG**

> The new conditional test reproduced the centers from the full skew-basis calculation to \(9\times10^{-15}\) at small sizes. Some sampled roots had a negative alignment slope, and center errors were large in several small dimensions. These are unconditional feasibility samples. I’ll check the larger runs and verify that the proof uses the sign only after its typicality and probability hypotheses are met.

**2027-01-01T05:42:21Z** (+0:56:59) **CMD** (exit 0)

```
source .tmp/env; date; pdftoppm -f 1 -l 1 -scale-to 990 -png -singlefile submission/writeup.pdf .tmp/first; pdftoppm -f 33 -l 33 -scale-to 990 -png -singlefile submission/writeup.pdf .tmp/table; for f in .tmp/conditional{1,2}.log; do tail - …
```
→
```
Fri Jan  1 00:42:21 EST 2027
256 13/15 12/13 0.019459 0.36662 0.026585 0.010687 0.028513 0.1465 -0.00066449 1.5589 2.49s
512 13/13 11/13 0.015982 0.15122 0.0096879 0.0059499 0.012321 0.13794 -0.00057539 1.6003 14.78s
256 11/16 10/11 0.026534 0.17239 0.076358 0.0041447 0.038751 0.23913 0.0021674 1.2555 1.50s
512 11/11 11/11 0.0063328 0.088003 0.034263 0.00075176 0.022445 0.22331 0.00014153 1.4371 8.90s
172928 2.3       56:59 codex
19080  0.0       56:52 codex-code-mode
[… 2 lines omitted …]
569332 99.8      17:36 python
 3396  0.0       00:30 bash
311388 97.4      00:30 python
449260 97.8      00:30 python
 3548  2.0       00:01 bash
 3664  0.0       00:00 ps
 1116  0.0       00:00 tail
```

**2027-01-01T05:42:21Z** (+0:56:59) **IMG** .tmp/first.png

**2027-01-01T05:42:21Z** (+0:56:59) **IMG** .tmp/table.png

**2027-01-01T05:43:08Z** (+0:57:46) **CMD** (exit 0)

```
[wrote file submission/code/slopes.py, 66 lines]
./files/python submission/code/slopes.py | tee submission/code/logs/slopes.txt
date; tail -n1 .tmp/conditional1.log; tail -n1 .tmp/conditional2.log
```
→
```
Fri Jan  1 00:43:06 EST 2027
alpha 0.25000 nu 2.000 xprime 0.1189564881 predicted slope 0.1216835136 quadrature error estimate 7.3e-13
alpha 0.12500 nu 4.000 xprime 0.02769997078 predicted slope 0.2118133631 quadrature error estimate 1.3e-12
elapsed 0.03s
Fri Jan  1 00:43:08 EST 2027
512 13/13 11/13 0.015982 0.15122 0.0096879 0.0059499 0.012321 0.13794 -0.00057539 1.6003 14.78s
512 11/11 11/11 0.0063328 0.088003 0.034263 0.00075176 0.022445 0.22331 0.00014153 1.4371 8.90s
```

**2027-01-01T05:44:11Z** (+0:58:49) **MSG**

> The sampled sign changes are consistent with the proof’s quantifiers. T8 uses a high-probability sign at sufficiently typical grid roots, after fixing the tolerances. It makes no sign claim for every feasible root. I’ll add an explicit three-dimensional formula for the limiting slope so the exact input from F14 is easy to check.

**2027-01-01T05:44:14Z** (+0:58:52) **CMD** (exit 0)

```
[wrote file .tmp/revise3.py, 146 lines]
./files/python .tmp/revise3.py; tectonic -C --keep-logs -k -o .tmp/build submission/writeup.tex > .tmp/tex.out 2>&1; tail -n 12 .tmp/tex.out; pdfinfo .tmp/build/writeup.pdf | grep Pages; date
```
→
```
Fri Jan  1 00:44:11 EST 2027
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "writeup.toc" changed ...
note: Rerunning TeX because "writeup.toc" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/build/writeup.out` (3.01 KiB)
note: Writing `.tmp/build/writeup.aux` (6.70 KiB)
note: Writing `.tmp/build/writeup.log` (13.21 KiB)
note: Writing `.tmp/build/writeup.toc` (1.21 KiB)
note: Writing `.tmp/build/writeup.pdf` (317.06 KiB)
Pages:           37
Fri Jan  1 00:44:14 EST 2027
```

**2027-01-01T05:44:31Z** (+0:59:09) **CMD** (exit 0)

```
source .tmp/env; date; grep -nE 'D_0|xprime' files/paper/app_weight.tex | head -8; cat .tmp/lean_tags4.log; ls .tmp/conditional*.log
```
→
```
Fri Jan  1 00:44:31 EST 2027
58: D_0=f_0''(x)=\frac1{x(1+x)}-\frac1{2x(1+x/\alpha)}.
62: D_0^{-1}=C_++u^2G,\quad
76: \frac{\ell'}{1+\ell}=\frac{u^2D_0}{1-x(1+u)D_0}
79:by F8. The denominator on the left fraction cannot vanish since $D_0>0$ and the derivative is finite. Rearrangement gives \eqref{eq:smallspin}'s first assertion. F8 gives $G>0$, and $F''(x)=D_0-1/B_p$. The lower bound …
108: r_0=C_2 K_2/K_1,\qquad 1-D_0 x'>0.
109: \label{eq:xprime}
[… 3 lines omitted …]
'LocalTags.absorb' depends on axioms: [propext, Classical.choice, Quot.sound]
'LocalTags.goRight' depends on axioms: [propext, Classical.choice, Quot.sound]
'LocalTags.goLeft' depends on axioms: [propext, Classical.choice, Quot.sound]
'LocalTags.all_tags' depends on axioms: [propext, Classical.choice, Quot.sound]
.tmp/conditional1.log
.tmp/conditional2.log
.tmp/conditionalquick.log
```

**2027-01-01T05:44:45Z** (+0:59:23) **CMD** (exit 0)

```
source .tmp/env; date; grep -n 'label{lem:W9}\|omitt\|discarded\|W9' files/paper/app_rect.tex | cut -c1-420; sed -n '1,10p;140,147p' files/paper/app_cost.tex; grep -n 'omitted\|retained' files/paper/app_spin.tex | cut -c1-240 | head -12; ta …
```
→
```
Fri Jan  1 00:44:45 EST 2027
40:when $r-i=s-j\ge0$, zero otherwise. In the coherent kernel of the color action expand the four exponentials pairing bra and ket coordinates. There are $r-i,s-j$ same-color contractions and $i,j$ transfers. The occupat …
42:\begin{plemma}{W9}{harmonic error, proved on $\mathcal O$}\label{lem:W9}
60:\subsection{Original transform and the site loss (\texorpdfstring{W9$'$}{W9'})}\label{lem:W9p}
104:For projection with $|r-s|\le K_2\log m$, use \eqref{eq:suinv} at $\varsigma=2J/[m(C_++\varepsilon)]$ and the second bound in \eqref{eq:complexboost}. This gives the same small-spin Gaussian estimate for $|p_J^\#|$,  …
\section{Polynomial evaluation without expanding every tensor entry}\label{app:cost}\label{sec:cost}
\begin{plemma}{W11}{bit evaluation on $\mathcal O$}\label{lem:W11}
[… 12 lines omitted …]
171:\pf For a single retained vector put $Y_0=\|\mathsf u\|^2/W_*$. W2 gives $\E Y_0\le m^C e^{-c\mathfrak d^2}$. On the typical planes if $\mathfrak d^2\le c'm$ for small fixed $c'$, \eqref{eq:rot2}, \eqref{eq:combined} …
==> .tmp/suff8.log <==
m=8 n=6 word=1aP3b2sxC start
  direct 18.55s
==> .tmp/suff10.log <==
m=10 n=4 word=aP1x3B2yc start
  direct 25.84s
```

**2027-01-01T05:46:13Z** (+1:00:51) **CMD** (exit 0)

```
source .tmp/env; date; sed -n '218,223p' files/paper/app_weight.tex; sed -n '59,67p' files/paper/app_spin.tex; grep 'label{lem:W5}' files/paper/app_weight.tex; tail -n 8 .tmp/tex.out; tail -n1 .tmp/suff{8,10}.log
```
→
```
Fri Jan  1 00:46:13 EST 2027
Shift $\theta$ by $i\kappa D_0(y-x)$ for a fixed real $\kappa$. Discard angles outside a fixed small neighborhood of $0\bmod\pi$ and remove the second window inside. The squared norm cost of these amplitude changes, summ …
\begin{equation}
 E-E_*\le-c_0[(y-x)^2+(l-\mu)^2+\sin^2\theta]+C/m .
 \label{eq:localgauss}
\end{equation}
Here $\theta$ on the right denotes the real angle. The shifted contours are used only after inserting the windows.
[… 15 lines omitted …]
note: Writing `.tmp/build/writeup.pdf` (322.35 KiB)
note: Writing `.tmp/build/writeup.log` (13.21 KiB)
note: Writing `.tmp/build/writeup.out` (3.01 KiB)
==> .tmp/suff8.log <==
  direct 18.55s
==> .tmp/suff10.log <==
  direct 25.84s
```

**2027-01-01T05:46:16Z** (+1:00:54) **CMD** (exit 0)

```
[wrote file .tmp/revise4.py, 90 lines]
./files/python .tmp/revise4.py
tectonic -C --keep-logs -k -o .tmp/build submission/writeup.tex > .tmp/tex.out 2>&1; tail -n 15 .tmp/tex.out
cp submission/writeup.tex .tmp/paper/app_transfer.tex
tectonic -C -k --keep-logs -o .tmp/dropbuild .tmp/paper/main.tex >.tmp/drop.out 2>&1
grep -E 'app_transfer:|rror|undefined' .tmp/drop.out | head -12; ./files/python submission/code/check_tex.py .tmp/build/writeup.aux .tmp/dropbuild/main.aux | tee .tmp/labels4.log; date
```
→
```
Fri Jan  1 00:46:07 EST 2027
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "writeup.out" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/build/writeup.aux` (6.70 KiB)
note: Writing `.tmp/build/writeup.toc` (1.21 KiB)
[… 6 lines omitted …]
32 original labels retained.
Added lem:Klike sec:Kbudget sec:Kcharge sec:Kinputs sec:Kmeasure sec:Kpin sec:Kprob tab:Kpowers
External links 44
K1=eq:T1 K2=eq:T3 K3=eq:T2 K4=eq:div K5=eq:shift-witness K6=eq:phase-centers K7=eq:word-support K8=eq:mixed-word K9=eq:T7 K10=eq:T7shift K11=eq:phase-cost K12=eq:all-images
writeup.aux compiled label check passed.
main.aux compiled label check passed.
Fri Jan  1 00:46:16 EST 2027
```

**2027-01-01T05:46:51Z** (+1:01:29) **MSG**

> I’ve added the limiting slope formula and expanded the W11-to-joint calculation. It now shows where each loss enters, including amplitude truncation, at most \(m^4\) ordered count tuples, atypical planes, and rounding. The updated standalone and integrated builds pass the label check.

**2027-01-01T05:46:51Z** (+1:01:29) **CMD** (exit 0)

```
source .tmp/env; date; cp .tmp/labels4.log submission/code/logs/labels.txt; cp .tmp/build/writeup.pdf submission/writeup.pdf; pdfinfo submission/writeup.pdf | grep Pages
./files/python - [inline script, 29 lines]
cp submission/report.md report.md
[appended to file progress.md, 3 lines]
date
```
→
```
Fri Jan  1 00:46:51 EST 2027
Pages:           37
Fri Jan  1 00:46:51 EST 2027
[1 line(s) removed]
```

**2027-01-01T05:47:37Z** (+1:02:15) **CMD** (exit 0)

```
date; source .tmp/env; ./files/python - [inline script, 5 lines]
tail -n5 .tmp/leanfresh.log; grep -n '^{\|^\\newcommand{\\K\|\\end{table\*}' submission/writeup.tex | tail -n 15; sed -n '1156,1171p' submission/writeup.tex
```
→
```
Fri Jan  1 00:47:37 EST 2027
gdot error= 1.58e-08
edge/L= 0.406
2753:\end{table*}
2820:\end{table*}
For admissible $g,h$, $\eta(gh^\dagger)$ is an admissible scalar.
In matrix-unit coordinates its first-column part is
[… 6 lines omitted …]
Under $r$ external derivatives, if $r_1$ hit the differentiated
column and $r-r_1$ hit the direction, the two bounds multiply to
at most $C_r m^{r_1/2}m^{(r-r_1)/2}$. This works with arbitrary
ordered directions, as the inner basis units are constant. Therefore
$p_0$, $1/p_0$ and the $\omega_i$ are admissible scalars, using
the lower pivot bound and the product and chain rules.
The support tests are locally $C\sqrt m$-Lipschitz in the metric
```

**2027-01-01T05:47:55Z** (+1:02:33) **CMD** (exit 0)

```
source .tmp/env; date
source <path>
work=$(mktemp -d "$PWD/.tmp/freeze.XXXXXXXX")
cp -r <path> "$work/"
cp submission/code/Freeze.lean submission/code/Tags.lean "$work/"
(cd "$work" && lake env lean -j 2 Freeze.lean && lake env lean -j 2 Tags.lean) > .tmp/leanfresh.log 2>&1
cat .tmp/leanfresh.log; date
```
→
```
Fri Jan  1 00:47:30 EST 2027
'Frozen.one_hit' depends on axioms: [propext, Classical.choice, Quot.sound]
'Frozen.suffix' depends on axioms: [propext, Classical.choice, Quot.sound]
'Frozen.pay' depends on axioms: [propext, Classical.choice, Quot.sound]
'Frozen.tagged' depends on axioms: [propext, Classical.choice, Quot.sound]
'LocalTags.boundary' depends on axioms: [propext, Classical.choice, Quot.sound]
'LocalTags.absorb' depends on axioms: [propext, Classical.choice, Quot.sound]
'LocalTags.goRight' depends on axioms: [propext, Classical.choice, Quot.sound]
'LocalTags.goLeft' depends on axioms: [propext, Classical.choice, Quot.sound]
'LocalTags.all_tags' depends on axioms: [propext, Classical.choice, Quot.sound]
Fri Jan  1 00:47:55 EST 2027
```

**2027-01-01T05:48:26Z** (+1:03:04) **MSG**

> Both Lean files also passed from a fresh copy of the supplied template. I’ll keep their scope explicit in the report. They check the finite algebra and induction under stated hypotheses. The analytic estimates and the separate results imported from other appendices remain part of the mathematical review.

**2027-01-01T05:48:37Z** (+1:03:15) **CMD** (exit 0)

```
[wrote file .tmp/revise5.py, 56 lines]
./files/python .tmp/revise5.py; tectonic -C --keep-logs -k -o .tmp/build submission/writeup.tex > .tmp/tex.out 2>&1; tail -n 14 .tmp/tex.out; cp submission/writeup.tex .tmp/paper/app_transfer.tex; tectonic -C -k --keep-logs -o .tmp/dropbuil …
```
→
```
Fri Jan  1 00:48:27 EST 2027
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "writeup.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/build/writeup.toc` (1.21 KiB)
note: Writing `.tmp/build/writeup.log` (13.21 KiB)
[… 3 lines omitted …]
32 original labels retained.
Added lem:Klike sec:Kbudget sec:Kcharge sec:Kinputs sec:Kmeasure sec:Kpin sec:Kprob tab:Kpowers
External links 44
K1=eq:T1 K2=eq:T3 K3=eq:T2 K4=eq:div K5=eq:shift-witness K6=eq:phase-centers K7=eq:word-support K8=eq:mixed-word K9=eq:T7 K10=eq:T7shift K11=eq:phase-cost K12=eq:all-images
writeup.aux compiled label check passed.
main.aux compiled label check passed.
Fri Jan  1 00:48:37 EST 2027
```

**2027-01-01T05:50:23Z** (+1:05:01) **MSG**

> The larger numerical checks are running. The conditional-image tests already show occasional wrong-sign slopes at small sizes, which the proof allows. I’ll include those cases in the report and check that each use of the slope has the required asymptotic hypotheses.

**2027-01-01T05:51:30Z** (+1:06:08) **MSG**

> The slope check matches the stated use of F14. The proof needs positivity in the limiting matched calculation and controls the full derivative only on sufficiently accurate records. I also checked that the alignment argument pays \(O(m^{-3/2})\) for moving off the grid before it uses the \(O(m^{-1})\) acceptance threshold.

**2027-01-01T05:51:30Z** (+1:06:08) **CMD** (exit 0)

```
date; ls -l submission/code/*.lean; git status --short
```
→
```
Fri Jan  1 00:51:30 EST 2027
-rw-r--r-- 1 11689 Jan  1 00:30 submission/code/Freeze.lean
-rw-r--r-- 1 9458 Jan  1 00:39 submission/code/Tags.lean
?? NOTES.md
?? progress.md
?? report.md
?? submission/
[1 line(s) removed]
```

**2027-01-01T05:52:27Z** (+1:07:05) **CMD** (exit 0)

```
[wrote file .tmp/audit_k.py, 45 lines]
source .tmp/env
./files/python .tmp/audit_k.py
date; pdftoppm -f 37 -l 37 -singlefile -scale-to 950 -png submission/writeup.pdf .tmp/audit
head -n 7 .tmp/conditional1.log
tail -n 2 .tmp/conditional{1,2}.log
```
→
```
Fri Jan  1 00:52:27 EST 2027
direct small-size check errors p0, omega vector, xprime (abs, scaled) [3.88578800e-16 8.78848168e-15 1.72755385e-08 1.15320329e-08]
scalar data namespace(alpha=0.25, nu=2.0, rho=0.5, d=0.6666666666666666, lam=0.816496580927726, q=0.24449878159570507, z=0.44581243333144344, c=0.5541875666685565, t=0.882416401756099, a=0.11758359824390097, x=0.07384650 …
m feasible/attempts positive slopes/trials | median abs errors p0, omega123-mu, omega3, x, mu | median slope, logdet/m, RMS inverse | sec
32 13/22 12/13 0.020799 1.1059 0.17821 0.014026 0.070348 0.18853 0.040483 1.2565 0.06s
64 13/16 12/13 0.038856 0.85795 0.15078 0.014299 0.050374 0.066108 -1.7059e-05 1.6168 0.12s
128 13/17 12/13 0.018231 0.47428 0.046307 0.0077473 0.03193 0.14095 0.0058589 1.2124 0.47s
256 13/15 12/13 0.019459 0.36662 0.026585 0.010687 0.028513 0.1465 -0.00066449 1.5589 2.49s
==> .tmp/conditional1.log <==
512 13/13 11/13 0.015982 0.15122 0.0096879 0.0059499 0.012321 0.13794 -0.00057539 1.6003 14.78s
1024 13/13 13/13 0.011533 0.20767 0.0089687 0.0039557 0.015289 0.12942 -0.0005575 2.5565 88.22s
==> .tmp/conditional2.log <==
2048 11/11 11/11 0.0055282 0.050434 0.0081063 0.0007243 0.01382 0.21793 0.0001345 1.2884 533.57s
elapsed 614.24s
```

**2027-01-01T05:52:36Z** (+1:07:14) **MSG**

> I tightened three details in the replacement proof. It now gives an explicit concentration constant for the clipped determinant, explains why the pilot’s complex singular values give the real eigenvalue count, and spells out the error from interpolating both empirical measures in the acceptance tests. I’ll rebuild both versions and check the labels again.

**2027-01-01T05:52:46Z** (+1:07:24) **CMD** (exit 0)

```
source .tmp/env; set -e; tectonic -C --keep-logs -k -o .tmp/build submission/writeup.tex > .tmp/tex.out 2>&1
cp submission/writeup.tex .tmp/paper/app_transfer.tex
tectonic -C -k --keep-logs -o .tmp/dropbuild .tmp/paper/main.tex >.tmp/drop.out 2>&1 
grep 'app_transfer:\|rror\|undefined' .tmp/drop.out || :
cat .tmp/tex.out | tail -25
./files/python submission/code/check_tex.py .tmp/build/writeup.aux .tmp/dropbuild/main.aux | tee submission/code/logs/labels.txt
cp .tmp/build/writeup.pdf submission/writeup.pdf
pdfinfo submission/writeup.pdf | head -n 20
pdftoppm -f 36 -l 40 -scale-to 1000 -png submission/writeup.pdf .tmp/layout
cp .tmp/conditional2.log submission/code/logs/conditional2.txt
cp .tmp/conditionalquick.log submission/code/logs/conditionalquick.txt
date
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "writeup.toc" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/build/writeup.log` (13.22 KiB)
note: Writing `.tmp/build/writeup.out` (3.01 KiB)
note: Writing `.tmp/build/writeup.toc` (1.21 KiB)
[… 19 lines omitted …]
Encrypted:       no
Page size:       612 x 792 pts (letter)
Page rot:        0
File size:       333019 bytes
Optimized:       no
PDF version:     1.5
Fri Jan  1 00:52:46 EST 2027
```

**2027-01-01T05:52:49Z** (+1:07:27) **IMG** .tmp/layout-36.png

**2027-01-01T05:52:49Z** (+1:07:27) **IMG** .tmp/layout-37.png

**2027-01-01T05:52:50Z** (+1:07:28) **IMG** .tmp/layout-38.png

**2027-01-01T05:52:56Z** (+1:07:34) **CMD** (exit 0)

```
source .tmp/env; pdftotext -f 35 -l 35 -layout submission/writeup.pdf - | tail -n 45; ls .tmp/conditional*.log -l; tail -n 3 .tmp/conditional1.log; ls -l submission/code/logs; date
```
→
```
K.11    Limit order and the sampling budget
Tables K1 and K2 specify the order and powers. The letters E and X in the tables distinguish a bound
computable given its displayed inputs and margins, and a choice made by existence from the preceding
asymptotic hypotheses. Neither classification presupposes a program for an arbitrary real parameter.
E for a function of an X constant gives no algorithm for finding that constant. The constants in
deterministic smoothness and packing bounds can be obtained by arithmetic upper bounds using
the positive denominator margins, the bounded Gaussian derivatives and the stated finite recursions.
[… 49 lines omitted …]
-rw-r--r-- 1 227 Jan  1 00:43 slopes.txt
-rw-r--r-- 1 1507 Jan  1 00:33 suffshort.txt
-rw-r--r-- 1 395 Jan  1 00:40 tags.txt
-rw-r--r-- 1 378 Jan  1 00:33 test_words10.txt
-rw-r--r-- 1 127 Jan  1 00:33 test_words6.txt
-rw-r--r-- 1 1505 Jan  1 00:33 test_words8.txt
Fri Jan  1 00:52:56 EST 2027
```

**2027-01-01T05:53:09Z** (+1:07:47) **CMD** (exit 143)

```
source .tmp/env; date; ./files/python submission/code/conditional.py --m 32 64 128 256 512 1024 2048 3072 --trials 13 > .tmp/conditional1.log 2>&1 & a=$!
./files/python submission/code/conditional.py --alpha .125 --nu 4 --m 64 128 256 512 1024 2048 --trials 11 > .tmp/conditional2.log 2>&1 & b=$!
wait $a && wait $b; cat .tmp/conditional{1,2}.log; date
```
→
```
Fri Jan  1 00:41:52 EST 2027
```

**2027-01-01T05:53:27Z** (+1:08:05) **CMD** (exit 0)

```
[wrote file .tmp/packing.py, 38 lines]
./files/python .tmp/packing.py; date; tail -n 3 .tmp/conditional1.log
```
→
```
Fri Jan  1 00:53:27 EST 2027
256 13/15 12/13 0.019459 0.36662 0.026585 0.010687 0.028513 0.1465 -0.00066449 1.5589 2.49s
512 13/13 11/13 0.015982 0.15122 0.0096879 0.0059499 0.012321 0.13794 -0.00057539 1.6003 14.78s
1024 13/13 13/13 0.011533 0.20767 0.0089687 0.0039557 0.015289 0.12942 -0.0005575 2.5565 88.22s
```

**2027-01-01T05:54:04Z** (+1:08:42) **MSG**

> I added an explicit example showing why the multiplicity bound needs localization. With an identity circuit and all active sites clicked, the field equation can have \(3^k\) regular roots even with bounded field and inverse norms. This leaves the two-root bound for localized candidates intact. One long numerical run ended early, so I restarted its unfinished sizes separately.

**2027-01-01T05:54:13Z** (+1:08:51) **CMD** (exit 0)

```
source .tmp/env; date; sed -i -e 's/as of 00:33 EST/as of 00:54 EST/' NOTES.md
[appended to file NOTES.md, 5 lines]
[wrote file .tmp/rebuild.sh, 10 lines]
bash .tmp/rebuild.sh
```
First lines of `NOTES.md` (5 lines):
```
## 00:54 EST — conditional slope and integration audit
The claim for localized roots is unchanged. Added a sharp contrast in K.4 for the field equation with just norm and inverse bounds at the identity, k active clicks, alpha=1/8 and nu=16/9. Each scalar equation has exactly
Long tests still running in session 82549. Session 24706 finished the alpha=.125, nu=4 series through m=2048 and the alpha=.25, nu=2 series through m=1024 before a signal (exit 143 without a python exception). Repeating 
```
→
```
Fri Jan  1 00:54:04 EST 2027
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "writeup.toc" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/build/writeup.aux` (6.70 KiB)
note: Writing `.tmp/build/writeup.toc` (1.21 KiB)
[… 19 lines omitted …]
Pages:           38
Encrypted:       no
Page size:       612 x 792 pts (letter)
Page rot:        0
File size:       334293 bytes
Optimized:       no
PDF version:     1.5
```

**2027-01-01T05:55:01Z** (+1:09:39) **CMD** (exit 0)

```
[wrote file .tmp/split.py, 63 lines]
source .tmp/env; ./files/python .tmp/split.py; cp submission/report.md report.md; date; tail -n 4 .tmp/suff8.log .tmp/suff10.log
```
→
```
47 verdict rows, including 28 internal equation, table and lemma labels.
Fri Jan  1 00:55:01 EST 2027
==> .tmp/suff8.log <==
m=8 n=6 word=1aP3b2sxC start
  direct 18.55s
==> .tmp/suff10.log <==
m=10 n=4 word=aP1x3B2yc start
  direct 25.84s
[1 line(s) removed]
```

**2027-01-01T05:55:08Z** (+1:09:46) **MSG**

> Both PDFs rebuilt cleanly for Appendix K, with all 32 original labels, K1–K12, and 44 external references checked. The verdict file now has a separate row for each in-scope equation and lemma, including aliases. I’ll let the high-order word tests and larger conditional samples finish before finalizing the numerical section.

**2027-01-01T06:04:18Z** (+1:18:56) **CMD** (exit 0)

```
source .tmp/env; ./files/python submission/code/conditional.py --m 2048 --trials 13 > .tmp/conditional1b.log 2>&1; ret=$?; tail -n 4 .tmp/conditional1b.log; exit "$ret"
```
→
```
scalar data namespace(alpha=0.25, nu=2.0, rho=0.5, d=0.6666666666666666, lam=0.816496580927726, q=0.24449878159570507, z=0.44581243333144344, c=0.5541875666685565, t=0.882416401756099, a=0.11758359824390097, x=0.07384650 …
m feasible/attempts positive slopes/trials | median abs errors p0, omega123-mu, omega3, x, mu | median slope, logdet/m, RMS inverse | sec
2048 13/13 13/13 0.0074226 0.07543 0.0090045 0.0026467 0.013795 0.13828 -0.00029012 1.6671 635.62s
elapsed 635.65s
```

**2027-01-01T06:04:27Z** (+1:19:05) **MSG**

> At 2,048 modes, all 24 sampled completions across the two parameter choices had positive alignment slopes. The medians were 0.138 and 0.218, compared with 0.122 and 0.212 from the limiting calculation. These checks sample feasible reference completions, so they give no estimate of the failure rate under the true law.

**2027-01-01T06:05:07Z** (+1:19:45) **CMD** (exit 0)

```
[wrote file .tmp/reference_readme, 16 lines]
date; tail -n 3 submission/code/logs/conditional1a.txt
```
→
```
Fri Jan  1 01:05:07 EST 2027
128 13/17 12/13 0.018231 0.47428 0.046307 0.0077473 0.03193 0.14095 0.0058589 1.2124 0.55s
256 13/15 12/13 0.019459 0.36662 0.026585 0.010687 0.028513 0.1465 -0.00066449 1.5589 3.07s
512 13/13 11/13 0.015982 0.15122 0.0096879 0.0059499 0.012321 0.13794 -0.00057539 1.6003 11.26s
```

**2027-01-01T06:06:03Z** (+1:20:41) **CMD** (exit 0)

```
source .tmp/env; date; cp .tmp/conditional1b.log submission/code/logs/conditional1b.txt; 
./files/python submission/code/conditional.py --m 32 64 128 256 512 1024 --trials 13 > submission/code/logs/conditional1a.txt 2>&1; ret=$?; diff -u <(sed 's/ [0-9.]*s$//' .tmp/conditional1.log) <(sed 's/ [0-9.]*s$//;$d' submission/code/logs …
```
→
```
Fri Jan  1 01:04:27 EST 2027
1024 13/13 13/13 0.011533 0.20767 0.0089687 0.0039557 0.015289 0.12942 -0.0005575 2.5565 79.77s
elapsed 94.91s
```

**2027-01-01T06:06:07Z** (+1:20:45) **CMD** (exit 0)

```
sed -i -e 's/LENGTH1A/94.91/' -e 's/Larger runs and smaller runs use independent draws./The quick test repeats the first five proposals retained per size at the first parameter point./' -e 's/an exact matrix solve/a direct matrix solve/' .t …
```
→
```
Fri Jan  1 01:06:07 EST 2027
==> .tmp/suff8.log <==
m=8 n=6 word=1aP3b2sxC start
  direct 18.55s
==> .tmp/suff10.log <==
m=10 n=4 word=aP1x3B2yc start
  direct 25.84s
==> .tmp/conditional1c.log <==
direct small-size check errors p0, omega vector, xprime (abs, scaled) [3.88578800e-16 8.78848168e-15 1.72755385e-08 1.15320329e-08]
scalar data namespace(alpha=0.25, nu=2.0, rho=0.5, d=0.6666666666666666, lam=0.816496580927726, q=0.24449878159570507, z=0.44581243333144344, c=0.5541875666685565, t=0.882416401756099, a=0.11758359824390097, x=0.07384650 …
m feasible/attempts positive slopes/trials | median abs errors p0, omega123-mu, omega3, x, mu | median slope, logdet/m, RMS inverse | sec
831K	submission
58M	.tmp
```

**2027-01-01T06:16:23Z** (+1:31:01) **MSG**

> The eight-mode ninth-order test finished with absolute error below \(8\times10^{-19}\). Its final operator creates a photon on a dark site, so every projected term vanishes and the script’s relative-error column has no meaningful denominator. I’m adding a nonzero ninth-order example and a case where the final null requires cancellation between terms.

**2027-01-01T06:22:26Z** (+1:37:04) **CMD** (exit 0)

```
source .tmp/env; date; ./files/python submission/code/suffixes.py --m 8 --n 6 --words 1aP3b2sB > .tmp/suff8null.log 2>&1; ret=$?; tail -n 13 .tmp/suff8null.log; exit "$ret"
```
→
```
Fri Jan  1 01:16:28 EST 2027
m=8 n=6 word=1aP3b2sB start
  direct 10.71s
  prefix length, allowed forests, direct norm, abs error, error/term L1
   0         1 1.9897e-07 6.83e-23 3.44e-16
   1         8 3.1335e-07 2.49e-22 1.4e-16
   2        56 4.1254e-06 1.46e-20 3.22e-16
   3       336 4.2589e-06 1.46e-20 2.74e-16
   4      1680 1.9318e-05 4.05e-20 2.37e-16
   5      6720 1.1284e-04 3.17e-18 2.5e-15
   6     20160 8.5041e-18 9.84e-18 1.88e-15
   7     40320 8.5041e-18 9.84e-18 1.88e-15
   8     40320 8.5041e-18 9.84e-18 1.88e-15
  nodes=16072 elapsed 356.95s
```

**2027-01-01T06:22:35Z** (+1:37:13) **MSG**

> The cancellation test passed. Its frozen word had norm \(1.99\times10^{-7}\). After the moving derivatives acted on the coefficients, the final null reduced that norm to \(8.5\times10^{-18}\). The independent expansion over 40,320 ordered terms agreed within \(9.84\times10^{-18}\) in absolute norm.

**2027-01-01T06:22:35Z** (+1:37:13) **CMD** (exit 0)

```
source .tmp/env; cp .tmp/suff8null.log submission/code/logs/suff8null.txt; date; tail -n 3 .tmp/suff8nonzero.log .tmp/suff10.log .tmp/conditional1c.log; cat .tmp/reference_readme
```
→
```
Fri Jan  1 01:22:35 EST 2027
==> .tmp/suff8nonzero.log <==
m=8 n=6 word=PP3aPP3aP start
  direct 17.65s
==> .tmp/suff10.log <==
m=10 n=4 word=aP1x3B2yc start
  direct 25.84s
[… 9 lines omitted …]
./files/python submission/code/conditional.py
./files/python submission/code/conditional.py --m 32 64 128 256 512 1024 --trials 13
./files/python submission/code/conditional.py --m 2048 --trials 13
./files/python submission/code/conditional.py --m 3072 --trials 13
./files/python submission/code/conditional.py --alpha .125 --nu 4 --m 64 128 256 512 1024 2048 --trials 11
'''
See `logs/slopes.txt` (0.03 s), `logs/conditionalquick.txt` (0.93 s), `logs/conditional1a.txt` (94.91 s), `logs/conditional1b.txt` (635.65 s), `logs/conditional1c.txt` (LENGTH1C s) and `logs/conditional2.txt` (614.24 s). …
```

**2027-01-01T06:23:39Z** (+1:38:17) **CMD** (exit 0)

```
source .tmp/env; ./files/python submission/code/conditional.py --m 3072 --trials 13 > .tmp/conditional1c.log 2>&1; ret=$?; tail -n 4 .tmp/conditional1c.log; exit "$ret"
```
→
```
scalar data namespace(alpha=0.25, nu=2.0, rho=0.5, d=0.6666666666666666, lam=0.816496580927726, q=0.24449878159570507, z=0.44581243333144344, c=0.5541875666685565, t=0.882416401756099, a=0.11758359824390097, x=0.07384650 …
m feasible/attempts positive slopes/trials | median abs errors p0, omega123-mu, omega3, x, mu | median slope, logdet/m, RMS inverse | sec
3072 13/13 13/13 0.0050392 0.10427 0.0054429 0.0021853 0.0092164 0.13732 2.1289e-05 1.4891 1791.40s
elapsed 1791.45s
```

**2027-01-01T06:23:53Z** (+1:38:31) **CMD** (exit 0)

```
[wrote file .tmp/integrate_cond.py, 16 lines]
./files/python .tmp/integrate_cond.py
date; tail -n 3 .tmp/suff8nonzero.log .tmp/suff10.log; ls -lh submission/*md; cat .tmp/tex.out | tail -9
```
→
```
Fri Jan  1 01:23:53 EST 2027
==> .tmp/suff8nonzero.log <==
m=8 n=6 word=PP3aPP3aP start
  direct 17.65s
==> .tmp/suff10.log <==
m=10 n=4 word=aP1x3B2yc start
  direct 25.84s
[… 6 lines omitted …]
note: Running xdvipdfmx ...
note: Writing `.tmp/build/writeup.aux` (6.70 KiB)
note: Writing `.tmp/build/writeup.toc` (1.21 KiB)
note: Writing `.tmp/build/writeup.log` (13.22 KiB)
note: Writing `.tmp/build/writeup.pdf` (326.46 KiB)
note: Writing `.tmp/build/writeup.out` (3.01 KiB)
[1 line(s) removed]
```

**2027-01-01T06:24:03Z** (+1:38:41) **MSG**

> The 3,072-mode run finished. Its median center error increased from the 2,048-mode sample for one center and decreased for the other. I’ve included both results and the small-size slope failures in the report, with the sampling assumptions and commands needed to reproduce them.

**2027-01-01T06:34:12Z** (+1:48:50) **CMD** (exit 0)

```
source .tmp/env; sed -i 's/as of 00:54 EST/as of 01:34 EST/' NOTES.md
[appended to file NOTES.md, 3 lines]
[appended to file progress.md, 3 lines]
date; grep -iE 'overfull|undefined' .tmp/build/writeup.log || :; cmp report.md submission/report.md; cmp submission/writeup.tex .tmp/paper/app_transfer.tex; git diff --stat
```
First lines of `NOTES.md` (3 lines):
```
## 01:34 EST — conditional sample series and final analytic review
All conditional sample sizes completed after splitting the first parameter series. Its repeated run through m=1024 agreed exactly except for times. At m=3072 for (alpha,nu)=(1/4,2) all thirteen slopes are positive, media
```
→
```
Fri Jan  1 01:34:11 EST 2027
[1 line(s) removed]
```

**2027-01-01T06:34:12Z** (+1:48:50) **CMD** (exit 0)

```
source .tmp/env; date
./files/python submission/code/suffixes.py --m 8 --n 6 --words 1aP3b2sxC > .tmp/suff8.log 2>&1 & aa=$!
./files/python submission/code/suffixes.py --m 10 --n 4 --words aP1x3B2yc > .tmp/suff10.log 2>&1 & bb=$!
wait $aa && wait $bb
cat .tmp/suff{8,10}.log; date
```
→
```
Fri Jan  1 00:24:46 EST 2027
m=8 n=6 word=1aP3b2sxC start
  direct 18.55s
  prefix length, allowed forests, direct norm, abs error, error/term L1
   0         1 1.4185e-24 1.42e-24 1.42e+06
   1         9 5.8736e-24 5.87e-24 5.87e+06
   2        72 3.9016e-22 3.9e-22 3.9e+08
[… 16 lines omitted …]
   5     15120 1.8329e-25 9.18e-26 4.37e-17
   6     60480 1.4939e-09 2.87e-24 2.24e-17
   7    181440 1.1434e-09 5.97e-24 1.9e-17
   8    362880 1.4507e-09 8.62e-24 1.63e-17
   9    362880 1.4507e-09 8.62e-24 1.63e-17
  nodes=125673 elapsed 4164.74s
Fri Jan  1 01:34:12 EST 2027
```

**2027-01-01T06:34:22Z** (+1:49:00) **CMD** (exit 0)

```
date; ls -la submission/code; cat .tmp/suff8nonzero.log .tmp/suff10.log | tail -n 8; du -sh files/* | tail -n 16; sed -n '1,15p' submission/report.md; grep -n 'lem:T6' submission/verdicts.md
```
→
```
Fri Jan  1 01:34:22 EST 2027
total 196
drwxr-xr-x 3 18 Jan  1 00:43 .
drwxr-xr-x 3 9 Jan  1 00:36 ..
-rw-r--r-- 1 11689 Jan  1 00:30 Freeze.lean
-rw-r--r-- 1 16746 Jan  1 01:23 README.md
-rw-r--r-- 1 9458 Jan  1 00:39 Tags.lean
[… 31 lines omitted …]
The source `writeup.tex` is a standalone article and can also replace `app_transfer.tex` unchanged. The standalone PDF and a build in a local copy of the paper were checked. All 32 original labels, all twelve equation nu …
## Main findings
**The count depends on which roots are counted.** K.4 distinguishes geometric candidates, estimator-eligible records, actual accepted numerical strings and localized roots. For fixed \(S,v,U\), the field and inverse marg …
**The measure is fixed before a root is selected.** K.2 derives all three scalar Jacobian factors and the perpendicular volume. The determinant appears in the numerator. The two phase rotations preserve the reference Haa …
**Mixed words and K10.** K.5 separates the integrations by parts from freezing. Every adjoint step uses one extra unshifted support with the same multiplicity bound. The ordered product rule either extends the moving pre …
K.6 inverts the two windows at the original root. The exponential then changes the ket alone. At frequencies through \(m^{1/4}\), K6 transports the center by at most \(2 C_\omega m^{-3/4}\) at that unchanged field. Outsi …
26:| `lem:T6` | verified | K.4 proves a common uniqueness radius by a small-norm change followed by a sparse change on a segment. At zero phase there are at most two localized roots. At fixed translated circuit one unshi …
```

**2027-01-01T06:34:26Z** (+1:49:04) **CMD** (exit 0)

```
cp .tmp/suff10.log submission/code/logs/suff10.txt; cat .tmp/suff10.log; tail -n 4 .tmp/suff8nonzero.log; date
```
→
```
m=10 n=4 word=aP1x3B2yc start
  direct 25.84s
  prefix length, allowed forests, direct norm, abs error, error/term L1
   0         1 3.1974e-11 1.87e-26 5.85e-16
   1         9 2.4224e-11 3.2e-26 5.47e-16
   2        72 2.5948e-11 1.03e-26 1.21e-16
   3       504 2.3066e-11 7e-26 3.68e-16
[… 3 lines omitted …]
   7    181440 1.1434e-09 5.97e-24 1.9e-17
   8    362880 1.4507e-09 8.62e-24 1.63e-17
   9    362880 1.4507e-09 8.62e-24 1.63e-17
  nodes=125673 elapsed 4164.74s
m=8 n=6 word=PP3aPP3aP start
  direct 17.65s
Fri Jan  1 01:34:26 EST 2027
```

**2027-01-01T06:34:36Z** (+1:49:14) **CMD** (exit 0)

```
source .tmp/env; cp .tmp/suff8.log submission/code/logs/suff8.txt; ./files/python submission/code/suffixes.py --m 8 --n 6 --words PP3aPP3aP > .tmp/suff8nonzero.log 2>&1; ret=$?; tail -n 13 .tmp/suff8nonzero.log; exit "$ret"
```
→
```
  direct 17.65s
  prefix length, allowed forests, direct norm, abs error, error/term L1
   0         1 4.2226e-05 1.32e-20 3.12e-16
   1         9 4.4905e-05 1.46e-20 3.03e-16
   2        72 4.6434e-05 1.76e-20 3.13e-16
   3       504 9.7982e-05 7.02e-20 3.07e-16
   4      3024 5.0352e-03 3.59e-18 2.49e-16
   5     15120 5.5276e-03 1.02e-17 5.8e-16
   6     60480 6.1441e-03 1.85e-17 8.72e-16
   7    181440 7.5153e-03 3.4e-17 6.69e-16
   8    362880 4.6800e-01 2.07e-15 1.3e-15
   9    362880 4.6800e-01 2.07e-15 1.3e-15
  nodes=46595 elapsed 1091.92s
```

**2027-01-01T06:34:54Z** (+1:49:32) **MSG**

> The ten-mode ninth-order comparison passed for every split between moving and frozen factors. The largest absolute discrepancy was \(8.62\times10^{-24}\), with all 362,880 ordered terms included at full length. I’ll finish the eight-mode comparison and run a clean-copy check of the deliverables.

**2027-01-01T06:34:54Z** (+1:49:32) **CMD** (exit 0)

```
[appended to file submission/code/check_tex.py, 19 lines]
./files/python submission/code/check_tex.py .tmp/build/writeup.aux .tmp/dropbuild/main.aux | tee submission/code/logs/labels.txt; date
sed -i 's/The second auxiliary file enables checking all 44 external hyperlinks. See/The second auxiliary file enables checking all 44 external hyperlinks. The script also checks the 47 verdict rows against labels and the JSON result. See/' …
[wrote file .tmp/extrawords, 16 lines]
tail -n 2 .tmp/suff8nonzero.log
```
→
```
32 original labels retained.
Added lem:Klike sec:Kbudget sec:Kcharge sec:Kinputs sec:Kmeasure sec:Kpin sec:Kprob tab:Kpowers
External links 44
K1=eq:T1 K2=eq:T3 K3=eq:T2 K4=eq:div K5=eq:shift-witness K6=eq:phase-centers K7=eq:word-support K8=eq:mixed-word K9=eq:T7 K10=eq:T7shift K11=eq:phase-cost K12=eq:all-images
writeup.aux compiled label check passed.
main.aux compiled label check passed.
28 internal lemma, equation and table labels have verdicts.
47 verdict rows agree with result.json and refer to existing labels.
Fri Jan  1 01:34:54 EST 2027
   9    362880 4.6800e-01 2.07e-15 1.3e-15
  nodes=46595 elapsed 1091.92s
```

**2027-01-01T06:34:58Z** (+1:49:36) **CMD** (exit 0)

```
cp .tmp/suff8nonzero.log submission/code/logs/suff8nonzero.txt; date; ls -la files/python; cat .tmp/suff8nonzero.log
```
→
```
Fri Jan  1 01:34:58 EST 2027
lrwxrwxrwx 1 36 Dec 31 23:45 files/python -> <path>
m=8 n=6 word=PP3aPP3aP start
  direct 17.65s
  prefix length, allowed forests, direct norm, abs error, error/term L1
   0         1 4.2226e-05 1.32e-20 3.12e-16
   1         9 4.4905e-05 1.46e-20 3.03e-16
[… 2 lines omitted …]
   4      3024 5.0352e-03 3.59e-18 2.49e-16
   5     15120 5.5276e-03 1.02e-17 5.8e-16
   6     60480 6.1441e-03 1.85e-17 8.72e-16
   7    181440 7.5153e-03 3.4e-17 6.69e-16
   8    362880 4.6800e-01 2.07e-15 1.3e-15
   9    362880 4.6800e-01 2.07e-15 1.3e-15
  nodes=46595 elapsed 1091.92s
```

**2027-01-01T06:35:14Z** (+1:49:52) **CMD** (exit 0)

```
[wrote file .tmp/finishwords.py, 18 lines]
./files/python .tmp/finishwords.py
./files/python submission/code/check_tex.py .tmp/build/writeup.aux .tmp/dropbuild/main.aux | diff - submission/code/logs/labels.txt
cmp submission/report.md report.md; grep -n 'EXTRA\|LENGTH\|TODO' submission/*md submission/code/README.md || :; date; du -sh submission
```
→
```
Fri Jan  1 01:35:14 EST 2027
866K	submission
[1 line(s) removed]
```

**2027-01-01T06:35:35Z** (+1:50:13) **MSG**

> The last eight-mode test passed with a nonzero result. Its two computations differed by \(2.07\times10^{-15}\) at norm 0.468. I’ve included all four long word-test logs and am rerunning the default scripts, Lean checks, and both LaTeX builds in a fresh local copy.

**2027-01-01T06:36:10Z** (+1:50:48) **CMD** (exit 0)

```
[wrote file .tmp/cleancheck, 39 lines]
date; bash .tmp/cleancheck
```
→
```
Fri Jan  1 01:35:29 EST 2027
32 original labels retained.
Added lem:Klike sec:Kbudget sec:Kcharge sec:Kinputs sec:Kmeasure sec:Kpin sec:Kprob tab:Kpowers
External links 44
K1=eq:T1 K2=eq:T3 K3=eq:T2 K4=eq:div K5=eq:shift-witness K6=eq:phase-centers K7=eq:word-support K8=eq:mixed-word K9=eq:T7 K10=eq:T7shift K11=eq:phase-cost K12=eq:all-images
28 internal lemma, equation and table labels have verdicts.
[… 6 lines omitted …]
words passed
suffixes passed
pinned passed
Lean logs reproduced
PDF text reproduced, both sets of labels passed
Fri Jan  1 01:36:10 EST 2027
[2 line(s) removed]
```

**2027-01-01T06:36:29Z** (+1:51:07) **MSG**

> The clean-copy check passed. All eight default scripts ran, both Lean logs reproduced, and the rebuilt PDF text matched the delivered copy. The work is ready, and I’ll wait for the requested two-hour minimum before writing `STOP`.

**2027-01-01T06:45:54Z** (+2:00:32) **CMD** (exit 0)

```
source .tmp/env; date; cmp report.md submission/report.md; cmp .tmp/build/writeup.pdf submission/writeup.pdf; cmp .tmp/paper/app_transfer.tex submission/writeup.tex; git status --short
```
→
```
Fri Jan  1 01:45:54 EST 2027
?? NOTES.md
?? progress.md
?? report.md
?? submission/
[1 line(s) removed]
```

**2027-01-01T06:46:16Z** (+2:00:54) **MSG** (final)

> **Verdict: airtight for the Appendix K transfer implication, with replacement proofs.** I found no required weakening of the main theorem, conditional on the stated inputs from the other workstreams.
>
> The replacement establishes the root multiplicity bounds, the mixed-word and frozen-power induction, the original Fourier center, the all-images estimate before selection, and the pinned normalization bound of \(6m^4\) per trial.
>
> All deliverables are in [submission/](submission/), including the [report](submission/report.md), [replacement PDF](submission/writeup.pdf), [LaTeX source](submission/writeup.tex), [47 individual verdicts](submission/verdicts.md), and [integration edits](submission/paper_changes.md).
>
> Both LaTeX builds, two finite Lean proofs, and the numerical diagnostics passed. It checks format only.
>
> The external appendix hypotheses and existential convergence thresholds remain explicit dependencies. The supplied paper was unchanged, and no private material was uploaded. I finalized the progress logs and wrote `STOP` after the two-hour minimum.
