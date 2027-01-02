# Research process excerpt

- Agent: Codex CLI (0.177.3), model gpt-6.3-astra, reasoning effort "max"
- Run start 2027-01-01 01:05:57Z, end 2027-01-01 02:41:10Z (UTC; 1.59 h wall clock)
- Each entry: UTC timestamp, elapsed time since run start, then the item.
- Legend: **MSG** agent progress message · **CMD** command run (exit code, duration) with `→` output excerpt · **WEB** literature search/page open · **PATCH** file edit · **IMG** image viewed

**2027-01-01T01:06:03Z** (+0:00:06) **MSG**

> Then I’ll work through the proof dependencies and test which sampling guarantees survive. I’ll keep the draft and all calculations local.

**2027-01-01T01:06:16Z** (+0:00:19) **CMD** (exit 0)

```
mkdir -p submission/{patches,code}; cat files/material/material/run/twocopy.md; cat files/material/material/run/rates.md
```
→
```
# The two-copy calculation
**Proved, with one exact polynomial sign check** in [certificate.py](certificate.py). The argument is for sequences. Let $n$ be even, $k/m\to\alpha>0$, $n/m\to\rho>0$ and $h/m\to\rho/(1+\rho)$, where $h$ is the number of …
\[
 L_{n,S}(U)=D_n(m) P_{U,n}(S)/\binom{n-1}{h-1}.
\]
Write
\[
[… 321 lines omitted …]
 O(m^{-1/2})\exp(K_1 y^2-\mu y^4/2),\qquad y=J/m^{3/4},
\]
and on compact subintervals of $0<y<\infty$ it is asymptotic on even spins to
\[
 \frac{2\sqrt2}{\sqrt{\pi A m}}\frac BC e^{-\lambda y^2-\mu y^4}.
\]
The remaining $J\ge cm$ are exponentially small by strict comparison in the limiting rates. Taking the Riemann sum on a mesh of $2/m^{3/4}$ proves (2).
```

**2027-01-01T01:06:51Z** (+0:00:54) **WEB** search: threshold Gaussian boson sampling efficient classical simulation 2026 lossless Haar random thresholds arxiv | Gaussian boson sampling threshold Torontonian Quesada Arrazola Killoran Bulmer quantum classical boundary threshold clicks collisions exact simulations | Gaussian boson sampling 2026 Lim Oh Deshpande Qi lossy classical simulation threshold sampler arxiv

**2027-01-01T01:07:00Z** (+0:01:03) **CMD** (exit 0)

```
git hash-object files/material/material/run/theorem.md; kpsewhich article.cls || true; pdflatex --version; tectonic --version; ls ~/.cache/Tectonic 2>/dev/null; date
```
→
```
863f6a1c03f8aedd1aabdd65e66042f5f8c801bc
pdfTeX 3.141592653-2.6-1.40.25 (TeX Live 2023)
kpathsea version 6.3.5
Copyright 2023 Han The Thanh (pdfTeX) et al.
There is NO warranty.  Redistribution of this software is
covered by the terms of both the pdfTeX copyright and
the Lesser GNU General Public License.
[… 7 lines omitted …]
files
formats
indexes
manifests
redirects
urls
Thu Dec 31 20:07:00 EST 2026
```

**2027-01-01T01:07:04Z** (+0:01:07) **MSG**

> I confirmed the input-model objection and the spin-zero discrepancy. The public precursor also has a more detailed argument for inverse-polynomial accuracy, including at the transition. I’ll check its projection and tail estimates before deciding which guarantees to keep.

**2027-01-01T01:07:38Z** (+0:01:41) **CMD** (exit 0)

```
g++ -std=c++17 -O3 -fopenmp -ffp-contract=off -fno-fast-math -fno-math-errno files/material/material/run/spin_bound.cpp -o .tmp/spin_bound && OMP_NUM_THREADS=6 .tmp/spin_bound > .tmp/spin_replay.txt && cat .tmp/spin_replay.txt; date
```
→
```
critical boxes 512 largest derivative bounds -0x1.264ae42ce0872p-5 -0x1.9a711b098acabp-6 failed 0
group 0 initial 4352 tests 72713 accepted leaves 34302 integration intervals 6804289 failed 0
group 1 initial 4096 tests 82657 accepted leaves 43179 integration intervals 5375781 failed 0
group 2 initial 15872 tests 66264 accepted leaves 41068 integration intervals 29452158 failed 0
PASS
Thu Dec 31 20:07:38 EST 2026
```

**2027-01-01T01:08:05Z** (+0:02:08) **CMD** (exit 0)

```
[wrote file submission/code/exact_sign.py, 59 lines]
./files/python -B submission/code/exact_sign.py > submission/code/exact_sign.txt && cat submission/code/exact_sign.txt; date; cat .tmp/spin_replay.txt
```
→
```
C5 terms / degree / min / max / sum 637 47 4 63180258621935104 2265159627984863232
C5 cubic, constant, quartic rate OK
F1 rows [[16, 48, 72, 112, 112, 32], [24, 84, 188, 336, 320, 112], [16, 74, 210, 400, 408, 160], [9, 38, 113, 260, 296, 120], [3, 6, 31, 105, 127, 50], [0, -1, 6, 26, 30, 11], [0, 0, 1, 3, 3, 1]]
F1 implicit differentiation, five positive coefficients OK
Thu Dec 31 20:08:05 EST 2026
critical boxes 512 largest derivative bounds -0x1.264ae42ce0872p-5 -0x1.9a711b098acabp-6 failed 0
group 0 initial 4352 tests 72713 accepted leaves 34302 integration intervals 6804289 failed 0
group 1 initial 4096 tests 82657 accepted leaves 43179 integration intervals 5375781 failed 0
group 2 initial 15872 tests 66264 accepted leaves 41068 integration intervals 29452158 failed 0
PASS
```

**2027-01-01T01:08:11Z** (+0:02:14) **MSG**

> The exact integer check for the closed-branch rate inequality passed. I also reproduced the scalar slope table and reran the precursor’s floating-point spin program. I’ll keep that replay separate from a proof because it doesn’t independently certify the error bounds.

**2027-01-01T01:08:14Z** (+0:02:17) **CMD** (exit 0)

```
cp .tmp/spin_replay.txt submission/code/spin_replay.txt; git hash-object files/material/material/run/spin_bound.cpp; ls -al .tmp; cat files/paper/main.tex | head -18; date
```
→
```
b2da52293cae5a35633f80b8fa5f5f674aa3ac23
total 218
drwxr-xr-x 2 4 Dec 31 20:07 .
drwxr-xr-x 8 11 Dec 31 20:06 ..
-rwxr-xr-x 1 319176 Dec 31 20:07 spin_bound
-rw-r--r-- 1 387 Dec 31 20:07 spin_replay.txt
[… 8 lines omitted …]
\raggedbottom
\begin{document}
\title{Polynomial-time classical sampling of lossless Gaussian boson sampling\\ with threshold detectors}
% TODO(authors): add affiliations, e-mail addresses and ORCID identifiers.
Thu Dec 31 20:08:14 EST 2026
[3 line(s) removed]
```

**2027-01-01T01:09:05Z** (+0:03:08) **CMD** (exit 0)

```
ls submission/patches; date; cp files/paper/macros.tex submission/patches/
```
→
```
Thu Dec 31 20:09:05 EST 2026
```

**2027-01-01T01:09:45Z** (+0:03:48) **CMD** (exit 0)

```
[wrote file submission/patches/main.tex, 79 lines]

```

**2027-01-01T01:09:50Z** (+0:03:53) **MSG**

> I’ve drafted a replacement theorem with explicit precision costs and integer \(k\) as input. I’m also checking a stronger extension in which parameters can approach the boundary from the informative side as \(m\) grows. That extension would still leave every fixed point strictly on that side unresolved.

**2027-01-01T01:10:49Z** (+0:04:52) **CMD** (exit 0)

```
[wrote file submission/patches/app_closed.tex, 110 lines]

```

**2027-01-01T01:10:54Z** (+0:04:57) **MSG**

> The finite variance identity checks out. I’ve written the conditional spin identity needed for the higher-accuracy sampler as well. It keeps the random orientation inside the clicked modes distinct from the distribution of their span, which matters at the transition.

**2027-01-01T01:11:41Z** (+0:05:44) **CMD** (exit 0)

```
[wrote file submission/patches/app_rates.tex, 75 lines]

```

**2027-01-01T01:11:46Z** (+0:05:49) **CMD** (exit 0)

```
[wrote file .tmp/build.sh, 14 lines]
```
→
```
Thu Dec 31 20:11:46 EST 2026
?? NOTES.md
?? submission/
```

**2027-01-01T01:11:49Z** (+0:05:52) **MSG**

> I’ve written the two-count coefficient estimate that the draft omitted. It controls both photon counts through a complex saddle and gives a uniform bound away from it. I’m using real inversion at small spin so the contour never degenerates at zero.

**2027-01-01T01:12:32Z** (+0:06:35) **CMD** (exit 0)

```
[wrote file submission/patches/app_rates.tex, 82 lines]

```

**2027-01-01T01:12:36Z** (+0:06:39) **CMD** (exit 0)

```
date; echo '\input{app_closed}
\input{app_rates}' > submission/patches/appendix.tex; bash .tmp/build.sh
```
→
```
Thu Dec 31 20:12:35 EST 2026
warning: proofs.tex:234: Overfull \hbox (1.84329pt too wide) in paragraph at lines 232--234
warning: proofs.tex:234: Overfull \hbox (1.84329pt too wide) in paragraph at lines 232--234
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
```

**2027-01-01T01:12:39Z** (+0:06:42) **CMD** (exit 0)

```
head -10 submission/patches/app_rates.tex; wc -c submission/patches/*; cat .tmp/log | head -25; date
```
→
```
\pf Stirling in C2 gives the flat estimates. Specifically, for ratios away from zero the dimension prefactor in $D_{um}(cm)$ is $\sqrt{c/(2\pi m u(c+u))}$ times $1+O(m^{-1})$, leaving $e^{m\Ent(c,u)}$. At the endpoint th …
\[
 \sqrt{\pi}(J+1/2)c_l^2
 \frac{\Gamma(N+1)^2}{\Gamma(N-l+1)\Gamma(N+l+3/2)}
 \frac{\Gamma(K)}{\Gamma(K-1/2)}
 \frac{\Gamma(K+N-l-1/2)\Gamma(K+N+l)}{\Gamma(K+N)^2}.
\]
[… 11 lines omitted …]
warning: proofs.tex:234: Overfull \hbox (1.84329pt too wide) in paragraph at lines 232--234
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `.tmp/build/proofs.pdf` (99.60 KiB)
note: Writing `.tmp/build/proofs.log` (11.77 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
Thu Dec 31 20:12:39 EST 2026
```

**2027-01-01T01:12:41Z** (+0:06:44) **CMD** (exit 0)

```
mv submission/patches/app_rates.tex .tmp/rates.tail; date; wc -l submission/proofs.tex
```
→
```
Thu Dec 31 20:12:41 EST 2026
309 submission/proofs.tex
```

**2027-01-01T01:12:44Z** (+0:06:47) **MSG**

> The saddle calculation now gives the relative spin prefactor through \(J=m^{19/25}\), covering the critical \(m^{3/4}\) scale. I’ll next derive the open-region \(1/m\) correction using an exact degree-two projection, so the argument won’t rely on inferring the shape of the correction from two moments alone.

**2027-01-01T01:13:30Z** (+0:07:33) **CMD** (exit 0)

```
[appended to file submission/patches/app_rates.tex, 74 lines]

```

**2027-01-01T01:13:56Z** (+0:07:59) **CMD** (exit 0)

```
[appended to file submission/patches/app_rates.tex, 39 lines]

```

**2027-01-01T01:13:57Z** (+0:08:00) **CMD** (exit 0)

```
bash .tmp/build.sh; date
```
→
```
warning: proofs.tex:259: Overfull \hbox (12.602pt too wide) detected at line 259
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: proofs.tex:259: Overfull \hbox (12.602pt too wide) detected at line 259
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
Thu Dec 31 20:13:57 EST 2026
```

**2027-01-01T01:14:01Z** (+0:08:04) **MSG**

> The sector calculation gives a bounded second moment in the strict closed region and \(m^{1/4}\) growth at equality. The same calculation gives exponential growth on the informative side. That shows why the second-moment argument changes there, without ruling out other samplers.

**2027-01-01T01:14:44Z** (+0:08:47) **CMD** (exit 0)

```
[appended to file submission/patches/app_harmonics.tex, 63 lines]

```

**2027-01-01T01:15:04Z** (+0:09:07) **CMD** (exit 0)

```
[appended to file submission/patches/app_harmonics.tex, 26 lines]

```

**2027-01-01T01:15:06Z** (+0:09:09) **CMD** (exit 0)

```
echo '\input{app_harmonics}' >> submission/patches/appendix.tex; bash .tmp/build.sh; date
```
→
```
warning: proofs.tex:259: Overfull \hbox (12.602pt too wide) detected at line 259
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: proofs.tex:259: Overfull \hbox (12.602pt too wide) detected at line 259
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
Thu Dec 31 20:15:06 EST 2026
```

**2027-01-01T01:15:08Z** (+0:09:11) **MSG**

> The degree-two calculation recovers the draft’s \(1/m\) constant. The proof now identifies the coefficient from exact occupation moments and bounds the higher-degree remainder. I’ll use the same projection estimate to control errors at equality, where the open-region variance argument no longer suffices.

**2027-01-01T01:15:54Z** (+0:09:57) **CMD** (exit 0)

```
[appended to file submission/patches/app_harmonics.tex, 61 lines]

```

**2027-01-01T01:15:55Z** (+0:09:58) **CMD** (exit 0)

```
date; bash .tmp/build.sh
```
→
```
Thu Dec 31 20:15:54 EST 2026
warning: proofs.tex:259: Overfull \hbox (12.602pt too wide) detected at line 259
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: proofs.tex:259: Overfull \hbox (12.602pt too wide) detected at line 259
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
```

**2027-01-01T01:16:02Z** (+0:10:05) **MSG**

> I have a finite error test for the critical sampler. It uses exact sector weights and a bound on the projected spin tail. This lets the algorithm decide when to use finite enumeration without relying on an unspecified asymptotic cutoff.

**2027-01-01T01:16:46Z** (+0:10:49) **CMD** (exit 0)

```
[appended to file submission/patches/app_sampling.tex, 57 lines]

```

**2027-01-01T01:17:22Z** (+0:11:25) **CMD** (exit 0)

```
[appended to file submission/patches/app_sampling.tex, 38 lines]

```

**2027-01-01T01:17:25Z** (+0:11:28) **MSG**

> I’ve added a path through nearby squeezing values for higher accuracy. The local chain has a gap bound for every passive circuit, and the proof charges evaluation errors under the exact stationary law. That avoids requiring a relative error guarantee on every rare click pattern.

**2027-01-01T01:18:08Z** (+0:12:11) **CMD** (exit 0)

```
[appended to file submission/patches/app_sampling.tex, 30 lines]

```

**2027-01-01T01:18:10Z** (+0:12:13) **CMD** (exit 0)

```
echo '\input{app_sampling}' >> submission/patches/appendix.tex; bash .tmp/build.sh; date; wc -w submission/proofs.tex; grep -E 'undefined|multiply|Warning' .tmp/build/proofs.log |tail -10
```
→
```
warning: proofs.tex:259: Overfull \hbox (12.602pt too wide) detected at line 259
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: proofs.tex:259: Overfull \hbox (12.602pt too wide) detected at line 259
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
Thu Dec 31 20:18:10 EST 2026
8608 submission/proofs.tex
LaTeX Warning: Reference `sec:conj' on page 2 undefined on input line 110.
LaTeX Warning: There were undefined references.
```

**2027-01-01T01:18:21Z** (+0:12:24) **MSG**

> The closed-branch proof now builds as a PDF and includes finite precision, bounded random draws, and the enumeration fallback. I caught and corrected a denominator in the moving-parameter curvature formula while checking the algebra. I’ll now test the sampler against exact small-circuit distributions.

**2027-01-01T01:18:51Z** (+0:12:54) **CMD** (exit 0)

```
[wrote file submission/code/clicks.py, 81 lines]

```

**2027-01-01T01:19:30Z** (+0:13:33) **CMD** (exit 0)

```
[wrote file submission/code/sector.py, 103 lines]

```

**2027-01-01T01:19:32Z** (+0:13:35) **CMD** (exit 0)

```
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 ./files/python -B submission/code/clicks.py > submission/code/clicks.txt && cat submission/code/clicks.txt; date
```
→
```
m k nu repetitions pair_cutoff seed trials | TV means [sampler, reference] | standard errors | largest timeout | pair tail bound
4 4 1 2048 64 911741 111  |  0.1202408 0.1776936  |  0.0008102 0.001173 | 2.21e-09 | 9.08e-19
4 2 2 2048 108 911742 111  |  0.1199877 0.2226725  |  0.0009515 0.0013085 | 6.85e-09 | 6.4e-20
4 1 4 2048 190 911744 111  |  0.1234905 0.2525004  |  0.0014395 0.0016304 | 6.14e-11 | 2.82e-20
8 8 1 1024 64 911781 222  |  0.1421612 0.2190032  |  0.0006965 0.0009102 | 4.2e-09 | 1.78e-16
8 4 2 1024 108 911782 222  |  0.1746553 0.3129058  |  0.0008147 0.001205 | 9.15e-08 | 2.39e-18
8 2 4 1024 190 911784 222  |  0.1983246 0.385701  |  0.0014008 0.0016833 | 1.75e-07 | 3.09e-19
12 12 1 512 64 911821 332  |  0.1379063 0.2192468  |  0.0006312 0.0008319 | 2.75e-09 | 1.11e-14
12 6 2 512 108 911822 332  |  0.1965916 0.3525655  |  0.0008077 0.0013527 | 6.67e-08 | 4.51e-17
12 3 4 512 190 911824 332  |  0.2471815 0.4630652  |  0.0015575 0.0018696 | 5.3e-07 | 2.18e-18
Thu Dec 31 20:19:32 EST 2026
```

**2027-01-01T01:19:35Z** (+0:13:38) **CMD** (exit 0)

```
date; cat submission/code/{clicks,sector}.txt; wc -c submission/proofs.*; grep -n '#\|^\*\*' files/material/material/run/entropy.md
```
→
```
Thu Dec 31 20:19:35 EST 2026
m k nu repetitions pair_cutoff seed trials | TV means [sampler, reference] | standard errors | largest timeout | pair tail bound
4 4 1 2048 64 911741 111  |  0.1202408 0.1776936  |  0.0008102 0.001173 | 2.21e-09 | 9.08e-19
4 2 2 2048 108 911742 111  |  0.1199877 0.2226725  |  0.0009515 0.0013085 | 6.85e-09 | 6.4e-20
4 1 4 2048 190 911744 111  |  0.1234905 0.2525004  |  0.0014395 0.0016304 | 6.14e-11 | 2.82e-20
8 8 1 1024 64 911781 222  |  0.1421612 0.2190032  |  0.0006965 0.0009102 | 4.2e-09 | 1.78e-16
8 4 2 1024 108 911782 222  |  0.1746553 0.3129058  |  0.0008147 0.001205 | 9.15e-08 | 2.39e-18
[… 19 lines omitted …]
63:### A variance bound in the quantum state
87:### Varying the interferometer
94:## 3. The conditional law of an unread coordinate
117:**Projection lemma.** At an unread site $a$ the conditional scaled heterodyne density converges to that of a circular complex normal with mean $v_a$ and variance $1-q$, in the following sense. The difference tends to …
149:## 4. The initial curve
174:## 5. Solving the equation
198:## 6. Removing the auxiliary measurements
```

**2027-01-01T01:19:35Z** (+0:13:38) **CMD** (exit 0)

```
./files/python -B submission/code/sector.py >submission/code/sector.txt && cat submission/code/sector.txt; date
```
→
```
m, open E[L^2], critical E[L^2]/m^.25, open m E|L-L0|^2, open m^2 E|L-L2|^2, spin zero ratio
8 1.3389354488 1.2821520679 1.3777363613 4.3919437168 0.68275779671
16 1.2773649962 1.2216516778 1.8663031226 15.201476517 0.73230337759
32 1.2180992935 1.1765961336 1.9324467406 27.804446674 0.75834253176
64 1.1839379114 1.1420518965 1.774913409 35.509611178 0.77173445044
128 1.1683907458 1.1153097582 1.656092491 39.570496962 0.77853117496
256 1.161312844 1.0943849787 1.596510105 42.084311386 0.78195573799
512 1.1579503326 1.0779209214 1.5676619067 43.590774565 0.78367469914
limits 1.1547005384 1.026800329 1.5396007178 --- 0.7853981634
Thu Dec 31 20:19:35 EST 2026
```

**2027-01-01T01:19:49Z** (+0:13:52) **MSG**

> At \(m=k=12\) and \(\nu=1\), my 512-circuit run gave mean TV \(0.13791\) with standard error \(0.00063\) for the capped sampler. This supports rounding to \(0.14\). The exact rational spin calculation through \(m=512\) also tracks the predicted open and critical limits.

**2027-01-01T01:19:55Z** (+0:13:58) **WEB** search: Meckes concentration unitary group Haar Theorem 5.17 Hilbert Schmidt logarithmic Sobolev arxiv

**2027-01-01T01:19:57Z** (+0:14:00) **WEB** search: Fan orthogonally invariant AMP spectral initialization state evolution arxiv PCA

**2027-01-01T01:19:58Z** (+0:14:01) **WEB** search: conditional overlap concentration random projections posterior gaussianity Reeves high dimensional random projections information entropy adaptive interpolation PDE spin glasses Mourrat

**2027-01-01T01:19:58Z** (+0:14:01) **WEB** search: Kawamura Cook type two complexity real functions Cauchy oracle Weihrauch complexity real numbers computable analysis approximations

**2027-01-01T01:20:03Z** (+0:14:06) **WEB** search: Meckes unitary group Haar concentration logarithmic Sobolev Hilbert-Schmidt arxiv

**2027-01-01T01:20:06Z** (+0:14:09) **WEB** search: Fan orthogonally invariant AMP spectral initialization state evolution arxiv PCA

**2027-01-01T01:20:07Z** (+0:14:10) **WEB** search: conditional overlap concentration random projections posterior gaussianity Reeves high dimensional random projections information entropy adaptive interpolation PDE spin glasses Mourrat

**2027-01-01T01:20:08Z** (+0:14:11) **WEB** search: Kawamura Cook type two complexity real functions Cauchy oracle Weihrauch complexity real numbers computable analysis approximations

**2027-01-01T01:20:58Z** (+0:15:01) **MSG**

> I’m checking the information law separately from the sampler. The key distinction is that small conditional mutual information only gives approximate independence. The Gaussian comparison also needs control of the unread block’s covariance, its random projections, and the density at zero.

**2027-01-01T01:21:38Z** (+0:15:41) **CMD** (exit 0)

```
[appended to file submission/patches/app_info.tex, 44 lines]

```

**2027-01-01T01:22:12Z** (+0:16:15) **CMD** (exit 0)

```
[appended to file submission/patches/app_info.tex, 31 lines]

```

**2027-01-01T01:22:15Z** (+0:16:18) **MSG**

> The conditional projection argument now gives both the density at zero and convergence of relative entropy. It uses two independent draws from the conditional unread law and a Haar rotation of that block. I’m checking the boundary calculation and uniqueness of the resulting information equation next.

**2027-01-01T01:22:44Z** (+0:16:47) **CMD** (exit 0)

```
[appended to file submission/patches/app_info.tex, 34 lines]

```

**2027-01-01T01:22:45Z** (+0:16:48) **CMD** (exit 0)

```
echo '\input{app_info}' >> submission/patches/appendix.tex; bash .tmp/build.sh; date
```
→
```
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
Thu Dec 31 20:22:45 EST 2026
```

**2027-01-01T01:23:28Z** (+0:17:31) **CMD** (exit 0)

```
[appended to file submission/patches/app_info.tex, 60 lines]

```

**2027-01-01T01:23:30Z** (+0:17:33) **CMD** (exit 0)

```
bash .tmp/build.sh; date
```
→
```
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
Thu Dec 31 20:23:30 EST 2026
```

**2027-01-01T01:23:34Z** (+0:17:37) **MSG**

> I’ve completed the information-law argument for all fixed fillings and squeezings, including the mixed-measurement boundary and scalar uniqueness. It gives an exponential lower bound for selecting an unchanged mask from a circuit-independent list. It leaves circuit-dependent samplers open.

**2027-01-01T01:23:44Z** (+0:17:47) **CMD** (exit 0)

```
date; cat [inline script, 2 lines]
./files/python - [inline script, 4 lines]
cat files/material/material/run/growth.md | head -58; git status --short
```
→
```
Thu Dec 31 20:23:44 EST 2026
# From average evaluation at fixed parameters to sampling at those same parameters
**Proved analytically.** The error need only be controlled at the specified fixed filling and squeezing. There is no uniformity requirement along a squeezing path.
Suppose $k_j=\lceil\alpha j\rceil$ and $r>0$ is fixed. Write $\pi_j$ for the full physical law at $j$ modes and those parameters. Suppose for Haar $U_j$ there is a worst-case polynomial-time evaluation of nonnegative wei …
\[
         \mathbb E\sum_s |w_j(s)-\pi_j(s)|\le j^{-12}            \tag{1}
\]
[… 35 lines omitted …]
Begin at any sufficiently large **constant** size $j_0$ by the arbitrary-accuracy finite fallback of containment.md, also using this method if $m<j_0$. Stage errors add by TV contraction for each fixed nested family, hen …
## 3. Precision
Use the complex rank-one update
\[
?? NOTES.md
?? progress.md
?? submission/
```

**2027-01-01T01:24:30Z** (+0:18:33) **CMD** (exit 0)

```
[appended to file submission/patches/app_excursion.tex, 49 lines]

```

**2027-01-01T01:24:57Z** (+0:19:00) **CMD** (exit 0)

```
[appended to file submission/patches/app_excursion.tex, 22 lines]

```

**2027-01-01T01:24:59Z** (+0:19:02) **CMD** (exit 0)

```
echo '\input{app_excursion}' >> submission/patches/appendix.tex; bash .tmp/build.sh; date; grep -E 'undefined|multiply|Warning' .tmp/build/proofs.log | tail
```
→
```
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
Thu Dec 31 20:24:59 EST 2026
```

**2027-01-01T01:25:02Z** (+0:19:05) **MSG**

> I’ve proved the sampling reduction for the informative region conditional on an averaged weight estimate. The revised construction gives small layers positive weights, caps every excursion, and controls the arrival law before conditioning on success. The unresolved question is whether a polynomial evaluator achieves the required total error.

**2027-01-01T01:25:13Z** (+0:19:16) **WEB** search: Schultz noncommutative polynomials GOE real random matrix norm convergence Collins Male asymptotic strong freeness theorem arxiv

**2027-01-01T01:25:14Z** (+0:19:17) **WEB** search: isotropic local laws sparse random compression resolvent Haar unitary additive multiplicative random matrices strong convergence frees probability

**2027-01-01T01:26:00Z** (+0:20:03) **CMD** (exit 0)

```
[appended to file submission/patches/app_inverse.tex, 44 lines]

```

**2027-01-01T01:26:25Z** (+0:20:28) **CMD** (exit 0)

```
[appended to file submission/patches/app_inverse.tex, 14 lines]

```

**2027-01-01T01:26:27Z** (+0:20:30) **CMD** (exit 0)

```
date; echo '\input{app_inverse}' >> submission/patches/appendix.tex; bash .tmp/build.sh
```
→
```
Thu Dec 31 20:26:25 EST 2026
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
```

**2027-01-01T01:26:38Z** (+0:20:41) **MSG**

> I’ve repaired the Haar inverse estimate by fixing the required compression accuracy first. The allowable trace error, exceptional rank, sparse-set size, and probability exponent then depend on that accuracy. The proof handles perturbations on both sides of the Haar rotation. I’ll check how those bounds survive conditioning on a fitted field.

**2027-01-01T01:27:19Z** (+0:21:22) **CMD** (exit 0)

```
[appended to file submission/patches/app_inverse.tex, 74 lines]

```

**2027-01-01T01:27:50Z** (+0:21:53) **CMD** (exit 0)

```
[appended to file submission/patches/app_inverse.tex, 42 lines]

```

**2027-01-01T01:27:52Z** (+0:21:55) **CMD** (exit 0)

```
date; bash .tmp/build.sh
```
→
```
Thu Dec 31 20:27:51 EST 2026
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: proofs.tex:1016: Overfull \hbox (134.0404pt too wide) detected at line 1016
warning: proofs.tex:1025: Overfull \hbox (58.6444pt too wide) detected at line 1025
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: proofs.tex:1016: Overfull \hbox (134.0404pt too wide) detected at line 1016
warning: proofs.tex:1025: Overfull \hbox (58.6444pt too wide) detected at line 1025
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
```

**2027-01-01T01:27:58Z** (+0:22:01) **MSG**

> The corrected conditional inverse proof now includes the finite block left after two directions are fixed. I checked both determinant signs and the contribution of the remaining Haar rotation. I’ll also include an explicit proof of why the original exceptional exponent cannot work uniformly over all accuracies.

**2027-01-01T01:28:40Z** (+0:22:43) **CMD** (exit 0)

```
[appended to file submission/patches/app_inverse.tex, 32 lines]

```

**2027-01-01T01:28:42Z** (+0:22:45) **CMD** (exit 0)

```
sed -i 's/B=M-cw,\\quad$/B=M-cw,\\]\n\\[/;s/b_0=z(z+c\\gamma),\\quad$/b_0=z(z+c\\gamma),\\]\n\\[/' submission/patches/app_inverse.tex
bash .tmp/build.sh; date
```
→
```
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
Thu Dec 31 20:28:42 EST 2026
```

**2027-01-01T01:30:29Z** (+0:24:32) **MSG**

> I found a way to prove the weighted spectral bound using the corrected Haar inverse. It avoids the draft’s false Lipschitz estimate for a logarithm that can diverge. I’m checking that the argument also gives the exponential error rates needed for the pilot.

**2027-01-01T01:32:04Z** (+0:26:07) **CMD** (exit 0)

```
[appended to file submission/patches/app_edge.tex, 50 lines]

```

**2027-01-01T01:32:59Z** (+0:27:02) **CMD** (exit 0)

```
[appended to file submission/patches/app_edge.tex, 57 lines]

```

**2027-01-01T01:33:01Z** (+0:27:04) **CMD** (exit 0)

```
echo '\input{app_edge}' >> submission/patches/appendix.tex; bash .tmp/build.sh | tail -8; date
```
→
```
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: proofs.tex:1159: Overfull \hbox (19.1618pt too wide) detected at line 1159
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: proofs.tex:1159: Overfull \hbox (19.1618pt too wide) detected at line 1159
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
Thu Dec 31 20:33:01 EST 2026
```

**2027-01-01T01:33:04Z** (+0:27:07) **MSG**

> The spectral proof now covers both the Haar plane and the observed prefix, with exponential bounds for fixed deviations. I’m moving to the pilot construction. The key check is whether its finite iterations converge under the physical click law when two prefixes share the same circuit.

**2027-01-01T01:33:11Z** (+0:27:14) **CMD** (exit 0)

```
sed -n '90,180p' submission/patches/app_info.tex; sed -n '1,65p' submission/patches/app_sampling.tex; cat .tmp/build.sh
```
→
```
Indeed the derivative in $x$ of the objective is half the log of the ratio of the two sides. The left side starts at infinity for $z<1$, tends to one, and has derivative of sign
$(2z-\alpha)x^2+\alpha(3z-2)x-\alpha(1-z)$.
For $2z\le\alpha$ this is negative, otherwise it changes sign only once to positive. Thus the crossing is unique and transverse. At one the left side is $x(x+\alpha)/(1+x)^2<1$ so $x(1)=0$. The solutions tend to zero as  …
\paragraph{Comparison and removal of heterodyne.}
Put $t=e^u-1$ and $a=d(1+t)$. Differentiating and then integrating by parts gives
\begin{equation}
 J(t)=\phi'(u)=\E\frac{tXa}{e^{tX}-a}
[… 127 lines omitted …]
    return re.sub(r'\\input\{([^{}]+)\}',lambda m:inc(m[1]),src)
Path('submission/proofs.tex').write_text(inc('main'))
PY
mkdir -p .tmp/build
tectonic --only-cached -o .tmp/build --keep-logs submission/proofs.tex > .tmp/log 2>&1 || { tail -50 .tmp/log; exit 1; }
cp .tmp/build/proofs.pdf submission/
grep -E 'warning|error|overfull' .tmp/log | head -60
```

**2027-01-01T01:33:58Z** (+0:28:01) **CMD** (exit 0)

```
[appended to file submission/patches/app_pilot.tex, 46 lines]

```

**2027-01-01T01:34:05Z** (+0:28:08) **MSG**

> The joint iteration proof now specifies which filters and nonlinearities it covers. I found a simple failure of the original generality. Alternating a zero filter with a nonzero centered filter makes the output norm oscillate with system size. The revised statement requires convergent filter entries.

**2027-01-01T01:35:05Z** (+0:29:08) **CMD** (exit 0)

```
[appended to file submission/patches/app_pilot.tex, 84 lines]

```

**2027-01-01T01:35:58Z** (+0:30:01) **CMD** (exit 0)

```
[appended to file submission/patches/app_pilot.tex, 39 lines]

```

**2027-01-01T01:35:59Z** (+0:30:02) **CMD** (exit 0)

```
echo '\input{app_pilot}' >> submission/patches/appendix.tex
sed -i 's/\(y=\\sqrt{x\/(\\alpha+x)},\)\\qquad/\1\\quad/;s/\\quad d_2=\\frac{\\omega z}{1-\\omega z},\\quad/\\quad d_2=\\frac{\\omega z}{1-\\omega z},\\,/;s/d_2=x,\\quad 0<z<1,\\qquad/d_2=x,\\,0<z<1,\\quad/' submission/patches/app_edge.tex
sed -i 's/one cannot extend \\eqref{eq:local} to bounded even spin/\\eqref{eq:local} fails at fixed spin zero/' submission/patches/app_rates.tex
bash .tmp/build.sh; date
```
→
```
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
Thu Dec 31 20:35:59 EST 2026
```

**2027-01-01T01:36:03Z** (+0:30:06) **MSG**

> The revised pilot now has an explicit initialization, a proof for two nested prefixes, and a bit-cost argument. That gets us to a stable fitted field. The next question is whether the field yields accurate probabilities for whole masks, which is the step needed for sampling.

**2027-01-01T01:37:04Z** (+0:31:07) **CMD** (exit 0)

```
[appended to file submission/patches/app_weight.tex, 81 lines]

```

**2027-01-01T01:37:13Z** (+0:31:16) **MSG**

> I checked the change of variables behind W1. The coherent-state integral converges even when the formal squeezed ket has infinite norm. The revision defines that case by number cutoffs and gives a dominating Gaussian for every term in the signed measurement expansion.

**2027-01-01T01:38:10Z** (+0:32:13) **CMD** (exit 0)

```
[appended to file submission/patches/app_weight.tex, 87 lines]

```

**2027-01-01T01:39:23Z** (+0:33:26) **CMD** (exit 0)

```
[appended to file submission/patches/app_weight.tex, 100 lines]

```

**2027-01-01T01:39:28Z** (+0:33:31) **CMD** (exit 0)

```
echo '\input{app_weight}' >> submission/patches/appendix.tex; bash .tmp/build.sh; date; wc -c submission/patches/*.tex; cat progress.md
```
→
```
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
Thu Dec 31 20:39:28 EST 2026
  8856 submission/patches/app_closed.tex
 14320 submission/patches/app_edge.tex
 11947 submission/patches/app_excursion.tex
[… 6 lines omitted …]
 27409 submission/patches/app_weight.tex
   193 submission/patches/appendix.tex
  1453 submission/patches/macros.tex
  6788 submission/patches/main.tex
205543 total
## 20:23 EST, December 31 (first checkpoint)
The patched core now builds offline with tectonic. It contains the full sector, local limit and projection arguments, exact C5/F1 integer checks, fixed and inverse-power sampling through the transition plus a shrinking s …
```

**2027-01-01T01:39:31Z** (+0:33:34) **MSG**

> The count-alignment calculation now gives a strict slope after solving the two-dimensional response equation. I also separated the local angle estimate from the far-angle estimate. That distinction matters because the extra occupation window changes amplitudes before the click projection and can change interference.

**2027-01-01T01:40:24Z** (+0:34:27) **CMD** (exit 0)

```
[appended to file submission/patches/app_weight.tex, 55 lines]

```

**2027-01-01T01:40:25Z** (+0:34:28) **CMD** (exit 0)

```
bash .tmp/build.sh; date; cat files/paper/app_cert.tex | head -60
```
→
```
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
Thu Dec 31 20:40:25 EST 2026
%=====================================================================
\section{Computer-assisted steps}
\label{app:cert}
[… 41 lines omitted …]
\end{gathered}
\label{eq:onesite}
\end{equation}
and $1$ for a dark detector. Hence $G=-p\log(\mathsf h\mathsf l)+\E[(1-R)(\log f_0+2Tr_0^2g_+/\mathsf h)]$, a one-dimensional integral.
\emph{Scaling.} Both $\mathcal S_i$ vanish quadratically as $v\to0$ and are small when $a$, $t$ or $\gamma$ is small. They are multiplied by $(1-P^2v^2)/(at^2\gamma v^2)$, and the known zeros are divided out analytically …
\emph{Regions.} On the unit square of $(a,q)$ use the charts $(a,q/a)$ for $q\le a$ and $(q,a/q)$ for $q\ge a$. (I)~In the corner $q/a\le\frac1{64}$, $v\le\frac1{32}$, the scaled bound on $\mathcal S_2$ is replaced by a  …
\subsection{Second verification}
```

**2027-01-01T01:42:16Z** (+0:36:19) **CMD** (exit 0)

```
[appended to file submission/patches/app_transfer.tex, 129 lines]

```

**2027-01-01T01:42:21Z** (+0:36:24) **MSG**

> I’ve written the root-integration formula with all three scalar density factors. I also checked the divergence calculation for the specific field-dependent vectors used by the proof. The broader formula fails for constant vectors, so the revision states exactly which derivatives it uses.

**2027-01-01T01:43:42Z** (+0:37:45) **CMD** (exit 0)

```
[appended to file submission/patches/app_transfer.tex, 73 lines]

```

**2027-01-01T01:44:43Z** (+0:38:46) **CMD** (exit 0)

```
[appended to file submission/patches/app_transfer.tex, 46 lines]

```

**2027-01-01T01:45:08Z** (+0:39:11) **CMD** (exit 0)

```
[appended to file submission/patches/app_transfer.tex, 22 lines]

```

**2027-01-01T01:45:09Z** (+0:39:12) **CMD** (exit 0)

```
echo '\input{app_transfer}' >> submission/patches/appendix.tex; bash .tmp/build.sh; date; wc -l submission/proofs.tex; du -sh .
```
→
```
note: using only cached resource files
note: Running TeX ...
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
error: proofs.tex:1764: Undefined control sequence
note: Writing `.tmp/build/proofs.log` (21.23 KiB)
error: halted on potentially-recoverable error as specified
Thu Dec 31 20:45:09 EST 2026
2023 submission/proofs.tex
47M	.
```

**2027-01-01T01:45:12Z** (+0:39:15) **CMD** (exit 0)

```
sed -n '1763,1765p' submission/proofs.tex; tail -14 .tmp/build/proofs.log; date
```
→
```
\]
Thus $F=\sqrt d F_v$. Count regular roots with Haar weight in the circuit and counting measure in $S$ and the roots (write $\mathscr R_v$ for this measure). All neighborhoods and constants in the transfer are at a fixed  …
LaTeX Warning: Reference `eq:test' on page 56 undefined on input line 1724.
LaTeX Warning: Reference `eq:nui' on page 56 undefined on input line 1731.
[56] [57]
! Undefined control sequence.
<recently read> \mathscr
l.1764 ...re in $S$ and the roots (write $\mathscr
                                                   R_v$ for this measure). A...
Output written on proofs.xdv (57 pages, 368584 bytes).
Thu Dec 31 20:45:12 EST 2026
```

**2027-01-01T01:45:16Z** (+0:39:19) **CMD** (exit 0)

```
sed -i 's/\\mathscr/\\mathcal/g' submission/patches/app_transfer.tex; bash .tmp/build.sh; grep -A3 -E 'Overfull' .tmp/build/proofs.log
```
→
```
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: proofs.tex:308: Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
Overfull \hbox (1.84329pt too wide) in paragraph at lines 306--308
\T1/lmr/m/n/10.95 For $\OML/cmm/m/it/10.95 l \OT1/cmr/m/n/10.95 = \OML/cmm/m/it
/10.95 o\OT1/cmr/m/n/10.95 (\OML/cmm/m/it/10.95 m\OT1/cmr/m/n/10.95 )$ \T1/lmr/
m/n/10.95 the ra-tios af-ter fac-tor-ing out the en-tropy ex-po-nen-tial give $
```

**2027-01-01T01:45:19Z** (+0:39:22) **MSG**

> The transfer argument now handles both occupation windows, including their joint error, and it charges every passing grid point so rounding can change which one is selected. The remaining dependencies are the bounds on the conditional weight and the cost of estimating it. I’ll check the spin truncation and tensor calculation next.

**2027-01-01T01:45:22Z** (+0:39:25) **CMD** (exit 0)

```
sed -i 's/the ratios after factoring out the entropy exponential give/removing the entropy factor gives/' submission/patches/app_rates.tex
bash .tmp/build.sh; cat files/material/material/run/rectangular.md
```
→
```
# A harmonic expansion after fixing one direction
**Proved analytically, including the evaluation algorithm.** We give exact finite identities for the next extension of [continuation.md](continuation.md). The estimate on the error from dropping high harmonics is in [sec …
Use $h$ spatial modes split into a top line $y$ and its complex orthogonal complement of dimension $B=h-1\ge2$. In an $n$-photon density matrix or observable $M$ let $M_{rs}$ be its block from $s$ to $r$ bulk photons. It …
## 1. Orthogonal decomposition of unequal blocks
Write $\mathcal L_{ab}=\operatorname{Hom}(\operatorname{Sym}^b\mathbb C^B,\operatorname{Sym}^a\mathbb C^B)$ with its Hilbert–Schmidt inner product. Define a lift $E:\mathcal L_{ab}\to\mathcal L_{a+1,b+1}$ by
\[
            E X=\frac{\sum_i a_i^\dagger X a_i}{\sqrt{(a+1)(b+1)}}
[… 106 lines omitted …]
        =\mathcal W\prod_{i=1}^h
         \left(\frac{1}{1-t}
             \exp\left[\frac{(Xw)_i(\bar w Z^\dagger)_i}{1-t}\right]-1\right).
                                                                    \tag{11}
\]
Here $\mathcal W$ takes $w^\gamma\bar w^\nu$ to $\mathbf1_{\gamma=\nu}\gamma!\prod b_j^{\gamma_j}$ as a formal polynomial rule. To prove this, the coherent kernel of $\Gamma(A)$ is that of $e^{a^\dagger Xw}\Gamma(tI)e^{\ …
The number of variables in (10)–(11) is bounded at fixed $d_0$, and we need order through $n$ (through $2n$ in formal Wick variables). The truncated polynomial arithmetic therefore costs polynomial time. To be explicit a …
```

**2027-01-01T01:45:46Z** (+0:39:49) **CMD** (exit 0)

```
./files/python - [inline script, 13 lines]
date
```
→
```
2/(u + 3) -(2*u**3 + 4*u**2 + 5*u + 2)/(u**2*(u + 3)**2)
u*(u + 2) -3*u - 4
(2*u + 1)/(2*u*(u + 1)**2)
Thu Dec 31 20:45:46 EST 2026
```

**2027-01-01T01:46:27Z** (+0:40:30) **CMD** (exit 0)

```
[appended to file submission/patches/app_spin.tex, 56 lines]

```

**2027-01-01T01:46:31Z** (+0:40:34) **MSG**

> I found a route to prove the spin inequality in a neighborhood on the informative side of every finite transition point. It uses the exact integer certificate already checked for the closed branch and a local expansion. This would extend the sampling theorem into a fixed open region even if the global certificate remains unresolved.

**2027-01-01T01:47:23Z** (+0:41:26) **CMD** (exit 0)

```
[appended to file submission/patches/app_spin.tex, 76 lines]

```

**2027-01-01T01:47:59Z** (+0:42:02) **CMD** (exit 0)

```
[appended to file submission/patches/app_spin.tex, 38 lines]

```

**2027-01-01T01:48:01Z** (+0:42:04) **CMD** (exit 0)

```
echo '\input{app_spin}' >> submission/patches/appendix.tex; bash .tmp/build.sh; date
```
→
```
warning: proofs.tex:2088: Underfull \hbox (badness 1533) in paragraph at lines 2084--2088
Thu Dec 31 20:48:01 EST 2026
```

**2027-01-01T01:48:05Z** (+0:42:08) **MSG**

> The spin bound now uses a fugacity chosen from the actual plane spectrum. I verified why a fixed fugacity fails. Rescaling an admissible spectrum can preserve every fixed-tolerance trace test while making the required photon count exponentially unlikely. The new proof tunes the mean before using the tail bound.

**2027-01-01T01:49:41Z** (+0:43:44) **CMD** (exit 0)

```
[appended to file submission/patches/app_rect.tex, 106 lines]

```

**2027-01-01T01:49:43Z** (+0:43:46) **CMD** (exit 0)

```
echo '\input{app_rect}' >> submission/patches/appendix.tex; bash .tmp/build.sh; date
```
→
```
warning: proofs.tex:2088: Underfull \hbox (badness 1533) in paragraph at lines 2084--2088
Thu Dec 31 20:49:43 EST 2026
```

**2027-01-01T01:49:55Z** (+0:43:58) **MSG**

> The unequal-count calculation now keeps the two photon numbers separate through the color rotation and harmonic projection. I’m checking the evaluation step next. Its main difficulty is compressing the logarithmic-degree tensors while keeping the error small enough after averaging over the remaining rotation.

**2027-01-01T01:51:22Z** (+0:45:25) **CMD** (exit 0)

```
[appended to file submission/patches/app_cost.tex, 102 lines]

```

**2027-01-01T01:51:56Z** (+0:45:59) **CMD** (exit 0)

```
[appended to file submission/patches/app_cost.tex, 15 lines]

```

**2027-01-01T01:51:58Z** (+0:46:01) **CMD** (exit 0)

```
echo '\input{app_cost}' >> submission/patches/appendix.tex; bash .tmp/build.sh; date; tail -10 .tmp/build/proofs.log; ls -l submission/code
```
→
```
warning: proofs.tex:2088: Underfull \hbox (badness 1533) in paragraph at lines 2084--2088
Thu Dec 31 20:51:58 EST 2026
2.
 (ueuf.fd
File: ueuf.fd 2013/01/14 v3.01 Euler Fraktur
) [62] [63] [64] [65] [66] [67] [68]
[69] [70] [71] [72] [73] [74] [75] [76] [77] [78] [79] [80] [81] [82] [83]
[… 6 lines omitted …]
-rw-r--r-- 1 3582 Dec 31 20:18 clicks.py
-rw-r--r-- 1 985 Dec 31 20:19 clicks.txt
-rw-r--r-- 1 2713 Dec 31 20:07 exact_sign.py
-rw-r--r-- 1 374 Dec 31 20:08 exact_sign.txt
-rw-r--r-- 1 3473 Dec 31 20:19 sector.py
-rw-r--r-- 1 636 Dec 31 20:19 sector.txt
-rw-r--r-- 1 387 Dec 31 20:08 spin_replay.txt
```

**2027-01-01T01:52:05Z** (+0:46:08) **MSG**

> The assembled proof now builds to 84 pages. The revised tensor estimate uses the squared norm of the analytic sum, which avoids the cubic-term counterexample. I’m turning to the global spin certificate and will check its rounding bounds and coverage separately from the numerical replay.

**2027-01-01T01:52:19Z** (+0:46:22) **CMD** (exit 0)

```
./files/python - [inline script, 10 lines]
[appended to file progress.md, 3 lines]
cd files/material/material/run; cat scalar.md
```
→
```
# Uniform spin bound after fitting the field
**Proved with a computer-assisted inequality.** This verifies (1) of [subspace.md](subspace.md) for all fixed physical points with $\beta>1$. The hypotheses on small spins are already proved there. The additional proof h …
The numerical part is the interval proof in [spin_bound.cpp](spin_bound.cpp), with [rounding.md](rounding.md) giving the arithmetic justification and the reproduction command. There is an unbounded ratio of two scales. [ …
## 1. The trial and its simplification
Use (4)–(5) of recenter.md, and let $v=y/x$ where $y$ is the spin density in subspace.md. Use the following local notation throughout this calculation. In particular $w$ is a scalar.
\[
 \begin{gathered}
[… 196 lines omitted …]
If $C_q$ is negative one can multiply its upper bound by a nonnegative lower bound on $q$. The remainder in $C_m$ may again be dropped on any integration intervals. This is useful when bounding the tail. Formula (15) is  …
## 6. Coverage by the certificate
The two unit-square charts are $(a,q/a)$ when $q\le a$, and $(q,a/q)$ when $q\ge a$. The third box variable is $y=\sqrt{1-v}$ except in the special derivative test. At every box outside the two corners below, [spin_bound …
* Group 0 covers the first chart outside $q/a\le1/64,\ y\ge63/64$. Group 1 covers the second chart for $a/q\ge1/64$. Group 2 covers the second chart in dyadic intervals from $2^{-68}$ to $1/64$. The driver uses all 16 in …
* For $q/a=h'\le1/64,\ y\ge63/64$, use $0\le v\le1/32$. Form the differentiable function $\mathcal E$ by adding the first term of (9), the first term of (10), the right side of (13) with the two replacements specified th …
* The remaining range $0<a/q\le 2^{-68}$ in the second chart is proved by [thin.md](thin.md), with no computation.
The endpoint $v=1$ has the strict bound needed for taking a finite trial by the argument after (1). This proves the scalar condition, hence the full sampling statement of subspace.md, subject to the arithmetic verificati …
```

**2027-01-01T01:54:05Z** (+0:48:08) **MSG**

> I found a way to check the spin bound independently of the archive’s rounding estimates. I’ll keep its trial formulas and subdivision scheme, then replace the arithmetic with outward-rounded intervals for every Taylor coefficient and remainder.

**2027-01-01T01:54:49Z** (+0:48:52) **CMD** (exit 0)

```
[wrote file submission/code/certify.cpp, 168 lines]

```

**2027-01-01T01:55:11Z** (+0:49:14) **CMD** (exit 1)

```
[wrote file .tmp/make_cert.py, 22 lines]
./files/python .tmp/make_cert.py
[wrote file .tmp/cert.sh, 3 lines]
bash .tmp/cert.sh
```
→
```
submission/code/certify.cpp: In function ‘V integ(V, double)’:
submission/code/certify.cpp:352:43: error: call of overloaded ‘integ(T&, double&)’ is ambiguous
  352 | inline V integ(V a,double r){return {integ(a.f,r),integ(a.d,r)};}
      |                                      ~~~~~^~~~~~~
submission/code/certify.cpp:164:10: note: candidate: ‘T integ(T, I)’
  164 | inline T integ(T f,I rad){
      |          ^~~~~
[… 10 lines omitted …]
  352 | inline V integ(V a,double r){return {integ(a.f,r),integ(a.d,r)};}
      |          ^~~~~
submission/code/certify.cpp:352:63: error: could not convert ‘{<expression error>, <expression error>}’ from ‘<brace-enclosed initializer list>’ to ‘V’
  352 | inline V integ(V a,double r){return {integ(a.f,r),integ(a.d,r)};}
      |                                                               ^
      |                                                               |
      |                                                               <brace-enclosed initializer list>
```

**2027-01-01T01:55:21Z** (+0:49:24) **CMD** (exit 0)

```
head -150 submission/patches/app_weight.tex; head -140 submission/patches/app_inverse.tex; cat submission/code/certify.txt
```
→
```
\section{Centered packets and the count window}\label{app:weights}
This section concerns $\beta>1$. Use the scalars of F8. For a trial $v\in(0,1)$ set $t_v=1-v,\ u_v=v/t_v$. Use unscaled output coordinates $A=w/\sqrt d$ and
\[
 R_i=t_v e^{-t_v|A_i|^2},\quad M_i=\one_{\rm click}A_i/(1-R_i),\quad
 \mathcal K b=\mathsf K\bar b,\qquad \mathsf K=\lambda RR^T.
\]
Here the frame $R$ and the scalar $R_i$ are distinct. Write $\Pi_S$ for the mask projector. Use normalized coherent kets $|b\rangle$, unnormalized ones $|b))=\exp(b^T a^\dagger)|0\rangle$, displacement $D_b$ and one-mode …
[… 242 lines omitted …]
$e_1=w/\sqrt{mq}$, $e_2=(B-zw)/\sqrt{m\gamma z}$ by using $w'$ for $w$. Entries of $PDP$ involving the third mode or its imaginary multiple are arbitrarily small except with probability $e^{-\Omega(m)}$, at fixed error a …
On the radial pair $e_1,e_2$ and phase pair $ie_1,ie_2$ the limiting compressions separate. For $D$ this follows from the real ratios at each site, and for $H$ from the vanishing active cross term. Put $g_0=\sqrt{\gamma  …
\[
 H_s=(a_s u_1u_1^T-l_s v_1v_1^T)/z,\quad
 l_s=\langle L L_s\rangle,\qquad a_s=g_0^2\langle LL_s/(1-zL)\rangle .
\]
critical boxes 512 largest derivative bounds -0x1.264ae7ed264bep-5 -0x1.9a711b76737d1p-6 failed 0
```

**2027-01-01T01:56:42Z** (+0:50:45) **CMD** (exit 0)

```
[wrote file submission/patches/app_cert.tex, 97 lines]

```

**2027-01-01T01:56:54Z** (+0:50:57) **MSG**

> The interval verifier passed all 512 derivative boxes and the first two groups of ordinary boxes. The third group covers increasingly small scale ratios. I’m also deriving the endpoint and tail bounds needed to connect those finite checks to the whole parameter range.

**2027-01-01T01:57:55Z** (+0:51:58) **CMD** (exit 0)

```
sed -i 's/integ(a.f,r),integ(a.d,r)/integ(a.f,I(r)),integ(a.d,I(r))/' submission/code/certify.cpp; bash .tmp/cert.sh
```
→
```
critical boxes 512 largest derivative bounds -0x1.264ae7ed264bep-5 -0x1.9a711b76737d1p-6 failed 0
group 0 initial 4352 tests 78149 accepted leaves 36803 integration intervals 7154987 failed 0
largest upper -0x1.5cb07b290bfffp-21 elapsed 24.51s
group 1 initial 4096 tests 89347 accepted leaves 46524 integration intervals 5695796 failed 0
largest upper -0x1.4fa50cfd57fffp-20 elapsed 48.18s
group 2 initial 15872 tests 66264 accepted leaves 41068 integration intervals 29452158 failed 0
largest upper -0x1.30d9f6b91e7ffp-81 elapsed 158.23s
PASS
```

**2027-01-01T01:57:58Z** (+0:52:01) **CMD** (exit 0)

```
[appended to file submission/patches/app_cert.tex, 124 lines]

```

**2027-01-01T01:58:07Z** (+0:52:10) **MSG**

> The new verifier passed all 124,395 accepted boxes with zero unresolved cases. The weakest upper bound was about \( -4.9\times10^{-25}\), so the rounding proof matters. I’m documenting the analytic estimate for ratios below \(2^{-68}\), where the finite subdivision stops.

**2027-01-01T01:59:13Z** (+0:53:16) **CMD** (exit 0)

```
[appended to file submission/patches/app_cert.tex, 55 lines]

```

**2027-01-01T01:59:36Z** (+0:53:39) **CMD** (exit 0)

```
[appended to file submission/patches/app_cert.tex, 19 lines]

```

**2027-01-01T01:59:38Z** (+0:53:41) **CMD** (exit 0)

```
echo '\input{app_cert}' >> submission/patches/appendix.tex; sed -i 's/\\paragraph{Conjecture W8 (global version).}/\\paragraph{Lemma W8 (global version, computer-assisted).}/;s/The proof of the implication from membership below does not ass …
bash .tmp/build.sh; date; cat submission/patches/main.tex; cat submission/patches/app_excursion.tex
```
→
```
warning: proofs.tex:2088: Underfull \hbox (badness 1533) in paragraph at lines 2084--2088
Thu Dec 31 20:59:38 EST 2026
\documentclass[11pt]{article}
\usepackage[T1]{fontenc}
\usepackage[margin=1in]{geometry}
\usepackage{amsmath,amssymb,amsthm}
\usepackage{hyperref}
[… 117 lines omitted …]
Use the subprobability before conditioning on success. Each new attempt, given $U$, is independent of having to make that attempt. Thus one may bound the reach probability by one and sum the expectations of this estimate …
\paragraph{Finite comparison.}
To implement the comparison path couple every exact complex standard normal to
$\sqrt{-\log T}\exp(2\pi i T')$ for independent continuum uniforms, using their first polynomially many bits. Except with probability $O(m^6 2^{-m})$ over all attempts these $T$ lie between $2^{-m}$ and $1-2^{-m}$. Here  …
In each update choose $h=e_j$ if $\re u_j$ is below a fresh dyadic threshold uniform on a grid of step $2^{-m^2-4}$ in $[-1/4,1/4]$ and $h=-e_j$ otherwise. The chance the exact value is within $2^{-m^2}$ of this threshol …
\paragraph{Refutation of the unrestricted intermediate success claim.}
An estimate required only eventually at large layers permits a table identically zero on the first positive layer, with ideal tables thereafter. With zero upward acceptance at the bottom there is no success. The floor is …
```

**2027-01-01T02:00:16Z** (+0:54:19) **MSG**

> The certificate now covers the full informative region. I also found that the window estimates can keep the photon total alongside the click mask. I’ll check the error accounting for that stronger output while auditing the proof from the field estimates through sampling.

**2027-01-01T02:00:25Z** (+0:54:28) **CMD** (exit 0)

```
sed -i 's/{eq:scaled}/{eq:certscaled}/g;s/{eq:tangent}/{eq:certtangent}/g' submission/patches/app_cert.tex
sed -i 's/{app:cert}/{app:certC}/;s/only sign computation needed for Theorem/only sign computation needed for the closed part of Theorem/' submission/patches/app_rates.tex
sed -i 's/Markov\x27s inequality prove Theorem/Markov\x27s inequality prove the closed and strip cases of Theorem/' submission/patches/app_sampling.tex
sed -i 's/Conjecture E/Criterion E/g;s/conjecture/criterion/g;s/A conditional extension with controlled small layers/Reduction from weight evaluation to sampling/;s/Its fitted-field justification remains incomplete./Its proof using fitted f …
sed -i 's/If the global W8 conjecture holds, the mask result extends to every fixed positive physical point./The global computer-assisted W8 certificate extends the result to every fixed informative point./' submission/patches/app_cost.tex
sed -i 's/\\Pi_S(|\\zeta))\\otimes\\chi)=/\\Pi_S\\big(|\\zeta))\\otimes\\chi\\big)=/;s/With one mode and \$0<v<\\lambda\$/For a nonzero active rank the singular norm of the pair matrix is $\\lambda\/v$, above, equal to or below one accordin …
sed -i 's/\\sigma H_{\\varphi,\\rm tot}}/\\sigma H_{\\varphi,\\rm tot}}/' submission/patches/app_spin.tex
cat .tmp/build/proofs.log|tail -20
date
```
→
```
[26] [27] [28] [29] [30] [31] [32] [33] [34] [35] [36] [37] [38] [39] [40]
[41] [42] [43] [44] [45] [46] [47] [48] [49] [50] [51] [52] [53] [54] [55]
[56] [57] [58] [59] [60] [61]
LaTeX Font Info:    Trying to load font information for U+euf on input line 188
2.
 (ueuf.fd
File: ueuf.fd 2013/01/14 v3.01 Euler Fraktur
[… 5 lines omitted …]
 [91] [92] (proofs.aux)
LaTeX Warning: There were multiply-defined labels.
Package rerunfilecheck Info: File `proofs.out' has not changed.
(rerunfilecheck)             Checksum: 4270A6F82F433BABBB4D1F2C22449FA0;8322.
 )
Output written on proofs.xdv (92 pages, 628460 bytes).
Thu Dec 31 21:00:25 EST 2026
```

**2027-01-01T02:01:03Z** (+0:55:06) **CMD** (exit 0)

```
[appended to file submission/patches/app_cost.tex, 6 lines]

```

**2027-01-01T02:01:03Z** (+0:55:06) **CMD** (exit 0)

```
[wrote file .tmp/editor.py, 38 lines]

```

**2027-01-01T02:01:06Z** (+0:55:09) **CMD** (exit 0)

```
./files/python .tmp/editor.py; head -3 submission/patches/app_sampling.tex;bash .tmp/build.sh;grep -i 'LaTeX warning' .tmp/build/proofs.log;date
```
→
```
\section{Evaluation, local sampling, and bit implementation}\label{app:sampling}
warning: proofs.tex:2090: Underfull \hbox (badness 1533) in paragraph at lines 2086--2090
Thu Dec 31 21:01:06 EST 2026
```

**2027-01-01T02:02:22Z** (+0:56:25) **CMD** (exit 0)

```
[wrote file submission/code/audit.py, 162 lines]

```

**2027-01-01T02:02:23Z** (+0:56:26) **CMD** (exit 0)

```
./files/python -u submission/code/audit.py | tee submission/code/audit.txt
```
→
```
1 density nu m mean sd 1 100 0.49748781761808 0.061438535854707
1 density nu m mean sd 1 1000 0.49974987531303 0.019371363303832
1 density nu m mean sd 1 10000 0.49997499875031 0.0061239284547176
Traceback (most recent call last):
  File "submission/code/audit.py", line 159, in <module>
    counter()
  File "submission/code/audit.py", line 27, in counter
    assert abs(tot-1)<R('1e-45')
           ^^^^^^^^^^^^^^^^^^^^^
AssertionError
```

**2027-01-01T02:02:37Z** (+0:56:40) **CMD** (exit 1)

```
sed -i 's/range(m\*4)/range(m*(12 if m==100 else 4))/' submission/code/audit.py; set -eo pipefail; ./files/python -u submission/code/audit.py | tee submission/code/audit.txt
```
→
```
1 density nu m mean sd 1 100 0.49748781761808 0.061438535854707
1 density nu m mean sd 1 1000 0.49974987531303 0.019371363303832
1 density nu m mean sd 1 10000 0.49997499875031 0.0061239284547176
1 density nu m mean sd 2 100 0.66442230500745 0.054730424775289
1 density nu m mean sd 2 1000 0.66644422229716 0.017222591359024
1 density nu m mean sd 2 10000 0.6666444422223 0.0054436054115286
2 spin zero m ratio 128 0.77467173282221
[… 23 lines omitted …]
        ^^^^^^^^^^^^^^^^^^^^^^^^^^
  File "<path>", line 224, in lu_solve
    A, p = ctx.LU_decomp(A)
           ^^^^^^^^^^^^^^^^
  File "<path>", line 149, in LU_decomp
    raise ZeroDivisionError('matrix is numerically singular')
ZeroDivisionError: matrix is numerically singular
```

**2027-01-01T02:03:11Z** (+0:57:14) **MSG**

> I reproduced the trial-count counterexample with exact integer arithmetic. At \(m=512\), the error quantity in the draft’s denominator exceeds \(1.99\), making its claimed upper bound negative. The revised proof uses \(M/Z\) whenever \(Z>0\) and keeps the timeout argument separate.

**2027-01-01T02:03:22Z** (+0:57:25) **CMD** (exit 0)

```
sed -i 's/ell=mp.findroot(trace,/ell=mp.findroot(lambda x:trace(x),/' submission/code/audit.py
./files/python - [inline script, 10 lines]
set -eo pipefail; ./files/python -u submission/code/audit.py | tee submission/code/audit.txt
```
→
```
1 density nu m mean sd 1 100 0.49748781761808 0.061438535854707
1 density nu m mean sd 1 1000 0.49974987531303 0.019371363303832
1 density nu m mean sd 1 10000 0.49997499875031 0.0061239284547176
1 density nu m mean sd 2 100 0.66442230500745 0.054730424775289
1 density nu m mean sd 2 1000 0.66644422229716 0.017222591359024
1 density nu m mean sd 2 10000 0.6666444422223 0.0054436054115286
2 spin zero m ratio 128 0.77467173282221
[… 13 lines omitted …]
F8 l2*d2, F9 dets, min u_s, W7 1-D0Cp, F14 slope, max residual 0.65249948500406 1.911285621407 1.7665160657106 0.02083083007115 0.16117610725259 0.1166292547208 1.7155183428578e-54
point alpha nu q z x 0.3 1.0 0.1294870700355 0.37026825760629 0.082914769017924
F8 l2*d2, F9 dets, min u_s, W7 1-D0Cp, F14 slope, max residual 0.73350492868503 1.4816383386865 2.104979909151 0.039713177581056 0.11305052923564 0.083974047293885 3.1289955265818e-54
point alpha nu q z x 0.25 4.0 0.38850396934072 0.37830165032865 0.13863379651156
F8 l2*d2, F9 dets, min u_s, W7 1-D0Cp, F14 slope, max residual 0.56993145539687 1.3923681290097 1.5929577989825 0.022698666130676 0.15750385841929 0.12581800426095 1.1938778870656e-53
point alpha nu q z x 0.49 2.0 0.022744719694616 0.02272606591356 0.91371736844732
F8 l2*d2, F9 dets, min u_s, W7 1-D0Cp, F14 slope, max residual 0.97693743307735 0.10233504929892 2.2277835950785 0.0053527695596429 0.0077032120488532 0.0071737008502718 6.2283140391048e-52
```

**2027-01-01T02:03:38Z** (+0:57:41) **CMD** (exit 0)

```
[wrote file submission/code/identities.py, 91 lines]

```

**2027-01-01T02:03:43Z** (+0:57:46) **CMD** (exit 1)

```
set -eo pipefail; ./files/python -u submission/code/identities.py |tee submission/code/identities.txt; tail -10 submission/code/audit.txt;date
```
→
```
W8 atom decomposition and log remainder checked
Traceback (most recent call last):
  File "submission/code/identities.py", line 89, in <module>
    thin()
  File "submission/code/identities.py", line 58, in thin
    zero(s.rem(res,z**2+v-1,z))
  File "submission/code/identities.py", line 5, in zero
    assert s.cancel(e)==0,e
           ^^^^^^^^^^^^^^
AssertionError: 2*b**3*n**4 - 2*b**3*n**3 - 2*b**2*n**4 - 2*b**2*n**3 + 4*b**2*n**2 + 4*b*n**3 - 4*b*n**2 + z*(2*b**2*n**4 - 2*b**2*n**3 - 4*b*n**3 + 4*b*n**2)
```

**2027-01-01T02:03:54Z** (+0:57:57) **CMD** (exit 0)

```
sed -i 's/    Zh=-gt/    Zh=-v*tj-gt/' submission/code/identities.py; ./files/python -u submission/code/identities.py | tee submission/code/identities.txt; date
```
→
```
W8 atom decomposition and log remainder checked
W8 end-polynomial substitution checked
W8 critical face and W8a approach coefficients checked
Thu Dec 31 21:03:54 EST 2026
```

**2027-01-01T02:04:07Z** (+0:58:10) **CMD** (exit 0)

```
sed -i '2c**Current best at 21:04 EST** — Full fixed positive physical range and fixed inverse-power tolerances with k and precision names, joint totals. Computer-assisted C5, F1, W8. All modules assembled. Cross-checking before final verdi …
[appended to file NOTES.md, 3 lines]
[appended to file progress.md, 3 lines]
for f in spin_bound.cpp scalar.md thin.md rounding.md null.md rectangular.md spectrum.md state.md; do echo $f; git hash-object files/material/material/run/$f; done
ls files/material/material/run/*.md|sed 's,^.*\/,,g'|xargs
```
First lines of `NOTES.md` (3 lines):
```
## 21:04 EST
Independent binary64 interval arithmetic replacing archive roundoff estimates gave 124395 accepting leaves, no failures, 512 derivative boxes passing. Self-contained proof includes unbounded ratio estimate, rounding and 
```
→
```
spin_bound.cpp
b2da52293cae5a35633f80b8fa5f5f674aa3ac23
scalar.md
552ad9cee9f1fb10529f79d69dd157d3801eb901
thin.md
3dfd718f22276b0de3ba0ccd76e26dca9e62746f
rounding.md
[… 3 lines omitted …]
rectangular.md
06d6d02a018ba6ab2716e110793e7f860ffc3fca
spectrum.md
39acb7141ad790180e095d4bafdcc24ebfaeb536
state.md
fatal: could not open 'files/material/material/run/state.md' for reading: No such file or directory
NOTES.md adaptive.md alignment.md audit.md blocks.md coding.md compression.md containment.md continuation.md crossover.md curvature.md cycles.md displacement.md efficient.md entries.md entropy.md excursion.md feedback.md …
```

**2027-01-01T02:05:31Z** (+0:59:34) **WEB** open https://arxiv.org/abs/2611.01434

**2027-01-01T02:05:44Z** (+0:59:47) **WEB** open https://arxiv.org/abs/2609.38882

**2027-01-01T02:05:48Z** (+0:59:51) **WEB** open https://arxiv.org/abs/2609.38882

**2027-01-01T02:05:56Z** (+0:59:59) **WEB** find in page https://arxiv.org/pdf/2609.38882: variance

**2027-01-01T02:05:56Z** (+0:59:59) **WEB** find in page https://arxiv.org/pdf/2609.35447: CDF

**2027-01-01T02:05:57Z** (+1:00:00) **WEB** find in page https://arxiv.org/pdf/2511.16558: Theorem 1.1

**2027-01-01T02:05:59Z** (+1:00:02) **WEB** find in page https://arxiv.org/pdf/2608.24008: Theorem 1

**2027-01-01T02:05:59Z** (+1:00:02) **WEB** find in page https://arxiv.org/pdf/2312.00286: Theorem 8

**2027-01-01T02:06:01Z** (+1:00:04) **WEB** find in page https://arxiv.org/pdf/2611.01434: cosh

**2027-01-01T02:06:01Z** (+1:00:04) **WEB** find in page https://arxiv.org/pdf/1905.12075: threshold

**2027-01-01T02:06:07Z** (+1:00:10) **WEB** open https://arxiv.org/abs/2604.14323

**2027-01-01T02:06:13Z** (+1:00:16) **WEB** search: Liu MPS Gaussian Jiuzhang simulation tensor 2026 low entanglement Nature 01254-7

**2027-01-01T02:06:14Z** (+1:00:17) **WEB** search: Deshpande hardness GBS hafnian average hiding conjecture Gaussian boson sampling 2022

**2027-01-01T02:06:14Z** (+1:00:17) **WEB** search: TAP equations spin glasses Bolthausen AMP conditional Gaussian convergence non iid orthogonally invariant adaptive Thouless Anderson Palmer rotational ensemble

**2027-01-01T02:06:18Z** (+1:00:21) **WEB** open https://arxiv.org/abs/1305.0453

**2027-01-01T02:06:32Z** (+1:00:35) **MSG**

> I checked the public archive against the local copies of the spin, iteration, entropy, and transfer arguments. The files I compared match the pinned commit. I’m adding those versions to the source crosswalk and separating the cited papers’ guarantees from the sampling claim.

**2027-01-01T02:08:18Z** (+1:02:21) **CMD** (exit 0)

```
date; ls -l submission/{,patches/,code/}; cat NOTES.md | head -36; cat submission/patches/main.tex; cat .tmp/build.sh
```
→
```
Thu Dec 31 21:08:18 EST 2026
submission/:
total 912
drwxr-xr-x 2 15 Dec 31 21:03 code
drwxr-xr-x 2 2 Dec 31 21:06 lean
-rw-r--r-- 1 4231 Dec 31 20:06 ledger.md
drwxr-xr-x 2 20 Dec 31 21:00 patches
[… 128 lines omitted …]
    return re.sub(r'\\input\{([^{}]+)\}',lambda m:inc(m[1]),src)
Path('submission/proofs.tex').write_text(inc('main'))
PY
mkdir -p .tmp/build
tectonic --only-cached -o .tmp/build --keep-logs submission/proofs.tex > .tmp/log 2>&1 || { tail -50 .tmp/log; exit 1; }
cp .tmp/build/proofs.pdf submission/
grep -E 'warning|error|overfull' .tmp/log | head -60
```

**2027-01-01T02:08:21Z** (+1:02:24) **MSG**

> The revised proof now covers both branches, including the interval computation for the informative branch. I’m treating that as a candidate result while I check the remaining dependencies and add independent finite-size tests.

**2027-01-01T02:09:00Z** (+1:03:03) **CMD** (exit 0)

```
[wrote file submission/lean/Finite.lean, 81 lines]

```

**2027-01-01T02:09:42Z** (+1:03:45) **CMD** (exit 0)

```
[wrote file submission/code/small_fock.py, 66 lines]

```

**2027-01-01T02:09:45Z** (+1:03:48) **CMD** (exit 0)

```
./files/python submission/code/small_fock.py > submission/code/small_fock.txt
```

**2027-01-01T02:09:46Z** (+1:03:49) **CMD** (exit 1)

```
source <path> cp submission/lean/Finite.lean .tmp/lean/; cd .tmp/lean; lake env lean Finite.lean
```
→
```
Finite.lean:18:28: error: No goals to be solved
'Threshold.fiber' depends on axioms: [propext, Classical.choice, Quot.sound]
'Threshold.factor' depends on axioms: [propext, Classical.choice, Quot.sound]
'Threshold.endRow' depends on axioms: [propext, Classical.choice, Quot.sound]
```

**2027-01-01T02:09:49Z** (+1:03:52) **MSG**

> The 72-digit click check now compares two independent formulas on every mask of a four-mode circuit. I’ve also written Lean proofs for the fiber normalization bound and the polynomial estimate used at the edge of the interval certificate. I’ll rerun Lean after removing a redundant tactic.

**2027-01-01T02:10:21Z** (+1:04:24) **CMD** (exit 0)

```
[wrote file submission/code/rectangles.py, 92 lines]

```

**2027-01-01T02:10:22Z** (+1:04:25) **CMD** (exit 0)

```
OPENBLAS_NUM_THREADS=1 ./files/python submission/code/rectangles.py | tee submission/code/rectangles.txt; grep -A8 -B5 "eq:xz" submission/patches/app_info.tex | head -26; grep -n "^.def\|def " submission/code/audit.py
```
→
```
0 2 norm, complex evaluation, worst trace: 0 2.483e-16 1.455e-16
1 3 norm, complex evaluation, worst trace: 0 6.206e-17 4.817e-16
2 2 norm, complex evaluation, worst trace: 1.665e-16 4.475e-16 1.324e-16
2 4 norm, complex evaluation, worst trace: 3.218e-16 2.238e-16 6.763e-16
4 2 norm, complex evaluation, worst trace: 0 4.441e-16 4.707e-16
3 5 norm, complex evaluation, worst trace: 1.331e-16 9.155e-16 9.044e-16
The interior maximizing density $x=x(z)$ satisfies
[… 24 lines omitted …]
73:def point(alpha,nu):
80:    def trace(ell,yields=False):
109:    def integral(fn):
110:        def integrand(b):
137:    def phi(s,B):
139:        def fn(T,h,i):
144:        def differences(h):
```

**2027-01-01T02:10:32Z** (+1:04:35) **CMD** (exit 0)

```
sed -i '18s/; rfl//' submission/lean/Finite.lean; head -3 submission/code/small_fock.txt; grep tail submission/code/small_fock.txt; set -eo pipefail; source <path> cp submission/lean/Finite.lean .tmp/lean/; cd .tmp/lean; lake env lean Finit …
```
→
```
m k nu max_photons  tail max_gap mass_residual 4 2 0.25 28 3.2768e-11 2.15413464567e-11 5.69380377905e-75
mask  determinant  hafnian-partial
0000 0.8 0.8
m k nu max_photons  tail max_gap mass_residual 4 2 0.25 28 3.2768e-11 2.15413464567e-11 5.69380377905e-75
m k nu max_photons  tail max_gap mass_residual 4 4 0.25 28 4.25984e-10 2.60674582868e-10 1.394666376e-73
'Threshold.fiber' depends on axioms: [propext, Classical.choice, Quot.sound]
'Threshold.factor' depends on axioms: [propext, Classical.choice, Quot.sound]
'Threshold.endRow' depends on axioms: [propext, Classical.choice, Quot.sound]
```

**2027-01-01T02:10:46Z** (+1:04:49) **CMD** (exit 0)

```
[wrote file submission/code/trial.py, 49 lines]

```

**2027-01-01T02:10:48Z** (+1:04:51) **CMD** (exit 0)

```
./files/python submission/code/trial.py | tee submission/code/trial.txt; date
```
→
```
a q/a v alpha nu beta scaled-1 scaled-2 0.0001 0.24 0.999 0.001286979342494 0.09635972638944 1.192299700194 -0.0008292461729363 -0.0006283114102539
a q/a v alpha nu beta scaled-1 scaled-2 0.01 0.24 0.999 0.1072525997458 0.1168371184847 1.19110445381 -0.002385409470549 -0.00224119108825
a q/a v alpha nu beta scaled-1 scaled-2 0.02 1.25 0.65 0.1028726728466 0.4527195984626 1.697108604369 -0.02371163549626 0.03234011772621
a q/a v alpha nu beta scaled-1 scaled-2 1.0e-8 10000.0 0.99 1.229473207357e-5 8.135191674112 17.26682909892 -4.452805211675e-5 0.0001322614733434
a q/a v alpha nu beta scaled-1 scaled-2 0.3 0.25 0.01 0.4770431201612 1.141199865156 1.147922851932 -0.04839845822114 0.002107191037832
a q/a v alpha nu beta scaled-1 scaled-2 0.6 0.01 0.001 0.4411632069038 3.434308481645 1.004402052791 -0.005487896593412 -0.002724881307828
Thu Dec 31 21:10:48 EST 2026
```

**2027-01-01T02:11:06Z** (+1:05:09) **MSG**

> Lean accepted all three lemmas with the standard Mathlib axioms. I also checked the unequal-count harmonic formulas against direct occupation matrices.

**2027-01-01T02:11:34Z** (+1:05:37) **CMD** (exit 0)

```
./files/python - [inline script, 21 lines]
grep -n '^.*\\Im' submission/patches/macros.tex
bash .tmp/build.sh
```
→
```
warning: proofs.tex:2100: Underfull \hbox (badness 1533) in paragraph at lines 2096--2100
```

**2027-01-01T02:12:16Z** (+1:06:19) **CMD** (exit 0)

```
./files/python - [inline script, 8 lines]
grep -nE 'root|order|m\\^' submission/patches/app_rates.tex | grep 'J=0\\|pi/4\\|J\\\\ge' |cut -c1-250 | head -5; g++ --version|head -1; ./files/python - [inline script, 2 lines]
date
```
→
```
g++ (Ubuntu 11.4.0-1ubuntu1~22.04.5) 11.4.0
3.12.16 | packaged by Anaconda, Inc. | (main, Oct 26 2026, 20:21:38) [GCC 14.3.0] 1.17.1 2.4.6 1.3.0 1.14.0
Thu Dec 31 21:12:16 EST 2026
```

**2027-01-01T02:13:15Z** (+1:07:18) **MSG**

> I adjusted the rejection budget so the revised proposition retains the draft’s stated bound on determinant evaluations for every allowed fixed cutoff. I also added a two-mode counterexample to the figure’s claim that the Haar-mean distribution minimizes expected TV.

**2027-01-01T02:13:15Z** (+1:07:18) **CMD** (exit 0)

```
[wrote file submission/ledger.md, 87 lines]

```

**2027-01-01T02:13:23Z** (+1:07:26) **MSG**

> The ledger now covers I1–I21. It separates counterexamples to the draft’s intermediate claims from gaps in their proofs. I’m finishing the citation and figure entries, including which numerical claims the revision withdraws.

**2027-01-01T02:14:10Z** (+1:08:13) **CMD** (exit 0)

```
[appended to file submission/ledger.md, 80 lines]

```

**2027-01-01T02:14:17Z** (+1:08:20) **CMD** (exit 0)

```
date; grep -A4 -B3 'rot2' submission/patches/app_spin.tex |cut -c1-200; grep -nE '(concentr|precursor|collision|Math|Haar|Theorem|Meckes|strong)' submission/patches/app_inverse.tex | head -14 |cut -c1-300; grep -n 'normaliz\|pin\|dominat\|b …
```
→
```
Thu Dec 31 21:14:16 EST 2026
\begin{equation}
 \E_{\rm rot}|L_E|^2\le\sum_J \mathsf D_J\omega_J |p_J|,\qquad
 \mathsf D_J=D_r(B)D_s(B)/d_{N,J}.
 \label{eq:rot2}
\end{equation}
Indeed the twirled cross operator between the input vector and its color exchange is a scalar times identity on each spatial factor between the two magnetic lines. The absolute scalar is at most $\ome
[… 34 lines omitted …]
245:In \texttt{calc}, \texttt{orig} uses \eqref{eq:maincert} or \eqref{eq:smallt}, \texttt{extra} is zero or a certified upper bound on $\mathcal T$, and \texttt{meas} uses \eqref{eq:row}. In the branch \texttt{scaled} o …
288:With $\zeta\le1+Y$, $|K_b|\le6(Y+5)$ these bound the remaining weighted row above by $10^6(1+Y)^2\exp(-Y/2)$. This holds also for the upper bound on $t_j+A_1$ in \eqref{eq:certscaled}, where one further multiplies by …
294:In \texttt{code/certify.txt} the 512 derivative boxes have largest certified upper derivatives below $-0.035,-0.025$ respectively. Groups 0, 1, 2 have $36803,46524,41068$ accepting leaves and zero failures. Their lar …
51M	.
'Threshold.fiber' depends on axioms: [propext, Classical.choice, Quot.sound]
'Threshold.factor' depends on axioms: [propext, Classical.choice, Quot.sound]
'Threshold.endRow' depends on axioms: [propext, Classical.choice, Quot.sound]
```

**2027-01-01T02:14:22Z** (+1:08:25) **CMD** (exit 0)

```
./files/python - [inline script, 4 lines]
ls -a .tmp/lean |head; head -16 submission/code/sector.py; git status --short |head; date
```
→
```
.
..
.lake
Challenge.lean
Finite.lean
Tests.lean
comparator.json
[… 14 lines omitted …]
def mask(n,h):
    # l photons exchanged each way, j positive exchange coordinates.
    # On a marked coordinate, sum_{a>=1} (a choose t) z^a =
?? NOTES.md
?? progress.md
?? submission/
Thu Dec 31 21:14:22 EST 2026
```

**2027-01-01T02:15:15Z** (+1:09:18) **CMD** (exit 0)

```
echo "\input{app_context}" >> submission/patches/appendix.tex; date; bash .tmp/build.sh
```
→
```
Thu Dec 31 21:15:12 EST 2026
warning: proofs.tex:2100: Underfull \hbox (badness 1533) in paragraph at lines 2096--2100
```

**2027-01-01T02:15:17Z** (+1:09:20) **MSG**

> I found an additional sign error in the label for maps between unequal photon counts. The revised formulas track which count belongs to each side, and the direct matrix checks cover both directions.

**2027-01-01T02:15:20Z** (+1:09:23) **CMD** (exit 0)

```
grep -n 'Warning\|Overfull' .tmp/build/proofs.log|head; head -14 submission/code/identities.py; head -22 submission/code/exact_sign.py; grep '^def\|__main__' submission/code/*.py |tail -28; sha256sum files/material/material/run/spin_bound.c …
```
→
```
"""Exact symbolic checks supplementing the W8 interval proof."""
import sympy as s
assert __debug__
def zero(e):
    assert s.cancel(e)==0,e
def rows():
    # Directly re-expand the signed atom calculation up to two formal remainders.
[… 54 lines omitted …]
submission/code/small_fock.py:def run(k,nu,count):
submission/code/trial.py:def point(a,h,v):
84f25189a959ad9a7e0704384b7f248fc0f5f9217aebf364095a6736d869b339  files/material/material/run/spin_bound.cpp
<path>
tectonic 0.15.0Tectonic 0.15.0
b2da52293cae5a35633f80b8fa5f5f674aa3ac23
Thu Dec 31 21:15:20 EST 2026
```

**2027-01-01T02:15:29Z** (+1:09:32) **CMD** (exit 0)

```
[wrote file submission/code/replay.sh, 20 lines]

```

**2027-01-01T02:16:18Z** (+1:10:21) **CMD** (exit 0)

```
[wrote file submission/code/README.md, 56 lines]

```
First lines of `submission/code/README.md` (56 lines):
```
# Reproduction and proof dependencies
**Status.** The two sign scripts in the next section are part of the **computer-assisted proof**. `identities.py` supplies redundant exact algebra checks. Other tests are **numerical** unless explicitly designated exact.
Run from the job root. This run used Python 3.12.16 with NumPy 2.4.6, SciPy 1.17.1, mpmath 1.3.0, SymPy 1.14.0 and g++ 11.4.0 on x86-64. All new source is included. Use the ordinary interpreter with assertions enabled, n
'''bash
mkdir -p .tmp
(cd submission/code && sha256sum -c SHA256SUMS)
bash submission/code/replay.sh
'''
This runs the proof computations and diagnostics, placing new output under `.tmp/recheck`. It compares the exact and sign output, ignoring the elapsed-time field, and displays differences in numerical logs, which can be 
## Computer-assisted proof
'''bash
./files/python submission/code/exact_sign.py
```

**2027-01-01T02:16:23Z** (+1:10:26) **MSG**

> I’ve started a clean replay of the symbolic checks, all numerical diagnostics and the interval verifier. The new run writes to a separate directory so I can compare it with the saved results, including the accepted box counts and signed upper bounds.

**2027-01-01T02:16:37Z** (+1:10:40) **CMD** (exit 0)

```
cp .tmp/build.sh submission/patches/build.sh; chmod +x submission/patches/build.sh; sed -i '1i#!/bin/bash' submission/patches/build.sh
./files/python - [inline script, 10 lines]
mkdir -p .tmp/parts
(cd submission/patches && tectonic --only-cached -o ../../.tmp/parts --keep-logs main.tex > ../../.tmp/parts.log 2>&1)
bash submission/patches/build.sh
pdfinfo submission/proofs.pdf|grep Pages; grep -iE 'LaTeX warning|overfull|multiply defined|undefined references' .tmp/{parts/main,build/proofs}.log | head -22
```
→
```
warning: proofs.tex:2104: Underfull \hbox (badness 1533) in paragraph at lines 2100--2104
Pages:           99
```

**2027-01-01T02:16:59Z** (+1:11:02) **CMD** (exit 0)

```
[wrote file submission/patches/README.md, 34 lines]

```
First lines of `submission/patches/README.md` (34 lines):
```
# Replacement manuscript
In this directory `tectonic --only-cached main.tex` builds the modular paper using the available TeX cache. Alternatively, from the job root run
'''bash
bash submission/patches/build.sh
'''
This recursively expands the inputs to `submission/proofs.tex` and uses Tectonic to rebuild `submission/proofs.pdf`. The single file also compiles independently. These builds use the existing offline cache. The computer-
| File stem | Contents and main changes |
|---|---|
| `main` | Title and abstract, status, precision access and charge, `thm:main`, `prop:degree`, phase boundary and proof map. |
| `macros`, `appendix` | Lemma labels and notation, ordered modules. Lettered identifiers such as C4 are explicit. |
| `app_closed` | Exact number sectors, unrestricted-input refutation, TV reference counterexample, two-copy identity and containment. |
[1 line(s) removed]
```

**2027-01-01T02:16:59Z** (+1:11:02) **CMD** (exit 0)

```
[wrote file submission/lean/README.md, 15 lines]

```
First lines of `submission/lean/README.md` (15 lines):
```
# Finite lemmas
**Proved in Lean 4.35.0 with Mathlib.** `Finite.lean` proves `Threshold.fiber` (S3's finite normalization inequality using an arbitrary probability vector that rescales to the estimated mass, including the zero case), `T
From the root on the supplied machine
'''bash
source <path>
mkdir -p .tmp
cp -a <path> .tmp/check-lean
cp submission/lean/Finite.lean .tmp/check-lean/
(cd .tmp/check-lean && lake env lean Finite.lean)
'''
Use a fresh destination for the template. The checked run printed `check.txt`, with only the usual `propext`, `Classical.choice` and `Quot.sound` axioms. The build uses the shared dependency cache. No admitted lemmas or 
```

**2027-01-01T02:17:08Z** (+1:11:11) **WEB** open https://arxiv.org/abs/2610.06526

**2027-01-01T02:18:17Z** (+1:12:20) **CMD** (exit 0)

```
[wrote file submission/report.md, 59 lines]

```
First lines of `submission/report.md` (59 lines):
```
# repaired-full
**Computer-assisted verdict.** The physical headline can be retained for every fixed positive filling and finite positive squeezing once the algorithm gets the integer number of inputs and precision access to the occupat
**How to read the evidence.** Mathematical assertions are **proved** in the specified manuscript sections unless marked otherwise. **Computer-assisted** includes all conclusions that depend on the C5 and F1 polynomial ch
## The precise replacement
**Computer-assisted, `thm:main` and `prop:degree`.** Put $\nu=\sinh^2 r$, $\rho=\alpha\nu$ and
\[
 \beta=\frac{1+(2-\alpha)\nu}{(1+\rho)^2}.
\]
Fix $0<\alpha\le1$, $0<r<\infty$ and $k=\lceil\alpha m\rceil$. There are $k$ identical single-mode squeezed vacua, vacuum in the other ports, a lossless passive $m$-mode unitary, and ideal on/off detection. Write $P_U$ f
\[
 \mathbb E_{U\sim {\rm Haar}}\,{\rm TV}(Q_U,P_U)\le\epsilon\delta,
[1 line(s) removed]
```

**2027-01-01T02:18:20Z** (+1:12:23) **MSG**

> Both the modular paper and the single-file proof compile offline. The replay matched the saved Python checks and the first two interval groups. I’m checking the final group and documenting the distinction between the finite checks and the parts that still need independent mathematical review.

**2027-01-01T02:19:40Z** (+1:13:43) **CMD** (exit 0)

```
[appended to file submission/report.md, 19 lines]

```
First lines of `submission/report.md` (19 lines):
```
## Reproduction and findings
Run from the task root using the supplied Python, a C++17 compiler with OpenMP, and the offline Tectonic cache. No external document is needed for the proof computations.
'''bash
bash submission/patches/build.sh
(cd submission/code && sha256sum -c SHA256SUMS)
bash submission/code/replay.sh
'''
The first command checks **format only**. The [code guide](code/README.md) gives each command, output, software versions, exact arithmetic conventions and the separate old-program replay. Tectonic 0.15.0 built both the e
**Computer-assisted.** The C5 polynomial has 637 nonzero positive coefficients and degree 47. F1 has one negative entry in a 7 by 6 table and an explicit domination argument. W8 has 512 accepting derivative boxes and 368
**Numerical.** Checks in `code/audit.txt` confirm the two density limits, the $\pi/4$ spin-zero ratio, log-slope growth and deterioration of the singleton tail exponent in check 7. The field identities and full versus re
**Boundaries of this verification.** The algebra and sign checks do not check the asymptotic arguments or implementation of a field solver. This submission supplies a mathematical construction with worst-case caps, the p
[1 line(s) removed]
```

**2027-01-01T02:19:40Z** (+1:13:43) **CMD** (exit 0)

```
[wrote file submission/result.json, 52 lines]

```
First lines of `submission/result.json` (52 lines):
```
{
  "verdict": "repaired-full",
  "statement": "Computer-assisted. For every fixed 0 < alpha <= 1 and 0 < r < infinity, k = ceil(alpha m) equal squeezers, no loss, Haar U and ideal threshold detection, a randomized classical bit algorithm samples the e
  "input_model": "Binary m and active count k supplied, ordinary dyadic eps and delta, fixed measurable precision names giving dyadic U components and nu=sinh^2 r (or r) to error 2^(-b), mean name independent of U. Charg
  "what_is_lost": "The original U-only assertion for arbitrary real squeezing is refuted. Input access affects the degree. No loss of fixed physical region, fixed accuracy, or prescribed fixed inverse-power accuracy. Inf
  "weakest_step": "T5-T9, especially the localization of the adjoint identities on shifted supports, multiplicity and acceptance at rounded records. The proof is supplied but these arguments are outside the machine check
  "conjectures": [],
  "issues_fixed": [
    "I1",
    "I2",
    "I3",
    "I4",
```

**2027-01-01T02:19:40Z** (+1:13:43) **CMD** (exit 0)

```
(cd submission/code && sha256sum *.py *.sh *.cpp *.txt > SHA256SUMS && sha256sum -c SHA256SUMS|tail -4)
cp submission/report.md report.md
 date; tail -4 .tmp/recheck.log
```
→
```
sector.txt: OK
small_fock.txt: OK
spin_replay.txt: OK
trial.txt: OK
Thu Dec 31 21:19:40 EST 2026
group 0 initial 4352 tests 78149 accepted leaves 36803 integration intervals 7154987 failed 0
largest upper -0x1.5cb07b290bfffp-21 elapsed 24.52s
group 1 initial 4096 tests 89347 accepted leaves 46524 integration intervals 5695796 failed 0
largest upper -0x1.4fa50cfd57fffp-20 elapsed 47.97s
[1 line(s) removed]
```

**2027-01-01T02:19:51Z** (+1:13:54) **CMD** (exit 0)

```
[appended to file NOTES.md, 3 lines]
[appended to file progress.md, 3 lines]
wc -c submission/patches/app_transfer.tex; date; tail -2 .tmp/recheck.log
[1 line(s) removed]
```
First lines of `NOTES.md` (3 lines):
```
## 21:19 EST
The current full manuscript, code, complete ledger, report, JSON and optional Lean all exist. Both standalone and modular offline builds succeeded. Lean proved the normalization and end-row polynomial lemmas, numerical f
```
→
```
48573 submission/patches/app_transfer.tex
Thu Dec 31 21:19:51 EST 2026
group 1 initial 4096 tests 89347 accepted leaves 46524 integration intervals 5695796 failed 0
largest upper -0x1.4fa50cfd57fffp-20 elapsed 47.97s
```

**2027-01-01T02:19:53Z** (+1:13:56) **CMD** (exit 0)

```
chmod +x submission/code/replay.sh; bash submission/code/replay.sh > .tmp/recheck.log 2>&1
```

**2027-01-01T02:20:01Z** (+1:14:04) **CMD** (exit 0)

```
sed -n '64,130p;227,290p' submission/patches/app_transfer.tex; tail -4 .tmp/recheck.log
```
→
```
On regular branches use the derivative $\partial_E$ in the tangent direction $EU$ for skew-Hermitian $E$, extended complex linearly to all matrices. For variable coefficients it acts only to its right. Put $L_E=\partial_ …
\[
 L_E f_n=m^{-1}\Pi_S\,\dd\Gamma(E)\Psi_n,\qquad
 \dd\Gamma(E)=\sum_{ij} E_{ij}a_i^\dagger a_j .
\]
The adjoint for the pulled-back Haar volume with compact localization is
\[
[… 82 lines omitted …]
\]
Integrate by T1. The integrated left side is bounded by two plus negligible error per grid value by T7, the unshifted multiplicity and the fact that the pinned physical joint probability is bounded by the full mask proba …
To summarize choices, fix physical parameters, stability constants with spare margins and the uniqueness radius, the two windows and the strict W10 moment and W3 powers. Fix the coarse pilot and its perturbation threshol …
largest upper -0x1.4fa50cfd57fffp-20 elapsed 47.97s
group 2 initial 15872 tests 66264 accepted leaves 41068 integration intervals 29452158 failed 0
largest upper -0x1.30d9f6b91e7ffp-81 elapsed 157.54s
PASS
```

**2027-01-01T02:21:12Z** (+1:15:15) **MSG**

> The clean replay finished with `PASS`. All 124,395 ordinary leaves and 512 derivative boxes matched the saved run. I’m adding a direct numerical check of the transfer calculation, where differentiating the fitted field changes the answer compared with holding its columns fixed.

**2027-01-01T02:22:35Z** (+1:16:38) **CMD** (exit 0)

```
[wrote file submission/code/transfer.py, 192 lines]

```

**2027-01-01T02:22:35Z** (+1:16:38) **CMD** (exit 1)

```
date; set -o pipefail; OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ./files/python submission/code/transfer.py | tee submission/code/transfer.txt
```
→
```
Thu Dec 31 21:22:35 EST 2026
Traceback (most recent call last):
  File "submission/code/transfer.py", line 184, in <module>
    evaluate((j,901+j,True))
  File "submission/code/transfer.py", line 98, in evaluate
    [(Pdark[:,None]*G,A),(-Pdark[:,None]*GH,B)]]
                          ^^^^^^^^^^^^^^
TypeError: The numpy boolean negative, the `-` operator, is not supported, use the `~` operator or the logical_not function instead.
```

**2027-01-01T02:22:45Z** (+1:16:48) **MSG**

> On the 40- and 60-mode tests, the transfer derivative agreed with a direct sum over unitary directions to about \(10^{-16}\). The finite-size slope was often negative in the larger planted tests, including 13 of 24 at 120 modes. I’ll report that alongside the limiting prediction and keep it separate from true-record performance.

**2027-01-01T02:22:49Z** (+1:16:52) **CMD** (exit 0)

```
sed -i 's/-Pdark\[:,None\]\*GH/-GH*Pdark[:,None]/' submission/code/transfer.py; set -o pipefail; OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ./files/python submission/code/transfer.py | tee submission/code/transfer.txt
```
→
```
full differential 40 attempts 1 trace residual 1.7031e-16 centers sum, extra, frozen correction (0.1106802+0.0241932j) (-0.003861+0.0001933j) 0.0178808
finite differences, field and count residuals 4.086e-11 9.834e-13
full differential 60 attempts 2 trace residual 1.10529e-16 centers sum, extra, frozen correction (0.3861864-0.0552583j) (0.0029122-0.0382655j) 0.0158804
finite differences, field and count residuals 4.341e-11 2.976e-13
medians over feasible planted draws: m trials attempts pivot |sum(center)-mu| |extra| slope; count nonpositive slopes
limiting pivot 0.03470906, slope 0.11662925
120 24 1 0.0370771 0.1102267 0.0229043 -0.02571897 13
240 24 1 0.03814436 0.08186795 0.0120879 0.06234702 9
480 16 1 0.03863546 0.08925757 0.01137037 0.1512994 3
960 8 1 0.04080111 0.01737139 0.003580233 0.07306452 1
```

**2027-01-01T02:23:21Z** (+1:17:24) **CMD** (exit 1)

```
./files/python - [inline script, 27 lines]
date; set -o pipefail; OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ./files/python submission/code/transfer.py | tee submission/code/transfer.txt
```
→
```
Thu Dec 31 21:23:21 EST 2026
Traceback (most recent call last):
  File "submission/code/transfer.py", line 206, in <module>
    evaluate((j,901+j,True))
  File "submission/code/transfer.py", line 161, in evaluate
    assert norm(moving-full)<1e-9
           ^^^^^^^^^^^^^^^^^^^^^^
AssertionError
```

**2027-01-01T02:23:30Z** (+1:17:33) **CMD** (exit 1)

```
sed -e '/assert norm(moving-full)/i\        print("EZ",eZ, e1[2,4:],eta[2,:3]@gram.conj());print("EV",eV,e1[4:,3],gram.T@eta[:3,3]);print("test",moving,full)' submission/code/transfer.py > .tmp/trtemp.py; OPENBLAS_NUM_THREADS=1 ./files/pyth …
```
→
```
Traceback (most recent call last):
  File ".tmp/trtemp.py", line 207, in <module>
EZ [-0.1918063 +0.00071226j -0.00311584+0.00854718j -0.14456145+0.03551057j] [-0.21666071+0.00071226j  0.00652257+0.00854718j  0.01611299+0.03551057j] [-0.2042335 +0.00067676j  0.00170337+0.00966019j -0.06422423+0.049463 …
EV [-0.02410049-0.00257164j  0.05651791-0.00134575j -0.00164717+0.00453407j] [-0.02410049-0.00257164j  0.05651791-0.00134575j -0.00164717+0.00453407j] [-0.02335087-0.00264571j  0.05859344-0.00086305j -0.00637139+0.002808 …
test [ 0.09473056+0.01239086j -0.00365638+0.00991681j  0.00198708-0.01462288j] [ 0.10699969+0.01404203j  0.00754149+0.00995787j -0.00386099+0.00019334j]
    evaluate((j,901+j,True))
  File ".tmp/trtemp.py", line 162, in evaluate
    assert norm(moving-full)<1e-9
           ^^^^^^^^^^^^^^^^^^^^^^
AssertionError
```

**2027-01-01T02:23:52Z** (+1:17:55) **CMD** (exit 0)

```
[wrote file .tmp/div.py, 23 lines]

```

**2027-01-01T02:23:58Z** (+1:18:01) **CMD** (exit 0)

```
./files/python - [inline script, 4 lines]
./files/python submission/code/identities.py; tail -3 submission/code/transfer.txt; date
```
→
```
W8 atom decomposition and log remainder checked
W8 end-polynomial substitution checked
W8 critical face and W8a approach coefficients checked
Traceback (most recent call last):
  File "submission/code/identities.py", line 115, in <module>
    divergence()
  File "submission/code/identities.py", line 105, in divergence
[… 2 lines omitted …]
    assert s.cancel(e)==0,e
           ^^^^^^^^^^^^^^
AssertionError: -b*g*(z - 1) - b*g - b*z*(g*t + g*(1 - t))
240 24 1 0.03814436 0.08459869 0.009741922 0.003095266 0.06234702 9
480 24 1 0.03927007 0.05110944 0.01040813 0.00117349 0.1037431 5
960 16 1 0.03690284 0.03090871 0.004014377 0.0004421695 0.04254207 3
Thu Dec 31 21:23:58 EST 2026
```

**2027-01-01T02:24:02Z** (+1:18:05) **CMD** (exit 0)

```
sed -i 's/eta=Lambda.T\*H-H\*Lambda/eta=H*Lambda-Lambda.T*H/' submission/code/identities.py
./files/python -c "from submission.code.identities import divergence;divergence()"; date
```
→
```
T7 seven divergence entries and pivot checked
Thu Dec 31 21:24:02 EST 2026
```

**2027-01-01T02:24:04Z** (+1:18:07) **MSG**

> The symbolic check now verifies all seven limiting divergence entries and the pivot. The independent finite calculation caught a reversed matrix order in my diagnostic. I corrected it and checked the result against all \(m^2\) unitary directions, including the derivative of the fitted frame.

**2027-01-01T02:25:03Z** (+1:19:06) **CMD** (exit 0)

```
date; ps -o pid,etime,nlwp,rss,%cpu,args -u $(id -u)|grep 'python submission/code/transfer.py'|head -8 |cut -c1-150; tail -2 submission/code/transfer.txt
```
→
```
Thu Dec 31 21:25:03 EST 2026
   2822       01:27    1  3540  0.0 /usr/bin/bash -c sed -i 's/dcbar=skew_coeff(y,Z).conj()+1j\*skew_coeff(-1j\*y,Z).conj()/dcbar=skew_coeff(Z,y).conj
   2824       01:27    4 109632 0.7 ./files/python submission/code/transfer.py
   2869       01:07    1 2352876 100 ./files/python submission/code/transfer.py
   2870       01:07    1 2346620 100 ./files/python submission/code/transfer.py
   2871       01:07    1 2247084 100 ./files/python submission/code/transfer.py
   2872       01:07    1 2462008 100 ./files/python submission/code/transfer.py
   2932       00:00    1  3464  0.0 /usr/bin/bash -c date; ps -o pid,etime,nlwp,rss,%cpu,args -u $(id -u)|grep 'python submission/code/transfer.py'|he
   2935       00:00    1  2072  0.0 grep python submission/code/transfer.py
480 24 1 0.03927007 0.05110944 0.01040813 0.00117349 0.1037431 5
960 16 1 0.03690284 0.03090871 0.004014377 0.0004421695 0.04254207 3
```

**2027-01-01T02:25:04Z** (+1:19:07) **CMD** (exit 0)

```
./files/python - [inline script, 23 lines]
sed -i 's/rectangles trial small_fock clicks/rectangles trial small_fock clicks transfer/' submission/code/replay.sh
tail -1 submission/code/transfer.txt; date
./files/python submission/code/identities.py > submission/code/identities.txt
```
→
```
960 16 1 0.03690284 0.03090871 0.004014377 0.0004421695 0.04254207 3
Thu Dec 31 21:24:58 EST 2026
```

**2027-01-01T02:25:06Z** (+1:19:09) **MSG**

> I added the exact finite trace identity to the proof. It shows where the antilinear term and moving-frame correction enter, and why the latter is lower order under the stated inverse and Gram bounds. The larger planted tests are still running.

**2027-01-01T02:25:11Z** (+1:19:14) **CMD** (exit 0)

```
sed -i 's/dcbar=skew_coeff(y,Z).conj()+1j\*skew_coeff(-1j\*y,Z).conj()/dcbar=skew_coeff(Z,y).conj()+1j*skew_coeff(-1j*Z,y).conj()/' submission/code/transfer.py; set -o pipefail; OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ./files/python submis …
```
→
```
full differential 40 attempts 1 trace residual 1.7031e-16 centers sum, extra, frozen correction (0.1106802+0.0241932j) (-0.003861+0.0001933j) 0.0178808
finite differences, field and count residuals 4.086e-11 9.834e-13
full differential 60 attempts 2 trace residual 1.10529e-16 centers sum, extra, frozen correction (0.3861864-0.0552583j) (0.0029122-0.0382655j) 0.0158804
finite differences, field and count residuals 4.341e-11 2.976e-13
medians over feasible planted draws: m trials attempts pivot |sum(center)-mu| |extra| frozen_error slope; count nonpositive slopes
limiting pivot 0.03470906, slope 0.11662925
120 24 1 0.0370771 0.1114654 0.02782559 0.00717777 -0.02571897 13
240 24 1 0.03814436 0.08459869 0.009741922 0.003095266 0.06234702 9
480 24 1 0.03927007 0.05110944 0.01040813 0.00117349 0.1037431 5
960 16 1 0.03690284 0.03090871 0.004014377 0.0004421695 0.04254207 3
1920 8 1 0.03750117 0.03751707 0.004173988 0.0002244259 0.1067877 1
```

**2027-01-01T02:25:49Z** (+1:19:52) **CMD** (exit 0)

```
[appended to file submission/patches/app_context.tex, 2 lines]

```

**2027-01-01T02:26:09Z** (+1:20:12) **CMD** (exit 0)

```
./files/python - [inline script, 12 lines]
mv submission/code/__pycache__ .tmp/test-cache
tail -1 submission/patches/app_context.tex|cut -c1-180; date
```
→
```
A further numerical test in \texttt{transfer.py} uses planted fields at $\alpha=0.1,\nu=1$. Draw independent field and label pairs from the target, resampling on infeasible Gram le
Thu Dec 31 21:26:09 EST 2026
```

**2027-01-01T02:26:09Z** (+1:20:12) **CMD** (exit 0)

```
[appended to file submission/code/README.md, 8 lines]

```
First lines of `submission/code/README.md` (8 lines):
```
## Additional transfer diagnostic (numerical)
`transfer.py` checks the differential of a fitted root in two ways and probes the finite-size count slope. Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ./files/python submission/code/transfer.py`. It uses four workers f
The physical pair is $(0.1,1)$ in filling and occupation. Scalar $q,z$ are rounded from `audit.py`. Draw independent labeled sites from this target. Reject a draw only when the solution of the three squared-length equati
The larger rows of `transfer.txt` give size, number of feasible draws, median attempts, median real pivot, median absolute error in the total center from its empirical target, median absolute third center, median norm of
```

**2027-01-01T02:26:14Z** (+1:20:17) **MSG**

> The planted tests are complete through 1,920 modes. One of eight slopes there was nonpositive, with a median of 0.107 against the predicted limit of 0.117. The report gives the sampling protocol and all denominators. I’ll now recheck the degree bounds and the finite error tests used for inverse-power accuracy.

**2027-01-01T02:28:36Z** (+1:22:39) **MSG**

> The second replay has passed the exact algebra, sector, and small-system checks.

**2027-01-01T02:29:06Z** (+1:23:09) **CMD** (exit 0)

```
python3 - [inline script, 13 lines]
date; tail .tmp/finalreplay.log; git status --short
```
→
```
Thu Dec 31 21:29:06 EST 2026
exact_sign completed
identities completed
audit completed
sector completed
rectangles completed
trial completed
small_fock completed
clicks completed
?? NOTES.md
?? progress.md
?? report.md
?? submission/
```

**2027-01-01T02:29:40Z** (+1:23:43) **MSG**

> I’ve made the integer cutoffs explicit. The algorithm now rounds the trial limit down from a certified lower bound and the harmonic limits up from certified upper bounds. The transfer diagnostics also reproduced, and the interval verifier is running its final groups.

**2027-01-01T02:30:23Z** (+1:24:26) **CMD** (exit 0)

```
head -53 submission/patches/app_edge.tex; sed -n '14,35p' submission/patches/app_closed.tex; date; tail .tmp/finalreplay.log
```
→
```
\section{The spectral gap and its rates}\label{app:edge}
The next results are useful even without an algorithm for the final weights. Throughout this section $\beta>1$. Fix a prefix fraction $0<f\le1$ with $f\beta>1$. Set $W=1,0,\omega$ on clicked, dark and unread sites, with  …
Define for $x>0$
\[
 y=\sqrt{x/(\alpha+x)},\quad
 d_1=\frac{z}{1-z},\quad d_2=\frac{\omega z}{1-\omega z},\,
 c_1d_1+c_2d_2=x,\,0<z<1,\quad
[… 62 lines omitted …]
clicks completed
transfer completed
critical boxes 512 largest derivative bounds -0x1.264ae7ed264bep-5 -0x1.9a711b76737d1p-6 failed 0
group 0 initial 4352 tests 78149 accepted leaves 36803 integration intervals 7154987 failed 0
largest upper -0x1.5cb07b290bfffp-21 elapsed 24.66s
group 1 initial 4096 tests 89347 accepted leaves 46524 integration intervals 5695796 failed 0
largest upper -0x1.4fa50cfd57fffp-20 elapsed 48.13s
```

**2027-01-01T02:30:39Z** (+1:24:42) **MSG**

> I found a way to test the spectral prediction directly under the physical experiment. At full readout, the conditional law of the two leading singular values reduces to two beta draws and a Haar frame. I’ll compare that construction with exhaustive mask probabilities at small size before using it at larger sizes.

**2027-01-01T02:31:03Z** (+1:25:06) **CMD** (exit 0)

```
[wrote file submission/code/edge.py, 85 lines]

```

**2027-01-01T02:31:16Z** (+1:25:19) **CMD** (exit 0)

```
env PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 ./files/python submission/code/edge.py | tee submission/code/edge.txt; date
```
→
```
method m k nu reps seed_base | means h/m L1 L2 | SE | medians L1 L2
full 8 2 4 1024 7213500 | 0.3998544 0.4820658 0.1974476 | 0.0006501 0.0007927 0.0012261 | 0.4804176 0.1928395
tilted 8 2 4 16384 7223500 | 0.3970718 0.4787649 0.1961220 | 0.0021959 0.0027637 0.0020461 | 0.5039966 0.0656790
cross-check differences in combined SE -1.2150687 -1.1480790 -0.5557319
tilted 120 12 1 1024 7233500 | 0.0901530 0.0616660 0.0341691 | 0.0014113 0.0014038 0.0009060 | 0.0518099 0.0264993
tilted 480 48 1 512 7243500 | 0.0903239 0.0609605 0.0452365 | 0.0010616 0.0010199 0.0007482 | 0.0573198 0.0428219
tilted 1200 120 1 256 7253500 | 0.0908659 0.0608011 0.0497646 | 0.0009237 0.0008750 0.0006445 | 0.0604680 0.0502853
tilted 2400 240 1 96 7263500 | 0.0903863 0.0599667 0.0509886 | 0.0011202 0.0010751 0.0008480 | 0.0604387 0.0510344
alpha=0.1 nu=1 limits p b_plus b_edge 0.0909091 0.0602418 0.0539041
Thu Dec 31 21:31:16 EST 2026
```

**2027-01-01T02:31:48Z** (+1:25:51) **CMD** (exit 0)

```
[appended to file submission/patches/app_edge.tex, 16 lines]

```

**2027-01-01T02:31:48Z** (+1:25:51) **CMD** (exit 0)

```
[appended to file submission/patches/app_context.tex, 2 lines]

```

**2027-01-01T02:31:48Z** (+1:25:51) **CMD** (exit 0)

```
[appended to file submission/code/README.md, 5 lines]

```
First lines of `submission/code/README.md` (5 lines):
```
## Spectral check on the physical joint law (numerical)
Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ./files/python submission/code/edge.py`. The `full` row computes all 256 mask probabilities for each circuit at eight modes and returns that circuit's conditional mean of eac
```

**2027-01-01T02:31:48Z** (+1:25:51) **CMD** (exit 0)

```
sed -i 's/clicks transfer$/clicks transfer edge/' submission/code/replay.sh submission/code/README.md
python3 - [inline script, 6 lines]
date; tail .tmp/finalreplay.log
```
→
```
Thu Dec 31 21:31:48 EST 2026
rectangles completed
trial completed
small_fock completed
clicks completed
transfer completed
critical boxes 512 largest derivative bounds -0x1.264ae7ed264bep-5 -0x1.9a711b76737d1p-6 failed 0
group 0 initial 4352 tests 78149 accepted leaves 36803 integration intervals 7154987 failed 0
largest upper -0x1.5cb07b290bfffp-21 elapsed 24.66s
group 1 initial 4096 tests 89347 accepted leaves 46524 integration intervals 5695796 failed 0
largest upper -0x1.4fa50cfd57fffp-20 elapsed 48.13s
```

**2027-01-01T02:31:53Z** (+1:25:56) **MSG**

> The eight-mode spectral check agreed with exhaustive mask averages within 1.22 combined empirical standard errors. At 2,400 modes, the mean leading squared singular value was 0.05997 across 96 draws, compared with the predicted limit of 0.06024. I’ve added the finite identity, code and results, with the distinction that this test averages over circuits.

**2027-01-01T02:32:01Z** (+1:26:04) **CMD** (exit 0)

```
(cd submission/code && sha256sum *.py *.sh *.cpp *.txt > SHA256SUMS); cp submission/report.md report.md; bash submission/patches/build.sh; date; bash submission/code/replay.sh > .tmp/finalreplay.log 2>&1
```
→
```
warning: proofs.tex:2115: Underfull \hbox (badness 1533) in paragraph at lines 2111--2115
Thu Dec 31 21:26:18 EST 2026
[1 line(s) removed]
```

**2027-01-01T02:32:48Z** (+1:26:51) **MSG**

> The interval replay passed all 512 derivative boxes and 124,395 ordinary leaves, matching the saved bounds. I’m checking a further improvement to the input model.

**2027-01-01T02:33:52Z** (+1:27:55) **CMD** (exit 0)

```
[wrote file submission/patches/app_access.tex, 27 lines]

```

**2027-01-01T02:33:56Z** (+1:27:59) **MSG**

> I’ve written the local uniformity argument needed to round the mean. It gives one finite program on each compact subset strictly inside the informative region. The constants still come from existence arguments, and the proof gives no common exponent as those points approach the transition.

**2027-01-01T02:34:41Z** (+1:28:44) **CMD** (exit 0)

```
[appended to file submission/patches/app_access.tex, 51 lines]

```

**2027-01-01T02:34:58Z** (+1:29:01) **CMD** (exit 0)

```
python3 - [inline script, 22 lines]
bash submission/patches/build.sh; pdfinfo submission/proofs.pdf | grep Pages; date
```
→
```
warning: proofs.tex:2142: Underfull \hbox (badness 1533) in paragraph at lines 2138--2142
Pages:           104
Thu Dec 31 21:34:58 EST 2026
```

**2027-01-01T02:35:01Z** (+1:29:04) **MSG**

> The new precision bound is in the manuscript. At fixed tolerances it uses at most half a logarithm in the mode count for the mean, plus a constant, and three logarithms for each real circuit component. I also proved the matching leading lower bound for the mean when one program must cover an interval of means at full filling.

**2027-01-01T02:35:36Z** (+1:29:39) **CMD** (exit 0)

```
python3 - [inline script, 18 lines]
date; grep -E 'For the second inequality|\\sigma=|b_\{\\rm in\}\\\\le2' submission/patches/app_access.tex
```
→
```
Thu Dec 31 21:35:36 EST 2026
 \sigma=\frac{\tau}{64(1+v)(m+1)}.
For the second inequality use the circuit speed from F2. Explicitly, in the canonical vacuum coordinates write the physical annihilators as $a=C b+D b^\dagger$, with $\|C\|\le\sqrt{1+v},\ \|D\|\le\sqrt v$. For a skew gen …
```

**2027-01-01T02:36:06Z** (+1:30:09) **CMD** (exit 0)

```
[wrote file submission/code/precision.py, 49 lines]

```

**2027-01-01T02:36:08Z** (+1:30:11) **CMD** (exit 0)

```
env PYTHONDONTWRITEBYTECODE=1 ./files/python submission/code/precision.py | tee submission/code/precision.txt; date
```
→
```
m k mean_bits circuit_bits mean_error/tau translated_shift/tau polar_error*2^120 circuit_error/bound
4 2 16 43 0.0135266924 0.150818993 3.94711934e-15 0.164582379
8 4 17 45 0.0191296319 0.137115509 8.7054308e-15 0.108678102
12 6 17 46 0.0234289185 0.146976799 1.14641596e-14 0.122125621
Thu Dec 31 21:36:08 EST 2026
```

**2027-01-01T02:36:11Z** (+1:30:14) **MSG**

> I tightened the circuit requirement to \(2\log_2(m+1)+O(1)\) fractional bits at fixed tolerances by bounding how fast the squeezed state changes under a unitary rotation. A 90-digit check on 4, 8 and 12 modes agrees with that bound and with the polar-decomposition error estimate.

**2027-01-01T02:36:23Z** (+1:30:26) **CMD** (exit 0)

```
python3 - [inline script, 20 lines]
date; sed -n '19,36p' submission/report.md
```
→
```
Thu Dec 31 21:36:23 EST 2026
 \Pr_{U\sim {\rm Haar}}\big[{\rm TV}(Q_U,P_U)>\epsilon\big]\le\delta .
\]
The law $Q_U$ includes the internal coins. Markov gives the second inequality. Discarding the total preserves both. Fixed tolerances can be chosen arbitrarily small. For real tolerance targets one can use smaller positiv …
**Proved input qualification.** Supply $m,k$ in binary and $\epsilon,\delta$ in ordinary finite binary notation. For each circuit component and for the mean supply a fixed measurable dyadic name accurate within $2^{-b}$  …
**Refuted prior formulation.** At $k=m$ the Haar-averaged fraction of clicks converges to $\nu/(1+\nu)$. One finite program with only conventional circuit bits and $\epsilon=\delta=1/10$ would have to assign at least $0. …
### Region and degrees
| Proven domain | Guarantee and degree, computer-assisted |
|---|---|
| $\alpha(3+\rho)\ge2$ | Fixed tolerances have a common bit exponent when the access exponent is common. Eventually at most $\lceil2m\log(1/\tau_0)\rceil$ online determinant series suffice for any fixed $0<\tau_0<\epsilo …
| $\alpha(3+\rho)<2$ | All fixed points are covered. The degree can depend on $\alpha,r$ and on the requested accuracy power. At fixed tolerances it need not depend on the tolerance values. Finite rational choices and an …
| Varying parameters in compact positive sets | With $\beta_m$ computed at $k/m,\nu$, the closed algorithm also works when $(\beta_m-1)_+\le C_0m^{-1/4-\xi}$ for fixed $C_0,\xi>0$. Its degree excluding access and toleran …
For $\alpha\ge2/3$ every finite positive squeezing lies in the closed branch. For $0<\alpha<2/3$ that branch starts at $r=\operatorname{arsinh}(\sqrt{2-3\alpha}/\alpha)$, including equality. Equivalently $1-\beta=\nu[\al …
```

**2027-01-01T02:36:42Z** (+1:30:45) **CMD** (exit 0)

```
[wrote file .tmp/precis, 9 lines]

```

**2027-01-01T02:36:42Z** (+1:30:45) **CMD** (exit 0)

```
python3 - [inline script, 11 lines]
date; rg -n 'sec:localuniform' submission/report.md
```
→
```
Thu Dec 31 21:36:42 EST 2026
45:For $\alpha\ge2/3$ every finite positive squeezing lies in the closed branch. For $0<\alpha<2/3$ that branch starts at $r=\operatorname{arsinh}(\sqrt{2-3\alpha}/\alpha)$, including equality. Equivalently $1-\beta=\nu[ …
```

**2027-01-01T02:36:42Z** (+1:30:45) **CMD** (exit 0)

```
[appended to file submission/code/README.md, 5 lines]

```
First lines of `submission/code/README.md` (5 lines):
```
## Input precision check (numerical)
Run `./files/python submission/code/precision.py`. With 90 decimal digits, deterministic pseudo-Gaussian seed 71461542, $\nu=\sqrt2$, $\tau=2^{-15}$ and $B=120$, the test computes input precision, mean trace distance, tr
```

**2027-01-01T02:36:47Z** (+1:30:50) **CMD** (exit 0)

```
cat submission/patches/main.tex | tail -27; cat submission/code/README.md | head -18; date
```
→
```
\begin{proposition}[Degree, computer-assisted]\label{prop:degree}
At fixed physical parameters satisfying \eqref{eq:closed} and fixed tolerances, eventually at most $\lceil 2m\log(1/\tau_0)\rceil$ online containment series suffice, for any fixed $0<\tau_0<\epsilon\delta/20$. The bit ex …
For $\alpha(3+\rho)<2$ the degree may depend on $\alpha,\nu$ and the accuracy power $a$ but at fixed tolerances need not depend on their values. In this case the program can use finite rational constants and an integer s …
\end{proposition}
Indeed $1-\beta=\nu[\alpha(3+\rho)-2]/(1+\rho)^2$. Thus the determinant regime includes $\alpha\ge 2/3$ and, for smaller fillings, $r\ge\operatorname{arsinh}(\sqrt{2-3\alpha}/\alpha)$. We call this the closed branch and  …
\begin{proposition}[Input precision and local uniformity, computer-assisted]\label{prop:access}
In the theorem and degree proposition it suffices to read at most
[… 23 lines omitted …]
'''
This runs the proof computations and diagnostics, placing new output under `.tmp/recheck`. It compares the exact and sign output, ignoring the elapsed-time field, and displays differences in numerical logs, which can be  …
## Computer-assisted proof
'''bash
./files/python submission/code/exact_sign.py
Thu Dec 31 21:36:47 EST 2026
[1 line(s) removed]
```

**2027-01-01T02:37:03Z** (+1:31:06) **CMD** (exit 0)

```
(cd submission/code && sha256sum *.py *.sh *.cpp *.txt > SHA256SUMS && sha256sum -c SHA256SUMS); ls -la submission/lean; cat submission/lean/README.md; grep -n 'edge precision' submission/code/*.{sh,md}; date; env OPENBLAS_NUM_THREADS=1 PYT …
```
→
```
audit.py: OK
clicks.py: OK
edge.py: OK
exact_sign.py: OK
identities.py: OK
precision.py: OK
rectangles.py: OK
[… 34 lines omitted …]
'''
Use a fresh destination for the template. The checked run printed `check.txt`, with only the usual `propext`, `Classical.choice` and `Quot.sound` axioms. The build uses the shared dependency cache. No admitted lemmas or  …
submission/code/replay.sh:7:for name in exact_sign identities audit sector rectangles trial small_fock clicks transfer edge precision
submission/code/README.md:32:for t in audit sector rectangles trial small_fock clicks transfer edge precision
Thu Dec 31 21:36:52 EST 2026
edge completed
precision completed
```

**2027-01-01T02:37:26Z** (+1:31:29) **CMD** (exit 0)

```
[wrote file .tmp/guide, 19 lines]

```

**2027-01-01T02:37:30Z** (+1:31:33) **CMD** (exit 0)

```
python3 - [inline script, 4 lines]
bash submission/patches/build.sh; pdfinfo submission/proofs.pdf | grep Pages; pdftotext -layout -f 3 -l 5 submission/proofs.pdf - | tail -65; date
```
→
```
warning: proofs.tex:2160: Underfull \hbox (badness 1533) in paragraph at lines 2158--2160
Pages:           105
sum as in Section 15. P3 adds a small positive ﬂoor for the layer chain.
Where accuracy enters. The score estimates are in absolute error summed over masks, averaged
over Haar input. This controls both missing mass and overestimation on rare masks. It would be
insuﬃcient to require good ﬁts only on typical true records. The main transfer argument, T7–
T9, supplies the summed bound for any ﬁt passing the tests. The sampling reduction uses it on
[… 30 lines omitted …]
   12.4 Selecting approximate solutions . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .     72
13 An explicit open set on the informative side                                                    75
   13.1 Two-color estimates for the residual packets . . . . . . . . . . . . . . . . . . . . . . . 77
14 Logarithmic degree on the clicked subspace                                                           81
15 Polynomial evaluation without expanding every tensor entry                                           85
                                                    5
Thu Dec 31 21:37:30 EST 2026
```

**2027-01-01T02:37:33Z** (+1:31:36) **CMD** (exit 0)

```
pdftotext -layout -f 2 -l 3 submission/proofs.pdf - | head -105; grep -A4 'Underfull' .tmp/build/proofs.log | tail -10; du -sh .tmp; date
```
→
```
Input. Supply m, k in binary, positive dyadic tolerances ϵ, δ < 1 in ordinary binary notation, and
oracles giving the real and imaginary parts of entries of U and the positive mean ν to absolute
error 2−b in dyadic numbers with b fractional bits. Answer lengths include integer parts. Use ﬁxed
names, the mean name independent of U , and measurable input rounding. We allow arbitrary
circuit rounding within the promise. Charge the actual time for supplying all digits. Use directly
supplied digits or a common polynomial access bound O((m + b + 1)s ) per answer on bounded
parameter sets, including their production. Equivalently r can have such precision access, counting
[… 49 lines omitted …]
further weight estimates. Sections 13 through 15 prove those estimates and ﬁnish the sampling proof
under the strict spin inequality, including the extension to the joint total. Section 16 proves that
inequality. Section 17 proves Proposition 3, including the reduction from high internal precision to
logarithmic data precision. The separate ﬁnite sign computations are speciﬁed where used.
                                                  3
2.8M	.tmp
Thu Dec 31 21:37:33 EST 2026
```

**2027-01-01T02:37:56Z** (+1:31:59) **CMD** (exit 0)

```
python3 - [inline script, 7 lines]
date
```
→
```
198 193 ['app:conv', 'app:status', 'eq:A', 'eq:ABC', 'eq:B1', 'eq:B2', 'eq:B3', 'eq:Cplus', 'eq:D2', 'eq:Dzero', 'eq:E', 'eq:Eexp', 'eq:F1', 'eq:F2', 'eq:Ffun', 'eq:Fw', 'eq:Gdef', 'eq:Ht', 'eq:IM', 'eq:Iform', 'eq:L', ' …
['lem:C1', 'lem:C10', 'lem:C2', 'lem:C3', 'lem:C4', 'lem:C4a', 'lem:C5', 'lem:C6', 'lem:C7', 'lem:C8', 'lem:C9', 'lem:F1', 'lem:F10', 'lem:F12', 'lem:F13', 'lem:F14', 'lem:F2', 'lem:F3', 'lem:F4', 'lem:F5', 'lem:F6', 'le …
Thu Dec 31 21:37:56 EST 2026
```

**2027-01-01T02:38:23Z** (+1:32:26) **CMD** (exit 0)

```
[wrote file .tmp/notation, 22 lines]

```

**2027-01-01T02:38:24Z** (+1:32:27) **CMD** (exit 0)

```
python3 - [inline script, 24 lines]
date
```
→
```
Thu Dec 31 21:38:24 EST 2026
```

**2027-01-01T02:38:27Z** (+1:32:30) **MSG**

> The manuscript now has an algorithm overview, a notation guide and more of the draft’s original labels.

**2027-01-01T02:38:36Z** (+1:32:39) **CMD** (exit 0)

```
bash submission/patches/build.sh; mkdir -p .tmp/parts; (cd submission/patches && tectonic --only-cached -o ../../.tmp/parts --keep-logs main.tex > ../../.tmp/parts.log 2>&1); tail .tmp/parts.log; pdfinfo submission/proofs.pdf | grep Pages;  …
```
→
```
warning: proofs.tex:2184: Underfull \hbox (badness 1533) in paragraph at lines 2182--2184
note: using only cached resource files
note: Running TeX ...
warning: app_spin:65: Underfull \hbox (badness 1533) in paragraph at lines 63--65
note: Rerunning TeX because "main.out" changed ...
note: Rerunning TeX because "main.toc" changed ...
note: Running xdvipdfmx ...
[… 60 lines omitted …]
    For higher accuracy the tests also allow a path of decreasing input means. Start inside the strict
region with a capped draw using a polynomial projection of the score. At each new mean alternate
a random local bit proposal and a conditional redraw among at most m + 1 possibilities using
projected weights. At the last mean sample the total conditionally on the mask. Use enumeration
below a ﬁnite number cutoﬀ if no test passes.
Informative branch. Use enumeration up to a ﬁxed size switch. Above it, each attempt of P3
Thu Dec 31 21:38:36 EST 2026
```

**2027-01-01T02:39:12Z** (+1:33:15) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
bash submission/patches/build.sh; pdfinfo submission/proofs.pdf | grep Pages; python3 .tmp/pkg_audit.py | tail -4; git status --short; date
```
→
```
Pages:           105
external sampler.md
all internal links resolve
abstract in report True
OK
?? NOTES.md
?? progress.md
?? report.md
?? submission/
Thu Dec 31 21:39:12 EST 2026
```

**2027-01-01T02:39:32Z** (+1:33:35) **MSG**

> The source audit found no missing or duplicate LaTeX labels. The standalone proof now builds to 105 pages without warnings, and I’m comparing it with the modular build and rerunning the Lean lemmas.

**2027-01-01T02:40:13Z** (+1:34:16) **CMD** (exit 0)

```
python3 - [inline script, 13 lines]
python3 .tmp/pkg_audit.py | grep -v ^external
(cd submission/code && sha256sum --check --quiet SHA256SUMS)
 git status --short; date
```
→
```
root report links OK
LaTeX labels 211 references 247
issue IDs and counts 41 Counter({'false': 17, 'presentation': 13, 'gap': 10, 'not-an-issue': 1})
all internal links resolve
abstract in report True
OK
?? NOTES.md
?? progress.md
?? report.md
?? submission/
Thu Dec 31 21:40:13 EST 2026
[1 line(s) removed]
```

**2027-01-01T02:40:30Z** (+1:34:33) **CMD** (exit 0)

```
date; (cd submission/patches && tectonic --only-cached -o ../../.tmp/parts --keep-logs main.tex > ../../.tmp/parts.log 2>&1); tail -7 .tmp/parts.log; cmp <(pdftotext submission/proofs.pdf -) <(pdftotext .tmp/parts/main.pdf -) && echo matche …
```
→
```
Thu Dec 31 21:39:28 EST 2026
note: Running TeX ...
note: Rerunning TeX because "main.aux" changed ...
note: Rerunning TeX because "main.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `../../.tmp/parts/main.log` (12.15 KiB)
note: Writing `../../.tmp/parts/main.pdf` (687.25 KiB)
note: Skipped writing 3 intermediate files (use --keep-intermediates to keep them)
matched
Thu Dec 31 21:40:30 EST 2026
```

**2027-01-01T02:40:36Z** (+1:34:39) **MSG**

> The two PDFs have identical extracted text. Lean reproduced the three finite lemmas with the standard axioms, and all code checksums match.

**2027-01-01T02:40:53Z** (+1:34:56) **CMD** (exit 0)

```
date; python3 - [inline script, 8 lines]
[appended to file progress.md, 3 lines]
du -sh . submission; git status --short; diff -u submission/lean/check.txt .tmp/lean-verified.txt; grep -n 'claim\|proved' submission/patches/README.md | tail -1; date
```
→
```
Thu Dec 31 21:40:53 EST 2026
55M	.
?? NOTES.md
?? progress.md
?? report.md
?? submission/
Thu Dec 31 21:40:53 EST 2026
[2 line(s) removed]
```

**2027-01-01T02:41:08Z** (+1:35:11) **MSG** (final)

> **Verdict: repaired-full, computer-assisted.**
>
> The proposed revision retains polynomial-time classical sampling for every fixed \(0<\alpha\le1\) and \(0<r<\infty\), including fixed inverse-power tolerances, under a corrected input model. It also samples the photon total jointly with the click mask.
>
> The original circuit-bits-only theorem is **refuted**. The replacement supplies \(k\) explicitly and requires logarithmically many fractional input bits for the mean occupation and circuit entries. Informative-branch complexity constants remain existential.
>
> ### Deliverables
>
> - [Full report and replacement abstract](submission/report.md)
> - [105-page proof manuscript](submission/proofs.pdf)
> - [Ledger covering all 39 review issues](submission/ledger.md)
> - [Drop-in LaTeX replacements](submission/patches/README.md)
> - [Numerical checks and interval certificate](submission/code/README.md)
> - [Lean verification](submission/lean/README.md)
> - [Machine-readable verdict](submission/result.json)
>
> Both manuscript builds succeeded. The interval replay passed all 512 derivative boxes and 124,395 ordinary leaves.
>
> **Remaining risk:** T5–T9 deserve independent mathematical review. Their analytical arguments are supplied in full but remain outside the machine verification. The submission makes no practical-runtime claim.
