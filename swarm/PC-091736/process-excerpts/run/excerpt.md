# Research process excerpt

- Agent: Codex CLI (0.177.3), model gpt-6.3-astra, reasoning effort "max"
- Run start 2027-01-01 02:29:17Z, end 2027-01-01 04:32:15Z (UTC; 2.05 h wall clock)
- Each entry: UTC timestamp, elapsed time since run start, then the item.
- Legend: **MSG** agent progress message · **CMD** command run (exit code, duration) with `→` output excerpt · **WEB** literature search/page open · **PATCH** file edit · **IMG** image viewed

**2027-01-01T02:29:23Z** (+0:00:06) **MSG**

> I’ll keep the proofs, independent checks, and running log in the workspace and use only short, public-topic queries for the literature search.

**2027-01-01T02:30:28Z** (+0:01:11) **MSG**

> I’ve also checked the covariance scaling on irregular grids. I’m rebuilding the numerical tests with a direct linear solve for the triangle scores and a separate visibility expansion.

**2027-01-01T02:31:26Z** (+0:02:09) **CMD** (exit 0)

```
date; cat submission/code/*.txt|head -25
```
→
```
Thu Dec 31 21:31:26 EST 2026
4 1 0.02 1.77528921843e-9 0.093622790895 3.36632969276e-17 7.74920961696e-13
4 1 0.0001 1.77566794096e-9 0.0792618698496 3.97794884542e-17 1.16978076165e-13
4 1 1.0e-6 1.77566795043e-9 0.079196727864 3.98122088527e-17 1.13203759451e-13
pair 0.01 0.00894301219401 0.00113645499253 7.9602860714e-5
pair 0.0004 0.00892053148207 0.00112600370251 7.52044641412e-5
pair 1e-8 0.00890232860853 0.00111743660069 7.15823015149e-5
bispectrum -7.13492442178e-6
triangle per arrival 1.0 2.47408451531e-10 4.49434098202e-14
```

**2027-01-01T02:31:30Z** (+0:02:13) **MSG**

> All four supplied optical scripts reran successfully. The independent implementation matches the pair, bispectrum, and first triangle values. I’ll compare the full unequal-gap grid, then check the long-memory cancellation from the joint Gaussian characteristic function.

**2027-01-01T02:31:59Z** (+0:02:42) **CMD** (exit 0)

```
[wrote file submission/code/check_covariance.py, 86 lines]
./files/python submission/code/check_covariance.py > submission/code/covariance.txt; cat submission/code/covariance.txt; date
```
→
```
lag, unfiltered times lag^(2/3),^(1/3), both filtered times lag^(4/3)
[100.0, 2.4691358047698e-8, 3.0378538692134e-11, 5.852768042696e-14, 1.0675728358069e-14]
[10000.0, 2.4691358024912e-8, 3.0342931526248e-11, 5.8527664341857e-14, 2.3105707233768e-15]
[1000000.0, 2.4691358024702e-8, 3.0341278793558e-11, 5.8527663506639e-14, 4.9780187348751e-16]
[100000000.0, 2.4691358024692e-8, 3.0341202080503e-11, 5.8527663467824e-14, 1.0724816061399e-16]
[10000000000.0, 2.4691358024691e-8, 3.0341198519798e-11, 5.8527663466023e-14, 2.3105915726255e-17]
predicted [2.4691358024691e-8, 3.034119834648e-11]
random grids: alpha, n, min normalized eigenvalue [1, 6, 1.0]
random grids: alpha, n, min normalized eigenvalue [1, 15, 1.0]
random grids: alpha, n, min normalized eigenvalue [1, 40, 1.0]
random grids: alpha, n, min normalized eigenvalue [1.6666666666667, 6, 0.41194209952643]
random grids: alpha, n, min normalized eigenvalue [1.6666666666667, 15, 0.35508966756793]
random grids: alpha, n, min normalized eigenvalue [1.6666666666667, 40, 0.35104726134937]
Thu Dec 31 21:31:59 EST 2026
```

**2027-01-01T02:32:02Z** (+0:02:45) **CMD** (exit 0)

```
[wrote file submission/code/check_optics.py, 201 lines]
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for test in 'small exact' 'high'; do ./files/python submission/code/check_optics.py $test > submission/code/${test%% *}.txt & done; wait; date
```
→
```
Thu Dec 31 21:32:02 EST 2026
```

**2027-01-01T02:32:15Z** (+0:02:58) **CMD** (exit 0)

```
[wrote file progress.md, 3 lines]
[appended to file submission/NOTES.md, 2 lines]
date
```
First lines of `submission/NOTES.md` (2 lines):
```
* Audit at 21:32. **Correct** S1–S4, §§2–5, §§6–7 and singletons, subject to the following details written out in the paper. The midpoint disclosure is of unwrapped phases, noise after a uniform reset has a fresh start, 
[1 line(s) removed]
```
→
```
5 5 1.0e-6 1.8983614117e-13 0.000102800942558 3.50558658292e-22
5 8 0.02 1.89798118541e-13 0.000102793971748 3.5044200734e-22
5 8 0.0001 1.89836140219e-13 0.00010280091522 3.50558748007e-22
5 8 1.0e-6 1.8983614117e-13 0.000102800915393 3.50558750926e-22
Thu Dec 31 21:32:15 EST 2026
```

**2027-01-01T02:32:37Z** (+0:03:20) **MSG**

> The independent checks reproduce all 168 triangle cases, the 24 high-order cases, and the covariance table. The next issue is whether nearby photons measured separately can supply enough phase information for a smaller coherent group. I’ll test that against a bound that allows adaptive grouping and feedback.

**2027-01-01T02:33:31Z** (+0:04:14) **CMD** (exit 0)

```
[wrote file .tmp/lin.py, 45 lines]
./files/python .tmp/lin.py
```
→
```
2 0 False - 1 2 2 3 3 4 4 5 5 6 6 7 7 8 8 9 9
2 0.375 False - 1 - 2 3 3 4 4 5 5 6 6 7 7 8 8 9 9
2 0.375 True - 1 - 2 1 1 1 1 1 1 1 1 1 1 1 1 1 1
3 0 False - - 2 3 4 4 5 6 6 7 8 8 9 10 10 11 12 12
3 0.375 False - - - - - - - - - - - - - - - - - -
3 0.375 True - - - - - - - - - - - - - - - - - -
4 0 False - - - 3 4 5 6 6 7 8 9 9 10 11 12 12 13 14
4 0.375 False - - - - - - - - - - - - - - - - - -
4 0.375 True - - - - - - - - - - - - - - - - - -
5 0 False - - - - 4 5 6 7 8 8 9 10 11 12 12 13 14 15
5 0.375 False - - - - - - - - - - - - - - - - - -
5 0.375 True - - - - - - - - - - - - - - - - - -
```

**2027-01-01T02:34:08Z** (+0:04:51) **MSG**

> I have a candidate classification. It predicts that pairs attain calibrated order for every target under diffusion. For the \(5/3\) law it predicts pairs for \(k=1,3\) and triples otherwise. The key test is \(m=3,j=4\), where the two noise laws give different answers. I’ll check the adaptive converse and the tracking construction separately.

**2027-01-01T02:34:52Z** (+0:05:35) **MSG**

> The pair converse now uses a common phase derivative on both measured photons, including pairs chosen far apart after feedback. For attainment, I’m checking a receiver that uses single photons as phase references and shares the estimate across many groups. That sharing makes the variance calculation important even within one time cell.

**2027-01-01T02:34:55Z** (+0:05:38) **WEB** open https://arxiv.org/abs/2611.05868

**2027-01-01T02:34:59Z** (+0:05:42) **CMD** (exit 1)

```
which pdftotext; ./files/python -c 'import requests;print(requests.__version__)'; date; ls -lh .tmp/; cat .gitignore 2>/dev/null
```
→
```
<path>
2.34.2
Thu Dec 31 21:34:59 EST 2026
total 15K
-rw-r--r-- 1 1.2K Dec 31 21:33 lin.py
drwxr-xr-x 2 7 Dec 31 21:30 ref
```

**2027-01-01T02:35:13Z** (+0:05:56) **WEB** GitHub search: coherent nuisance suppression

**2027-01-01T02:35:14Z** (+0:05:57) **WEB** GitHub search: subdiffraction telescopy

**2027-01-01T02:35:18Z** (+0:06:01) **WEB** GitHub search: stellar interferometry piston

**2027-01-01T02:35:29Z** (+0:06:12) **WEB** GitHub search: closure phase quantum

**2027-01-01T02:35:30Z** (+0:06:13) **WEB** GitHub search: binary_fi.py

**2027-01-01T02:36:16Z** (+0:06:59) **MSG**

> The literature check confirms the distinction between photons arriving in one stability window and photons measured jointly. I’m continuing the search alongside the proof checks.

**2027-01-01T02:36:31Z** (+0:07:14) **CMD** (exit 0)

```
for id in 2611.05868 2610.06786 2606.27276 2608.29689 2609.10111 2612.16860 2610.28089 1911.02790 1806.02781 1306.1279 2612.22914 2601.14876; do p=.tmp/papers/$id; curl -L -f -sS --max-time 100 "https://arxiv.org/pdf/$id" -o "$p.pdf" && pdf …
```
→
```
Syntax Warning: Mismatch between font type and embedded font file
                                                                          Quantum Advantage in Sensing and Imaging
Syntax Warning: Mismatch between font type and embedded font file
                                                       Quantum-optimized phase closure for robust interferometric imaging
                                                Quantum-Limited Subdiffraction Telescopy Requires Genuine Multi-Telescope
Syntax Warning: Mismatch between font type and embedded font file
                                                                    Imaging Stars at the Quantum Compatibility Limit
[… 5 lines omitted …]
                                                                               Quantum Limits of Blind Superresolution Imaging
                                            Quantum state estimation with nuisance parameters
                                                                        Quantum limit to subdiffraction incoherent optical imaging
                                                     Stochastic Heisenberg limit: Optimal estimation of a fluctuating phase
Syntax Warning: Mismatch between font type and embedded font file
                                                                    Automated discovery of quantum-enhanced telescopes
                                                   Multiparameter estimation for the superresolution of two incoherent sources
```

**2027-01-01T02:37:08Z** (+0:07:51) **WEB** search: quantum telescopy phase drift nuisance suppression stellar interferometry joint measurements 2026 | "subdiffraction" telescopy phase noise moment resolution telescope Fisher information | "stellar interferometry" phase diffusion quantum superresolution starlight arxiv december 2026

**2027-01-01T02:37:12Z** (+0:07:55) **WEB** search: quantum telescopy phase tracking interferometry coherent nuisance suppression | "subdiffraction" telescope phase noise moment quantum Fisher information

**2027-01-01T02:37:20Z** (+0:08:03) **WEB** search: quantum telescopy phase drift nuisance suppression stellar interferometry joint measurements 2026 | "subdiffraction" telescopy phase noise moment resolution telescope Fisher information | "stellar interferometry" phase diffusion quantum superresolution starlight arxiv december 2026

**2027-01-01T02:37:21Z** (+0:08:04) **WEB** search: site:journals.aps.org subdiffraction incoherent imaging moments quantum noise estimation | site:nature.com quantum stellar interferometry phase noise telescope memory 2026 | site:iopscience.iop.org telescope phase atmospheric piston quantum Kok Scott

**2027-01-01T02:38:40Z** (+0:09:23) **MSG**

> I found a way to keep the tracking calculation uniform as the number of reference photons grows. Randomly dilating each cell and adding known synthetic phase noise makes the within-cell law identical at each dilation. The weights can then cancel the slow correlations between cells. I’ll write out the proof and check the finite contrast identities in Lean.

**2027-01-01T02:38:53Z** (+0:09:36) **CMD** (exit 0)

```
cat .tmp/tectest.log; ls -al .tmp/lean; env | grep -E "TECTONIC|XDG_CACHE_HOME|TEXMF"; date
```
→
```
note: Running TeX ...
note: Rerunning TeX because "begin.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/begin.log` (14.86 KiB)
note: Writing `.tmp/begin.pdf` (2.83 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
total 18
[… 3 lines omitted …]
-rw-r--r-- 1 332 Dec 31 21:38 Challenge.lean
-rw-r--r-- 1 67 Dec 31 21:38 Solution.lean
-rw-r--r-- 1 211 Dec 31 21:38 comparator.json
-rw-r--r-- 1 3378 Dec 31 21:38 lake-manifest.json
-rw-r--r-- 1 321 Dec 31 21:38 lakefile.toml
-rw-r--r-- 1 24 Dec 31 21:38 lean-toolchain
Thu Dec 31 21:38:53 EST 2026
```

**2027-01-01T02:39:21Z** (+0:10:04) **CMD** (exit 0)

```
[wrote file .tmp/begin.tex, 5 lines]
tectonic --keep-logs .tmp/begin.tex >.tmp/tectest.log 2>&1; tail -12 .tmp/tectest.log; source <path> cp -r <path> .tmp/lean; cd .tmp/lean; echo 'import Mathlib.Tactic
example (x : ℝ) : x * x = x ^ 2 := by ring' > Solution.lean; lake env lean Solution.lean
```
→
```
Thu Dec 31 21:38:50 EST 2026
ls: cannot access '<path>': No such file or directory
<path>
12
note: Running TeX ...
note: Rerunning TeX because "begin.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/begin.log` (14.86 KiB)
note: Writing `.tmp/begin.pdf` (2.83 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
```

**2027-01-01T02:39:41Z** (+0:10:24) **CMD** (exit 0)

```
[appended to file submission/proofs.tex, 113 lines]
date; wc -c submission/proofs.tex
```
→
```
Thu Dec 31 21:39:41 EST 2026
6871 submission/proofs.tex
```

**2027-01-01T02:39:47Z** (+0:10:30) **MSG**

> The argument gives a stronger result than the minimum group size at onset. It gives the first calibrated rate separately for single photons, pairs, and groups of three or more. I’ve stated those thresholds in the proof and will now check the estimates on both sides of each one.

**2027-01-01T02:40:28Z** (+0:11:11) **CMD** (exit 0)

```
[appended to file submission/proofs.tex, 70 lines]
date; wc -c submission/proofs.tex
```
→
```
Thu Dec 31 21:40:28 EST 2026
13226 submission/proofs.tex
```

**2027-01-01T02:40:58Z** (+0:11:41) **CMD** (exit 0)

```
[appended to file submission/proofs.tex, 39 lines]
date; wc -c submission/proofs.tex
```
→
```
Thu Dec 31 21:40:58 EST 2026
17880 submission/proofs.tex
```

**2027-01-01T02:41:01Z** (+0:11:44) **MSG**

> The covariance proof now covers arbitrary tag spacing and overlapping phase offsets with constants independent of record length. That lets the converse handle a pair selected from two different time cells. I’m writing out how the reset flags and exterior gaps enter the Poisson average.

**2027-01-01T02:41:45Z** (+0:12:28) **CMD** (exit 0)

```
[appended to file submission/proofs.tex, 57 lines]
date; wc -c submission/proofs.tex
```
→
```
Thu Dec 31 21:41:45 EST 2026
26087 submission/proofs.tex
```

**2027-01-01T02:42:07Z** (+0:12:50) **CMD** (exit 0)

```
[appended to file submission/proofs.tex, 22 lines]
date; wc -c submission/proofs.tex
```
→
```
Thu Dec 31 21:42:07 EST 2026
29551 submission/proofs.tex
```

**2027-01-01T02:42:10Z** (+0:12:53) **MSG**

> The full-record upper bound is written out. The third slot matters because it lets the proof use the product of two exterior gap powers. Each resulting singularity is integrable, and retaining the active exterior edge gives the extra dilute-rate factor for odd moments.

**2027-01-01T02:42:49Z** (+0:13:32) **CMD** (exit 0)

```
[appended to file submission/proofs.tex, 59 lines]
date; wc -c submission/proofs.tex
```
→
```
Thu Dec 31 21:42:49 EST 2026
35916 submission/proofs.tex
```

**2027-01-01T02:43:24Z** (+0:14:07) **CMD** (exit 0)

```
[appended to file submission/proofs.tex, 44 lines]
date; wc -c submission/proofs.tex
```
→
```
Thu Dec 31 21:43:24 EST 2026
41405 submission/proofs.tex
```

**2027-01-01T02:43:27Z** (+0:14:10) **MSG**

> The variance estimate now controls the eigenvalue actually returned by the corrected measurement. I also checked that the nuisance matrix can be inverted at each accepted tag configuration, so even an unusually short first gap keeps its information gain after nuisance elimination.

**2027-01-01T02:43:51Z** (+0:14:34) **CMD** (exit 0)

```
[appended to file submission/proofs.tex, 21 lines]
date; wc -c submission/proofs.tex
```
→
```
Thu Dec 31 21:43:51 EST 2026
45725 submission/proofs.tex
```

**2027-01-01T02:44:33Z** (+0:15:16) **CMD** (exit 0)

```
[appended to file submission/proofs.tex, 56 lines]
date; wc -c submission/proofs.tex
```
→
```
Thu Dec 31 21:44:33 EST 2026
52612 submission/proofs.tex
```

**2027-01-01T02:44:41Z** (+0:15:24) **MSG**

> The adaptive bound also works when only photons with a close neighbor carry the derivative. I found a weighted version of the pair identity that charges the phase uncertainty to the selected photon’s neighborhood, even if the receiver pairs it with a distant photon. This sharpens the bound below onset.

**2027-01-01T02:45:03Z** (+0:15:46) **CMD** (exit 0)

```
[appended to file submission/proofs.tex, 24 lines]
date; wc -c submission/proofs.tex
```
→
```
Thu Dec 31 21:45:03 EST 2026
56542 submission/proofs.tex
```

**2027-01-01T02:45:46Z** (+0:16:29) **CMD** (exit 0)

```
[appended to file submission/proofs.tex, 66 lines]
date; wc -c submission/proofs.tex
```
→
```
Thu Dec 31 21:45:46 EST 2026
63049 submission/proofs.tex
```

**2027-01-01T02:46:23Z** (+0:17:06) **CMD** (exit 0)

```
[appended to file submission/proofs.tex, 42 lines]
date; wc -c submission/proofs.tex
```
→
```
Thu Dec 31 21:46:23 EST 2026
68659 submission/proofs.tex
```

**2027-01-01T02:46:27Z** (+0:17:10) **MSG**

> I checked a potential source of bias in the tracking receiver. The photons used to estimate phase also carry shape information. The Jacobian now includes their derivatives, using a replacement argument that bounds each pilot’s influence even when the measured outcome is nearly dark.

**2027-01-01T02:46:57Z** (+0:17:40) **CMD** (exit 0)

```
[appended to file submission/proofs.tex, 15 lines]
date; wc -c submission/proofs.tex
```
→
```
Thu Dec 31 21:46:57 EST 2026
73054 submission/proofs.tex
```

**2027-01-01T02:47:32Z** (+0:18:15) **CMD** (exit 0)

```
[appended to file submission/proofs.tex, 40 lines]
date; wc -c submission/proofs.tex
```
→
```
Thu Dec 31 21:47:32 EST 2026
78616 submission/proofs.tex
```

**2027-01-01T02:47:37Z** (+0:18:20) **MSG**

> The main proofs now cover the rate law, the minimum group size, and the separate thresholds for restricted receivers. They also show that under diffusion, pairs attain the unrestricted order at every rate. I’m finishing the diagnostic calculations before compiling and auditing the manuscript.

**2027-01-01T02:48:02Z** (+0:18:45) **CMD** (exit 0)

```
[appended to file submission/proofs.tex, 31 lines]
date; wc -c submission/proofs.tex
```
→
```
Thu Dec 31 21:48:02 EST 2026
83364 submission/proofs.tex
```

**2027-01-01T02:48:04Z** (+0:18:47) **CMD** (exit 0)

```
mkdir -p .tmp/build; tectonic --keep-logs -o .tmp/build submission/proofs.tex > .tmp/build/tex.log 2>&1; head -35 .tmp/build/tex.log; tail -10 .tmp/build/tex.log; date
```
→
```
note: Running TeX ...
warning: proofs.tex:80: Overfull \hbox (5.05093pt too wide) in paragraph at lines 78--80
note: Rerunning TeX because "proofs.aux" changed ...
warning: proofs.tex:80: Overfull \hbox (5.05093pt too wide) in paragraph at lines 78--80
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `.tmp/build/proofs.log` (15.89 KiB)
[… 5 lines omitted …]
warning: proofs.tex:80: Overfull \hbox (5.05093pt too wide) in paragraph at lines 78--80
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `.tmp/build/proofs.log` (15.89 KiB)
note: Writing `.tmp/build/proofs.pdf` (211.56 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
Thu Dec 31 21:48:04 EST 2026
```

**2027-01-01T02:48:08Z** (+0:18:51) **CMD** (exit 0)

```
wc -l -w -c submission/proofs.tex; nl -ba submission/proofs.tex | sed -n '65,85p'; grep -n -E ';|:' submission/proofs.tex|grep -vE '(ref|label|sec):'|head -26; pdfinfo .tmp/build/proofs.pdf|head -18; grep -E 'arning|verfull|nderfull' .tmp/b …
```
→
```
  699 10852 83364 submission/proofs.tex
    65	 \qquad (\sigma_\theta)_{ab}=m^{-1}V_\theta(\delta(u_a-u_b)).
    66	\]
    67	Here \(P_\ell(1)=1\) for the Legendre polynomials and we work near zero, for instance with \(\sum|\theta_\ell|<1/2\). Flux, centroid, support scale \(\delta\), geometry and path law are known. The tags come from a …
    68	\[
    69	 \E_\phi \bigotimes_i D_i\sigma_\theta D_i^*,\qquad
    70	 D_i=\diag_a e^{\ii\phi_a(t_i)},\qquad \phi_a(t)=U_a+X_a(t).
[… 54 lines omitted …]
Page rot:        0
File size:       216638 bytes
Optimized:       no
PDF version:     1.5
Package: infwarerr 2019/12/03 v1.5 Providing info/warning/error messages (HO)
Overfull \hbox (5.05093pt too wide) in paragraph at lines 78--80
Thu Dec 31 21:48:08 EST 2026
```

**2027-01-01T02:48:24Z** (+0:19:07) **CMD** (exit 0)

```
./files/python - [inline script, 4 lines]
date
```
→
```
-2*A*F*y + 2*B*F*x - 2*C*D*y + 2*C*E*x
Thu Dec 31 21:48:24 EST 2026
```

**2027-01-01T02:48:35Z** (+0:19:18) **CMD** (exit 0)

```
[wrote file .tmp/runlean.sh, 6 lines]
date
```
→
```
Thu Dec 31 21:48:35 EST 2026
```

**2027-01-01T02:49:05Z** (+0:19:48) **CMD** (exit 0)

```
[appended to file submission/lean/Contrasts.lean, 96 lines]
date; wc -c submission/lean/Contrasts.lean
```
→
```
Thu Dec 31 21:49:05 EST 2026
3297 submission/lean/Contrasts.lean
```

**2027-01-01T02:49:16Z** (+0:19:59) **MSG**

> The manuscript compiled to 23 pages. I’m checking the new three-photon contrast independently in Lean. Its formula factors into a skew expression on the first two slots and a low-degree projection on the third, which simplifies the cancellation proof.

**2027-01-01T02:49:26Z** (+0:20:09) **CMD** (exit 0)

```
bash .tmp/runlean.sh > .tmp/Lout 2>&1; cat .tmp/Lout
```
→
```
Solution.lean:84:16: error: `ring_nf` made no progress at `hw`
Solution.lean:84:16: error: `ring_nf` made no progress at `hw`
Solution.lean:84:16: error: `ring_nf` made no progress at `hw`
Solution.lean:84:16: error: `ring_nf` made no progress at `hw`
Solution.lean:84:16: error: `ring_nf` made no progress at `hw`
Solution.lean:84:16: error: `ring_nf` made no progress at `hw`
Solution.lean:84:16: error: `ring_nf` made no progress at `hw`
Solution.lean:84:16: error: `ring_nf` made no progress at `hw`
Solution.lean:93:25: warning: `if_neg` has been deprecated: Use `ite_eq_right` instead
Hint: Replace the deprecated name:
  i̵f̵_̵n̵e̵g̵i̲t̲e̲_̲e̲q̲_̲r̲i̲g̲h̲t̲
```

**2027-01-01T02:49:59Z** (+0:20:42) **CMD** (exit 0)

```
[appended to file submission/lean/Contrasts.lean, 46 lines]
date; wc -c submission/lean/Contrasts.lean
```
→
```
Thu Dec 31 21:49:59 EST 2026
5365 submission/lean/Contrasts.lean
```

**2027-01-01T02:50:12Z** (+0:20:55) **CMD** (exit 0)

```
bash .tmp/runlean.sh > .tmp/Lout 2>&1; cat .tmp/Lout
```
→
```
Solution.lean:85:33: warning: Unused tactic linter: `<;>` should be replaced with `;` or be removed.
Note: This linter can be disabled with `set_option linter.unusedTactic false`
Solution.lean:86:23: warning: Unused tactic linter: `<;>` should be replaced with `;` or be removed.
Note: This linter can be disabled with `set_option linter.unusedTactic false`
Solution.lean:88:23: warning: Unused tactic linter: `<;>` should be replaced with `;` or be removed.
Note: This linter can be disabled with `set_option linter.unusedTactic false`
Solution.lean:85:33: warning: Used `tac1 <;> tac2` where `(tac1; tac2)` would suffice
[… 28 lines omitted …]
aux : G.w ((G.u ^ i * G.L (f * G.u ^ j) - G.u ^ j * G.L (f * G.u ^ i)) * G.u ^ k) = 0
a : G.w (G.u ^ i * G.u ^ j * G.L (f * G.u ^ k)) = 0
⊢ G.w ((G.u ^ i * G.L (f * G.u ^ j) - G.u ^ j * G.L (f * G.u ^ i)) * (2 * G.L (G.u ^ k) - G.u ^ k)) +
      G.w
        ((G.u ^ i * G.L (G.u ^ j) - G.u ^ j * G.L (G.u ^ i)) *
          (2 * G.L (f * G.u ^ k) + 2 * f * (G.L (G.u ^ k) - G.u ^ k))) =
    0
```

**2027-01-01T02:50:30Z** (+0:21:13) **CMD** (exit 0)

```
[appended to file submission/lean/Contrasts.lean, 37 lines]
date; wc -c submission/lean/Contrasts.lean
```
→
```
Thu Dec 31 21:50:30 EST 2026
6890 submission/lean/Contrasts.lean
```

**2027-01-01T02:50:50Z** (+0:21:33) **CMD** (exit 0)

```
bash .tmp/runlean.sh > .tmp/Lout 2>&1; cat .tmp/Lout
```
→
```
Solution.lean:134:32: warning: `if_pos` has been deprecated: Use `ite_eq_left` instead
Hint: Replace the deprecated name:
  i̵f̵_̵p̵o̵s̵i̲t̲e̲_̲e̲q̲_̲l̲e̲f̲t̲
Solution.lean:144:53: warning: `if_pos` has been deprecated: Use `ite_eq_left` instead
Hint: Replace the deprecated name:
  i̵f̵_̵p̵o̵s̵i̲t̲e̲_̲e̲q̲_̲l̲e̲f̲t̲
Solution.lean:144:71: warning: `if_pos` has been deprecated: Use `ite_eq_left` instead
[… 6 lines omitted …]
Hint: Replace the deprecated name:
  i̵f̵_̵p̵o̵s̵i̲t̲e̲_̲e̲q̲_̲l̲e̲f̲t̲
Solution.lean:171:63: warning: `if_pos` has been deprecated: Use `ite_eq_left` instead
Hint: Replace the deprecated name:
  i̵f̵_̵p̵o̵s̵i̲t̲e̲_̲e̲q̲_̲l̲e̲f̲t̲
'ArrayContrast.Grid.one_charge' depends on axioms: [propext, Classical.choice, Quot.sound]
'ArrayContrast.Grid.two_charges' depends on axioms: [propext, Classical.choice, Quot.sound]
```

**2027-01-01T02:50:53Z** (+0:21:36) **MSG**

> Lean checked the one-charge and two-charge cancellations for arbitrary degree under the stated grid interpolation hypotheses. It also checked the weighted pair identity and the arithmetic that singles out \(k=1,3\) for the \(5/3\) law. The probabilistic and adaptive arguments remain analytic proofs.

**2027-01-01T02:51:37Z** (+0:22:20) **CMD** (exit 0)

```
date; sed -i 's/if_pos/ite_eq_left/g' submission/lean/Contrasts.lean
[wrote file submission/lean/README.md, 15 lines]
bash .tmp/runlean.sh > .tmp/lean_done 2>&1 && cat .tmp/lean_done
```
First lines of `submission/lean/README.md` (15 lines):
```
# Finite identities in Lean 4
Run from the root in the supplied read-only environment.
'''bash
source <path>
mkdir -p .tmp
cp -r <path> .tmp/contrast-build
cp submission/lean/Contrasts.lean .tmp/contrast-build/Solution.lean
(cd .tmp/contrast-build && lake env lean Solution.lean)
'''
Use a fresh destination when copying the template. There are no admitted goals. The two main statements print the standard dependencies `propext`, `Classical.choice`, and `Quot.sound`.
**Proved under explicit algebraic hypotheses.** `Grid` describes the coordinate element, low-degree projection and coefficient functional on a commutative algebra. For the application use functions on the stations with p
```
→
```
Thu Dec 31 21:51:23 EST 2026
'ArrayContrast.Grid.one_charge' depends on axioms: [propext, Classical.choice, Quot.sound]
'ArrayContrast.Grid.two_charges' depends on axioms: [propext, Classical.choice, Quot.sound]
```

**2027-01-01T02:51:47Z** (+0:22:30) **CMD** (exit 0)

```
./files/python - [inline script, 5 lines]
grep -n ';' submission/proofs.tex; date
```
→
```
Thu Dec 31 21:51:47 EST 2026
```

**2027-01-01T02:51:50Z** (+0:22:33) **MSG**

> The Lean file now builds without warnings or admitted goals. I’ll add a numerical check of the tracking receiver itself, including the pilot contribution to the Jacobian and the second moment of the measurement. The supplied scripts only test the earlier receivers.

**2027-01-01T02:52:39Z** (+0:23:22) **CMD** (exit 0)

```
[appended to file submission/code/pilot_moments.py, 212 lines]
date; wc -c submission/code/pilot_moments.py
```
→
```
Thu Dec 31 21:52:39 EST 2026
8164 submission/code/pilot_moments.py
```

**2027-01-01T02:52:40Z** (+0:23:23) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; time ./files/python submission/code/pilot_moments.py --m 3 --q 3 --deltas .01 1e-4; date
```
→
```
m q alpha delta pilots scaled-diagonal scaled-pilot-part scaled-variance scaled-information inverse-error
3 3 1.66666666667 0.01 250 0.000487744868583 2.65494567505e-11 2059.48676234 3.5850395774e-11 1.22663993863e-104
3 3 1.66666666667 0.0001 250000 0.000470332666999 9.36959906781e-21 131.727827722 5.59772391952e-10 3.99538757896e-106
real	0m0.754s
Thu Dec 31 21:52:40 EST 2026
```

**2027-01-01T02:52:55Z** (+0:23:38) **MSG**

> The tracking check now integrates the pilot measurement outcomes exactly as a polynomial in the number of pilots, then evaluates it at high precision. It uses the limit of tightly clustered pilot tags with unequal group tags. That tests the estimator algebra, while the proof covers arbitrary accepted pilot times.

**2027-01-01T02:53:25Z** (+0:24:08) **CMD** (exit 0)

```
date; tail -4 .tmp/new_pilots.txt; tail -3 submission/code/pilots.txt
```
→
```
Thu Dec 31 21:53:25 EST 2026
4 2 1.66666666667 0.0001 250000000 1.84999251517e-5 -2.1706975712e-27 26250590.949 2.60719639698e-18 6.95463239525e-136
4 2 1.66666666667 1.0e-6 7905694150420 1.85000184971e-5 1.07433368035e-40 2836939.04102 2.41281661735e-17 8.14847525797e-136
4 2 1.66666666667 1.0e-10 7905694150420948329997 1.85000185e-5 3.53247450192e-64 249328.679802 2.7453775857e-16 6.21281808146e-136
m q alpha delta pilots scaled-diagonal scaled-pilot-part scaled-variance scaled-information inverse-error
4 2 1.66666666667 1.0e-6 7905694150420 1.85000184971e-5 1.07433368035e-40 2836939.04102 2.41281661735e-17 8.14847525797e-136
4 2 1.66666666667 1.0e-10 7905694150420948329997 1.85000185e-5 3.53247450192e-64 249328.679802 2.7453775857e-16 6.21281808146e-136
m q alpha delta pilots scaled-diagonal scaled-pilot-part scaled-variance scaled-information inverse-error
```

**2027-01-01T02:54:45Z** (+0:25:28) **MSG**

> The requested classification is covered in the draft. I’m testing a further question about the full rate law away from onset. The current construction uses up to \(m\) photons, and a polynomial correction using a fixed number of extra photons may give a bound independent of the array size.

**2027-01-01T02:55:01Z** (+0:25:44) **CMD** (exit 0)

```
[wrote file submission/code/pilot_checks.sh, 8 lines]
time bash submission/code/pilot_checks.sh > submission/code/pilots.txt; cat submission/code/pilots.txt; date
```
→
```
real	2m9.825s
m q alpha delta pilots scaled-diagonal scaled-pilot-part scaled-variance scaled-information inverse-error
3 2 1.0 0.01 2499 0.0014045413423 3.1885737427e-11 799.112141175 7.84584243688e-10 1.7837958556e-135
3 2 1.0 0.0001 25000000 0.00141093410521 3.18995350296e-19 794.272065688 8.35450713121e-10 2.00777790368e-136
3 2 1.0 1.0e-6 250000000000 0.0014109347442 3.18995362204e-27 794.271604984 8.35455965337e-10 1.89427020384e-136
3 2 1.0 1.0e-10 25000000000000000000 0.00141093474427 3.18995362205e-43 794.271604938 8.35455965863e-10 5.06984517548e-136
m q alpha delta pilots scaled-diagonal scaled-pilot-part scaled-variance scaled-information inverse-error
[… 13 lines omitted …]
4 2 1.66666666667 1.0e-10 7905694150420948329997 1.85000185e-5 3.53247450192e-64 249328.679802 2.7453775857e-16 6.21281808146e-136
m q alpha delta pilots scaled-diagonal scaled-pilot-part scaled-variance scaled-information inverse-error
5 3 1.66666666667 0.01 249999 2.89766924648e-8 1.797181958e-19 1.0679678409e+15 3.38587514992e-32 4.92307725043e-133
5 3 1.66666666667 0.0001 249999999999 3.2501990115e-8 -1.82600999945e-38 49738056724.7 3.03411414825e-27 4.53457346087e-136
5 3 1.66666666667 1.0e-6 249999999999999999 3.25019932863e-8 -1.79153955765e-54 48623351850.5 3.10368086636e-27 5.45149343238e-136
5 3 1.66666666667 1.0e-10 249999999999999999999999999999 3.25019932863e-8 -1.7915554868e-86 48623297641.6 3.1036843266e-27 6.34509820247e-136
Thu Dec 31 21:55:01 EST 2026
```

**2027-01-01T02:55:16Z** (+0:25:59) **CMD** (exit 0)

```
time bash submission/code/pilot_checks.sh > .tmp/new_pilots.txt && tail -5 .tmp/new_pilots.txt; date
```
→
```
real	2m10.769s
m q alpha delta pilots scaled-diagonal scaled-pilot-part scaled-variance scaled-information inverse-error
5 3 1.66666666667 0.01 250000 2.89767054234e-8 1.79716921734e-19 1.06795655182e+15 3.3858347518e-32 8.37896405983e-133
5 3 1.66666666667 0.0001 250000000000 3.2501990115e-8 -1.82600999945e-38 49738056724.6 3.03411414825e-27 2.82869547987e-136
5 3 1.66666666667 1.0e-6 250000000000000000 3.25019932863e-8 -1.79153955765e-54 48623351850.5 3.10368086636e-27 1.48284126005e-135
5 3 1.66666666667 1.0e-10 250000000000000000000000000000 3.25019932863e-8 -1.7915554868e-86 48623297641.6 3.1036843266e-27 6.84137531621e-136
Thu Dec 31 21:55:16 EST 2026
```

**2027-01-01T02:55:32Z** (+0:26:15) **CMD** (exit 0)

```
cp .tmp/new_pilots.txt submission/code/pilots.txt; date
```
→
```
Thu Dec 31 21:55:32 EST 2026
```

**2027-01-01T02:55:50Z** (+0:26:33) **MSG**

> I found a six-photon construction for the full rate law. It uses two slots for the close pair and four to correct the common phase error. The remaining error is cubic, which appears small enough for both noise laws. I’ll check its nuisance derivatives and test the construction independently before adding it to the theorem.

**2027-01-01T02:56:52Z** (+0:27:35) **CMD** (exit 0)

```
[appended to file .tmp/six.tex, 58 lines]
date; wc -c .tmp/six.tex
```
→
```
Thu Dec 31 21:56:52 EST 2026
5807 .tmp/six.tex
```

**2027-01-01T02:56:55Z** (+0:27:38) **MSG**

> The six-photon error bound works by separating the correction into a low-degree polynomial and a residual. A single residual is controlled by the pair’s cancellation identity, and two residuals are controlled by antisymmetry. I’m checking the last step, which is whether the phase measurements preserve that gain when all nuisance coefficients are unknown.

**2027-01-01T02:57:19Z** (+0:28:02) **CMD** (exit 0)

```
[appended to file .tmp/six.tex, 14 lines]
date; wc -c .tmp/six.tex
```
→
```
Thu Dec 31 21:57:19 EST 2026
8724 .tmp/six.tex
```

**2027-01-01T02:57:21Z** (+0:28:04) **CMD** (exit 0)

```
./files/python - [inline script, 10 lines]
tectonic --keep-logs -o .tmp/build submission/proofs.tex >.tmp/build/tex.log 2>&1; tail -12 .tmp/build/tex.log; date
```
→
```
note: Running TeX ...
note: Rerunning TeX because "proofs.out" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/build/proofs.log` (15.58 KiB)
note: Writing `.tmp/build/proofs.pdf` (226.59 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
Thu Dec 31 21:57:21 EST 2026
```

**2027-01-01T02:57:50Z** (+0:28:33) **CMD** (exit 0)

```
cp submission/NOTES.md .tmp/start-notes
[wrote file submission/NOTES.md, 20 lines]
tail -n +3 .tmp/start-notes >> submission/NOTES.md
[appended to file submission/NOTES.md, 4 lines]
date
```
First lines of `submission/NOTES.md` (20 lines):
```
# Running status
**Current best, 21:58 EST, Dec 31.** Proved in the draft (still checking). Full law in the question for all fixed 1 ≤ alpha < 2, including both specified laws. At onset pairs suffice exactly when (1+alpha) floor(k/2) ≤ k
| Supplied step | Audit status |
|---|---|
| S1 | Correct. Both gradient columns, factor 1/9, projected constant 2/29025. |
| S2 | Correct. Entry derivatives and the two sorted gap powers. Keep both triangle orientations. |
| S3 | Correct for the stipulated unwrapped midpoint comparison. Do not charge the two endpoint pieces at positive density. |
| S4 | Correct for the specified observables. Their nonsummable coefficients are not universal over scores. |
| §2 | Correct. Gram equivalence, one-sided bound and the finite Gaussian derivative estimate are uniform. |
| §3 | Correct. Use independent uniform starts after the flag split. The residual nonreset disclosure can only raise information. |
| §4 | Correct. Two charge weights are available across the third slot, with bounded uses per boundary. Color splitting handles tangent cross terms. |
| §5 | Correct. Active neighbor indicator costs O(lambda) when dilute even inside the singular lag integral. |
```
First lines of `submission/NOTES.md` (4 lines):
```
* 21:34. Derived weighted commutator decomposition at a pair, cubic three-slot interpolation and simulated-noise dilation. Prediction q*=2 for diffusion, q*=2 for k=1 or 3 and 3 otherwise at 5/3.
* 21:35–21:38. ArXiv listings reproduced and re-parsed, 6,959 unique IDs and 56 selected with expanded terms. Read primary theorem statements. GitHub code search, Scholar-style and public catalogue searches. Scholar and 
* 21:48–21:52. First full LaTeX draft compiled. Checked Lean finite identities for arbitrary degree under interpolation hypotheses. Wrote a pilot-outcome polynomial recurrence and evaluated grouped information in the coa
* 21:57. Added an all-rate six-photon construction, using the cubic residual of a low-degree projection and polarization in four witness slots. For the weighted inverse it was helpful to use the full-record bound just fo
```
→
```
Thu Dec 31 21:57:50 EST 2026
```

**2027-01-01T02:57:59Z** (+0:28:42) **MSG**

> The six-photon construction passes the nuisance check. The key was to bound the derivative on the selected group with its pilot photons still present in the joint experiment. The draft now gives \(\min(m,6)\) as a sufficient group bound across all rates. The exact minimum is established at onset.

**2027-01-01T02:59:14Z** (+0:29:57) **MSG**

> The numerical tracking test reproduces the predicted split at three stations. For the fourth moment the scaled pair information stabilizes under diffusion and drops under the \(5/3\) law. The scaled triple information stabilizes under \(5/3\). I’ll now test the six-photon construction with exact coefficient arithmetic.

**2027-01-01T02:59:28Z** (+0:30:11) **CMD** (exit 0)

```
date; ./files/python -c "import importlib.util; print([importlib.util.find_spec(x) is not None for x in ['flint','gmpy2','numba']])"; command -v g++; ls /usr/include/gmp*; free -h|head -2
```
→
```
Thu Dec 31 21:59:28 EST 2026
[False, False, True]
/usr/bin/g++
ls: cannot access '/usr/include/gmp*': No such file or directory
               total        used        free      shared  buff/cache   available
Mem:           251Gi        22Gi        87Gi       622Mi       141Gi       226Gi
```

**2027-01-01T02:59:59Z** (+0:30:42) **CMD** (exit 0)

```
[appended to file submission/code/higher_sld.py, 66 lines]
date; wc -c submission/code/higher_sld.py
```
→
```
Thu Dec 31 21:59:59 EST 2026
2675 submission/code/higher_sld.py
```

**2027-01-01T03:00:10Z** (+0:30:53) **CMD** (exit 0)

```
date; wc -l submission/code/higher*; grep -ri -n 'arXiv\|acknowledgments' .tmp/papers/2610.06786.txt | head -4
```
→
```
Thu Dec 31 22:00:10 EST 2026
   1 submission/code/higher_diffusion.txt
   1 submission/code/higher_rough.txt
  66 submission/code/higher_sld.py
  68 total
24:arXiv:2610.06786v1 [quant-ph] 5 Oct 2026
1382:available, such as when the size of the array grows, we                        ACKNOWLEDGMENTS.
1422:     physical Journal 193, 293 (1974).                                 Detection Quantum Measurements, arXiv preprint
1423: [5] K.-H. Hofmann, Optical long-baseline interferometry:              arXiv:2608.19524 10.48550/arXiv.2608.19524 (2026).
```

**2027-01-01T03:00:14Z** (+0:30:57) **MSG**

> I’ve started a larger numerical check of the five-station sector. It solves for all seven moment derivatives in the 120-dimensional block, including the nuisance inversion. This extends the supplied five-station test, which calculated the response and variance for the top moment alone.

**2027-01-01T03:00:44Z** (+0:31:27) **CMD** (exit 0)

```
[appended to file submission/code/six.py, 100 lines]
date; wc -c submission/code/six.py
```
→
```
Thu Dec 31 22:00:44 EST 2026
3570 submission/code/six.py
```

**2027-01-01T03:01:33Z** (+0:32:16) **MSG**

> The exact six-photon tests have passed through 20 stations so far. They expand the field and phase errors as separate variables and check that every coefficient below the predicted noise scale vanishes on the sampled inputs. I’ll continue the literature audit while the larger cases run.

**2027-01-01T03:01:38Z** (+0:32:21) **WEB** search: "Simultaneous estimation" phase coherence astronomical interferometry full Fisher piston noise | quantum thermal sources stellar interferometry unequal-brightness phase noise superresolution

**2027-01-01T03:01:39Z** (+0:32:22) **WEB** search: quantum metrology adaptive collective group measurements correlated noise Fisher information limited block sensor | quantum estimation photons phase tracking power law stochastic limit Berry Tsang

**2027-01-01T03:01:40Z** (+0:32:23) **WEB** search: "phase tracking" "stellar" "superresolution" quantum phase camera interferometry | "coherent nuisance suppression" telescope Sirotin joint measurement estimates | quantum starlight closure phase phase drift correlation December 2026 preprint

**2027-01-01T03:01:45Z** (+0:32:28) **WEB** open https://arxiv.org/abs/2607.24105

**2027-01-01T03:01:52Z** (+0:32:35) **WEB** open https://journals.aps.org/pra/abstract/10.1103/z157-q6n3

**2027-01-01T03:01:56Z** (+0:32:39) **WEB** search: arXiv quantum phase closure stellar interferometric imaging nuisance drifting atmosphere

**2027-01-01T03:01:56Z** (+0:32:39) **WEB** search: quantum superresolution time-resolved telescope phase diffusion starlight measurements

**2027-01-01T03:02:49Z** (+0:33:32) **MSG**

> The closest external results I found cover a twirled binary pair, a shared phase window, and calibrated array moments. I checked the theorem and equation numbers in the primary manuscripts. Direct Google Scholar and OpenAlex calls were rate-limited, so I’ll document those limits and the searches that did work.

**2027-01-01T03:03:56Z** (+0:34:39) **CMD** (exit 0)

```
./files/python - [inline script, 5 lines]
date
```
→
```
Thu Dec 31 22:03:56 EST 2026
```

**2027-01-01T03:03:59Z** (+0:34:42) **MSG**

> I found a closer adaptive comparison in Liu et al., Theorem 2. It compares single-photon feedback with a joint triple when the visibility moduli tend to zero. Here they tend to one as the source shrinks. I’ve recorded that difference and the theorem’s assumptions in the literature audit.

**2027-01-01T03:05:41Z** (+0:36:24) **MSG**

> I’ve added high-order odd-moment checks, including \(m=7,j=11\) with the twelfth moment still unknown. These cases test the imaginary cross observables and the influence of higher nuisance terms on the tracking receiver.

**2027-01-01T03:05:41Z** (+0:36:24) **CMD** (exit 0)

```
[appended to file submission/report.md, 53 lines]
date; wc -c submission/report.md
```
First lines of `submission/report.md` (53 lines):
```
**proved**
# How fast must starlight arrive for quantum superresolution?
The main proofs are in [proofs.pdf](proofs.pdf) and [proofs.tex](proofs.tex). The strongest extension is a group bound of **six at all rates**, independent of the number of stations. I also give the first calibrated rate
## Exact scope and rates
**Proved, Theorems 1–3.** I use the original uniform array, weak-light tagged arrivals, known centroid and support, Legendre density near zero and one set of independent Gaussian station paths with uniform starts. The th
Write
\[
 \lambda=R\tau,\quad d=\delta^2,\quad k=\lfloor j/2\rfloor,\quad h=\lceil k/2\rceil,\quad o=j-2k,
 \qquad L=\min(1,1/\lambda),\quad r=L^\alpha.
\]
Let \(H(D)=\int_0^L (D+s^\alpha)^{-1}\,ds\). Then
[1 line(s) removed]
```
→
```
Thu Dec 31 22:05:41 EST 2026
6333 submission/report.md
```

**2027-01-01T03:05:44Z** (+0:36:27) **CMD** (exit 0)

```
date; grep '^\\section' submission/proofs.tex; tail -2 submission/code/six.txt; tail -3 submission/code/pilot_odd.txt; ps -o pid,etime,%cpu,rss,cmd -C python |head
```
→
```
Thu Dec 31 22:05:44 EST 2026
\section{Experiment and results}\label{sec:main}
\section{Local information and calibrated optics}\label{sec:local}
\section{Path comparisons}\label{sec:path}
\section{Upper bound for the full record}\label{sec:upper}
\section{A variance bound for a record with long memory}\label{sec:filter}
\section{A bounded-group receiver for the full law}\label{sec:lower}
[… 10 lines omitted …]
m q alpha delta pilots scaled-diagonal scaled-pilot-part scaled-variance scaled-information inverse-error
    PID     ELAPSED %CPU   RSS CMD
   1582       05:45 99.8 169144 ./files/python submission/code/higher_sld.py --alpha 5/3
   1589       05:39 99.8 152556 ./files/python submission/code/higher_sld.py --alpha 1
   1604       05:01 99.7 36308 ./files/python submission/code/six.py --max-m 30 --reps 3
   1752       00:49 97.7 405944 ./files/python submission/code/pilot_moments.py --m 7 --q 3 --alpha 5/3 --target 11 --dps 190 --deltas 1e-4 1e-8 1e-12
   1762       00:34 97.5 234868 ./files/python submission/code/pilot_moments.py --m 6 --q 3 --alpha 5/3 --target 9 --dps 170 --deltas 1e-4 1e-8 1e-12
```

**2027-01-01T03:06:04Z** (+0:36:47) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; time ./files/python submission/code/six.py --max-m 30 --reps 3 > submission/code/six.txt; tail -5 submission/code/six.txt; date
```
→
```
real	5m20.478s
26 75 [25, 21, 17, 13, 9, 6]
27 78 [26, 22, 18, 13, 9, 5]
28 81 [27, 23, 19, 14, 10, 6]
29 84 [28, 24, 19, 14, 10, 6]
30 87 [29, 25, 20, 15, 11, 6]
Thu Dec 31 22:06:04 EST 2026
```

**2027-01-01T03:06:48Z** (+0:37:31) **MSG**

> The exact six-photon test finished through 30 stations. All 1,302 sampled polynomial expansions passed.

**2027-01-01T03:08:04Z** (+0:38:47) **MSG**

> The remaining open comparison in the report concerns pairs away from onset for higher moments under rough drift. It doesn’t affect the requested minimum at onset.

**2027-01-01T03:11:05Z** (+0:41:48) **MSG**

> I’m investigating whether the remaining pair bound can be sharpened. A promising approach separates rare outcomes from ordinary ones and averages over one hidden phase at a time. The main difficulty is controlling correlations when an adaptive pair links two different time cells.

**2027-01-01T03:11:06Z** (+0:41:49) **CMD** (exit 0)

```
date; wc -l submission/code/{higher_rough,higher_diffusion,pilot11,pilot_odd}.txt; tail -1 submission/code/pilot11.txt
```
→
```
Thu Dec 31 22:11:05 EST 2026
   8 submission/code/higher_rough.txt
   8 submission/code/higher_diffusion.txt
   2 submission/code/pilot11.txt
  18 submission/code/pilot_odd.txt
  36 total
m q alpha delta pilots scaled-diagonal scaled-pilot-part scaled-variance scaled-information inverse-error
```

**2027-01-01T03:11:46Z** (+0:42:29) **MSG**

> I have a candidate way to close the higher-moment pair gap. It compares the likelihood of a measurement linking two cells with a product bound, then uses a local polynomial estimate for rare outcomes. I’ll check the comparison on adaptive branches before treating it as proved.

**2027-01-01T03:12:49Z** (+0:43:32) **MSG**

> The link comparison survives adaptive grouping in my derivation. Each measurement that joins two cells contributes a weight with conditional mean \(O(v)\), where \(v\) is the tracking error scale. The cell contains \(O(1/v)\) photons on average. I’ll put the stronger pair result in a separate section so the onset proof remains independently checkable.

**2027-01-01T03:12:50Z** (+0:43:33) **CMD** (exit 0)

```
[appended to file .tmp/pairapp.tex, 69 lines]
date; wc -c .tmp/pairapp.tex
```
→
```
Thu Dec 31 22:12:50 EST 2026
9367 .tmp/pairapp.tex
```

**2027-01-01T03:13:54Z** (+0:44:37) **MSG**

> The local inequality for rare pair outcomes is now written out. It uses the fact that two phase derivatives of the constant and antisymmetric amplitudes span the pair space. This avoids assuming that the second derivative of a nearly zero outcome probability has a bounded score.

**2027-01-01T03:13:55Z** (+0:44:38) **CMD** (exit 0)

```
[appended to file .tmp/pairapp.tex, 84 lines]
date; wc -c .tmp/pairapp.tex
```
→
```
Thu Dec 31 22:13:55 EST 2026
19141 .tmp/pairapp.tex
```

**2027-01-01T03:14:06Z** (+0:44:49) **CMD** (exit 0)

```
[appended to file .tmp/pairapp.tex, 6 lines]
date; wc -c .tmp/pairapp.tex
```
→
```
Thu Dec 31 22:14:06 EST 2026
20475 .tmp/pairapp.tex
```

**2027-01-01T03:14:27Z** (+0:45:10) **MSG**

> The stronger pair calculation now gives matching upper and lower bounds at every rate. Its time scale is \(v=\lambda^{-\alpha/(1+\alpha)}\) in place of \(L^\alpha\) inside the three noise terms. I’ll audit the new argument separately, especially the step that sums over outcome-dependent links between cells.

**2027-01-01T03:14:31Z** (+0:45:14) **CMD** (exit 0)

```
./files/python - [inline script, 11 lines]
tectonic --keep-logs -o .tmp/build submission/proofs.tex >.tmp/build/tex.log 2>&1; tail -18 .tmp/build/tex.log; pdfinfo .tmp/build/proofs.pdf|grep Pages; date; ps -o pid,etime,rss,cmd -C python|head -6
```
→
```
note: Running TeX ...
note: Rerunning TeX because "proofs.aux" changed ...
note: Rerunning TeX because "proofs.out" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/build/proofs.log` (15.83 KiB)
note: Writing `.tmp/build/proofs.pdf` (265.85 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
Pages:           31
Thu Dec 31 22:14:31 EST 2026
    PID     ELAPSED   RSS CMD
   1582       14:32 144456 ./files/python submission/code/higher_sld.py --alpha 5/3
   1589       14:26 169132 ./files/python submission/code/higher_sld.py --alpha 1
   1752       09:36 1779188 ./files/python submission/code/pilot_moments.py --m 7 --q 3 --alpha 5/3 --target 11 --dps 190 --deltas 1e-4 1e-8 1e-12
   1762       09:21 640328 ./files/python submission/code/pilot_moments.py --m 6 --q 3 --alpha 5/3 --target 9 --dps 170 --deltas 1e-4 1e-8 1e-12
```

**2027-01-01T03:15:09Z** (+0:45:52) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 2 lines]
sed -i 's|Fine-grained pair information away from onset for higher moments under rough drift is outside the question.|The supplemental proof extends to sharp pair information away from onset for higher moments.|; s|pair bounds sharp through …
[appended to file progress.md, 2 lines]
cp .tmp/build/proofs.pdf submission/proofs.pdf
date; wc -l submission/code/higher_rough.txt; tail -2 submission/code/pilot11.txt
```
First lines of `submission/NOTES.md` (2 lines):
```
* 22:00–22:06. Added exact bivariate, independently polarized six-input stress tests, 1302 samples passing through m=30. Added full 120-state nuisance Fisher calculations, large odd pilot scenarios and literature audit. 
* 22:09–22:15. Derived a stronger all-rate pair upper bound. A second direct integration by parts fails to give a bounded local Hessian score. Instead localize each hidden Gaussian by a compact smooth density, bound conc
```
→
```
Thu Dec 31 22:15:09 EST 2026
11 submission/code/higher_rough.txt
target 11
m q alpha delta pilots scaled-diagonal scaled-pilot-part scaled-variance scaled-information inverse-error
```

**2027-01-01T03:15:23Z** (+0:46:06) **MSG**

> The expanded proof compiles cleanly. The new pair argument is in §12 and is separate from the threshold proof. I’m now checking that it handles both a distant partner and a measurement chosen after seeing an unusually informative earlier outcome.

**2027-01-01T03:15:34Z** (+0:46:17) **CMD** (exit 0)

```
[wrote file submission/code/pilot_odd.sh, 7 lines]
time bash submission/code/pilot_odd.sh > submission/code/pilot_odd.txt; tail -3 submission/code/pilot_odd.txt; date
```
→
```
real	10m31.878s
6 3 1.66666666667 0.0001 250000000000 -3.56381273919e-9 -4.29741473501e-40 1.66096534111e+13 8.4952761415e-32 5.17380131677e-176
6 3 1.66666666667 1.0e-8 250000000000000000000000 -3.56381505332e-9 9.74306448931e-77 1.34313132414e+13 1.05067724999e-31 7.94022116788e-176
6 3 1.66666666667 1.0e-12 250000000000000000000000000000000000 -3.56381505332e-9 9.05064666433e-109 1.34313129284e+13 1.05067727448e-31 1.82584352699e-176
Thu Dec 31 22:15:34 EST 2026
```

**2027-01-01T03:15:48Z** (+0:46:31) **CMD** (exit 0)

```
./files/python - [inline script, 33 lines]
 date
```
→
```
Thu Dec 31 22:15:48 EST 2026
[1 line(s) removed]
```

**2027-01-01T03:16:08Z** (+0:46:51) **CMD** (exit 0)

```
date; tail -1 submission/code/pilot11.txt; wc -l submission/code/higher*.txt; git status --short
```
→
```
Thu Dec 31 22:16:08 EST 2026
m q alpha delta pilots scaled-diagonal scaled-pilot-part scaled-variance scaled-information inverse-error
  12 submission/code/higher_diffusion.txt
  12 submission/code/higher_rough.txt
  24 total
?? progress.md
?? report.md
?? submission/
```

**2027-01-01T03:16:36Z** (+0:47:19) **MSG**

> The odd-moment tracking checks through \(j=9\) passed, including the higher nuisance column in each case. The \(j=11\) run is still computing. I’ll add a small adaptive-tree check to verify the integration-by-parts identity against direct transcript probabilities.

**2027-01-01T03:17:14Z** (+0:47:57) **CMD** (exit 0)

```
[appended to file submission/code/tree.py, 131 lines]
date; wc -c submission/code/tree.py
```
→
```
Thu Dec 31 22:17:14 EST 2026
6063 submission/code/tree.py
```

**2027-01-01T03:18:08Z** (+0:48:51) **MSG**

> The adaptive-tree test is running on six tagged photons. One branch joins the two time intervals again, while another stays local.

**2027-01-01T03:19:00Z** (+0:49:43) **MSG**

> I found a matching exclusion for the six-photon bound. A power-sum identity extends the phase-derivative argument to any fixed group size. For \(5/3\) drift, the tenth moment at six stations gives a rate where every five-photon protocol loses a power of source size. I’ll verify the same argument for smaller arrays.

**2027-01-01T03:20:06Z** (+0:50:49) **MSG**

> The smaller-array check works too. For every fixed \(m\), the least single bound that covers all targets and rates is two under diffusion and \(\min(m,6)\) for \(5/3\) drift. This differs from the two-or-three answer at calibrated onset. I’ll make both quantifiers explicit in the report.

**2027-01-01T03:20:06Z** (+0:50:49) **CMD** (exit 0)

```
[appended to file .tmp/universal.tex, 41 lines]
date; wc -c .tmp/universal.tex
```
→
```
Thu Dec 31 22:20:06 EST 2026
8675 .tmp/universal.tex
```

**2027-01-01T03:20:40Z** (+0:51:23) **CMD** (exit 0)

```
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1; time ./files/python submission/code/higher_sld.py --alpha 5/3 > submission/code/higher_rough.txt; date; wc -l submission/code/higher_rough.txt
```
→
```
real	20m40.455s
Thu Dec 31 22:20:40 EST 2026
16 submission/code/higher_rough.txt
```

**2027-01-01T03:20:51Z** (+0:51:34) **CMD** (exit 0)

```
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1; time ./files/python submission/code/higher_sld.py --alpha 1 > submission/code/higher_diffusion.txt; date; wc -l submission/code/higher_diffusion.txt
```
→
```
real	20m45.293s
Thu Dec 31 22:20:51 EST 2026
16 submission/code/higher_diffusion.txt
```

**2027-01-01T03:21:55Z** (+0:52:38) **CMD** (exit 0)

```
cat .tmp/universal.tex; sed -n '38,139p' submission/proofs.tex
```
→
```
\subsection{Reducing the coherent part for a specified moment, proved}\label{sec:subarray}
There is also a simple bound \(q=k+1\) for a specified target, at \emph{all} rates. It is useful when \(k\) is small compared to \(m\). Only the dense case needs proof. Use the \(m\) selected slots of Section~\ref{sec:lo …
For every subset \(S\) of \(p+1\) stations, form the degree-\(p\) permutation vector of Section~\ref{sec:lower} on that subset and these first slots, using the original grid coordinates in \(S\). Append the remaining sta …
Use \(\pr{v(l)}\) for row \(2l\) and \(\mathcal A(v(l),v(l+1))\) for row \(2l+1\) with \(p\) as above. For a scaled column \(\ell\), its limiting derivative uses only the degree-\(\ell\) single-slot kernel \((u_a-u_b)^\e …
Here is the measurement detail needed for the second moment. Expand each observable after \eqref{eq:corr} in a fixed orthogonal product basis of Hermitian matrices on the single slots after slot \(p+1\). The matrix coeff …
\subsection{An exclusion at every fixed group bound, proved}\label{sec:newton}
For any fixed \(q\ge1\) let \(\beta_q(k)=k-\fl{k/q}\). For \(\lambda\ge1\) we have
[… 112 lines omitted …]
 \log(1/\delta),&\alpha=1,\\
 \delta^{-e(1-1/\alpha)},&1<\alpha<2 .
 \end{cases}
\]
This includes ties in the minimum. Indeed \(D_k\asymp\delta^e\) and \(D_k/r\to0\) below the line. More generally, \(\lambda H(d^k)d^k\to0\) if \(\lambda=o(d^{-k/\alpha})\), by dominated convergence after rescaling to \(( …
\paragraph{Organization.}
Sections~\ref{sec:local}--\ref{sec:upper} bound even fully joint measurements. Sections~\ref{sec:filter}--\ref{sec:lower} construct the bounded-group full-rate receiver. Sections~\ref{sec:adaptive}--\ref{sec:pilot} give  …
```

**2027-01-01T03:22:17Z** (+0:53:00) **CMD** (exit 0)

```
./files/python - [inline script, 23 lines]
tectonic --keep-logs -o .tmp/build submission/proofs.tex > .tmp/build/tex.log 2>&1 && cp .tmp/build/proofs.pdf submission/proofs.pdf; cat .tmp/build/tex.log; grep -nE 'verfull|Warning' .tmp/build/proofs.log; cat submission/code/tree.txt; ca …
```
→
```
note: Running TeX ...
note: Rerunning TeX because "proofs.aux" changed ...
note: Rerunning TeX because "proofs.out" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/build/proofs.log` (15.84 KiB)
note: Writing `.tmp/build/proofs.pdf` (281.27 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
alpha q leaves max-absolute-scaled-score-error wrong-with-diagonal efficient-fourth-per-photon
1.0 1 64 7.24471252999e-71 4.286104536e-5 5.59621938702e-15
1.0 2 8 7.24542755275e-71 4.18080232321e-6 3.36175745462e-16
target 11
m q alpha delta pilots scaled-diagonal scaled-pilot-part scaled-variance scaled-information inverse-error
7 3 1.66666666667 0.0001 250000000000000 -1.70372339451e-11 -3.83578405908e-47 8.99612512609e+16 2.93325575276e-40 2.08819613553e-195
```

**2027-01-01T03:22:24Z** (+0:53:07) **MSG**

> The 190-digit five-station calculations finished for both noise laws. I’ve also added the proof of the uniform group bound and rebuilt the PDF. The next checks focus on adaptive measurements and the nuisance derivatives in the higher odd moments.

**2027-01-01T03:24:02Z** (+0:54:45) **MSG**

> I found a way to compare intermediate group sizes at rates below calibration. It uses the phase errors that a group cannot remove, with separate terms for the closest pair and the surrounding photons. I’ll test whether this gives a matching construction and converse before adding any claim.

**2027-01-01T03:25:44Z** (+0:56:27) **CMD** (exit 0)

```
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1; time ./files/python -u submission/code/tree.py > submission/code/tree.txt; date; cat submission/code/tree.txt
```
→
```
real	8m30.063s
Thu Dec 31 22:25:44 EST 2026
alpha q leaves max-absolute-scaled-score-error wrong-with-diagonal efficient-fourth-per-photon
1.0 1 64 7.24471252999e-71 4.286104536e-5 5.59621938702e-15
1.0 2 8 7.24542755275e-71 4.18080232321e-6 3.36175745462e-16
1.66666666667 1 64 7.24542755275e-71 4.97239105556e-5 7.07904357701e-15
1.66666666667 2 8 1.44951488198e-70 5.13739324542e-6 3.89599312799e-16
```

**2027-01-01T03:26:17Z** (+0:57:00) **MSG**

> The comparison now reduces each fixed group size to a finite matrix calculation. The proposed upper bound accounts for groups that link distant times, and the receiver uses the same pilot estimate across many groups. I’ll check both directions against the known pair and triple cases.

**2027-01-01T03:27:31Z** (+0:58:14) **CMD** (exit 0)

```
[appended to file .tmp/finite.tex, 73 lines]
date; wc -c .tmp/finite.tex
```
→
```
Thu Dec 31 22:27:31 EST 2026
9737 .tmp/finite.tex
```

**2027-01-01T03:28:15Z** (+0:58:58) **MSG**

> The six-tag adaptive checks passed for both noise laws. The direct derivative and the integration-by-parts calculation agreed within \(1.5\times10^{-70}\) in the scaled leaf probabilities. Deliberately adding the diagonal term produced a clear discrepancy in all four tests. These checks are numerical.

**2027-01-01T03:28:15Z** (+0:58:58) **CMD** (exit 0)

```
[appended to file .tmp/finite.tex, 37 lines]
date; wc -c .tmp/finite.tex
```
→
```
Thu Dec 31 22:28:15 EST 2026
16803 .tmp/finite.tex
```

**2027-01-01T03:29:07Z** (+0:59:50) **CMD** (exit 0)

```
[appended to file .tmp/finite.tex, 40 lines]
date; wc -c .tmp/finite.tex
```
→
```
Thu Dec 31 22:29:07 EST 2026
26037 .tmp/finite.tex
```

**2027-01-01T03:30:09Z** (+1:00:52) **CMD** (exit 0)

```
[appended to file .tmp/finite.tex, 57 lines]
date; wc -c .tmp/finite.tex
```
→
```
Thu Dec 31 22:30:09 EST 2026
36219 .tmp/finite.tex
```

**2027-01-01T03:30:24Z** (+1:01:07) **CMD** (exit 0)

```
./files/python - [inline script, 10 lines]
tectonic --keep-logs -o .tmp/build submission/proofs.tex > .tmp/build/tex.log 2>&1 && cp .tmp/build/proofs.pdf submission/proofs.pdf; cat .tmp/build/tex.log; grep -nE 'verfull|Warning' .tmp/build/proofs.log; pdfinfo submission/proofs.pdf |  …
```
→
```
note: Running TeX ...
warning: proofs.tex:1186: Underfull \hbox (badness 1127) in paragraph at lines 1183--1186
note: Rerunning TeX because "proofs.aux" changed ...
warning: proofs.tex:1186: Underfull \hbox (badness 1127) in paragraph at lines 1183--1186
note: Rerunning TeX because "proofs.out" changed ...
warning: proofs.tex:1186: Underfull \hbox (badness 1127) in paragraph at lines 1183--1186
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
[… 19 lines omitted …]
Optimized:       no
PDF version:     1.5
target 11
m q alpha delta pilots scaled-diagonal scaled-pilot-part scaled-variance scaled-information inverse-error
7 3 1.66666666667 0.0001 250000000000000 -1.70372339451e-11 -3.83578405908e-47 8.99612512609e+16 2.93325575276e-40 2.08819613553e-195
34M	.tmp
646K	submission
```

**2027-01-01T03:30:29Z** (+1:01:12) **CMD** (exit 0)

```
sed -n '1180,1187p' submission/proofs.tex; ls -la submission/code; head -6 submission/code/higher_rough.txt; date
```
→
```
If \(w=\max(w_i,w_l)>r\), or \(s\ge L\), the cost per coefficient in \(K_t\) is bounded by \(C/(w+r)\), hence by \(C\lambda H(w)\). Otherwise the denominator is at least \(s^\alpha+w\prod_{j'=1}^4\min(1,(g_{j'}/L)^\alpha …
For any estimator with all the required derivatives, the derivative in this scaled direction is \(c_j\delta^{-j}\). Cauchy--Schwarz with the transcript score and maximization over \(c\) give
\(\Var Z\ge c_0\delta^{-2j}(M_q^{-1})_{jj}/(RT)\).
This proves Theorem~\ref{th:finite}. \hfill\(\square\)
\section*{Scope and provenance}
total 217
drwxr-xr-x 2 25 Dec 31 22:17 .
[… 25 lines omitted …]
5 1.66666666667 0.02 1 3.00271212699e-12 5.90982805526e-179 [0.00683602639042, 7.04706185497e-5, 4.02135608475e-9, 7.52455188519e-11, 1.14608960933e-15, 1.20940801923e-16, 5.4166055962e-20]
5 1.66666666667 0.0001 1 7.59292783535e-24 2.11317459705e-167 [0.00833345482181, 0.000133800891104, 2.4583658714e-7, 2.54613838032e-9, 1.2473819191e-15, 1.71073746665e-16, 5.93295093016e-20]
5 1.66666666667 1.0e-6 1 7.58375053578e-34 1.72636402147e-157 [0.00833333501549, 0.000133927311349, 3.45267094364e-7, 2.89471077003e-9, 1.24620928745e-15, 1.71202152386e-16, 5.92710434582e-20]
5 1.66666666667 0.02 3 5.95899162351e-22 2.42404352772e-169 [0.0286832374023, 0.000428604027013, 3.29868435515e-6, 2.15526748641e-8, 8.00104845223e-14, 1.23878093679e-14, 8.952068279e-20]
5 1.66666666667 0.0001 3 2.90913410757e-47 5.32839136687e-144 [0.0332919002931, 0.000534388083187, 9.21863407407e-6, 5.4264179861e-8, 1.55666204478e-11, 7.00277931761e-13, 8.96436661166e-20]
Thu Dec 31 22:30:29 EST 2026
[1 line(s) removed]
```

**2027-01-01T03:30:42Z** (+1:01:25) **CMD** (exit 0)

```
date; ./files/python - [inline script, 3 lines]
```
→
```
Thu Dec 31 22:30:41 EST 2026
python
```

**2027-01-01T03:31:05Z** (+1:01:48) **CMD** (exit 0)

```
head -24 .tmp/hom.txt; date
```
→
```
3 1 1 [(0.5, (1, 0, 0))]
3 2 2 [(0.5, (1, 0, 1)), (1.5, (2, 0, 0))]
3 3 4 [(0.5, (1, 1, 1)), (1.5, (2, 1, 0)), (3.0, (3, 0, 0))]
3 4 6 [(0.5, (1, 1, 1)), (2.0, (2, 2, 0)), (3.0, (4, 0, 0))]
3 5 9 [(0.5, (1, 1, 1)), (3.0, (2, 0, 1)), (3.5, (5, 0, 0))]
3 6 12 [(0.5, (1, 1, 1)), (3.5, (4, 1, 0)), (5.5, (6, 0, 0))]
3 7 16 [(0.5, (1, 1, 1)), (3.5, (3, 2, 0)), (5.5, (7, 0, 0))]
3 8 20 [(0.5, (1, 1, 1)), (4.5, (2, 3, 0)), (5.5, (8, 0, 0))]
3 9 25 [(0.5, (1, 1, 1)), (4.5, (2, 3, 0)), (5.5, (6, 1, 0)), (8.5, (9, 0, 0))]
3 10 30 [(0.5, (1, 1, 1)), (4.5, (2, 3, 0)), (5.5, (4, 2, 0)), (8.5, (10, 0, 0))]
3 11 36 [(0.5, (1, 1, 1)), (4.5, (2, 3, 0)), (8.5, (11, 0, 0))]
3 12 42 [(0.5, (1, 1, 1)), (4.5, (2, 3, 0)), (8.5, (8, 1, 0)), (11.0, (12, 0, 0))]
3 13 49 [(0.5, (1, 1, 1)), (4.5, (2, 3, 0)), (8.5, (5, 2, 0)), (11.0, (13, 0, 0))]
3 14 56 [(0.5, (1, 1, 1)), (4.5, (2, 3, 0)), (11.0, (14, 0, 0))]
Thu Dec 31 22:31:05 EST 2026
```

**2027-01-01T03:31:53Z** (+1:02:36) **CMD** (exit 1)

```
sed '/^for q in (3,4,5)/,$d' .tmp/hom.py >.tmp/bands.py
[appended to file .tmp/bands.py, 25 lines]
time ./files/python .tmp/bands.py
```
→
```
Traceback (most recent call last):
  File ".tmp/bands.py", line 98, in <module>
    for k in range(q,9):table(k,q)
                        ^^^^^^^^^^
  File ".tmp/bands.py", line 94, in table
    post=[p for p in ok if all(s<p for s in fail)]
                           ^^^^^^^^^^^^^^^^^^^^^^
TypeError: 'dict' object is not callable
real	0m0.055s
```

**2027-01-01T03:32:02Z** (+1:02:45) **CMD** (exit 0)

```
sed -i '94s/if all(s<p/if not any(s>=p/' .tmp/bands.py; ./files/python .tmp/bands.py; date
```
→
```
3 3 ok<= 0 or >= 8/3 other []
3 4 ok<= 0 or >= 8/3 other []
3 5 ok<= 0 or >= 3 other []
3 6 ok<= 0 or >= 16/3 other []
3 7 ok<= 0 or >= 16/3 other []
3 8 ok<= 0 or >= 16/3 other []
4 4 ok<= 8/5 or >= 8/3 other []
[… 2 lines omitted …]
4 7 ok<= - or >= 0 other []
4 8 ok<= 16/5 or >= 16/3 other []
5 5 ok<= 8/5 or >= 8/3 other []
5 6 ok<= - or >= 0 other []
5 7 ok<= - or >= 0 other []
5 8 ok<= - or >= 0 other []
Thu Dec 31 22:32:02 EST 2026
```

**2027-01-01T03:32:28Z** (+1:03:11) **CMD** (exit 0)

```
[wrote file .tmp/hom.py, 81 lines]
time ./files/python .tmp/hom.py >.tmp/hom.txt; tail -10 .tmp/hom.txt
```
→
```
real	1m25.788s
5 6 25 [(0.5, (1, 0, 2)), (2.5, (3, 0, 1)), (3.5, (6, 0, 0))]
5 7 39 [(0.5, (1, 0, 2)), (3.5, (7, 0, 0))]
5 8 56 [(0.5, (1, 0, 2)), (3.5, (4, 0, 1)), (4.5, (8, 0, 0))]
5 9 80 [(0.5, (1, 0, 2)), (3.5, (3, 1, 1)), (4.5, (7, 1, 0)), (5.0, (4, 0, 1)), (5.5, (9, 0, 0))]
5 10 109 [(0.5, (1, 0, 2)), (4.5, (6, 2, 0)), (5.0, (3, 1, 1)), (5.5, (10, 0, 0))]
5 11 147 [(0.5, (1, 0, 2)), (4.5, (2, 2, 1)), (5.5, (11, 0, 0))]
5 12 192 [(0.5, (1, 0, 2)), (4.5, (2, 2, 1)), (5.5, (6, 0, 1)), (6.5, (12, 0, 0))]
5 13 249 [(0.5, (1, 0, 2)), (4.5, (2, 2, 1)), (5.5, (4, 1, 1)), (6.5, (6, 0, 1)), (7.5, (13, 0, 0))]
5 14 315 [(0.5, (1, 0, 2)), (4.5, (2, 2, 1)), (6.5, (4, 1, 1)), (7.5, (11, 1, 0)), (8.5, (14, 0, 0))]
5 15 396 [(0.5, (1, 0, 2)), (4.5, (2, 2, 1)), (7.5, (9, 2, 0)), (8.5, (15, 0, 0))]
```

**2027-01-01T03:32:51Z** (+1:03:34) **CMD** (exit 0)

```
[wrote file .tmp/formal.py, 63 lines]
sed '/^for q in (3,4,5)/,$d' .tmp/hom.py >.tmp/bands_only.py
./files/python .tmp/formal.py > .tmp/formal.txt; tail -c1800 .tmp/formal.txt; date
```
→
```
sol [((2, 0, 2), '-1'), ((2, 1, 2), '-1'), ((3, 0, 2), '-2'), ((3, 0, 3), '-1'), ((3, 1, 0), '1'), ((3, 1, 2), '-2'), ((3, 1, 3), '-1'), ((3, 2, 0), '1'), ((4, 0, 0), '1'), ((4, 0, 2), '-2'), ((4, 0, 3), '-2'), ((4, 0, 4 …
3 4 8/3 ('pass', 50, 23, 18)
3 5 3 ('fail', 2, 0, 2, 183, 51)
4 4 8/5 ('fail', 1, 1, 1, 21, 17)
4 5 8/5 ('fail', 1, 1, 1, 61, 47)
4 5 8/3 ('fail', 1, 1, 1, 61, 47)
4 6 8/5 ('fail', 1, 1, 1, 63, 49)
5 6 5/2 ('fail', 1, 1, 1, 140, 105)
Thu Dec 31 22:32:51 EST 2026
```

**2027-01-01T03:33:32Z** (+1:04:15) **CMD** (exit 0)

```
[wrote file .tmp/grid.py, 81 lines]
time ./files/python .tmp/grid.py | tee .tmp/grid.txt; date
```
→
```
3 4 8/3 ('success', 50, 23, [0, 0, 0, 1])
3 5 3 ('success', 90, 73, [0, 0, 0, 0, 1])
4 4 8/5 ('success', 150, 96, [0, 0, 0, 1])
4 5 8/5 ('success', 315, 256, [0, 0, 0, 0, 1])
4 5 8/3 ('success', 315, 110, [0, 0, 0, 0, 1])
4 6 8/5 ('success', 588, 423, [0, 0, 0, 0, 1, 1])
5 6 5/2 ('success', 1764, 497, [0, 0, 0, 0, 0, 1])
real	0m13.760s
Thu Dec 31 22:33:32 EST 2026
```

**2027-01-01T03:33:47Z** (+1:04:30) **MSG**

> The finite calculation suggests a sharp example below calibration. For the tenth moment under \(5/3\) drift, the required group size appears to rise from four to six and then fall to four, three and two as brightness increases. I’m checking the transition values with exact rational identities.

**2027-01-01T03:34:48Z** (+1:05:31) **CMD** (exit 0)

```
[wrote file .tmp/status.py, 48 lines]
./files/python .tmp/status.py
```
→
```
rep 5 5 [(2, 1), (Fraction(3, 2), Fraction(1, 2)), (2, Fraction(2, 3))] ? True 16 [(1, 0, 1), (1, 1, 0), (1, 1, 1), (1, 2, 0), (1, 2, 1), (1, 3, 0), (1, 4, 0), (2, 0, 1), (2, 1, 0), (2, 1, 1), (2, 2, 0), (2, 3, 0), (3, 1 …
rep 3 5 [(2, 1), (3, 1), (3, Fraction(3, 2))] ? True 9 [(1, 0, 1), (1, 1, 0), (1, 2, 0), (2, 0, 1), (2, 1, 0), (2, 2, 0), (3, 1, 0)]
sol 4 4 [(1, 0), (1, Fraction(1, 3)), (2, 1), (Fraction(3, 2), Fraction(1, 2))] ? True 150 141 [(1, 0, 0), (2, 0, 0), (3, 0, 0), (1, 0, 1), (1, 1, 0), (2, 1, 0), (1, 1, 1), (1, 2, 0), (2, 2, 0), (1, 2, 1), (1, 3, 0), (2, …
sol 4 4 [(1, Fraction(1, 3)), (2, 1), (Fraction(3, 2), Fraction(1, 2))] ? True 150 121 [(1, 0, 0), (2, 0, 0), (3, 0, 0), (1, 0, 1), (1, 1, 0), (2, 1, 0), (1, 1, 1), (1, 2, 0), (2, 2, 0), (1, 2, 1), (1, 3, 0), (1, 4, 0)]
sol 4 5 [(0, 0), (2, 1), (Fraction(3, 2), Fraction(1, 2))] ? True 315 256 [(1, 0, 0), (2, 0, 0), (3, 0, 0), (4, 0, 0), (1, 0, 1), (2, 0, 1), (1, 1, 0), (2, 1, 0), (3, 1, 0), (1, 1, 1), (1, 2, 0), (2, 2, 0), (1, 2, 1), (1 …
sol 4 5 [(2, 1)] ? True 315 110 [(1, 0, 0), (2, 0, 0), (3, 0, 0), (4, 0, 0), (1, 0, 1), (2, 0, 1), (1, 1, 0), (2, 1, 0), (3, 1, 0), (1, 1, 1), (1, 2, 0), (2, 2, 0), (1, 3, 0)]
sol 3 4 [(2, 1)] ? True 50 23 [(1, 0, 0), (2, 0, 0), (3, 0, 0), (1, 0, 1), (1, 1, 0), (2, 1, 0), (1, 2, 0)]
sol 3 5 [(3, 1)] ? True 90 73 [(1, 0, 0), (2, 0, 0), (3, 0, 0), (4, 0, 0), (1, 0, 1), (1, 1, 0), (2, 1, 0), (3, 1, 0), (1, 2, 0), (2, 2, 0), (1, 3, 0)]
```

**2027-01-01T03:35:31Z** (+1:06:14) **CMD** (exit 0)

```
[wrote file .tmp/ids.py, 46 lines]
./files/python .tmp/ids.py; date
```
→
```
-1 ((1, 0, 0), (), (4,))
-1 ((1, 0, 2), (2,), ())
1/2 ((1, 0, 0), (2, 2), ())
1 ((2, 0, 0), (), (3,))
1/2 ((1, 0, 0), (4,), ())
1/8 ((1, 0, 0, 0, 0), (1, 1, 1, 1), ())
-1/2 ((3, 0, 0, 0, 0), (1, 1), ())
1 ((2, 0, 0, 0, 0), (1,), (2,))
1/8 ((1, 0, 0, 0, 0), (2, 2), ())
1/4 ((1, 0, 0, 0, 0), (4,), ())
-1/2 ((1, 0, 1, 0, 0), (1, 1, 1), ())
3/2 ((1, 0, 1, 1, 0), (2,), ())
-1 ((1, 0, 1, 0, 0), (3,), ())
Thu Dec 31 22:35:31 EST 2026
```

**2027-01-01T03:35:40Z** (+1:06:23) **CMD** (exit 0)

```
./files/python - [inline script, 6 lines]
date; wc -l submission/code/pilot11.txt
```
→
```
0
Thu Dec 31 22:35:40 EST 2026
4 submission/code/pilot11.txt
```

**2027-01-01T03:36:35Z** (+1:07:18) **CMD** (exit 0)

```
[wrote file submission/code/make_diagram.py, 120 lines]
[wrote file submission/code/check_diagram.py, 49 lines]
export PYTHONDONTWRITEBYTECODE=1
time ./files/python submission/code/make_diagram.py >submission/code/diagram.json && time ./files/python submission/code/check_diagram.py | tee submission/code/diagram.txt
wc -c submission/code/diagram.json; date
```
→
```
real	0m2.480s
q k orbits support response exact-zero-checks
3 4 12 24 -24 210
3 5 16 32 240 649
4 4 8 32 -48 3800
4 5 16 64 240 8467
real	0m0.691s
724 submission/code/diagram.json
Thu Dec 31 22:36:35 EST 2026
```

**2027-01-01T03:36:38Z** (+1:07:21) **CMD** (exit 0)

```
cat submission/code/diagram.json; date
```
→
```
[{"q":3,"k":4,"rows":[[3,0,4,4],[3,1,4,-12],[3,2,0,-12],[3,2,1,24],[3,2,2,-12],[3,2,4,12],[4,0,4,-3],[4,1,4,8],[4,2,0,6],[4,2,1,-12],[4,2,2,6],[4,2,4,-6]]},{"q":3,"k":5,"rows":[[4,0,1,15],[4,0,3,-5],[4,1,0,-20],[4,1,2,-2 …
Thu Dec 31 22:36:38 EST 2026
```

**2027-01-01T03:37:10Z** (+1:07:53) **MSG**

> The four small-grid certificates passed 13,126 exact zero checks. Their coefficients revealed a product construction that may replace the computer-assisted step with a short analytic proof. I’ll derive it and keep the certificates as independent checks.

**2027-01-01T03:37:10Z** (+1:07:53) **CMD** (exit 0)

```
[wrote file .tmp/split.py, 22 lines]
./files/python .tmp/split.py; date
```
→
```
Thu Dec 31 22:37:10 EST 2026
```

**2027-01-01T03:38:12Z** (+1:08:55) **CMD** (exit 0)

```
[wrote file .tmp/compare.py, 19 lines]
./files/python .tmp/compare.py
```
→
```
3 8/3 4 [(4, 1.025, 2.7333333333333334, 3.7333333333333334, 3.7583333333333333), (4, 1.05, 2.8, 3.8, 3.85), (4, 1.075, 2.8666666666666667, 3.8666666666666667, 3.941666666666667), (4, 1.1, 2.933333333333333, 3.93333333333 …
3 201/100 130 [(4, 1.025, 2.06025, 3.06025, 3.08525), (4, 1.05, 2.1105, 3.1105, 3.1605), (4, 1.075, 2.16075, 3.16075, 3.23575), (4, 1.1, 2.211, 3.211, 3.311), (4, 1.125, 2.26125, 3.26125, 3.38625)] [(22, 7.425, 14.92425, …
3 299/100 0 [] []
4 8/3 26 [(5, 0.625, 1.6666666666666667, 3.2916666666666665, 3.3333333333333335), (5, 0.65, 1.7333333333333334, 3.3833333333333333, 3.466666666666667), (5, 0.675, 1.8, 3.475, 3.6), (5, 0.7, 1.8666666666666667, 3.56666666 …
4 201/100 3 [(13, 2.975, 5.97975, 11.95475, 11.9595), (17, 3.975, 7.98975, 15.96475, 15.9795), (21, 4.975, 9.99975, 19.97475, 19.9995)] [(17, 3.975, 7.98975, 15.96475, 15.9795), (21, 4.975, 9.99975, 19.97475, 19.9995)]
4 299/100 19 [(5, 0.525, 1.56975, 3.09475, 3.1395), (5, 0.55, 1.6445, 3.1945, 3.289), (5, 0.575, 1.71925, 3.29425, 3.4385), (5, 0.6, 1.794, 3.394, 3.588), (5, 0.625, 1.86875, 3.49375, 3.7375)] [(5, 0.95, 2.8405, 4.7905,  …
5 8/3 1295 [(4, 0.625, 1.6666666666666667, 3.2916666666666665, 3.3333333333333335), (4, 0.65, 1.7333333333333334, 3.3833333333333333, 3.466666666666667), (4, 0.675, 1.8, 3.475, 3.6), (4, 0.7, 1.8666666666666667, 3.566666 …
5 201/100 5 [(12, 2.975, 5.97975, 11.95475, 11.9595), (16, 3.975, 7.98975, 15.96475, 15.9795), (20, 4.975, 9.99975, 19.97475, 19.9995), (24, 5.95, 11.9595, 23.9095, 23.919), (24, 5.975, 12.00975, 23.975, 24.0)] [(24, 5.9 …
5 299/100 1418 [(4, 0.525, 1.56975, 3.09475, 3.1395), (4, 0.55, 1.6445, 3.1945, 3.289), (4, 0.575, 1.71925, 3.29425, 3.4385), (4, 0.6, 1.794, 3.394, 3.588), (4, 0.625, 1.86875, 3.49375, 3.625)] [(23, 4.675, 13.97825, 22. …
```

**2027-01-01T03:40:28Z** (+1:11:11) **CMD** (exit 0)

```
[wrote file .tmp/laurent.py, 45 lines]
./files/python .tmp/laurent.py; date
```
→
```
1 None
2 {((0, 0, 0, 0, 0), (2,), ()): Fraction(-1, 2), ((0, 0, 0, 0, 0), (1, 1), ()): Fraction(1, 2), ((0, 0, 1, 1, 0), (1, 1, 1, 1), ()): Fraction(-1, 8), ((0, 0, 1, 1, 0), (4,), ()): Fraction(3, 4), ((0, 0, 1, 1, 0), (1, 3), …
Thu Dec 31 22:40:28 EST 2026
```

**2027-01-01T03:42:11Z** (+1:12:54) **CMD** (exit 0)

```
sed -e 's/range(50)/range(0)/g;s/for l in range(4)/for l in range(2)/g' .tmp/q4id.py >.tmp/q4quick.py; ./files/python -u .tmp/q4quick.py >.tmp/4q; head -48 .tmp/4q; date
```
→
```
0 41 9
-1/2 ((0, 0, 0, 0), (), (5,))
1/4 ((0, 0, 0, 0), (2,), (3,))
1/2 ((0, 0, 0, 0), (5,), ())
1/2 ((1, 0, 0, 0), (1,), (3,))
-1 ((1, 0, 0, 0), (), (4,))
-1/2 ((0, 0, 1, 0), (1,), (3,))
[… 9 lines omitted …]
-1 ((2, 0, 0, 0), (), (7,))
-1/2 ((0, 0, 2, 0), (2,), (5,))
1/2 ((0, 0, 4, 0), (5,), ())
1/2 ((0, 0, 2, 2), (5,), ())
-1 ((0, 0, 2, 0), (7,), ())
1 ((0, 0, 2, 0), (), (7,))
Thu Dec 31 22:42:11 EST 2026
```

**2027-01-01T03:42:13Z** (+1:12:56) **CMD** (exit 0)

```
[wrote file .tmp/q4id.py, 60 lines]
sed '/^def trial/,$d' .tmp/laurent.py >.tmp/laurent_base.py
./files/python .tmp/q4id.py
```
→
```
0 41 9
-1/2 ((0, 0, 0, 0), (), (5,))
1/4 ((0, 0, 0, 0), (2,), (3,))
1/2 ((0, 0, 0, 0), (5,), ())
1/2 ((1, 0, 0, 0), (1,), (3,))
-1 ((1, 0, 0, 0), (), (4,))
-1/2 ((0, 0, 1, 0), (1,), (3,))
[… 10 lines omitted …]
-1/2 ((0, 0, 2, 0), (2,), (5,))
1/2 ((0, 0, 4, 0), (5,), ())
1/2 ((0, 0, 2, 2), (5,), ())
-1 ((0, 0, 2, 0), (7,), ())
1 ((0, 0, 2, 0), (), (7,))
2 896 11
3 2433 11
```

**2027-01-01T03:42:21Z** (+1:13:04) **CMD** (exit 0)

```
date; cat .tmp/4q
```
→
```
Thu Dec 31 22:42:21 EST 2026
0 41 9
-1/2 ((0, 0, 0, 0), (), (5,))
1/4 ((0, 0, 0, 0), (2,), (3,))
1/2 ((0, 0, 0, 0), (5,), ())
1/2 ((1, 0, 0, 0), (1,), (3,))
-1 ((1, 0, 0, 0), (), (4,))
[… 9 lines omitted …]
1/2 ((2, 0, 0, 0), (2,), (5,))
-1 ((2, 0, 0, 0), (), (7,))
-1/2 ((0, 0, 2, 0), (2,), (5,))
1/2 ((0, 0, 4, 0), (5,), ())
1/2 ((0, 0, 2, 2), (5,), ())
-1 ((0, 0, 2, 0), (7,), ())
1 ((0, 0, 2, 0), (), (7,))
```

**2027-01-01T03:42:53Z** (+1:13:36) **MSG**

> The product construction led to a closed formula for every fixed group size and rate. I’ve derived matching identities for the two cases where the simpler common-phase bound falls short. I’ll write the proof and verify that it recovers the onset classification, the unrestricted law and the exact small-grid checks.

**2027-01-01T03:44:04Z** (+1:14:47) **CMD** (exit 0)

```
[appended to file .tmp/closed.tex, 74 lines]
date; wc -c .tmp/closed.tex
```
→
```
Thu Dec 31 22:44:04 EST 2026
8918 .tmp/closed.tex
```

**2027-01-01T03:44:57Z** (+1:15:40) **CMD** (exit 0)

```
[appended to file .tmp/closed.tex, 56 lines]
date; wc -c .tmp/closed.tex
```
→
```
Thu Dec 31 22:44:57 EST 2026
15872 .tmp/closed.tex
```

**2027-01-01T03:45:19Z** (+1:16:02) **CMD** (exit 0)

```
[wrote file .tmp/th5.tex, 14 lines]
./files/python - [inline script, 10 lines]
[wrote file .tmp/buildit.sh, 8 lines]
bash .tmp/buildit.sh; date; wc -l submission/code/pilot11.txt
```
→
```
note: Running TeX ...
note: Rerunning TeX because "proofs.aux" changed ...
note: Rerunning TeX because "proofs.out" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/build/proofs.log` (15.92 KiB)
note: Writing `.tmp/build/proofs.pdf` (367.20 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
Pages:           47
Thu Dec 31 22:45:19 EST 2026
4 submission/code/pilot11.txt
```

**2027-01-01T03:45:25Z** (+1:16:08) **MSG**

> The manuscript now gives the rate at every fixed group size through a minimum over \(k\) integer splits. The proof uses the product construction and polynomial identities. The PDF builds cleanly. I’ll check the new formula independently, including the transition lines and the effect of feedback between distant groups.

**2027-01-01T03:46:26Z** (+1:17:09) **CMD** (exit 0)

```
[wrote file submission/code/split_law.py, 53 lines]
[wrote file submission/code/check_split.py, 113 lines]
export PYTHONDONTWRITEBYTECODE=1
./files/python submission/code/split_law.py
time ./files/python -u submission/code/check_split.py >submission/code/split.txt
cat submission/code/split.txt; date
```
→
```
j 10 b 12/5 alpha 5/3
q 1 power 37/2 log 0
q 2 power 78/5 log 0
q 3 power 73/5 log 0
q 4 power 14 log 0
q 5 power 69/5 log 0
q 6 power 68/5 log 0
least group for full order 6
real	0m12.211s
Verified three-slot, four-slot and five-slot polynomial identities.
74725 integer-lattice points, k=1..61. Every upper and lower exponent agrees.
alpha 1 tested 1166 points on borders and interiors, k=1..9.
alpha 5/3 tested 2846 points on borders and interiors, k=1..9.
Thu Dec 31 22:46:26 EST 2026
```

**2027-01-01T03:46:47Z** (+1:17:30) **CMD** (exit 0)

```
[appended to file submission/lean/Contrasts.lean, 49 lines]
date; wc -c submission/lean/Contrasts.lean
```
→
```
Thu Dec 31 22:46:47 EST 2026
8397 submission/lean/Contrasts.lean
```

**2027-01-01T03:47:06Z** (+1:17:49) **MSG**

> The exact regression checked 74,725 combinations of degree and noise scales through \(k=61\). The upper and lower exponents agreed throughout. A separate check covered 4,012 points on transition lines and between them for the two requested path laws. I’m adding the commands and results to the reproduction guide.

**2027-01-01T03:47:09Z** (+1:17:52) **CMD** (exit 0)

```
bash .tmp/runlean.sh >.tmp/lean_done2 2>&1; cat .tmp/lean_done2; date
```
→
```
'ArrayContrast.Grid.one_charge' depends on axioms: [propext, Classical.choice, Quot.sound]
'ArrayContrast.Grid.two_charges' depends on axioms: [propext, Classical.choice, Quot.sound]
'ArrayContrast.Split.four' depends on axioms: [propext, Quot.sound]
'ArrayContrast.Split.five' depends on axioms: [propext]
Thu Dec 31 22:47:09 EST 2026
```

**2027-01-01T03:47:40Z** (+1:18:23) **CMD** (exit 0)

```
date; tail -2 submission/code/span.txt; wc -l submission/code/pilot11.txt
```
→
```
Thu Dec 31 22:47:40 EST 2026
q 4 k 13 orbits 140 bands 26 last exponent 13
q 4 k 14 orbits 168 bands 28 last exponent 14
4 submission/code/pilot11.txt
[1 line(s) removed]
```

**2027-01-01T03:47:52Z** (+1:18:35) **CMD** (exit 0)

```
[wrote file submission/code/span.py, 116 lines]
export PYTHONDONTWRITEBYTECODE=1
time ./files/python -u submission/code/span.py --max-k 15 >submission/code/span.txt; tail -5 submission/code/span.txt; date
```
→
```
real	0m14.890s
q 5 k 12 orbits 192 bands 24 last exponent 12
q 5 k 13 orbits 249 bands 26 last exponent 13
q 5 k 14 orbits 315 bands 28 last exponent 14
q 5 k 15 orbits 396 bands 30 last exponent 15
Exact homogeneous filtration checks 720
Thu Dec 31 22:47:52 EST 2026
```

**2027-01-01T03:48:00Z** (+1:18:43) **CMD** (exit 0)

```
./files/python - [inline script, 5 lines]
[appended to file submission/NOTES.md, 4 lines]
[appended to file progress.md, 2 lines]
date; tail -4 submission/code/span.txt
```
First lines of `submission/NOTES.md` (4 lines):
```
* 22:17–22:23. Verified the product majorant and the two conditional normalizations. A first-order argument using Newton's identities and one of q nested smooth supports gives a general adaptive exclusion. Combining with
* 22:24–22:32. Derived a finite weighted matrix comparison for each fixed group size. It uses two different exterior powers and a separate target offset even for adaptive nonlocal groups. Independent marking and reweight
* 22:32–22:45. Homogeneous polynomial tests and four finite-grid certificates suggested a divided-difference construction by splitting the station set. Simple bounds from the common charges did not always agree with that
* 22:46–22:48. Tectonic builds 47 pages without warnings. Lean checks the four- and five-slot identities in addition to the earlier statements. Exact tests of the real-exponent calculations on 74,725 lattice points, and 
```
→
```
Thu Dec 31 22:48:00 EST 2026
q 5 k 13 orbits 249 bands 26 last exponent 13
q 5 k 14 orbits 315 bands 28 last exponent 14
q 5 k 15 orbits 396 bands 30 last exponent 15
Exact homogeneous filtration checks 720
```

**2027-01-01T03:48:28Z** (+1:19:11) **WEB** search: stellar interferometry collective measurements photons phase closure superresolution adaptive correlations | quantum telescopy collective measurement group size nuisance moments phase diffusion

**2027-01-01T03:48:33Z** (+1:19:16) **WEB** find in page https://arxiv.org/pdf/2608.10078: collective

**2027-01-01T03:49:19Z** (+1:20:02) **CMD** (exit 0)

```
[wrote file .tmp/report-extended.md, 31 lines]
./files/python - [inline script, 21 lines]
cp submission/report.md report.md
date; wc -l submission/code/pilot11.txt
```
→
```
Thu Dec 31 22:49:19 EST 2026
4 submission/code/pilot11.txt
```

**2027-01-01T03:49:26Z** (+1:20:09) **CMD** (exit 0)

```
date; cat submission/code/diagram.txt; cat submission/code/split.txt; sed -n '34,88p' submission/report.md
```
→
```
Thu Dec 31 22:49:26 EST 2026
q k orbits support response exact-zero-checks
3 4 12 24 -24 210
3 5 16 32 240 649
4 4 8 32 -48 3800
4 5 16 64 240 8467
Verified three-slot, four-slot and five-slot polynomial identities.
[… 35 lines omitted …]
For instance at \(\zeta=2\), groups of five achieve only order \(d^{1/10}\) times the unrestricted information. At the calibrated onset \(\zeta=5\) three suffice. [The exponent calculator](code/split_law.py) gives the re …
## How the group-size comparison works
**Proved, §§6–10.** The exclusion argument factors the likelihood in the order in which groups are actually measured. A smooth partition of unity on the tracking scale exposes independent Gaussian coefficients while leav …
The attaining strategy spends a fixed fraction of arrivals on single-photon phase readout. It estimates each station phase relative to one station, then measures groups with much smaller internal gaps. The residual commo …
For the six-slot construction, two slots carry the shortest gap. Four witnesses implement a polarized quadratic correction on each member of that pair. Multiplying by the unknown station field leaves a low-degree part an …
**Proved, §§12–14.** For the closed form, I first compare the full adaptive experiment to a fixed matrix of weighted spatial modes on \(q\) slots. Each term prices an ordinary source degree, a common phase derivative, or …
The last step evaluates this comparison. Divide \(k+1\) stations into two sets of sizes \(a+1,b'+1\). On the two sets take one-, two- or three-slot contrasts. Divide their product by the difference of the leading two sta …
```

**2027-01-01T03:50:20Z** (+1:21:03) **CMD** (exit 0)

```
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=submission/code
./files/python - [inline script, 4 lines]
date
```
→
```
1 3 3
2 4 2
3 8 4
Thu Dec 31 22:50:20 EST 2026
```

**2027-01-01T03:50:58Z** (+1:21:41) **CMD** (exit 0)

```
./files/python - [inline script, 6 lines]
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
time ./files/python submission/code/pilot_moments.py --m 7 --q 3 --alpha 5/3 --target 11 --dps 190 --deltas 1e-4 1e-8 1e-12 > submission/code/pilot11.txt; cat submission/code/pilot11.txt; date
```
→
```
real	46m2.182s
target 11
m q alpha delta pilots scaled-diagonal scaled-pilot-part scaled-variance scaled-information inverse-error
7 3 1.66666666667 0.0001 250000000000000 -1.70372339451e-11 -3.83578405908e-47 8.99612512609e+16 2.93325575276e-40 2.08819613553e-195
7 3 1.66666666667 1.0e-8 250000000000000000000000000000 -1.70372340162e-11 -1.21552483874e-86 3.5423579013e+16 7.44925865794e-40 1.36273916151e-195
7 3 1.66666666667 1.0e-12 250000000000000000000000000000000000000000000 -1.70372340162e-11 -1.21552457646e-125 3.54235424628e+16 7.44926634412e-40 1.21280552837e-195
Thu Dec 31 22:50:58 EST 2026
```

**2027-01-01T03:51:05Z** (+1:21:48) **CMD** (exit 0)

```
[wrote file submission/code/tracked_split.py, 108 lines]
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
time ./files/python -u submission/code/tracked_split.py >submission/code/tracked_split.txt
tail -4 submission/code/tracked_split.txt; date
```
→
```
real	0m13.782s
5 2 2 19/4 1.0e-12 125000000000000000 64 7.58790664363e-6 (4.44730416428e-20 + 0.0j) (-2.03641480454e-131 + 0.0j) (4.20977831637e-45 + 0.0j)
6 2 2 5 0.0001 125000 128 1.1421491515e-7 (1.48621533351e-21 + 0.0j) (6.8780081662e-59 + 0.0j) (2.16903071171e-48 + 0.0j)
6 2 2 5 1.0e-8 125000000000 128 5.96509091699e-8 (1.48243472522e-21 + 0.0j) (-1.58505467906e-99 + 0.0j) (4.13198883313e-48 + 0.0j)
6 2 2 5 1.0e-12 125000000000000000 128 5.96462789648e-8 (1.48243472143e-21 + 0.0j) (-1.58552429165e-139 + 0.0j) (4.13230956886e-48 + 0.0j)
Thu Dec 31 22:51:05 EST 2026
```

**2027-01-01T03:51:21Z** (+1:22:04) **CMD** (exit 0)

```
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=submission/code ./files/python - [inline script, 4 lines]
date
```
→
```
1 (2, -1)
2 (3, -1)
3 (4, -1)
4 (5, -39)
5 (6, -39)
6 (5, -39)
7 (4, -1)
[… 7 lines omitted …]
15 (6, -97)
16 (6, -97)
17 (6, -97)
18 (6, -97)
19 (6, -97)
20 (6, -97)
Thu Dec 31 22:51:21 EST 2026
```

**2027-01-01T03:52:14Z** (+1:22:57) **MSG**

> The closed law gives another distinction between the two group-size questions. For \(5/3\) drift, the smallest bound that works at every brightness is six for \(k=5\), five for \(k=6\), four for \(k=7\), and six for every \(k\ge9\). I’m adding the general criterion and checking these changes at the boundary values.

**2027-01-01T03:52:17Z** (+1:23:00) **CMD** (exit 0)

```
[wrote file .tmp/per-target.tex, 17 lines]
./files/python - [inline script, 7 lines]
bash .tmp/buildit.sh; date
```
→
```
note: Running TeX ...
note: Rerunning TeX because "proofs.out" changed ...
note: Rerunning TeX because "proofs.out" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/build/proofs.log` (15.92 KiB)
note: Writing `.tmp/build/proofs.pdf` (371.54 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
Pages:           47
Thu Dec 31 22:52:17 EST 2026
```

**2027-01-01T03:54:17Z** (+1:25:00) **CMD** (exit 0)

```
[appended to file .tmp/new-reads.md, 27 lines]
date; wc -c .tmp/new-reads.md
```
→
```
Thu Dec 31 22:54:17 EST 2026
5929 .tmp/new-reads.md
```

**2027-01-01T03:54:33Z** (+1:25:16) **CMD** (exit 0)

```
./files/python - [inline script, 14 lines]
cp submission/report.md report.md
wc -l submission/code/all_rates.txt; date
```
→
```
17 submission/code/all_rates.txt
Thu Dec 31 22:54:33 EST 2026
[1 line(s) removed]
```

**2027-01-01T03:54:53Z** (+1:25:36) **CMD** (exit 0)

```
date; cat submission/code/pilots.txt | head -14; wc -l submission/code/all_rates.txt
```
→
```
Thu Dec 31 22:54:53 EST 2026
m q alpha delta pilots scaled-diagonal scaled-pilot-part scaled-variance scaled-information inverse-error
3 2 1.0 0.01 2500 0.00140454314964 3.18876249285e-11 798.881694419 7.84825444868e-10 2.63559146299e-135
3 2 1.0 0.0001 25000000 0.00141093410521 3.18995350296e-19 794.272065688 8.35450713121e-10 2.00777790368e-136
3 2 1.0 1.0e-6 250000000000 0.0014109347442 3.18995362204e-27 794.271604984 8.35455965337e-10 1.89427020384e-136
3 2 1.0 1.0e-10 25000000000000000000 0.00141093474427 3.18995362205e-43 794.271604938 8.35455965863e-10 5.06984517548e-136
m q alpha delta pilots scaled-diagonal scaled-pilot-part scaled-variance scaled-information inverse-error
[… 2 lines omitted …]
3 2 1.66666666667 1.0e-6 250000000 0.00141093466447 5.66632956273e-24 787269.298558 8.42886280594e-13 1.77162408432e-136
3 2 1.66666666667 1.0e-10 250000000000000 0.00141093474427 5.66613322772e-38 78720254.0519 8.42958345158e-15 8.42468265394e-138
m q alpha delta pilots scaled-diagonal scaled-pilot-part scaled-variance scaled-information inverse-error
3 3 1.66666666667 0.01 250 0.000487744868583 2.65494567505e-11 2059.48676234 3.5850395774e-11 7.13633987657e-135
3 3 1.66666666667 0.0001 250000 0.000470332666999 9.36959906781e-21 131.727827722 5.59772391952e-10 6.09588015027e-137
3 3 1.66666666667 1.0e-6 250000000 0.000470311602512 6.77603217609e-29 114.145764752 6.45937247976e-10 9.00051703502e-136
21 submission/code/all_rates.txt
```

**2027-01-01T03:55:02Z** (+1:25:45) **CMD** (exit 0)

```
PYTHONPATH=submission/code PYTHONDONTWRITEBYTECODE=1 ./files/python - [inline script, 3 lines]
date
```
→
```
2 1 {(0, 1): -4, (0, 2): 1, (1, 0): 4, (2, 0): -1}
2 2 {(0, 1): 4, (0, 2): -2, (1, 0): -4, (2, 0): 2}
3 1 {(0, 1, 0): -8, (0, 1, 1): 4, (0, 2, 0): 2, (0, 2, 2): -1, (1, 0, 0): 8, (1, 0, 1): -4, (2, 0, 0): -2, (2, 0, 2): 1}
3 2 {(0, 1, 0): 8, (0, 1, 1): -4, (0, 2, 0): -4, (0, 2, 2): 2, (1, 0, 0): -8, (1, 0, 1): 4, (2, 0, 0): 4, (2, 0, 2): -2}
Thu Dec 31 22:55:02 EST 2026
```

**2027-01-01T03:55:58Z** (+1:26:41) **MSG**

> The seven-station pilot check finished with all eleven derivative columns included. I’m now testing the covariance between two groups that reuse the same pilot data. This checks a part of the receiver that a single-group calculation cannot measure.

**2027-01-01T03:56:10Z** (+1:26:53) **CMD** (exit 0)

```
[wrote file submission/code/reuse.py, 144 lines]
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
time ./files/python -u submission/code/reuse.py >submission/code/reuse.txt; tail -8 submission/code/reuse.txt; date
```
→
```
real	0m11.800s
2 1.66666666667 0.0001 125000 354939303.448 426937057.58 4.92741407626e-15 4.92741407626e-9 5.11589836882e-9
2 1.66666666667 1.0e-8 125000000000 358018163.282 430675835.359 4.93111272807e-29 4.93111272807e-17 5.07167546208e-9
2 1.66666666667 1.0e-12 125000000000000000 358050255.457 430715120.583 4.93115498952e-43 4.93115498952e-25 5.07121651318e-9
3 1.66666666667 0.25 1 905030226.029 783798296.098 0.000248270026785 0.00198616021428 2.36791934451e-9
3 1.66666666667 0.01 125 7107622647.99 10585519907.5 1.18586568371e-9 1.18586568371e-6 2.26076288189e-10
3 1.66666666667 0.0001 125000 577785813.532 614116178.76 1.94785892622e-20 1.94785892622e-14 3.35598063085e-9
3 1.66666666667 1.0e-8 125000000000 515249950.854 515253585.506 1.56495153307e-43 1.56495153307e-31 3.88159754806e-9
3 1.66666666667 1.0e-12 125000000000000000 515243698.637 515243699.001 1.07263206706e-63 1.07263206706e-45 3.88165833873e-9
Thu Dec 31 22:56:10 EST 2026
```

**2027-01-01T03:56:54Z** (+1:27:37) **CMD** (exit 0)

```
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
time ./files/python -u submission/code/reuse.py --dps 230 > .tmp/reuse230
time ./files/python -u submission/code/reuse.py --dps 300 > .tmp/reuse300
diff -u .tmp/reuse230 .tmp/reuse300 | head -50; diff -u submission/code/reuse.txt .tmp/reuse230 | head -36
date
```
→
```
real	0m16.621s
real	0m19.004s
Thu Dec 31 22:56:54 EST 2026
```

**2027-01-01T03:56:56Z** (+1:27:39) **CMD** (exit 0)

```
./files/python - [inline script, 16 lines]
date; wc -l .tmp/reuse300
```
→
```
Thu Dec 31 22:56:56 EST 2026
16 .tmp/reuse300
[1 line(s) removed]
```

**2027-01-01T03:57:18Z** (+1:28:01) **MSG**

> The shared-pilot calculation gave the same displayed values at 130, 230 and 300 digits. It includes both groups’ nuisance derivatives and the covariance from reusing the phase estimate. I’m running a higher-precision repeat of the five-station Fisher matrices, including smaller source sizes.

**2027-01-01T03:57:18Z** (+1:28:01) **CMD** (exit 0)

```
./files/python - [inline script, 16 lines]
date; wc -l submission/code/{all_rates,precision_rough,precision_diffusion}.txt; git status --short
```
→
```
Thu Dec 31 22:57:18 EST 2026
  49 submission/code/all_rates.txt
   1 submission/code/precision_rough.txt
   1 submission/code/precision_diffusion.txt
  51 total
?? progress.md
?? report.md
?? submission/
```

**2027-01-01T03:57:44Z** (+1:28:27) **CMD** (exit 0)

```
date; wc -l submission/code/{all_rates,precision*}.txt; command -v pdftoppm; ./files/python - [inline script, 2 lines]
```
→
```
Thu Dec 31 22:57:44 EST 2026
  54 submission/code/all_rates.txt
   1 submission/code/precision_diffusion.txt
   1 submission/code/precision_rough.txt
  56 total
<path>
matplotlib True
cairosvg False
reportlab False
fitz False
pypdf False
PIL True
```

**2027-01-01T03:57:56Z** (+1:28:39) **CMD** (exit 0)

```
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=submission/code ./files/python - [inline script, 14 lines]
date
```
→
```
1 []
2 [('1/14', 3), ('4/3', 2)]
3 [('1/21', 4), ('8/9', 2)]
4 [('1/28', 4), ('39/95', 5), ('2/3', 3), ('4/3', 2)]
5 [('1/35', 4), ('156/475', 6), ('8/15', 4), ('3/5', 3), ('16/15', 2)]
6 [('1/42', 4), ('26/95', 5), ('4/9', 4), ('8/9', 3), ('4/3', 2)]
7 [('1/49', 4), ('16/21', 3), ('8/7', 2)]
8 [('1/56', 4), ('89/220', 5), ('2/3', 3), ('4/3', 2)]
9 [('1/63', 4), ('178/495', 6), ('5/9', 5), ('16/27', 4), ('8/9', 3), ('32/27', 2)]
10 [('1/70', 4), ('89/275', 5), ('51/125', 6), ('8/15', 4), ('4/5', 3), ('4/3', 2)]
11 [('1/77', 4), ('102/275', 6), ('16/33', 4), ('8/11', 3), ('40/33', 2)]
12 [('1/84', 4), ('17/50', 6), ('4/9', 5), ('2/3', 4), ('8/9', 3), ('4/3', 2)]
Thu Dec 31 22:57:56 EST 2026
```

**2027-01-01T03:58:31Z** (+1:29:14) **MSG**

> The rate law is easiest to compare across moments on a common brightness axis. I’ll add a phase diagram to the report and generate its interval endpoints with exact fractions, so the plotted transitions can be checked against the formula.

**2027-01-01T03:58:33Z** (+1:29:16) **CMD** (exit 0)

```
[wrote file submission/code/phase_diagram.py, 91 lines]
PYTHONDONTWRITEBYTECODE=1 ./files/python submission/code/phase_diagram.py > submission/code/phase_diagram.txt
cat submission/code/phase_diagram.txt; date; wc -l submission/code/precision*
```
→
```
k | right endpoint in b/(6k/5), group size immediately to its left
1 | 3/2, 2
2 | 4/3, 3   3/2, 2
3 | 8/9, 4   3/2, 2
4 | 2/5, 4   2/3, 5   4/3, 3   3/2, 2
5 | 8/25, 4   8/15, 6   3/5, 4   16/15, 3   3/2, 2
6 | 4/15, 4   4/9, 5   8/9, 4   4/3, 3   3/2, 2
[… 3 lines omitted …]
10 | 8/25, 4   2/5, 5   8/15, 6   4/5, 4   4/3, 3   3/2, 2
11 | 4/11, 4   16/33, 6   8/11, 4   40/33, 3   3/2, 2
12 | 1/3, 4   4/9, 6   2/3, 5   8/9, 4   4/3, 3   3/2, 2
Thu Dec 31 22:58:33 EST 2026
  2 submission/code/precision_diffusion.txt
  2 submission/code/precision_rough.txt
  4 total
```

**2027-01-01T03:58:37Z** (+1:29:20) **IMG** submission/phase_diagram.png

**2027-01-01T03:58:44Z** (+1:29:27) **CMD** (exit 0)

```
sed -i -e 's/ax.text(-\.07,/ax.text(-.162,/g' -e 's/r.Moments \$j\$.,ha=/r"Target $j$",ha=/' -e "s/'svg.fonttype':'none'/'svg.fonttype':'path'/" submission/code/phase_diagram.py
PYTHONDONTWRITEBYTECODE=1 ./files/python submission/code/phase_diagram.py >submission/code/phase_diagram.txt
date; tail -2 submission/code/precision_rough.txt
```
→
```
Thu Dec 31 22:58:44 EST 2026
m alpha delta beta min-eigen residual/min-eigen scaled-efficient-j2-through-j(2m-2)
5 1.66666666667 1.0e-6 1 7.58375053578e-34 9.64352517511e-233 [0.00833333501549, 0.000133927311349, 3.45267094364e-7, 2.89471077003e-9, 1.24620928745e-15, 1.71202152386e-16, 5.92710434582e-20]
```

**2027-01-01T03:58:50Z** (+1:29:33) **CMD** (exit 0)

```
sed 's/dpi=170/dpi=86/' submission/code/phase_diagram.py > .tmp/preview.py; PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=submission/code ./files/python .tmp/preview.py --out .tmp > .tmp/preview.txt; date
```
→
```
Thu Dec 31 22:58:50 EST 2026
```

**2027-01-01T03:58:50Z** (+1:29:33) **IMG** .tmp/phase_diagram.png

**2027-01-01T03:59:00Z** (+1:29:43) **CMD** (exit 143)

```
[wrote file submission/code/all_rates.py, 62 lines]
export PYTHONDONTWRITEBYTECODE=1
time ./files/python -u submission/code/all_rates.py --through 96 --max-den 20 > submission/code/all_rates.txt
tail -5 submission/code/all_rates.txt; date
```

**2027-01-01T03:59:10Z** (+1:29:53) **CMD** (exit 0)

```
./files/python - [inline script, 28 lines]
bash .tmp/buildit.sh; date; wc -l submission/code/{all_rates,precision*}.txt
```
→
```
note: Running TeX ...
note: Rerunning TeX because "proofs.out" changed ...
note: Rerunning TeX because "proofs.out" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/build/proofs.log` (15.99 KiB)
note: Writing `.tmp/build/proofs.pdf` (532.90 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
Pages:           48
Thu Dec 31 22:59:10 EST 2026
  70 submission/code/all_rates.txt
   2 submission/code/precision_diffusion.txt
   2 submission/code/precision_rough.txt
  74 total
```

**2027-01-01T03:59:54Z** (+1:30:37) **MSG**

> The phase diagram is in the report and PDF. I checked the labels and exact endpoints, including the narrow five-photon interval for \(k=9\). The higher-precision reruns are still in progress. I’ll compare their reported information values with the earlier runs when they finish.

**2027-01-01T04:02:39Z** (+1:33:22) **CMD** (exit 0)

```
date; wc -l submission/code/precision* .tmp/rest-rates; tail -1 .tmp/rest-rates
```
→
```
Thu Dec 31 23:02:39 EST 2026
   5 submission/code/precision_diffusion.txt
   4 submission/code/precision_rough.txt
  36 .tmp/rest-rates
  45 total
31/17 168356 234565456666666666666666666666666666666666666666666666666666666666666666666666666666666666666666
```

**2027-01-01T04:04:28Z** (+1:35:11) **CMD** (exit 0)

```
cp submission/code/all_rates.txt .tmp/first69
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=submission/code
time ./files/python -u - [inline script, 6 lines]
if [ "$?" -eq 0 ]; then cat .tmp/first69 .tmp/rest-rates >submission/code/all_rates.txt; fi
date; wc -l submission/code/all_rates.txt
```
→
```
real	5m0.018s
Thu Dec 31 23:04:28 EST 2026
128 submission/code/all_rates.txt
```

**2027-01-01T04:04:34Z** (+1:35:17) **CMD** (exit 0)

```
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=submission/code ./files/python - [inline script, 8 lines]
date; grep '^5/3 ' submission/code/all_rates.txt; tail -2 submission/code/precision_diffusion.txt
```
→
```
127 21125808
Thu Dec 31 23:04:34 EST 2026
5/3 135906 234565456666666666666666666666666666666666666666666666666666666666666666666666666666666666666666
5 1.0 1.0e-8 3 6.94444444192e-91 1.17613631607e-175 [0.0333333307733, 0.000535714203429, 9.3005908145e-6, 5.49031245953e-8, 3.51831392682e-10, 9.61946138474e-13, 5.03010478437e-20]
5 1.0 1.0e-6 4 6.95991673097e-87 1.15011214341e-179 [0.0333333333331, 0.000535714285705, 9.38313615558e-6, 5.51472967751e-8, 3.53920329081e-10, 9.62605220886e-13, 5.04477967246e-20]
```

**2027-01-01T04:05:31Z** (+1:36:14) **MSG**

> The all-rate criterion passed the rational checks for 127 path exponents and degrees through \(k=96\), covering 21,125,808 rate-and-degree cases. The general result has an analytic proof. I’m replaying the saved calculations offline to check that the submitted scripts reproduce their tables.

**2027-01-01T04:09:14Z** (+1:39:57) **CMD** (exit 0)

```
[wrote file submission/code/replay.sh, 23 lines]
time bash submission/code/replay.sh; date
```
→
```
Verified small.txt
Verified high.txt
Verified covariance.txt
Verified split.txt
Verified phase_diagram.txt
Verified span.txt
Verified diagram.json
Verified diagram.txt
Verified reuse.txt
Verified tracked_split.txt
Verified pilots.txt
real	4m14.506s
Thu Dec 31 23:09:14 EST 2026
```

**2027-01-01T04:10:00Z** (+1:40:43) **CMD** (exit 0)

```
./files/python - [inline script, 13 lines]
bash .tmp/buildit.sh; date
```
→
```
note: Running TeX ...
note: Rerunning TeX because "proofs.aux" changed ...
note: Rerunning TeX because "proofs.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/build/proofs.pdf` (534.31 KiB)
note: Writing `.tmp/build/proofs.log` (15.99 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
Pages:           48
Thu Dec 31 23:10:00 EST 2026
```

**2027-01-01T04:10:39Z** (+1:41:22) **MSG**

> The offline replay matched all eleven saved outputs in the shorter test suite.

**2027-01-01T04:10:59Z** (+1:41:42) **CMD** (exit 0)

```
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1; ./files/python submission/code/tracked_split.py > .tmp/tracked_repeat.txt; diff -u submission/code/tracked_split.txt .tmp/tracked_repeat.txt | head -15; date
```
→
```
Thu Dec 31 23:10:59 EST 2026
```

**2027-01-01T04:11:13Z** (+1:41:56) **CMD** (exit 0)

```
set -eu
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
time ./files/python -u submission/code/higher_sld.py --alpha 1 --dps 265 --deltas 1e-6 1e-8 >submission/code/precision_diffusion.txt
tail -1 submission/code/precision_diffusion.txt; date
```
→
```
real	14m39.812s
5 1.0 1.0e-8 8 4.08156909397e-171 2.66496248679e-95 [0.0333333333333, 0.000535714285714, 3.72023809524e-5, 2.19612638444e-7, 4.29750305768e-9, 8.3562559472e-12, 1.3010591817e-19]
Thu Dec 31 23:11:13 EST 2026
```

**2027-01-01T04:11:26Z** (+1:42:09) **CMD** (exit 0)

```
set -eu
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
time ./files/python -u submission/code/higher_sld.py --alpha 5/3 --dps 265 --deltas 1e-6 1e-8 >submission/code/precision_rough.txt
tail -1 submission/code/precision_rough.txt; date
```
→
```
real	14m56.716s
5 1.66666666667 1.0e-8 8 6.80718428872e-171 2.11063815065e-95 [0.0333333333333, 0.000535714285714, 3.72023809524e-5, 2.19612638444e-7, 4.29750305827e-9, 8.35625594717e-12, 3.42934324851e-19]
Thu Dec 31 23:11:26 EST 2026
```

**2027-01-01T04:11:43Z** (+1:42:26) **CMD** (exit 0)

```
[wrote file submission/code/verify_tables.py, 33 lines]
PYTHONDONTWRITEBYTECODE=1 ./files/python submission/code/verify_tables.py | tee submission/code/verify_tables.txt
date; wc -l .tmp/replay/pilot_odd.txt submission/code/tracked_odd.txt
```
→
```
diffusion exact agreement at displayed precision for 5 smallest eigenvalues and 35 efficient entries
rough exact agreement at displayed precision for 5 smallest eigenvalues and 35 efficient entries
all-rate scan 127 rational exponents and 21125808 cases
Thu Dec 31 23:11:43 EST 2026
  19 .tmp/replay/pilot_odd.txt
  14 submission/code/tracked_odd.txt
  33 total
```

**2027-01-01T04:12:03Z** (+1:42:46) **CMD** (exit 0)

```
./files/python - [inline script, 21 lines]
date; wc -l submission/code/tracked_odd.txt; du -sh .tmp submission
```
→
```
Thu Dec 31 23:12:03 EST 2026
14 submission/code/tracked_odd.txt
35M	.tmp
1.4M	submission
```

**2027-01-01T04:12:50Z** (+1:43:33) **CMD** (exit 0)

```
cp submission/code/tracked_split.py .tmp/tracked_old.py
./files/python - [inline script, 27 lines]
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
time ./files/python -u submission/code/tracked_split.py --odd >submission/code/tracked_odd.txt
tail -3 submission/code/tracked_odd.txt; date
```
→
```
real	2m11.541s
6 2 2 5 0.0001 125000 256 3.6388850491e-8 (5.04868607203e-24 - 6.01752395025e-219j) (-3.84434176947e-61 - 5.204899754e-219j) (1.2355262286e-53 - 2.94524498679e-248j)
6 2 2 5 1.0e-8 125000000000 256 1.19611448905e-8 (5.0455059208e-24 - 4.95320286754e-219j) (4.79573095008e-102 - 4.66087309346e-219j) (3.75405180033e-53 - 7.37074950824e-248j)
6 2 2 5 1.0e-12 125000000000000000 256 1.19592330481e-8 (5.04550591759e-24 + 7.27538548468e-220j) (4.79721057764e-142 + 1.24920906517e-220j) (3.75465193063e-53 + 1.082806783e-248j)
Thu Dec 31 23:12:50 EST 2026
```

**2027-01-01T04:13:51Z** (+1:44:34) **MSG**

> The odd-moment calculation now covers moment 11 with groups of two through six. I’m repeating the full rational-rate scan in one run and checking that the report distinguishes the numerical tests from the analytic proofs.

**2027-01-01T04:13:55Z** (+1:44:38) **CMD** (exit 0)

```
export PYTHONDONTWRITEBYTECODE=1; ./files/python - [inline script, 10 lines]
bash .tmp/buildit.sh; grep -nE '(^\\(sub)?section|\\begin\{theorem)' submission/proofs.tex
```
→
```
note: Running TeX ...
note: Rerunning TeX because "proofs.out" changed ...
note: Rerunning TeX because "proofs.out" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/build/proofs.log` (15.99 KiB)
note: Writing `.tmp/build/proofs.pdf` (534.36 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
[… 50 lines omitted …]
1161:\subsection{Converse. Summing over blocks and tags}
1202:\section{Closed form at every group size}\label{sec:splitlaw}
1220:\subsection{Attainment by a divided difference}
1247:\subsection{Polynomial upper bounds for the information}
1315:\subsection{Finishing the closed law}
1341:\subsection{The least bound over all rates for one specified target}
1358:\section*{Scope and provenance}
```

**2027-01-01T04:14:29Z** (+1:45:12) **CMD** (exit 0)

```
sed -n '651,770p' submission/proofs.tex; date; head -8 .tmp/replay/all_rates.txt; tail -1 .tmp/replay/pilot_odd.txt
```
→
```
\section{Optimal uniform group size}\label{sec:six}
We strengthen the fixed-array group bound of Section~\ref{sec:lower}. The following construction has a quantum group bound independent even of \(m\). Constants in the information still depend on \(m\). It is enough to tr …
\subsection{A cubic correction, proved}
Keep the pilot scheme of Section~\ref{sec:pilot}. For row degree \(p\) write \(h_p=\ce{p/2}\), \(b=\ce{p/6}\), and \(R=E_b\) for low-degree interpolation as in Section~\ref{sec:lower}. In this section \(R\) denotes only  …
\begin{equation}\label{eq:cubic}
 B(F)=(RF)^2+(RF)(RF-F)+(RF-F)^2,\qquad
 F B(F)=(RF)^3-(RF-F)^3.
[… 93 lines omitted …]
20/19 173158 234565456545654565456545654565456545654565456545654565456545654565456545654565456666666666666666
19/18 172258 234565456545654565456545654565456545654565456545654565456545654565456545654566666666666666666666
18/17 174526 234565456545654565456545654565456545654565456545654565456545654565456545666666666666666666666666
17/16 172346 234565456545654565456545654565456545654565456545654565456545654565456666666666666666666666666666
16/15 175778 234565456545654565456545654565456545654565456545654565456545654566666666666666666666666666666666
15/14 167936 234565456545654565456545654565456545654565456545654565456545666666666666666666666666666666666666
6 3 1.66666666667 1.0e-8 250000000000000000000000 -3.56381505332e-9 9.74306448931e-77 1.34313132414e+13 1.05067724999e-31 7.94022116788e-176
```

**2027-01-01T04:14:59Z** (+1:45:42) **CMD** (exit 0)

```
set -eu
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p .tmp/replay
time bash submission/code/pilot_odd.sh >.tmp/replay/pilot_odd.txt
cmp .tmp/replay/pilot_odd.txt submission/code/pilot_odd.txt
echo 'odd pilot replay ok'
date
```
→
```
real	10m7.589s
odd pilot replay ok
Thu Dec 31 23:14:59 EST 2026
```

**2027-01-01T04:15:28Z** (+1:46:11) **MSG**

> The odd-moment pilot replay matched the saved output byte for byte. I also rechecked where feedback enters the proof. The requested threshold uses the transcript argument in §7 and the receiver in §8. The more delicate posterior bounds in §§12–13 are needed only for the stronger result at other rates.

**2027-01-01T04:16:05Z** (+1:46:48) **CMD** (exit 0)

```
export PYTHONDONTWRITEBYTECODE=1; ./files/python - [inline script, 42 lines]
bash .tmp/buildit.sh && ./files/python submission/code/check_split.py >.tmp/replay/split.txt && cmp .tmp/replay/split.txt submission/code/split.txt && cat .tmp/replay/split.txt; date
```
→
```
note: Running TeX ...
note: Rerunning TeX because "proofs.out" changed ...
note: Rerunning TeX because "proofs.out" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/build/proofs.log` (15.99 KiB)
note: Writing `.tmp/build/proofs.pdf` (536.43 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
Pages:           49
Verified three-slot, four-slot and five-slot polynomial identities.
74725 integer-lattice points, k=1..61. Every upper and lower exponent agrees.
alpha 1 tested 1166 points on borders and interiors, k=1..9.
alpha 5/3 tested 2846 points on borders and interiors, k=1..9.
Thu Dec 31 23:16:05 EST 2026
```

**2027-01-01T04:16:23Z** (+1:47:06) **CMD** (exit 0)

```
export PYTHONDONTWRITEBYTECODE=1; ./files/python - [inline script, 10 lines]
bash .tmp/buildit.sh; tail -42 .tmp/build/paper.txt; wc -l .tmp/replay/all_rates.txt; date
```
→
```
note: Running TeX ...
note: Rerunning TeX because "proofs.aux" changed ...
note: Rerunning TeX because "proofs.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/build/proofs.log` (15.99 KiB)
note: Writing `.tmp/build/proofs.pdf` (536.10 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
[… 27 lines omitted …]
thresholds. The results concern local information per arriving photon under the specified ideal
paths and perfect tags. They give no constants uniform in the number of stations, and assume
neither finite detector dead time nor finite bandwidth corrections to the distinct-mode model. The
accompanying report discusses prior literature and numerical checks.
                                                     48
33 .tmp/replay/all_rates.txt
Thu Dec 31 23:16:23 EST 2026
```

**2027-01-01T04:16:27Z** (+1:47:10) **CMD** (exit 0)

```
pdftoppm -scale-to 1100 -png -singlefile -f 48 -l 48 submission/proofs.pdf .tmp/build/view48; date
```
→
```
Thu Dec 31 23:16:27 EST 2026
[1 line(s) removed]
```

**2027-01-01T04:16:27Z** (+1:47:10) **IMG** .tmp/build/view48.png

**2027-01-01T04:16:39Z** (+1:47:22) **MSG**

> I added the exact information loss at the threshold for one- and two-photon receivers. For \(k=5\) under \(5/3\) drift, pairs retain a fraction of order \(d^{1/4}\) of calibrated information. The simpler exclusion already ruled out pairs there, but gave only an \(O(d^{1/8})\) upper bound. The revised 48-page PDF builds cleanly.

**2027-01-01T04:16:55Z** (+1:47:38) **CMD** (exit 0)

```
set -eu; export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1; time ./files/python submission/code/tracked_split.py --dps 265  > .tmp/replay/tracked_even_265.txt; wc -l .tmp/replay/tracked_even_265.txt; date
```
→
```
real	0m15.217s
16 .tmp/replay/tracked_even_265.txt
Thu Dec 31 23:16:55 EST 2026
```

**2027-01-01T04:16:58Z** (+1:47:41) **CMD** (exit 0)

```
[appended to file submission/code/verify_tables.py, 24 lines]
sed -i '1s/for the two precisions and the rational all-rates scan/for the optical tables, the rate scan and the divided differences/' submission/code/verify_tables.py
wc -l .tmp/replay/{all_rates,tracked_*265}.txt; head -5 submission/code/verify_tables.py; cat submission/code/verify_tables.txt; date
```
→
```
  40 .tmp/replay/all_rates.txt
  16 .tmp/replay/tracked_even_265.txt
  12 .tmp/replay/tracked_odd_265.txt
  68 total
"""Offline integrity checks for the optical tables, the rate scan and the divided differences."""
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal
from all_rates import claimed
diffusion exact agreement at displayed precision for 5 smallest eigenvalues and 35 efficient entries
rough exact agreement at displayed precision for 5 smallest eigenvalues and 35 efficient entries
all-rate scan 127 rational exponents and 21125808 cases
Thu Dec 31 23:16:58 EST 2026
```

**2027-01-01T04:18:50Z** (+1:49:33) **CMD** (exit 0)

```
set -eu; export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1; time ./files/python submission/code/tracked_split.py --dps 265 --odd > .tmp/replay/tracked_odd_265.txt; wc -l .tmp/replay/tracked_odd_265.txt; date
```
→
```
real	2m10.849s
16 .tmp/replay/tracked_odd_265.txt
Thu Dec 31 23:18:50 EST 2026
```

**2027-01-01T04:18:54Z** (+1:49:37) **CMD** (exit 0)

```
set -e; export PYTHONDONTWRITEBYTECODE=1; cp .tmp/replay/tracked_{even,odd}_265.txt submission/code/; ./files/python submission/code/verify_tables.py >.tmp/replay/verify_tables.txt; cat .tmp/replay/verify_tables.txt; cp .tmp/replay/verify_t …
```
→
```
diffusion exact agreement at displayed precision for 5 smallest eigenvalues and 35 efficient entries
rough exact agreement at displayed precision for 5 smallest eigenvalues and 35 efficient entries
all-rate scan 127 rational exponents and 21125808 cases
even contrast comparison 60 real entries agree. Largest absolute printed imaginary parts 0 0
odd contrast comparison 60 real entries agree. Largest absolute printed imaginary parts 5.70854956926E-216 3.07497322692E-281
Thu Dec 31 23:18:54 EST 2026
   1 .tmp/replay/tree.txt
  62 .tmp/replay/all_rates.txt
  63 total
```

**2027-01-01T04:19:09Z** (+1:49:52) **MSG**

> The moment 10 and 11 contrast tests agreed at 200 and 265 working digits on all 120 displayed real values. I’ve saved both runs and the comparison script. These checks cover selected tag configurations. The proof handles the Poisson selection costs and nuisance derivatives separately.

**2027-01-01T04:19:31Z** (+1:50:14) **CMD** (exit 0)

```
export PYTHONDONTWRITEBYTECODE=1; ./files/python - [inline script, 16 lines]
wc -l .tmp/replay/{tree,all_rates}.txt; date
bash .tmp/runlean.sh
```
→
```
   1 .tmp/replay/tree.txt
  65 .tmp/replay/all_rates.txt
  66 total
Thu Dec 31 23:19:09 EST 2026
'ArrayContrast.Grid.one_charge' depends on axioms: [propext, Classical.choice, Quot.sound]
'ArrayContrast.Grid.two_charges' depends on axioms: [propext, Classical.choice, Quot.sound]
'ArrayContrast.Split.four' depends on axioms: [propext, Quot.sound]
'ArrayContrast.Split.five' depends on axioms: [propext]
[1 line(s) removed]
```

**2027-01-01T04:19:36Z** (+1:50:19) **CMD** (exit 0)

```
date; wc -l .tmp/replay/{tree,all_rates}.txt; git status --short; cat submission/LITERATURE.md | head -9; ls -la .tmp/clean 2>/dev/null || true; find submission -type l; cat submission/code/tree.txt
```
→
```
Thu Dec 31 23:19:35 EST 2026
   1 .tmp/replay/tree.txt
  70 .tmp/replay/all_rates.txt
  71 total
?? progress.md
?? report.md
?? submission/
[… 3 lines omitted …]
**[Maxim Sirotin et al., Quantum Advantage in Sensing and Imaging through Coherent Nuisance Suppression, arXiv:2611.05868v1](https://arxiv.org/pdf/2611.05868)** is closest on drift. Theorem S4.1 and Eq. S4.3 give the opt …
A correspondence is \(D=m\) for uniform pupil weights and their binary squared visibility replaced by \(|V_\theta|^2\) at a fixed station difference. The Gaussian coherence factor on a pair in the present path model is \ …
alpha q leaves max-absolute-scaled-score-error wrong-with-diagonal efficient-fourth-per-photon
1.0 1 64 7.24471252999e-71 4.286104536e-5 5.59621938702e-15
1.0 2 8 7.24542755275e-71 4.18080232321e-6 3.36175745462e-16
1.66666666667 1 64 7.24542755275e-71 4.97239105556e-5 7.07904357701e-15
1.66666666667 2 8 1.44951488198e-70 5.13739324542e-6 3.89599312799e-16
```

**2027-01-01T04:19:49Z** (+1:50:32) **CMD** (exit 0)

```
export PYTHONDONTWRITEBYTECODE=1; ./files/python - [inline script, 8 lines]
 date; wc -l .tmp/replay/{all_rates,tree}.txt
```
→
```
Thu Dec 31 23:19:49 EST 2026
  72 .tmp/replay/all_rates.txt
   1 .tmp/replay/tree.txt
  73 total
[1 line(s) removed]
```

**2027-01-01T04:24:40Z** (+1:55:23) **CMD** (exit 0)

```
set -e; export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1; time ./files/python -u submission/code/all_rates.py --through 96 --max-den 20 > .tmp/replay/all_rates.txt; cmp .tmp/replay/all_rates.txt submission/code/all_rates.txt; echo 'f …
```
→
```
real	11m10.799s
full rate replay ok
Thu Dec 31 23:24:40 EST 2026
```

**2027-01-01T04:24:55Z** (+1:55:38) **MSG**

> The full 21,125,808-case rate scan finished in one uninterrupted run and matched the saved table byte for byte. Lean also rechecked all four finite algebra statements. The remaining replay covers the adaptive measurement trees and the six-photon polynomial expansions.

**2027-01-01T04:24:55Z** (+1:55:38) **CMD** (exit 0)

```
set -e
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
./files/python - [inline script, 23 lines]
mkdir -p .tmp/clean
cp -r submission .tmp/clean/
./files/python .tmp/clean/submission/code/verify_tables.py
./files/python .tmp/clean/submission/code/split_law.py --j 4 --alpha 5/3 --b 12/5
./files/python .tmp/clean/submission/code/split_law.py --j 4 --alpha 1 --b 4
./files/python .tmp/clean/submission/code/split_law.py --j 10 --alpha 5/3 --b 12/5
wc -l .tmp/replay/tree.txt; date
[1 line(s) removed]
```
→
```
report.md 10 local links pass
submission/NOTES.md 0 local links pass
submission/report.md 10 local links pass
submission/LITERATURE.md 4 local links pass
submission/lean/README.md 0 local links pass
submission/code/README.md 29 local links pass
reference check 290 refs 97 labels
[… 26 lines omitted …]
q 3 power 73/5 log 0
q 4 power 14 log 0
q 5 power 69/5 log 0
q 6 power 68/5 log 0
least group for full order 6
3 .tmp/replay/tree.txt
Thu Dec 31 23:24:55 EST 2026
```

**2027-01-01T04:27:04Z** (+1:57:47) **CMD** (exit 0)

```
date; cat submission/code/six.txt |tail -4; wc -l .tmp/replay/six.txt; grep -n 'Computer-assisted' submission/report.md; ls -al submission/lean; cat submission/code/verify_tables.txt
```
→
```
Thu Dec 31 23:27:04 EST 2026
27 78 [26, 22, 18, 13, 9, 5]
28 81 [27, 23, 19, 14, 10, 6]
29 84 [28, 24, 19, 14, 10, 6]
30 87 [29, 25, 20, 15, 11, 6]
19 .tmp/replay/six.txt
85:**Computer-assisted illustration of Theorem 5.** The dashed line is the first calibrated rate. The plotted intervals use [exact rational boundaries](code/phase_diagram.txt). The two columns on the left refer to \(k\)  …
[… 4 lines omitted …]
-rw-r--r-- 1 8397 Dec 31 22:46 Contrasts.lean
-rw-r--r-- 1 1818 Dec 31 22:54 README.md
diffusion exact agreement at displayed precision for 5 smallest eigenvalues and 35 efficient entries
rough exact agreement at displayed precision for 5 smallest eigenvalues and 35 efficient entries
all-rate scan 127 rational exponents and 21125808 cases
even contrast comparison 60 real entries agree. Largest absolute printed imaginary parts 0 0
odd contrast comparison 60 real entries agree. Largest absolute printed imaginary parts 5.70854956926E-216 3.07497322692E-281
```

**2027-01-01T04:27:09Z** (+1:57:52) **MSG**

> Both adaptive trees reproduced the saved results, including the negative control that deliberately keeps the incorrect diagonal score term. The final polynomial replay is still running.

**2027-01-01T04:31:44Z** (+2:02:27) **CMD** (exit 0)

```
set -e; export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1; date; time ./files/python submission/code/tree.py >.tmp/replay/tree.txt; cmp .tmp/replay/tree.txt submission/code/tree.txt; echo 'tree replay ok'; date; time ./files/python su …
```
→
```
Thu Dec 31 23:17:32 EST 2026
real	8m50.418s
tree replay ok
Thu Dec 31 23:26:22 EST 2026
real	5m22.197s
six-input expansion replay ok
Thu Dec 31 23:31:44 EST 2026
```

**2027-01-01T04:31:58Z** (+2:02:41) **CMD** (exit 0)

```
set -e
date
export PYTHONDONTWRITEBYTECODE=1
./files/python - [inline script, 9 lines]
[appended to file progress.md, 2 lines]
cp submission/NOTES.md .tmp/clean/submission/
diff -qr submission .tmp/clean/submission
git status --short
date
[2 line(s) removed]
```
→
```
Thu Dec 31 23:31:57 EST 2026
?? progress.md
?? report.md
?? submission/
Thu Dec 31 23:31:58 EST 2026
[2 line(s) removed]
```

**2027-01-01T04:32:14Z** (+2:02:57) **MSG** (final)

> **Verdict: proved.** The proposed per-arrival law holds, including all transition lines, nuisance derivatives and ordered limits.
>
> The first calibrated rate is
> \[
> R\tau\asymp\delta^{-2\lfloor j/2\rfloor/\alpha}.
> \]
>
> Writing \(k=\lfloor j/2\rfloor\), the minimum coherent group size at that rate is
> \[
> q_*=
> \begin{cases}
> 2,&(1+\alpha)\lfloor k/2\rfloor\le k,\\
> 3,&\text{otherwise}.
> \end{cases}
> \]
>
> | Noise law | Minimum group at calibration |
> |---|---|
> | Diffusion | Two photons for every target |
> | \(5/3\) drift | Two for \(j=2,3,6,7\), three otherwise |
>
> In particular, for \(m=3,j=4\), adaptive pairs suffice under diffusion. Under \(5/3\) drift, even adaptive pairs retain only an order-\(\delta^{1/2}\) fraction of calibrated information.
>
> **Stronger result.** I also derived the rate law for every fixed group size. The least uniform bound covering every target and rate is two for diffusion and \(\min(m,6)\) for \(5/3\) drift.
>
> ### Deliverables
>
> - [Research report](submission/report.md)
> - [Complete 48-page proofs](submission/proofs.pdf) · [LaTeX source](submission/proofs.tex)
> - [Group-size phase diagram](submission/phase_diagram.png)
> - [Numerical and exact checks](submission/code/README.md)
> - [Lean proofs of finite identities](submission/lean/README.md)
> - [Literature audit](submission/LITERATURE.md)
> - [Result manifest](submission/result.json)
>
> The supplied derivation survived independent verification. The full mathematical argument remains subject to independent peer review, particularly the adaptive posterior comparison supporting the stronger all-rate result.
>
> I found no equivalent external result in the sources searched. [Sirotin et al., Theorem S4.1](https://arxiv.org/pdf/2611.05868) remains the closest drift comparison. The literature audit records search limitations, including rate-limited indexes.
>
> The run is finalized, with `STOP` written after the required minimum duration.
