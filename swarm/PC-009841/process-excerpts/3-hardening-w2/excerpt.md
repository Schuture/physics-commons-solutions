# Research process excerpt

- Agent: Codex CLI (0.177.3), model gpt-6.3-astra, reasoning effort "max"
- Run start 2027-01-01 04:45:23Z, end 2027-01-01 06:46:55Z (UTC; 2.03 h wall clock)
- Each entry: UTC timestamp, elapsed time since run start, then the item.
- Legend: **MSG** agent progress message · **CMD** command run (exit code, duration) with `→` output excerpt · **WEB** literature search/page open · **PATCH** file edit · **IMG** image viewed

**2027-01-01T04:45:32Z** (+0:00:09) **MSG**

> I’ll start by mapping the claims in scope and tracing exactly which tensors W11 needs. Then I’ll work through the operation counts and bit bounds, test the core computation, and build the replacement text and review files locally.

**2027-01-01T04:46:33Z** (+0:01:10) **CMD** (exit 0)

```
date; du -sh ~/.cache/Tectonic; tectonic --help | head -80; rg -n 'F12|polynomial|bit|spectral|iterate|bracket|taylor' files/paper/app_pilot.tex
```
→
```
Thu Dec 31 23:46:33 EST 2026
52M	<path>
Tectonic 0.15.0
Process a (La)TeX document
USAGE:
    tectonic [FLAGS] [OPTIONS] <input>
FLAGS:
[… 53 lines omitted …]
172:\pf In F5 take $j$ large. One further update differs by arbitrarily little in probability by Markov, and the coefficients at the two scalar times approach those of the fixed point at $f$. At $y=z$ the filter in \eqre …
174:For two prefixes use a common heterodyne block disjoint from the larger prefix. Compare the mixed iterates on a positive-density group still unread. Conditional means are nested projections of the same heterodyne coo …
182:\begin{plemma}{F12(c,d)}{polynomially small exceptional sets}\label{lem:F12}
183:Choose a sufficiently accurate fixed pilot and solve as in F10--F11. For any fixed $D$ the event of failure to reach a typical stable root with any prescribed fixed slack in the outer typicality and residual tests ca …
191:Take $\mathcal A$ to impose the F6 and F10--F11 conclusions with slack, the F4 gap and separation from zero, and uniform small squared mass on every set of sufficiently small fractional size for the finitely many pil …
193:For a bit implementation all parameters can be evaluated at $k/m,\nu$ with vanishing error for pilot purposes. For the precise root use the desired finite parameters (in particular $k/m$ in place of $\alpha$) consist …
195:Use the shifted real positive matrix $I+W^{1/2}HW^{1/2}$ to power $m^2$ on every real basis vector, taking the longest resulting column and normalizing. One column has top component at least $1/\sqrt{2m}$ before powe …
```

**2027-01-01T04:46:38Z** (+0:01:15) **MSG**

> The draft uses two distinct cutoffs. The harmonic degree grows like \(\log m\), while a separate bound limits how many sites need nonquadratic corrections. I’ll check that the second bound really stays fixed and that the contraction uses only a fixed number of formal variables.

**2027-01-01T04:47:54Z** (+0:02:31) **CMD** (exit 1)

```
[appended to file NOTES.md, 4 lines]
date; grep -n -A2 -B2 'eq:xz\|eq:J}' files/paper/app_info.tex | head -38; cat /sys/fs/cgroup/cpu.max 2>/dev/null
```
First lines of `NOTES.md` (4 lines):
```
## 2026-12-31 23:48 EST
New routes in scope. Replace the complex flat saddle in M by the logarithmic derivative recurrence of the terminating hypergeometric polynomial. In N each centered correction is exactly a signed sum of at most three scal
```
→
```
Thu Dec 31 23:47:54 EST 2026
85- (1+\alpha/x)\left(\frac{1-z+x}{1+x}\right)^2
86-  =1+\frac{\alpha}{\rho},\qquad K'(z)=\log\frac{1+\rho}{1+x/(1-z)} .
87: \label{eq:xz}
88-\end{equation}
89-Indeed the derivative in $x$ of the objective is half the log of the ratio of the two sides. The left side starts at infinity for $z<1$, tends to one, and has derivative of sign
90-$(2z-\alpha)x^2+\alpha(3z-2)x-\alpha(1-z)$.
[… 14 lines omitted …]
116- J<h/(1+h),\qquad tJ'/J<1-q+h-(1+h)J.
--
142-Use $3Y^4+X^2Y^6\ge2\sqrt3 XY^5$. This proves the inequality by absolute convergence.
143-
144:For the other slope put $w=z/(1-z)$, $c=h+q$ and $D=h(1+h)w^2+2hcw+2c^2$. Substitution of $x/(1+x)=q/(c+hw)$ for the density in \eqref{eq:xz} gives
145-\[
146- \alpha^{-1}-1=\frac{c(c-w)(hw+c)}{qw(1+h)(hw+2c)},\qquad 0<w\le c .
```

**2027-01-01T04:48:57Z** (+0:03:34) **MSG**

> I found a simplification for W11. Each corrected site is a signed sum of at most three Gaussian exponentials. Keeping those intact lets the whole contraction use eight markers, even as the correction budget changes. I’ll test the formula against direct small-sector calculations and check whether the same harmonic estimates can strengthen the closed-branch accuracy guarantee.

**2027-01-01T04:49:00Z** (+0:03:37) **CMD** (exit 0)

```
[wrote file submission/code/bench.py, 118 lines]
./files/python submission/code/bench.py | tee submission/code/bench.csv; date
```
→
```
# Python 3.12.16 numpy 2.4.6 x86_64, BLAS threads 1
# Median wall seconds over 5 marker runs, one enumeration, seed 5120+m
m,degree,indices,marker_s,enumeration_s,max_scaled_error,abs_last
4,4,70,0.00007416,0.00031661,1.482e-17,0.00422249
6,4,210,0.00008326,0.00087062,1.552e-17,0.00532885
8,6,3003,0.00010057,0.01595748,1.561e-17,0.000695938
10,6,8008,0.00010831,0.04250342,1.963e-17,0.00121935
[… 3 lines omitted …]
32,10,1471442973,0.00064300,NA,NA,9.21041e-07
64,12,31022118677225,0.00459620,NA,NA,3.4388e-07
96,12,2788629694000605,0.01433146,NA,NA,9.0566e-08
128,14,8017685193881548305,0.03989663,NA,NA,8.89417e-09
192,14,1809466602559424780825,0.13056966,NA,NA,1.08107e-08
256,16,27361230617617949782033713,0.35305420,NA,NA,2.41904e-10
Thu Dec 31 23:49:00 EST 2026
```

**2027-01-01T04:49:08Z** (+0:03:45) **CMD** (exit 0)

```
[wrote file .tmp/tex/checktex.tex, 6 lines]
XDG_CACHE_HOME=$PWD/.tmp tectonic -C --keep-logs --outdir .tmp/tex .tmp/tex/checktex.tex
```
→
```
Thu Dec 31 23:49:02 EST 2026
total 4
drwxr-xr-x   8 8 Dec 31 23:49 .
drwxr-xr-x   4 4 Dec 31 23:49 ..
drwxr-xr-x 252 252 Dec 31 23:49 files
drwxr-xr-x   2 3 Dec 31 23:49 formats
drwxr-xr-x   2 3 Dec 31 23:49 indexes
[… 3 lines omitted …]
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "checktex.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/checktex.pdf` (2.68 KiB)
note: Writing `.tmp/tex/checktex.log` (12.44 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
```

**2027-01-01T04:49:35Z** (+0:04:12) **CMD** (exit 0)

```
[appended to file NOTES.md, 4 lines]
git status --short; ls -lh .tmp/tex
```
First lines of `NOTES.md` (4 lines):
```
## 2026-12-31 23:49 EST
[1 line(s) removed]
```
→
```
Thu Dec 31 23:49:35 EST 2026
?? NOTES.md
?? progress.md
?? submission/
total 28K
-rw-r--r-- 1 13K Dec 31 23:49 checktex.log
-rw-r--r-- 1 2.7K Dec 31 23:49 checktex.pdf
-rw-r--r-- 1 171 Dec 31 23:49 checktex.tex
```

**2027-01-01T04:50:33Z** (+0:05:10) **MSG**

> The first timing run agrees with explicit enumeration to within \(2\times10^{-17}\) on the small cases. At 256 modes and degree 16 the marker calculation took about 0.35 seconds. I’ll now test the full eight-marker formula, including unequal counts and complex projections.

**2027-01-01T04:50:52Z** (+0:05:29) **CMD** (exit 0)

```
date; cat submission/code/markers.csv; git diff --stat; rg -n 'widetilde|delta|M_0' files/paper/app_sampling.tex | tail -6
```
→
```
Thu Dec 31 23:50:52 EST 2026
m,B,r,s,bidegrees,max_power_slots,max_scaled_error,elapsed_s
3,2,0,2,1,4,6.2063e-17,0.002
3,2,2,0,1,4,2.0817e-17,0.003
4,2,2,2,3,288,1.1116e-17,1.417
50:Let $w$ be nonnegative and $\delta_w=\sum|w-\pi|$. Then
52: \sum_s\pi(s)\|K_w(s,\cdot)-K_\pi(s,\cdot)\|_{\TV}\le\delta_w.
57:\pf If nonnegative vectors $v,\hat v$ have sums $s,\hat s$, then $s\|v/s-\hat v/\hat s\|_{\TV}\le\sum|v-\hat v|$ by triangle inequality, with arbitrary fallback. Apply this on each auxiliary fiber of the joint masses  …
80:Choose a power of two $\tau$ with $\epsilon\delta/512<\tau\le\epsilon\delta/256$. In this appendix $\nu$ denotes the mean supplied to the inner algorithm. Appendix~\ref{sec:data} takes it to be the exact dyadic $\wide …
82:\item Test the determinant plan $M=m$, $j=0$ by C10 including C9. Use it if the bound is at most $\tau$. Take $R$ to be the floor of a certified lower bound on $2m\log(1/(32\tau))$ within one of its true value, losing …
```

**2027-01-01T04:51:15Z** (+0:05:52) **CMD** (exit 0)

```
date; cp submission/code/markers.py .tmp/markers_initial.py
./files/python - [inline script, 7 lines]
set -o pipefail; ./files/python submission/code/markers.py | tee .tmp/markers_sparse.csv

```
→
```
Thu Dec 31 23:51:15 EST 2026
m,B,r,s,bidegrees,max_power_slots,max_scaled_error,elapsed_s
3,2,0,2,1,4,6.2063e-17,0.001
3,2,2,0,1,3,2.0817e-17,0.002
4,2,2,2,3,38,1.1116e-17,0.020
4,3,4,2,3,73,2.1678e-16,0.074
5,3,2,4,3,102,1.2413e-16,0.137
3,2,4,4,5,252,2.7789e-17,0.353
```

**2027-01-01T04:51:22Z** (+0:05:59) **CMD** (exit 0)

```
[wrote file submission/code/markers.py, 204 lines]
set -o pipefail; ./files/python submission/code/markers.py | tee submission/code/markers.csv; date
```
→
```
Thu Dec 31 23:50:34 EST 2026
m,B,r,s,bidegrees,max_power_slots,max_scaled_error,elapsed_s
3,2,0,2,1,4,6.2063e-17,0.002
3,2,2,0,1,4,2.0817e-17,0.003
4,2,2,2,3,288,1.1116e-17,1.417
4,3,4,2,3,828,2.1678e-16,43.116
Terminated
Thu Dec 31 23:51:22 EST 2026
```

**2027-01-01T04:51:22Z** (+0:05:59) **CMD** (exit 0)

```
if [ "$(readlink /proc/416/cwd)" = "$PWD" ] && [ "$(ps -p 416 -o cmd=)" = "./files/python submission/code/markers.py" ]; then kill -TERM 416; fi
mv .tmp/markers_sparse.csv submission/code/markers.csv
date; cat submission/code/markers.csv
```
→
```
Thu Dec 31 23:51:22 EST 2026
m,B,r,s,bidegrees,max_power_slots,max_scaled_error,elapsed_s
3,2,0,2,1,4,6.2063e-17,0.001
3,2,2,0,1,3,2.0817e-17,0.002
4,2,2,2,3,38,1.1116e-17,0.020
4,3,4,2,3,73,2.1678e-16,0.074
5,3,2,4,3,102,1.2413e-16,0.137
3,2,4,4,5,252,2.7789e-17,0.353
```

**2027-01-01T04:52:24Z** (+0:07:01) **MSG**

> The eight-marker implementation matched direct occupation arrays in all six test cases, including \((r,s)=(4,2)\) and \((2,4)\). I also found a way to prove the complex flat-factor estimate by a coefficient recurrence. That removes the need to rely on a separate saddle-point argument for Appendix M.

**2027-01-01T04:52:25Z** (+0:07:02) **CMD** (exit 0)

```
[wrote file submission/writeup.tex, 165 lines]
date
```
→
```
Thu Dec 31 23:52:25 EST 2026
```

**2027-01-01T04:53:38Z** (+0:08:15) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 173 lines]
date
```
→
```
Thu Dec 31 23:53:38 EST 2026
```

**2027-01-01T04:54:43Z** (+0:09:20) **MSG**

> The new recurrence gives a uniform disk for the flat-factor logarithm and an explicit error bound. I’m using it to track how the count-difference cutoff affects the later harmonic cutoff. That dependence matters for the degree in the requested accuracy.

**2027-01-01T04:54:43Z** (+0:09:20) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 153 lines]
date
```
→
```
Thu Dec 31 23:54:43 EST 2026
```

**2027-01-01T04:55:59Z** (+0:10:36) **MSG**

> I’ve separated the assumptions imported from W4–W8 and Appendix L from the estimates proved here. The key precision point is that the algorithm can use the projected residual states before normalization. It never needs to divide by a projected sector probability that might be tiny or zero.

**2027-01-01T04:55:59Z** (+0:10:36) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 226 lines]
date
```
→
```
Thu Dec 31 23:55:59 EST 2026
```

**2027-01-01T04:57:19Z** (+0:11:56) **MSG**

> The cutoff proof now gives an explicit order of choices. The count difference is fixed first, and the harmonic cutoff can then be chosen without feeding back into the earlier bounds. I’m carrying those constants through the measurement approximation and both layers of averaging.

**2027-01-01T04:57:19Z** (+0:11:56) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 177 lines]
date
```
→
```
Thu Dec 31 23:57:19 EST 2026
```

**2027-01-01T04:58:30Z** (+0:13:07) **MSG**

> The error estimate now accounts for the full array of photon totals. It also keeps the order of averaging explicit. I use the last Haar rotation only for errors built without that rotation, then compare rounded and exact computations for every coupled coin sequence.

**2027-01-01T04:58:31Z** (+0:13:08) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 189 lines]
date
```
→
```
Thu Dec 31 23:58:31 EST 2026
```

**2027-01-01T04:59:40Z** (+0:14:17) **MSG**

> The correction estimate now works on a wider range of accuracies for a fixed record. In particular, it gives a correction budget linear in the requested inverse-power exponent. I’m keeping that conditional result separate from the sampler guarantee, which also depends on the rates in T7 and T8.

**2027-01-01T04:59:40Z** (+0:14:17) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 225 lines]
date
```
→
```
Thu Dec 31 23:59:40 EST 2026
```

**2027-01-01T05:00:56Z** (+0:15:33) **MSG**

> The replacement now specifies every matrix block, marker, factorial and coefficient extraction. The next check is numerical stability. I’m bounding the absolute error through each truncated series and the final clipping steps, including possible cancellation between exponentially large terms.

**2027-01-01T05:00:57Z** (+0:15:34) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 204 lines]
date
```
→
```
Fri Jan  1 00:00:57 EST 2027
```

**2027-01-01T05:01:04Z** (+0:15:41) **CMD** (exit 0)

```
if ! grep -Fq '\end{document}' submission/writeup.tex; then cat submission/writeup.tex > .tmp/tex/preview.tex; echo '\end{document}' >> .tmp/tex/preview.tex; file=.tmp/tex/preview.tex; else file=submission/writeup.tex; fi; name=$(basename " …
```
→
```
warning: accessing absolute path `/usr/share/fonts/opentype/mathjax/MathJax_SansSerif-Italic.otf`; build may not be reproducible in other environments
warning: accessing absolute path `/usr/share/fonts/opentype/mathjax/MathJax_Fraktur-Regular.otf`; build may not be reproducible in other environments
warning: accessing absolute path `<path>`; build may not be reproducible in other environments
warning: accessing absolute path `/usr/share/fonts/opentype/mathjax/MathJax_Size3-Regular.otf`; build may not be reproducible in other environments
warning: accessing absolute path `<path>`; build may not be reproducible in other environments
warning: accessing absolute path `/usr/share/fonts/opentype/mathjax/MathJax_WinChrome-Regular.otf`; build may not be reproducible in other environments
warning: accessing absolute path `/usr/share/fonts/truetype/lyx/cmr10.ttf`; build may not be reproducible in other environments
[… 13 lines omitted …]
warning: accessing absolute path `/usr/share/fonts/opentype/mathjax/MathJax_WinIE6-Regular.otf`; build may not be reproducible in other environments
error: preview.tex:515: Font OT1/cmss/m/n/12=cmss12 at 12.0pt not loadable: Metric (TFM) file or installed font not found
note: Writing `.tmp/tex/preview.log` (13.85 KiB)
error: halted on potentially-recoverable error as specified
446:! Font OT1/cmss/m/n/12=cmss12 at 12.0pt not loadable: Metric (TFM) file or inst
 1512 78916 78917 submission/writeup.tex
Fri Jan  1 00:01:04 EST 2027
```

**2027-01-01T05:01:09Z** (+0:15:46) **CMD** (exit 0)

```
sed -n '490,525p' submission/writeup.tex; rg -n 'section\{|BEGIN|END' submission/writeup.tex; head -60 .tmp/tex/build.log | cut -c1-200; ls -al .tmp/Tectonic/formats; cat .tmp/tex/preview.log | tail -50
```
→
```
Thus these uses of the estimates in L require no rate for convergence of
the empirical tests and no change of their fixed accuracies.
\begin{plemma}{W9}{two successive cutoffs}\label{lem:W9}
For fixed $K_0$ and $A_1\ge1$ choose $K_2,K_3$ in this order.
On the above planes the conditional mean square of $L_E$ when
$|r-s|>K_2H$, and of $L_E-L_E^\#$ otherwise with $d_0=\lceil K_3 H\rceil$,
is at most $\exp(-A_1H)$. One can take both constants
[… 136 lines omitted …]
! Font OT1/cmss/m/n/12=cmss12 at 12.0pt not loadable: Metric (TFM) file or inst
alled font not found.
<to be read again>
                   relax
l.515 ... transform and compact-site loss (W9$'$)}
                                                  \label{lem:W9p}
Output written on preview.xdv (6 pages, 39700 bytes).
```

**2027-01-01T05:01:15Z** (+0:15:52) **CMD** (exit 0)

```
if ! grep -Fq '\end{document}' submission/writeup.tex; then cat submission/writeup.tex > .tmp/tex/preview.tex; echo '\end{document}' >> .tmp/tex/preview.tex; file=.tmp/tex/preview.tex; else file=submission/writeup.tex; fi; name=$(basename " …
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "preview.toc" changed ...
note: Rerunning TeX because "preview.toc" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/preview.pdf` (205.41 KiB)
note: Writing `.tmp/tex/preview.log` (13.68 KiB)
note: Skipped writing 3 intermediate files (use --keep-intermediates to keep them)
 1511 78900 78901 submission/writeup.tex
Fri Jan  1 00:01:15 EST 2027
```

**2027-01-01T05:01:48Z** (+0:16:25) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 92 lines]
date
```
→
```
Fri Jan  1 00:01:48 EST 2027
```

**2027-01-01T05:03:16Z** (+0:17:53) **MSG**

> I found a promising route to a single polynomial in inverse accuracy for the closed branch. It needs two changes to the finite tests and a sharper angular estimate than W9 needs. I’ll write out the growing-degree argument separately so the original fixed-power theorem remains checkable on its own.

**2027-01-01T05:03:16Z** (+0:17:53) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 159 lines]
date
```
→
```
Fri Jan  1 00:03:16 EST 2027
```

**2027-01-01T05:04:28Z** (+0:19:05) **MSG**

> The finite spin test still bounds the error when its step width and bad-plane threshold vary. Both can be searched over polynomial-size lists before reading the circuit. That lets the algorithm choose a degree without knowing the constants in the asymptotic estimates.

**2027-01-01T05:04:28Z** (+0:19:05) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 199 lines]
date
```
→
```
Fri Jan  1 00:04:28 EST 2027
```

**2027-01-01T05:04:37Z** (+0:19:14) **CMD** (exit 0)

```
[appended to file NOTES.md, 4 lines]
date; wc -l submission/writeup.tex
```
First lines of `NOTES.md` (4 lines):
```
## 2027-01-01 00:04 EST
Standalone M and N replacement drafted and compiled in preview (cached Tectonic, 10pt article). Eight-marker reference test against direct occupation arrays passes including complex non-coordinate projections with r and 
```
→
```
Fri Jan  1 00:04:37 EST 2027
Fri Jan  1 00:04:37 EST 2027
1961 submission/writeup.tex
```

**2027-01-01T05:05:32Z** (+0:20:09) **MSG**

> The growing-degree argument now has a candidate bound of \(j=O(H/\log(m/H))\) when \(H=\lceil\log_2((m+1)/\tau)\rceil=o(m)\). At that degree, the full occupation basis has only \(\exp(O(H))\) entries. I’ll check the remaining accuracy range using a finite fallback with a photon cutoff proportional to \(m+H\).

**2027-01-01T05:05:32Z** (+0:20:09) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 149 lines]
date
```
→
```
Fri Jan  1 00:05:32 EST 2027
```

**2027-01-01T05:07:03Z** (+0:21:40) **MSG**

> The continuation test now has two proofs. The fixed-power guarantee follows directly from C9. The stronger version uses the new growing-degree estimate and keeps the same \(m^2\) path steps. I’m checking the bit lengths in the Gram solves, radical comparisons and fallback enumeration next.

**2027-01-01T05:07:04Z** (+0:21:41) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 223 lines]
date
```
→
```
Fri Jan  1 00:07:04 EST 2027
```

**2027-01-01T05:07:11Z** (+0:21:48) **CMD** (exit 0)

```
if ! grep -Fq '\end{document}' submission/writeup.tex; then cat submission/writeup.tex > .tmp/tex/preview.tex; echo '\end{document}' >> .tmp/tex/preview.tex; file=.tmp/tex/preview.tex; else file=submission/writeup.tex; fi; name=$(basename " …
```
→
```
note: using only cached resource files
note: Running TeX ...
warning: preview.tex:1845: Overfull \hbox (13.47865pt too wide) detected at line 1845
warning: preview.tex:2111: Underfull \hbox (badness 1838) in paragraph at lines 2101--2111
note: Rerunning TeX because "preview.aux" changed ...
warning: preview.tex:1845: Overfull \hbox (13.47865pt too wide) detected at line 1845
warning: preview.tex:2111: Underfull \hbox (badness 1838) in paragraph at lines 2101--2111
[… 4 lines omitted …]
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/preview.pdf` (277.88 KiB)
note: Writing `.tmp/tex/preview.log` (14.59 KiB)
note: Skipped writing 3 intermediate files (use --keep-intermediates to keep them)
437:Overfull \hbox (13.47865pt too wide) detected at line 1845
  2333 122579 122580 submission/writeup.tex
Fri Jan  1 00:07:11 EST 2027
```

**2027-01-01T05:07:11Z** (+0:21:48) **CMD** (exit 0)

```
date; pdfinfo .tmp/tex/preview.pdf | grep Pages; rg 'undefined|LaTeX Warning|overfull|Overfull' .tmp/tex/preview.log | head -40
```
→
```
Fri Jan  1 00:07:11 EST 2027
Pages:           28
LaTeX Warning: Reference `sec:localuniform' on page 5 undefined on input line 3
Overfull \hbox (13.47865pt too wide) detected at line 1845
LaTeX Warning: There were undefined references.
```

**2027-01-01T05:09:01Z** (+0:23:38) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 266 lines]
date
```
→
```
Fri Jan  1 00:09:01 EST 2027
```

**2027-01-01T05:09:07Z** (+0:23:44) **MSG**

> The input proof now handles arbitrary measurable circuit rounding by coupling the two noisy matrices before taking polar factors. It also accounts for extra randomness in the resulting circuit readings and for all guard failures. The stated logarithmic external digit bounds survive these checks.

**2027-01-01T05:10:31Z** (+0:25:08) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 212 lines]
date
```
→
```
Fri Jan  1 00:10:31 EST 2027
```

**2027-01-01T05:11:41Z** (+0:26:18) **MSG**

> I’ve traced the field solver through its scalar brackets, powered columns, damped Newton steps and final tests. I also found a concrete limitation of the current informative sampler. Its fixed photon-number band omits more mass than some smaller dyadic tolerances allow. I’ll include a proof that identifies exactly which implementation that limits.

**2027-01-01T05:12:33Z** (+0:27:10) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 135 lines]
date
```
→
```
Fri Jan  1 00:12:33 EST 2027
```

**2027-01-01T05:12:40Z** (+0:27:17) **CMD** (exit 0)

```
if ! grep -Fq '\end{document}' submission/writeup.tex; then cat submission/writeup.tex > .tmp/tex/preview.tex; echo '\end{document}' >> .tmp/tex/preview.tex; file=.tmp/tex/preview.tex; else file=submission/writeup.tex; fi; name=$(basename " …
```
→
```
note: using only cached resource files
note: Running TeX ...
warning: preview.tex:1845: Overfull \hbox (13.47865pt too wide) detected at line 1845
warning: preview.tex:2111: Underfull \hbox (badness 1838) in paragraph at lines 2101--2111
note: Rerunning TeX because "preview.toc" changed ...
warning: preview.tex:1845: Overfull \hbox (13.47865pt too wide) detected at line 1845
warning: preview.tex:2111: Underfull \hbox (badness 1838) in paragraph at lines 2101--2111
[… 4 lines omitted …]
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/preview.pdf` (338.25 KiB)
note: Writing `.tmp/tex/preview.log` (14.49 KiB)
note: Skipped writing 3 intermediate files (use --keep-intermediates to keep them)
432:Overfull \hbox (13.47865pt too wide) detected at line 1845
  2946 157462 157463 submission/writeup.tex
Fri Jan  1 00:12:40 EST 2027
```

**2027-01-01T05:12:40Z** (+0:27:17) **CMD** (exit 0)

```
date; grep -n 'Warning\|Overfull' .tmp/tex/preview.log | head -35; pdfinfo .tmp/tex/preview.pdf | head -18
```
→
```
Fri Jan  1 00:12:40 EST 2027
432:Overfull \hbox (13.47865pt too wide) detected at line 1845
Creator:         LaTeX with hyperref
Producer:        xdvipdfmx (0.1)
CreationDate:    Fri Jan  1 00:12:38 2027 EST
Custom Metadata: no
Metadata Stream: no
[… 5 lines omitted …]
Pages:           35
Encrypted:       no
Page size:       612 x 792 pts (letter)
Page rot:        0
File size:       346370 bytes
Optimized:       no
PDF version:     1.5
```

**2027-01-01T05:12:59Z** (+0:27:36) **MSG**

> The cost table now covers both samplers, including the solver, polar preprocessing, rejection and path caps, repeated queries, and finite fallback. It gives conservative worst-case bit exponents and separates those from the measured contraction times. I’ll next audit which constants can actually be computed from the physical parameters.

**2027-01-01T05:14:58Z** (+0:29:35) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 244 lines]
date
```
→
```
Fri Jan  1 00:14:58 EST 2027
```

**2027-01-01T05:15:04Z** (+0:29:41) **CMD** (exit 0)

```
if ! grep -Fq '\end{document}' submission/writeup.tex; then cat submission/writeup.tex > .tmp/tex/preview.tex; echo '\end{document}' >> .tmp/tex/preview.tex; file=.tmp/tex/preview.tex; else file=submission/writeup.tex; fi; name=$(basename " …
```
→
```
note: using only cached resource files
note: Running TeX ...
warning: writeup.tex:1845: Overfull \hbox (13.47865pt too wide) detected at line 1845
warning: writeup.tex:2111: Underfull \hbox (badness 1838) in paragraph at lines 2101--2111
note: Rerunning TeX because "writeup.out" changed ...
warning: writeup.tex:1845: Overfull \hbox (13.47865pt too wide) detected at line 1845
warning: writeup.tex:2111: Underfull \hbox (badness 1838) in paragraph at lines 2101--2111
[… 4 lines omitted …]
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/writeup.log` (14.64 KiB)
note: Writing `.tmp/tex/writeup.pdf` (357.97 KiB)
note: Skipped writing 3 intermediate files (use --keep-intermediates to keep them)
432:Overfull \hbox (13.47865pt too wide) detected at line 1845
  3190 171870 171871 submission/writeup.tex
Fri Jan  1 00:15:04 EST 2027
```

**2027-01-01T05:15:15Z** (+0:29:52) **CMD** (exit 0)

```
date; ./files/python - [inline script, 11 lines]
[appended to file NOTES.md, 4 lines]
ls -l submission; cat .tmp/tex/writeup.log | tail -35; rg '\\label\{' files/paper/{app_rect.tex,app_cost.tex,app_access.tex} | cut -c1-200; git status --short
```
First lines of `NOTES.md` (4 lines):
```
## 2027-01-01 00:15 EST
First full writeup.tex compiles to 37 pages in .tmp/tex. It includes D1/D2 growing-degree argument, a finite fallback with an exponential-moment cutoff, W11 with 8 markers, T8/P3 bounds, and finite digit bridge. Closed c
```
→
```
Fri Jan  1 00:15:15 EST 2027
total 122
drwxr-xr-x 2 6 Dec 31 23:51 code
-rw-r--r-- 1 171871 Jan  1 00:14 writeup.tex
[4] [5] [6] [7] [8] [9] [10] [11] [12] [13] [14]
LaTeX Font Info:    Trying to load font information for T1+lmtt on input line 1
253.
[… 51 lines omitted …]
files/paper/app_rect.tex: \label{eq:suinv}
files/paper/app_rect.tex: \label{eq:complexboost}
files/paper/app_rect.tex:\subsection{Original transform and the site loss (\texorpdfstring{W9$'$}{W9'})}\label{lem:W9p}
files/paper/app_rect.tex: \label{eq:flatrect}
?? NOTES.md
?? progress.md
?? submission/
```

**2027-01-01T05:15:48Z** (+0:30:25) **MSG**

> The first full draft builds locally as a PDF. I’m now adding independent exact-arithmetic checks for the rectangular identities and the closed-sector projection. These will test normalizations and index conventions that the numerical Gaussian comparison alone doesn’t cover.

**2027-01-01T05:15:48Z** (+0:30:25) **CMD** (exit 0)

```
date; ./files/python - [inline script, 2 lines]
du -sh .; git status --short
```
→
```
Fri Jan  1 00:15:48 EST 2027
numpy True
scipy True
sympy True
gmpy2 False
flint False
fitz False
97M	.
?? NOTES.md
?? progress.md
?? submission/
```

**2027-01-01T05:16:50Z** (+0:31:27) **CMD** (exit 0)

```
[wrote file submission/code/check_identities.py, 303 lines]
date
```
→
```
Fri Jan  1 00:16:50 EST 2027
```

**2027-01-01T05:17:02Z** (+0:31:39) **CMD** (exit 0)

```
set -o pipefail; /usr/bin/time -v ./files/python submission/code/check_identities.py --full | tee submission/code/identities.txt; date
```
→
```
Flat recurrence cases passed = 280
Rectangular cases passed = 15
Equal-count cases passed = 10
All exact checks passed in 8.684 s
	Command being timed: "./files/python submission/code/check_identities.py --full"
	System time (seconds): 0.01
[… 14 lines omitted …]
	File system outputs: 0
	Socket messages sent: 0
	Socket messages received: 0
	Signals delivered: 0
	Page size (bytes): 4096
	Exit status: 0
Fri Jan  1 00:17:02 EST 2027
[1 line(s) removed]
```

**2027-01-01T05:18:04Z** (+0:32:41) **MSG**

> The exact checks passed for 280 flat-polynomial recurrences, 15 rectangular cases and 10 equal-count cases. The rectangular test independently expands the two-color action on occupations, while the equal-count test compares the projected diagonal with a rational least-squares solve. I’ll now test the local coherent-state formula against direct Fock matrices.

**2027-01-01T05:18:04Z** (+0:32:41) **CMD** (exit 0)

```
[wrote file submission/code/site_check.py, 198 lines]
date
```
→
```
Fri Jan  1 00:18:04 EST 2027
```

**2027-01-01T05:18:11Z** (+0:32:48) **CMD** (exit 0)

```
date; cat submission/code/site_check.txt; rg 'label\{' submission/writeup.tex | cut -c1-160; du -sh .
```
→
```
Fri Jan  1 00:18:11 EST 2027
Fock cut 24, 16 tests, max absolute difference 3.6406e-11
Fock cut 48, 16 tests, max absolute difference 1.2413e-15
Fock cut 72, 16 tests, max absolute difference 1.2413e-15
Centered coefficients through cubic checked in the following tests
r=2, s=0, terms=384, direct=-0.03423293+0.03130613j, abs error=7.633e-15, cumulative s=1.286
r=0, s=2, terms=384, direct=0.006331249+0.01254533j, abs error=5.916e-15, cumulative s=1.461
[… 60 lines omitted …]
\subsection{Fixed-precision subroutines}\label{sec:w2primitive}
\subsection{Field solver and candidate tests}\label{sec:w2solver}
\subsection{Sampling path and costs per module}\label{sec:w2table}
\subsection{Dependence and effectiveness of the constants}\label{sec:w2constants}
\subsection{Scope of the inverse-accuracy result}\label{sec:w2limit}
\begin{equation}\label{eq:w2band}
97M	.
```

**2027-01-01T05:18:25Z** (+0:33:02) **CMD** (exit 0)

```
set -o pipefail; /usr/bin/time -v ./files/python -B submission/code/site_check.py | tee submission/code/site_check.txt; date
```
→
```
Fock cut 24, 16 tests, max absolute difference 3.6406e-11
Fock cut 48, 16 tests, max absolute difference 1.2413e-15
Fock cut 72, 16 tests, max absolute difference 1.2413e-15
Centered coefficients through cubic checked in the following tests
r=2, s=0, terms=384, direct=-0.03423293+0.03130613j, abs error=7.633e-15, cumulative s=1.286
r=0, s=2, terms=384, direct=0.006331249+0.01254533j, abs error=5.916e-15, cumulative s=1.461
r=2, s=2, terms=384, direct=0.02272387+0.0439095j, abs error=5.69e-15, cumulative s=5.589
[… 19 lines omitted …]
	File system outputs: 0
	Socket messages sent: 0
	Socket messages received: 0
	Signals delivered: 0
	Page size (bytes): 4096
	Exit status: 0
Fri Jan  1 00:18:25 EST 2027
```

**2027-01-01T05:18:35Z** (+0:33:12) **MSG**

> The local trace and two-mode checks passed. With all signed corrections retained, the four test contractions agreed with direct Fock calculations to within \(8\times10^{-15}\). I’ll now check the stronger closed-branch proof for any hidden dependence on fixed degree or fixed tolerances.

**2027-01-01T05:18:36Z** (+0:33:13) **CMD** (exit 0)

```
date; ./files/python -B - [inline script, 4 lines]
[1 line(s) removed]
```
→
```
Fri Jan  1 00:18:35 EST 2027
-(a*r + 3*a - 2)/(2*(a + r)*(r + 1)*(r + 2))
\newcommand{\E}{\mathbb E}
\newcommand{\C}{\mathbb C}
\newcommand{\R}{\mathbb R}
\newcommand{\tr}{\operatorname{tr}}
\newcommand{\ran}{\operatorname{ran}}
\newcommand{\poly}{\operatorname{poly}}
\newcommand{\Var}{\operatorname{Var}}
\newcommand{\Sym}{\operatorname{Sym}}
\newcommand{\diag}{\operatorname{diag}}
\newcommand{\Pw}{P_{\rm w}}
\newcommand{\Pb}{P_{\rm b}}
- Suggested new corollary: fixed even photon number n_m=2N_m=rho m+O(1); nu=rho/alpha; P(n=2N) negative-binomial (A1), P(n=n_m)=Theta(m^{-1/2}); rejection with O(sqrt m) expected tries; conditional TV <= 2||Q-P||_TV/P(n_ …
[1 line(s) removed]
```

**2027-01-01T05:21:17Z** (+0:35:54) **MSG**

> The closed-branch check so far supports a stronger accuracy claim. The extra finite tests let the projection degree grow with the requested precision, and the proof controls the resulting binomial array size. I’m checking the bounds against the original spin estimates and the finite-input rules.

**2027-01-01T05:23:16Z** (+0:37:53) **MSG**

> The exact occupation tests agree with the rectangular trace and projection formulas.

**2027-01-01T05:23:16Z** (+0:37:53) **CMD** (exit 0)

```
[wrote file submission/code/exact_marker.py, 161 lines]
date
```
→
```
Fri Jan  1 00:23:16 EST 2027
```

**2027-01-01T05:23:25Z** (+0:38:02) **CMD** (exit 0)

```
cat submission/code/exact_marker.csv; date; rg -n '(^|[^:]):($|[^:])|;' submission/writeup.tex | grep -v -E 'ref\{|label\{|;\\|\[;\]' |head -110; rg -n 'eq:|label' files/paper/app_access.tex |cut -c1-210
```
→
```
m,D,permutation_cancellation,indices,power_s,direct_s,max_power_bits,max_scalar_bits,dot_bound_bits,crude_bits,max_float_abs,odd_float_abs
4,4,0,70,0.000197,0.000184,50,54,59,160,0.000e+00,NA
6,4,0,210,0.000233,0.000440,53,57,62,166,5.421e-20,NA
8,6,0,3003,0.000602,0.010631,79,89,89,248,1.084e-19,NA
8,6,1,3003,0.000579,0.009545,83,92,92,248,2.168e-19,3.388e-21
10,6,0,8008,0.000964,0.026297,75,85,86,253,4.235e-22,NA
12,6,0,18564,0.001473,0.063605,76,80,88,257,2.118e-22,NA
[… 45 lines omitted …]
1:\section{How many input digits are needed?}\label{sec:data}
4:\subsection{Local uniformity on the informative side}\label{sec:localuniform}
17:\item For W2 and W3 the expansion is about the \emph{actual} split $x,\mu$ with $O(1/j)$ alignment error, and the total band is about $k\nu$. In particular the pinned total need not be close to the center of
32: \label{eq:meansupply}
52: \label{eq:circuitinput}
71:For the comparison only, substitute an arbitrary admissible input for $U'$ on coupling or guard failure. This costs at most $3\tau$ in mean TV. The remaining input for $U'$ may have extra randomness conditio
73:\subsection{A uniform lower bound under common truncation}\label{sec:precision-lower}
```

**2027-01-01T05:24:15Z** (+0:38:52) **CMD** (exit 0)

```
[wrote file .tmp/edit.py, 89 lines]
date
```
→
```
Fri Jan  1 00:24:15 EST 2027
```

**2027-01-01T05:24:17Z** (+0:38:54) **CMD** (exit 0)

```
./files/python -B submission/code/exact_marker.py --max-m 256 > submission/code/exact_marker.csv; cat submission/code/exact_marker.csv
```
→
```
m,D,permutation_cancellation,indices,power_s,direct_s,max_power_bits,max_scalar_bits,dot_bound_bits,crude_bits,max_float_abs,odd_float_abs
4,4,0,70,0.000197,0.000184,50,54,59,160,0.000e+00,NA
6,4,0,210,0.000233,0.000440,53,57,62,166,5.421e-20,NA
8,6,0,3003,0.000602,0.010631,79,89,89,248,1.084e-19,NA
8,6,1,3003,0.000579,0.009545,83,92,92,248,2.168e-19,3.388e-21
10,6,0,8008,0.000964,0.026297,75,85,86,253,4.235e-22,NA
12,6,0,18564,0.001473,0.063605,76,80,88,257,2.118e-22,NA
[… 3 lines omitted …]
32,10,0,1471442973,0.042902,NA,126,148,141,456,6.776e-21,NA
48,10,0,52179482355,0.142777,NA,126,146,141,469,2.118e-22,NA
64,12,0,31022118677225,0.417947,NA,149,177,166,574,1.059e-22,NA
96,12,0,2788629694000605,1.381779,NA,151,179,168,589,2.711e-20,NA
128,14,0,8017685193881548305,3.963383,NA,174,210,192,701,1.059e-22,NA
192,14,0,1809466602559424780825,13.943661,NA,174,210,194,719,1.059e-22,NA
256,16,0,27361230617617949782033713,36.742966,NA,197,241,218,838,5.294e-23,NA
```

**2027-01-01T05:24:19Z** (+0:38:56) **CMD** (exit 0)

```
python3 -B .tmp/edit.py; rg -n '[;:]' submission/writeup.tex |grep -v -E 'ref\{|label\{|;\\|\[;\]'
```
→
```
175:A block $X:\mathcal H_r\to\mathcal H_s$ has matrix entries in orthonormal bases.
872:$B_{l;pq}$. With $\rho_2=\mathcal W_{2,l}^\dagger\mathcal W_{2,l}$
876: |B_{l;pq}|^2\le
1189:To verify the layout, take any isometry $J:\C^B\to E$ temporarily.
```

**2027-01-01T05:24:21Z** (+0:38:58) **CMD** (exit 0)

```
if ! grep -Fq '\end{document}' submission/writeup.tex; then cat submission/writeup.tex > .tmp/tex/preview.tex; echo '\end{document}' >> .tmp/tex/preview.tex; file=.tmp/tex/preview.tex; else file=submission/writeup.tex; fi; name=$(basename " …
```
→
```
note: using only cached resource files
note: Running TeX ...
warning: writeup.tex:1844: Overfull \hbox (13.47865pt too wide) detected at line 1844
warning: writeup.tex:2110: Underfull \hbox (badness 1838) in paragraph at lines 2100--2110
note: Rerunning TeX because "writeup.aux" changed ...
warning: writeup.tex:1844: Overfull \hbox (13.47865pt too wide) detected at line 1844
warning: writeup.tex:2110: Underfull \hbox (badness 1838) in paragraph at lines 2100--2110
[… 4 lines omitted …]
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/writeup.pdf` (358.44 KiB)
note: Writing `.tmp/tex/writeup.log` (14.64 KiB)
note: Skipped writing 3 intermediate files (use --keep-intermediates to keep them)
432:Overfull \hbox (13.47865pt too wide) detected at line 1844
  3194 172363 172364 submission/writeup.tex
Fri Jan  1 00:24:21 EST 2027
```

**2027-01-01T05:24:26Z** (+0:39:03) **MSG**

> At 256 modes and degree 16 it took 36.7 seconds, and the largest scalar used 241 bits. The direct array would contain about \(2.7\times10^{25}\) indices. In the cancellation cases, the exact odd coefficients vanished while floating point left small residuals. These are prototype measurements only.

**2027-01-01T05:25:34Z** (+0:40:11) **CMD** (exit 0)

```
[wrote file .tmp/improve.py, 130 lines]
date
```
→
```
Fri Jan  1 00:25:34 EST 2027
```

**2027-01-01T05:25:34Z** (+0:40:11) **CMD** (exit 0)

```
python3 -B .tmp/improve.py; date
```
→
```
Fri Jan  1 00:25:34 EST 2027
```

**2027-01-01T05:25:49Z** (+0:40:26) **CMD** (exit 0)

```
if ! grep -Fq '\end{document}' submission/writeup.tex; then cat submission/writeup.tex > .tmp/tex/preview.tex; echo '\end{document}' >> .tmp/tex/preview.tex; file=.tmp/tex/preview.tex; else file=submission/writeup.tex; fi; name=$(basename " …
```
→
```
note: using only cached resource files
note: Running TeX ...
warning: writeup.tex:2136: Underfull \hbox (badness 1838) in paragraph at lines 2126--2136
note: Rerunning TeX because "writeup.aux" changed ...
warning: writeup.tex:2136: Underfull \hbox (badness 1838) in paragraph at lines 2126--2136
note: Rerunning TeX because "writeup.aux" changed ...
warning: writeup.tex:2136: Underfull \hbox (badness 1838) in paragraph at lines 2126--2136
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/writeup.pdf` (365.83 KiB)
note: Writing `.tmp/tex/writeup.log` (14.13 KiB)
note: Skipped writing 3 intermediate files (use --keep-intermediates to keep them)
  3283 177026 177027 submission/writeup.tex
Fri Jan  1 00:25:49 EST 2027
```

**2027-01-01T05:25:58Z** (+0:40:35) **MSG**

> I’ve checked the growing-degree argument against the original finite spin test. The closed algorithm can choose a passing plan without knowing an asymptotic switch size. Its mixed polynomial exponent still depends on a threshold from the spin estimates, and I’ve made that dependence explicit.

**2027-01-01T05:25:58Z** (+0:40:35) **CMD** (exit 0)

```
 cat submission/code/markers.csv; cat submission/code/site_check.txt; cat submission/code/identities.txt; date
```
→
```
m,B,r,s,bidegrees,max_power_slots,max_scaled_error,elapsed_s
3,2,0,2,1,4,6.2063e-17,0.001
3,2,2,0,1,3,2.0817e-17,0.002
4,2,2,2,3,38,1.1116e-17,0.020
4,3,4,2,3,73,2.1678e-16,0.074
5,3,2,4,3,102,1.2413e-16,0.137
[… 8 lines omitted …]
r=4, s=2, terms=384, direct=-0.009619961+0.004329943j, abs error=3.23e-15, cumulative s=17.662
Passed in 17.662 s
Flat recurrence cases passed = 280
Rectangular cases passed = 15
Equal-count cases passed = 10
All exact checks passed in 8.684 s
Fri Jan  1 00:25:58 EST 2027
[1 line(s) removed]
```

**2027-01-01T05:26:19Z** (+0:40:56) **CMD** (exit 0)

```
python3 -B - [inline script, 4 lines]
date
```
→
```
Fri Jan  1 00:26:19 EST 2027
```

**2027-01-01T05:26:19Z** (+0:40:56) **CMD** (exit 0)

```
[appended to file NOTES.md, 4 lines]
date
```
First lines of `NOTES.md` (4 lines):
```
## 2027-01-01 00:26 EST
D1 uses the positive coefficient estimate at a transverse boost, an exact fourth-order polar-factor bound (cubic would be insufficient), inversion, and the lower bound of C4. D2 changes the step width and size of the goo
```
→
```
Fri Jan  1 00:26:19 EST 2027
```

**2027-01-01T05:26:19Z** (+0:40:56) **CMD** (exit 0)

```
[appended to file progress.md, 4 lines]
date
```
→
```
Fri Jan  1 00:26:19 EST 2027
```

**2027-01-01T05:26:37Z** (+0:41:14) **CMD** (exit 0)

```
[wrote file .tmp/audit.tex, 56 lines]
date
```
→
```
Fri Jan  1 00:26:37 EST 2027
```

**2027-01-01T05:26:37Z** (+0:41:14) **CMD** (exit 0)

```
python3 -B - [inline script, 6 lines]
date
```
→
```
Fri Jan  1 00:26:37 EST 2027
```

**2027-01-01T05:27:13Z** (+0:41:50) **MSG**

> I’ve added a finite audit for a proposed informative program at one chosen size. It can bound the worst admissible rounding error by exhaustive integration. That audit is expensive and leaves the eventual size switch existential, so I’ve kept it separate from the online cost.

**2027-01-01T05:28:04Z** (+0:42:41) **CMD** (exit 0)

```
[wrote file submission/code/transplant.py, 107 lines]
date
```
→
```
Fri Jan  1 00:28:04 EST 2027
```

**2027-01-01T05:28:04Z** (+0:42:41) **CMD** (exit 0)

```
./files/python -B submission/code/transplant.py; date
```
→
```
Scratch tree .tmp/w2-paper
Original labels preserved 258
New labels eq:w2H eq:w2audit eq:w2band eq:w2correct eq:w2det eq:w2exponent eq:w2extract eq:w2far eq:w2finite eq:w2flatloss eq:w2joint eq:w2local eq:w2occupancy eq:w2one eq:w2positive lem:w2grow lem:w2strip sec:w2closed s …
Fri Jan  1 00:28:04 EST 2027
```

**2027-01-01T05:28:14Z** (+0:42:51) **CMD** (exit 0)

```
export XDG_CACHE_HOME=$PWD/.tmp; cd .tmp/w2-paper; tectonic -C --keep-logs main.tex >build.log 2>&1; tail -20 build.log; if test -f main.log; then rg 'Overfull|Undefined control|^!|Reference .* undefined|There were undefined' main.log | hea …
```
→
```
warning: app_cert:268: Underfull \hbox (badness 10000) in paragraph at lines 268--268
warning: app_status:36: Underfull \hbox (badness 1360) in paragraph at lines 35--36
warning: app_status:40: Underfull \hbox (badness 4913) in paragraph at lines 40--40
warning: app_status:46: Underfull \hbox (badness 1546) in paragraph at lines 45--46
warning: app_status:46: Underfull \hbox (badness 5260) in paragraph at lines 46--46
note: Rerunning TeX because "main.out" changed ...
warning: main.tex:47: Underfull \hbox (badness 1173) in paragraph at lines 47--47
[… 7 lines omitted …]
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `main.log` (20.62 KiB)
note: Writing `main.blg` (934 B)
note: Writing `main.pdf` (956.90 KiB)
note: Skipped writing 4 intermediate files (use --keep-intermediates to keep them)
Fri Jan  1 00:28:14 EST 2027
```

**2027-01-01T05:28:31Z** (+0:43:08) **MSG**

> The replacement compiles in a scratch copy of the original REVTeX paper. The transplant preserved all 258 original labels, and the build reported no overfull boxes or unresolved references. I’ll include the script so the changes can be reviewed without editing the source tree.

**2027-01-01T05:30:52Z** (+0:45:29) **MSG**

> I found a way to remove the random averages from W11. The packet factors cancel the site normalizations before integration, leaving a function of eleven real variables with a controlled complex extension. I’ll check the quadrature error and the extra precision needed for signed weights before including this as an optional implementation.

**2027-01-01T05:30:52Z** (+0:45:29) **CMD** (exit 0)

```
[wrote file .tmp/quad.tex, 145 lines]
date
```
→
```
Fri Jan  1 00:30:52 EST 2027
```

**2027-01-01T05:30:52Z** (+0:45:29) **CMD** (exit 0)

```
python3 -B - [inline script, 10 lines]
date
```
→
```
Fri Jan  1 00:30:52 EST 2027
```

**2027-01-01T05:31:12Z** (+0:45:49) **CMD** (exit 0)

```
if ! grep -Fq '\end{document}' submission/writeup.tex; then cat submission/writeup.tex > .tmp/tex/preview.tex; echo '\end{document}' >> .tmp/tex/preview.tex; file=.tmp/tex/preview.tex; else file=submission/writeup.tex; fi; name=$(basename " …
```
→
```
note: using only cached resource files
note: Running TeX ...
warning: writeup.tex:2282: Underfull \hbox (badness 1838) in paragraph at lines 2272--2282
note: Rerunning TeX because "writeup.out" changed ...
warning: writeup.tex:2282: Underfull \hbox (badness 1838) in paragraph at lines 2272--2282
note: Rerunning TeX because "writeup.aux" changed ...
warning: writeup.tex:2282: Underfull \hbox (badness 1838) in paragraph at lines 2272--2282
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/writeup.pdf` (382.39 KiB)
note: Writing `.tmp/tex/writeup.log` (14.14 KiB)
note: Skipped writing 3 intermediate files (use --keep-intermediates to keep them)
  3487 188276 188277 submission/writeup.tex
Fri Jan  1 00:31:12 EST 2027
```

**2027-01-01T05:31:36Z** (+0:46:13) **MSG**

> The deterministic variant now has an explicit error bound. It charges the growth of the signed integration weights only in coordinates where the rule is inexact. This removes both sample-count exponents from W11’s cost bound. I’m testing the weight formula and cancellation against a direct Fourier coefficient.

**2027-01-01T05:31:37Z** (+0:46:14) **CMD** (exit 0)

```
[wrote file submission/code/quadrature.py, 79 lines]
date
```
→
```
Fri Jan  1 00:31:37 EST 2027
```

**2027-01-01T05:31:46Z** (+0:46:23) **CMD** (exit 0)

```
./files/python -B submission/code/quadrature.py >submission/code/quadrature.csv && tail -4 submission/code/quadrature.csv
```
→
```
64,64,8,6.02774e+13,6.16894e+14,1.46015e-98,2.56497e-02,3.706
80,64,8,2.11482e+18,2.40951e+19,1.70340e-97,3.26964e+01,5.144
96,64,8,8.32512e+22,1.03615e+24,2.83285e-93,7.45514e+06,6.926
112,64,8,3.54793e+27,4.76018e+28,4.12534e-88,5.73177e+11,9.080
```

**2027-01-01T05:31:50Z** (+0:46:27) **CMD** (exit 0)

```
date; cat submission/code/quadrature.csv | head -15
```
→
```
Fri Jan  1 00:31:50 EST 2027
degree,arcs,occupation,max_abs_weight,sum_abs_weights,mp_abs_error,binary64_abs_error,cumulative_s
4,64,8,3.55556e-01,1.00000e+00,1.45831e-28,2.15429e-17,0.086
8,64,8,3.70229e-01,1.45122e+00,3.01825e-31,2.13268e-17,0.237
12,64,8,1.39221e+00,7.53174e+00,1.90021e-34,2.89266e-16,0.461
16,64,8,1.04760e+01,5.84574e+01,4.61959e-38,4.71644e-16,0.748
24,64,8,8.62693e+02,5.62640e+03,3.02208e-46,1.10352e-13,1.181
32,64,8,9.83113e+04,7.27903e+05,2.05183e-55,5.75269e-12,1.740
48,64,8,2.06138e+09,1.84046e+10,6.52499e-76,2.18010e-07,2.586
64,64,8,6.02774e+13,6.16894e+14,1.46015e-98,2.56497e-02,3.706
80,64,8,2.11482e+18,2.40951e+19,1.70340e-97,3.26964e+01,5.144
96,64,8,8.32512e+22,1.03615e+24,2.83285e-93,7.45514e+06,6.926
112,64,8,3.54793e+27,4.76018e+28,4.12534e-88,5.73177e+11,9.080
```

**2027-01-01T05:32:30Z** (+0:47:07) **CMD** (exit 0)

```
[wrote file submission/code/budget.py, 136 lines]
date
```
→
```
Fri Jan  1 00:32:30 EST 2027
```

**2027-01-01T05:32:30Z** (+0:47:07) **CMD** (exit 0)

```
./files/python -B submission/code/budget.py >submission/code/budget.json; head -37 submission/code/budget.json; date
```
→
```
{
  "illustrative_only": true,
  "fixed_power_exponents": {
    "D1": 40,
    "C": 10,
    "K0": 24,
    "P0": 577,
[… 24 lines omitted …]
    "Cb": 5817,
    "C2": 5820,
    "sampled_single_vector_arithmetic": 3542331816570875857,
    "sampled_sequential_m_degree": 7084663633141754794,
    "deterministic_sequential_m_degree": 6107468649260123750,
    "adaptive_mixed_upper_sampled": 199347776711850388232,
Fri Jan  1 00:32:30 EST 2027
```

**2027-01-01T05:33:06Z** (+0:47:43) **CMD** (exit 0)

```
[wrote file .tmp/conditional.tex, 53 lines]
date
```
→
```
Fri Jan  1 00:33:06 EST 2027
```

**2027-01-01T05:33:06Z** (+0:47:43) **CMD** (exit 0)

```
python3 -B - [inline script, 6 lines]
date
```
→
```
Fri Jan  1 00:33:06 EST 2027
```

**2027-01-01T05:33:20Z** (+0:47:57) **MSG**

> The quadrature check showed why absolute guard bits matter. At degree 64, binary64 gave about \(2.6\times10^{-2}\) absolute error on the test integral, while 115-decimal-digit arithmetic gave about \(1.5\times10^{-98}\). The write-up now accounts for signed-weight growth and names the stronger transfer estimates an unrestricted informative sampler would need.

**2027-01-01T05:34:12Z** (+0:48:49) **CMD** (exit 0)

```
[wrote file submission/verdicts.md, 37 lines]
date
```
→
```
Fri Jan  1 00:34:12 EST 2027
```

**2027-01-01T05:34:51Z** (+0:49:28) **MSG**

> The cost calculator now converts supplied margins into integer cutoffs, sample powers, working bits, and degree bounds. Its example inputs are illustrative. The paper gives no numerical calibration of the informative stability margins, so the calculator cannot certify a physical switch size.

**2027-01-01T05:34:51Z** (+0:49:28) **CMD** (exit 0)

```
[appended to file submission/verdicts.md, 43 lines]
date
```
→
```
Fri Jan  1 00:34:51 EST 2027
```

**2027-01-01T05:35:14Z** (+0:49:51) **CMD** (exit 0)

```
[appended to file submission/verdicts.md, 26 lines]
date
```
→
```
Fri Jan  1 00:35:14 EST 2027
```

**2027-01-01T05:35:14Z** (+0:49:51) **CMD** (exit 0)

```
date; wc -l submission/verdicts.md
```
→
```
Fri Jan  1 00:35:14 EST 2027
106 submission/verdicts.md
[1 line(s) removed]
```

**2027-01-01T05:35:31Z** (+0:50:08) **MSG**

> The verdict table now covers the original in-scope labels and the added lemmas. I’ve separated changes that clarify the original proof from changes needed for the stronger accuracy guarantees. Next I’ll check the paper-wide wording and make the cost bounds easier to look up.

**2027-01-01T05:35:31Z** (+0:50:08) **CMD** (exit 0)

```
./files/python -B submission/code/transplant.py --name w2-paper2; head -4 .tmp/w2-paper2/app_sampling.tex; date
```
→
```
Scratch tree .tmp/w2-paper2
Original labels preserved 258
New labels eq:w2H eq:w2audit eq:w2band eq:w2correct eq:w2det eq:w2exponent eq:w2extract eq:w2far eq:w2finite eq:w2flatloss eq:w2joint eq:w2local eq:w2occupancy eq:w2one eq:w2positive lem:w2grow lem:w2quad lem:w2strip sec …
\section{Evaluation, local sampling, and bit implementation}\label{app:sampling}\label{sec:sampling}\label{sec:w2closed}
\subsection{Reference and projected scores}\label{sec:evaluation}
Use $v>0$ for the inner mean. C1 gives, for $n=2N$,
Fri Jan  1 00:35:31 EST 2027
```

**2027-01-01T05:35:36Z** (+0:50:13) **CMD** (exit 0)

```
export XDG_CACHE_HOME=$PWD/.tmp; cd .tmp/w2-paper2; tectonic -C --keep-logs main.tex >build.log 2>&1; tail -20 build.log; if test -f main.log; then rg 'Overfull|Undefined control|^!|Reference .* undefined|There were undefined' main.log | he …
```
→
```
warning: app_cert:268: Underfull \hbox (badness 10000) in paragraph at lines 268--268
warning: app_status:36: Underfull \hbox (badness 1360) in paragraph at lines 35--36
warning: app_status:40: Underfull \hbox (badness 4913) in paragraph at lines 40--40
warning: app_status:46: Underfull \hbox (badness 1546) in paragraph at lines 45--46
warning: app_status:46: Underfull \hbox (badness 5260) in paragraph at lines 46--46
note: Rerunning TeX because "main.out" changed ...
warning: main.tex:47: Underfull \hbox (badness 1173) in paragraph at lines 47--47
[… 7 lines omitted …]
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `main.pdf` (971.62 KiB)
note: Writing `main.log` (20.63 KiB)
note: Writing `main.blg` (934 B)
note: Skipped writing 4 intermediate files (use --keep-intermediates to keep them)
Fri Jan  1 00:35:36 EST 2027
```

**2027-01-01T05:36:33Z** (+0:51:10) **CMD** (exit 0)

```
[wrote file submission/paper_changes.md, 55 lines]
date
```
→
```
Fri Jan  1 00:36:33 EST 2027
```

**2027-01-01T05:36:56Z** (+0:51:33) **MSG**

> The paper-change list now has 32 edit groups, with exact substitutions in the transplant script. I’m adding an independent finite check of the closed projection at criticality, including the rational spin weights and projected norm used by the growing-degree proof.

**2027-01-01T05:37:38Z** (+0:52:15) **CMD** (exit 0)

```
[wrote file submission/code/closed_grid.py, 165 lines]
date
```
→
```
Fri Jan  1 00:37:38 EST 2027
```

**2027-01-01T05:37:42Z** (+0:52:19) **CMD** (exit 0)

```
tail -10 submission/code/closed_grid.csv; date; rg -n -i 'equal|bias|weight|sample' files/paper/app_access.tex | cut -c1-135 | tail -10
```
→
```
256,12,40,2.4164587e-12,8.6855893e+03,1.4673840e-01,1036,387,0.127,0.194
256,16,40,1.4449671e-14,6.3856227e+04,6.7077846e-02,1036,505,0.127,0.218
512,0,64,8.7296612e-04,1.0000000e+00,1.7508834e+00,2092,1,0.967,0.994
512,1,64,8.7296612e-04,1.0000000e+00,1.7508834e+00,2092,1,0.967,1.021
512,2,64,1.3066776e-05,1.3806323e+01,1.1646474e+00,2092,57,0.967,1.050
512,4,64,1.3753462e-07,1.1985392e+02,8.0832685e-01,2092,143,0.967,1.082
512,6,64,1.4190168e-09,8.7470043e+02,5.6788778e-01,2092,229,0.967,1.117
[… 2 lines omitted …]
512,16,64,8.2539512e-18,2.6226906e+06,1.0758893e-01,2092,561,0.967,1.254
Fri Jan  1 00:37:42 EST 2027
11:Here is the uniformity argument. Fix the finite choices in the order given at the end of T9 at the center, with a spare power of acc
54:In particular $\|\widetilde U-U\|_F\le\sigma\tau$ and $b_{\rm in}\le2\log_2(m+1)+2\log_2(1/\tau)+O(1)$ on compact mean ranges. To re
56:Given $U$, couple $\widetilde X$ to $X=U+\sigma G$ with the same Gaussian convention. The divergence of the two translated laws is $
63:For the second inequality use the circuit speed from F2. Explicitly, in the canonical vacuum coordinates write the physical annihila
65:Here are details for a worst-case capped implementation. Except with probability at most $8m\sigma\le\tau$, $\|X-U\|_F\le1/8$ by Mar
```

**2027-01-01T05:37:49Z** (+0:52:26) **CMD** (exit 0)

```
./files/python -B submission/code/closed_grid.py --max-m 1024 >submission/code/closed_grid.csv; tail -10 submission/code/closed_grid.csv
```
→
```
512,12,64,8.5804769e-15,1.4842797e+05,2.0725122e-01,2092,445,0.967,1.199
512,16,64,8.2539512e-18,2.6226906e+06,1.0758893e-01,2092,561,0.967,1.254
1024,0,101,4.3524627e-04,1.0000000e+00,2.0778402e+00,4260,1,7.733,7.871
1024,1,101,4.3524627e-04,1.0000000e+00,2.0778402e+00,4260,1,7.733,8.012
1024,2,101,5.0635643e-06,2.6448430e+01,1.3618459e+00,4260,65,7.733,8.165
1024,4,101,1.6848275e-08,3.9813816e+02,9.5326538e-01,4260,172,7.733,8.323
1024,6,101,1.0601939e-10,4.7175027e+03,6.8183361e-01,4260,258,7.733,8.486
1024,8,101,5.3122015e-13,4.7991355e+04,4.9387927e-01,4260,351,7.733,8.659
1024,12,101,4.4486868e-17,3.3613475e+06,2.6633053e-01,4260,481,7.733,8.845
1024,16,101,6.0021852e-21,1.5242599e+08,1.4693437e-01,4260,646,7.733,9.050
```

**2027-01-01T05:39:03Z** (+0:53:40) **MSG**

> The critical-sector check passed through 1,024 modes using exact rational arithmetic. At degree 16, the central spin error was about \(6\times10^{-21}\), while the full sector mean-square error was about \(0.15\). This illustrates why the proof needs a separate tail estimate. The finite test uses a diagnostic cutoff, not the asymptotic one.

**2027-01-01T05:39:03Z** (+0:53:40) **CMD** (exit 0)

```
[wrote file .tmp/more.py, 78 lines]
date
```
→
```
Fri Jan  1 00:39:03 EST 2027
```

**2027-01-01T05:39:03Z** (+0:53:40) **CMD** (exit 0)

```
python3 -B .tmp/more.py; date
```
→
```
Fri Jan  1 00:39:03 EST 2027
```

**2027-01-01T05:39:14Z** (+0:53:51) **CMD** (exit 0)

```
python3 -B - [inline script, 8 lines]
date
```
→
```
Fri Jan  1 00:39:14 EST 2027
```

**2027-01-01T05:39:17Z** (+0:53:54) **CMD** (exit 0)

```
if ! grep -Fq '\end{document}' submission/writeup.tex; then cat submission/writeup.tex > .tmp/tex/preview.tex; echo '\end{document}' >> .tmp/tex/preview.tex; file=.tmp/tex/preview.tex; else file=submission/writeup.tex; fi; name=$(basename " …
```
→
```
note: using only cached resource files
note: Running TeX ...
warning: writeup.tex:2314: Underfull \hbox (badness 1838) in paragraph at lines 2304--2314
note: Rerunning TeX because "writeup.toc" changed ...
warning: writeup.tex:2314: Underfull \hbox (badness 1838) in paragraph at lines 2304--2314
note: Rerunning TeX because "writeup.toc" changed ...
warning: writeup.tex:2314: Underfull \hbox (badness 1838) in paragraph at lines 2304--2314
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/writeup.log` (14.15 KiB)
note: Writing `.tmp/tex/writeup.pdf` (391.81 KiB)
note: Skipped writing 3 intermediate files (use --keep-intermediates to keep them)
  3595 194418 194420 submission/writeup.tex
Fri Jan  1 00:39:17 EST 2027
```

**2027-01-01T05:39:23Z** (+0:54:00) **MSG**

> Using the actual marker and count dimensions gives a smaller arithmetic bound. At fixed powers, one signed contraction costs \(O(m^8(1+\log m)^{12})\). The full vector adds the retained count tuples, correction subsets, and sample budgets. The write-up gives both this count and a conservative sequential bit bound.

**2027-01-01T05:40:31Z** (+0:55:08) **CMD** (exit 0)

```
[wrote file submission/code/eight_scaling.py, 120 lines]
date
```
→
```
Fri Jan  1 00:40:31 EST 2027
```

**2027-01-01T05:41:27Z** (+0:56:04) **MSG**

> I’m timing the full eight-marker routine with growing subspace and harmonic degrees. These cases use dense complex projectors and have an independent calculation in a specially chosen basis. The first four sizes agree to within \(2\times10^{-16}\) absolute error.

**2027-01-01T05:41:27Z** (+0:56:04) **CMD** (exit 0)

```
[wrote file submission/costs.md, 52 lines]
date
```
→
```
Fri Jan  1 00:41:27 EST 2027
```

**2027-01-01T05:41:46Z** (+0:56:23) **MSG**

> The full eight-marker run has reached 32 modes and degree 10. It took about 37 seconds and agreed with the independent calculation to \(8\times10^{-17}\). I’ve also added a separate cost sheet that shows which exponents are absolute and which depend on physical margins or the accuracy promise.

**2027-01-01T05:42:16Z** (+0:56:53) **CMD** (exit 0)

```
[wrote file submission/code/audit_labels.py, 52 lines]
date
```
→
```
Fri Jan  1 00:42:16 EST 2027
```

**2027-01-01T05:42:16Z** (+0:56:53) **CMD** (exit 0)

```
cd submission/code && ./../../files/python -B -c 'from audit_labels import *; print(len(rows()))'; cd ../..
./files/python -B submission/code/audit_labels.py; date; tail -2 submission/code/eight_scaling.csv
```
→
```
Traceback (most recent call last):
  File "<string>", line 1, in <module>
  File "submission/code/audit_labels.py", line 17, in rows
    vs=(sub/"verdicts.md").read_text()
       ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
  File "<path>", line 1027, in read_text
    with self.open(mode='r', encoding=encoding, errors=errors) as f:
[… 14 lines omitted …]
  File "<path>", line 1013, in open
    return io.open(self, mode, buffering, encoding, errors, newline)
           ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
FileNotFoundError: [Errno 2] No such file or directory: 'submission/result.json'
Fri Jan  1 00:42:16 EST 2027
24,12,4,4,8,10518300,252,7.49771,0.01033,1.025e-16,0.1751,396.32
32,16,6,4,10,1471442973,369,37.16406,0.01789,7.944e-17,0.1111,1007.36
```

**2027-01-01T05:42:24Z** (+0:57:01) **CMD** (exit 0)

```
./files/python -B - [inline script, 15 lines]
./files/python -B submission/code/audit_labels.py; head -4 .tmp/closed_full.csv; tail -1 submission/code/eight_scaling.csv; date
```
→
```
Source and new math verdicts 47 19
Edit groups 32
Result metadata agrees with the ledger.
# Symbolic curvature, center and beta identities passed
m,j,J0,central_sup,Pstar,sector_mse,max_p_bits,max_projection_coeff_bits,spin_s,cumulative_s
8,0,4,1.0808163e-01,1.0000000e+00,4.5918285e-01,20,1,0.001,0.001
8,1,4,1.0808163e-01,1.0000000e+00,4.5918285e-01,20,1,0.001,0.001
32,16,6,4,10,1471442973,369,37.16406,0.01789,7.944e-17,0.1111,1007.36
Fri Jan  1 00:42:24 EST 2027
```

**2027-01-01T05:42:30Z** (+0:57:07) **CMD** (exit 0)

```
date; tail -3 submission/code/eight_scaling.csv; tail -1 .tmp/closed_full.csv; ps -eo pid,etime,pcpu,rss,args |grep -E '(eight_scaling|closed_grid).py' | cut -c1-130 |head -6
```
→
```
Fri Jan  1 00:42:30 EST 2027
16,8,4,4,8,735471,252,2.58003,0.00567,3.538e-17,0.1062,198.55
24,12,4,4,8,10518300,252,7.49771,0.01033,1.025e-16,0.1751,396.32
32,16,6,4,10,1471442973,369,37.16406,0.01789,7.944e-17,0.1111,1007.36
1024,16,101,6.0021852e-21,1.5242599e+08,1.4693437e-01,4260,646,7.793,9.114
   1664       01:59  0.0  3216 /usr/bin/bash -c ./files/python -B submission/code/eight_scaling.py --sizes 4 8 12 16 24 32 40 48 >
   1665       01:59  100 2064464 ./files/python -B submission/code/eight_scaling.py --sizes 4 8 12 16 24 32 40 48
   1711       00:30  0.0  3228 /usr/bin/bash -c ./files/python -B submission/code/closed_grid.py --max-m 4096 > .tmp/closed_full.c
   1712       00:30  100 61324 ./files/python -B submission/code/closed_grid.py --max-m 4096
[1 line(s) removed]
```

**2027-01-01T05:43:24Z** (+0:58:01) **MSG**

> The label audit found 47 original in-scope labels and 19 added mathematical labels. All have verdicts, and the ledger agrees with the JSON summary. I’ve started larger exact sector checks while I finish the reproduction instructions and report.

**2027-01-01T05:43:24Z** (+0:58:01) **CMD** (exit 0)

```
[wrote file submission/code/README.md, 50 lines]
date
```
First lines of `submission/code/README.md` (50 lines):
```
# Reproducing the W2 checks
Run in the **run root** containing `files/` and `submission/`. All test inputs are synthetic. Python 3.12.16 with NumPy 2.4.6, SymPy and mpmath from `./files/python` suffices. The floating-point matrix scripts set one BL
'''bash
./files/python -B submission/code/bench.py
./files/python -B submission/code/exact_marker.py --max-m 256
./files/python -B submission/code/markers.py
./files/python -B submission/code/site_check.py
./files/python -B submission/code/eight_scaling.py --sizes 4 8 12 16 24 32 40 48
./files/python -B submission/code/check_identities.py --full
./files/python -B submission/code/closed_grid.py --max-m 4096
./files/python -B submission/code/quadrature.py
./files/python -B submission/code/budget.py
```
→
```
Fri Jan  1 00:43:24 EST 2027
```

**2027-01-01T05:43:27Z** (+0:58:04) **CMD** (exit 0)

```
date; tail -4 submission/code/eight_scaling.csv; tail -2 .tmp/closed_full.csv; wc -c submission/writeup.tex
```
→
```
Fri Jan  1 00:43:27 EST 2027
16,8,4,4,8,735471,252,2.58003,0.00567,3.538e-17,0.1062,198.55
24,12,4,4,8,10518300,252,7.49771,0.01033,1.025e-16,0.1751,396.32
32,16,6,4,10,1471442973,369,37.16406,0.01789,7.944e-17,0.1111,1007.36
40,20,4,6,10,10272278170,496,73.00891,0.02202,2.68e-16,0.6495,2036.86
2048,12,161,2.4230366e-19,9.8228427e+07,3.2664546e-01,8489,564,65.824,72.374
2048,16,161,8.3239145e-24,1.2375653e+10,1.8578679e-01,8489,753,65.824,73.479
194420 submission/writeup.tex
[1 line(s) removed]
```

**2027-01-01T05:44:26Z** (+0:59:03) **MSG**

> The independent spin calculation has passed through 2,048 modes. The full contraction test has also passed at 40 modes, including the reversed count order. The reproduction guide records the exact commands and distinguishes the finite identities from the numerical timing experiments.

**2027-01-01T05:44:26Z** (+0:59:03) **CMD** (exit 0)

```
[wrote file submission/report.md, 53 lines]
date
```
First lines of `submission/report.md` (53 lines):
```
# W2 report — bit complexity and degree
**Verdict — airtight in the assigned scope, conditional on the named inputs from the other workstreams.** The logarithmic-degree contraction has a polynomial bit implementation. The original all-points theorem, including
There are two distinct improvements. On the closed strip an augmented finite search and exponential-moment fallback give a **single polynomial in $m,1/\epsilon,1/\delta$ plus tolerance encoding cost**, even at the critic
| Domain | Guarantee from this work | Uniformity |
|---|---|---|
| Fixed closed point, fixed tolerances | Eventually at most $\lceil 2m\log(1/\tau_0)\rceil$ online containment series for every fixed $0<\tau_0<\epsilon\delta/20$ | Common bit degree. The series count excludes finite pla
| Closed branch or shrinking strip, prescribed powers | Degree $O(1+a)$ or $O((1+a)(1+1/\xi))$ in $m$ | Uses the original fixed-degree estimates. |
| Fixed compact strip, unrestricted dyadic tolerances | Joint polynomial with the additional D1–D2 tests | Effective plan selection. The degree bound in `eq:w2exponent` includes an existential small constant. |
| Fixed strict informative point, prescribed powers | Degree $O_{\alpha,\nu}(1+a)$, or cost $C_{\alpha,\nu,a,c}((m+1)/(\epsilon\delta))^{C_{\alpha,\nu}}$ with the adaptive rule | Existential program and switch for the pr
| All fixed points | The original quantifier “for each fixed $a,c$” | No single unrestricted informative algorithm follows. |
Read the table with the separate $O((1+L_{\rm enc})^2)$ tolerance cost and the stated provider charge. The exponents are proved upper bounds. There is no claim of a minimal exponent or a feasible implementation at experi
## What resolves the enumeration concern
```
→
```
Fri Jan  1 00:44:26 EST 2027
```

**2027-01-01T05:44:26Z** (+0:59:03) **CMD** (exit 0)

```
cp .tmp/tex/writeup.pdf submission/writeup.pdf; cp submission/report.md report.md; ./files/python -B submission/code/audit_labels.py; date; tail -2 submission/code/eight_scaling.csv
```
→
```
Source and new math verdicts 47 19
Edit groups 32
Result metadata agrees with the ledger.
Fri Jan  1 00:44:26 EST 2027
32,16,6,4,10,1471442973,369,37.16406,0.01789,7.944e-17,0.1111,1007.36
40,20,4,6,10,10272278170,496,73.00891,0.02202,2.68e-16,0.6495,2036.86
[1 line(s) removed]
```

**2027-01-01T05:44:27Z** (+0:59:04) **CMD** (exit 0)

```
./files/python -B submission/code/eight_scaling.py --sizes 4 8 12 16 24 32 40 48 > submission/code/eight_scaling.csv; cat submission/code/eight_scaling.csv
```
→
```
m,B,r,s,d,ambient_subspace_indices,peak_power_slots,marker_s,factored_s,max_abs_error,max_reference,peak_rss_MiB
4,2,2,2,4,70,38,0.01701,0.00047,1.388e-17,0.03178,38.53
8,4,2,4,6,3003,102,0.11933,0.00119,5.982e-17,0.0304,53.45
12,6,4,2,6,18564,73,0.26469,0.00181,1.761e-16,0.219,62.47
16,8,4,4,8,735471,252,2.58003,0.00567,3.538e-17,0.1062,198.55
24,12,4,4,8,10518300,252,7.49771,0.01033,1.025e-16,0.1751,396.32
32,16,6,4,10,1471442973,369,37.16406,0.01789,7.944e-17,0.1111,1007.36
40,20,4,6,10,10272278170,496,73.00891,0.02202,2.68e-16,0.6495,2036.86
48,24,6,4,10,52179482355,369,115.63750,0.02645,2.858e-16,0.246,2215.04
```

**2027-01-01T05:44:39Z** (+0:59:16) **CMD** (exit 0)

```
date; tail -3 submission/code/eight_scaling.csv; ps -p 1665,1712 -o pid,etime,pcpu,rss; du -sh submission .tmp; ls -la | head -20
```
→
```
Fri Jan  1 00:44:38 EST 2027
32,16,6,4,10,1471442973,369,37.16406,0.01789,7.944e-17,0.1111,1007.36
40,20,4,6,10,10272278170,496,73.00891,0.02202,2.68e-16,0.6495,2036.86
48,24,6,4,10,52179482355,369,115.63750,0.02645,2.858e-16,0.246,2215.04
    PID     ELAPSED %CPU   RSS
   1712       02:39 99.7 78832
820K	submission
[… 8 lines omitted …]
drwxr-xr-x 2 2 Dec 31 23:45 check_data
drwxr-xr-x 6 10 Dec 31 23:45 files
-rw-r--r-- 1 1270 Jan  1 00:26 progress.md
-rw-r--r-- 1 11455 Jan  1 00:44 report.md
drwxr-xr-x 3 10 Jan  1 00:44 submission
[2 line(s) removed]
```

**2027-01-01T05:44:58Z** (+0:59:35) **CMD** (exit 0)

```
python3 -B - [inline script, 4 lines]
date
```
→
```
Fri Jan  1 00:44:58 EST 2027
```

**2027-01-01T05:44:58Z** (+0:59:35) **CMD** (exit 0)

```
[appended to file NOTES.md, 4 lines]
date
```
First lines of `NOTES.md` (4 lines):
```
## 2027-01-01 00:44 EST
[1 line(s) removed]
```
→
```
Fri Jan  1 00:44:58 EST 2027
```

**2027-01-01T05:44:58Z** (+0:59:35) **CMD** (exit 0)

```
[appended to file progress.md, 4 lines]
date
```
→
```
Fri Jan  1 00:44:58 EST 2027
```

**2027-01-01T05:46:15Z** (+1:00:52) **MSG**

> I’m formalizing the finite angular estimate behind the growing-degree proof in Lean. The important point is the fourth-order remainder. A cubic bound at the proposed spin cutoff would be too large for the mixed-polynomial argument.

**2027-01-01T05:46:54Z** (+1:01:31) **CMD** (exit 0)

```
cp -r <path> .tmp/lean
source <path>
export LEAN_NUM_THREADS=2
cd .tmp/lean
cat Challenge.lean
[wrote file Inspect.lean, 23 lines]
lake env lean -j 2 Inspect.lean > inspect.log 2>&1; cat inspect.log; date
```
→
```
import Mathlib
import Physlib.ClassicalMechanics.HarmonicOscillator.Basic
open ClassicalMechanics
theorem amgm_two (a b : ℝ) : 2 * a * b ≤ a ^ 2 + b ^ 2 := by sorry
theorem gauss_sum_100 : ∑ i ∈ Finset.range 101, i = 5050 := by sorry
theorem ho_omega_sq_mul_m (S : HarmonicOscillator) : S.ω ^ 2 * S.m = S.k := by sorry
Complex.mul_re (z w : ℂ) : (z * w).re = z.re * w.re - z.im * w.im
[… 20 lines omitted …]
pow_le_pow_left₀.{u_2} {M₀ : Type u_2} [MonoidWithZero M₀] [Preorder M₀] {a b : M₀} [PosMulMono M₀] [MulPosMono M₀]
  (ha : 0 ≤ a) (hab : a ≤ b) (n : ℕ) : a ^ n ≤ b ^ n
pow_le_pow_of_le_one.{u_2} {M₀ : Type u_2} [MonoidWithZero M₀] [Preorder M₀] {a : M₀} [PosMulMono M₀] (ha₀ : 0 ≤ a)
  (ha₁ : a ≤ 1) {m n : ℕ} (hmn : m ≤ n) : a ^ n ≤ a ^ m
Complex.norm_real (r : ℝ) : ‖↑r‖ = ‖r‖
Inspect.lean:23:7: error(lean.unknownIdentifier): Unknown constant `Complex.ofReal_norm`
Fri Jan  1 00:46:54 EST 2027
```

**2027-01-01T05:47:39Z** (+1:02:16) **CMD** (exit 0)

```
[wrote file submission/code/Polar.lean, 115 lines]
date
```
→
```
Fri Jan  1 00:47:39 EST 2027
```

**2027-01-01T05:47:51Z** (+1:02:28) **CMD** (exit 0)

```
source <path> export LEAN_NUM_THREADS=2; cp submission/code/Polar.lean .tmp/lean/ && cd .tmp/lean; time lake env lean -j 2 Polar.lean >Polar.log 2>&1; cat Polar.log |head -95; date
```
→
```
real	0m11.664s
Polar.lean:56:16: error(lean.unknownIdentifier): Unknown identifier `norm_mul`
Polar.lean:56:4: error: Type mismatch: After simplification, term
  first
 has type
  c * ‖f‖ + s * ‖h‖ ≤ 2 * ‖f‖ + s
but is expected to have type
[… 17 lines omitted …]
lp : ‖↑c * f + ↑s * h‖ ≤ 2 * ‖f‖ + s
rp : ‖-↑c * (starRingEnd ℂ) f + ↑s * (starRingEnd ℂ) h‖ ≤ 2 * ‖f‖ + s
⊢ ‖(↑c * f + ↑s * h) * (-↑c * (starRingEnd ℂ) f + ↑s * (starRingEnd ℂ) h)‖ ≤ (2 * ‖f‖ + s) ^ 2
Polar.lean:69:8: error(lean.unknownIdentifier): Unknown identifier `norm_one`
Polar.lean:77:14: error(lean.unknownIdentifier): Unknown identifier `norm_div`
'W2.polar_fourth_order' depends on axioms: [propext, sorryAx, Classical.choice, Quot.sound]
Fri Jan  1 00:47:51 EST 2027
```

**2027-01-01T05:48:13Z** (+1:02:50) **CMD** (exit 0)

```
source <path> export LEAN_NUM_THREADS=2; cp submission/code/Polar.lean .tmp/lean/ && cd .tmp/lean; time lake env lean -j 2 Polar.lean >Polar.log 2>&1; cat Polar.log |head -95; date
```
→
```
real	0m9.772s
'W2.polar_fourth_order' depends on axioms: [propext, Classical.choice, Quot.sound]
Fri Jan  1 00:48:13 EST 2027
```

**2027-01-01T05:48:34Z** (+1:03:11) **MSG**

> Lean verified the fourth-order polar inequality with no unfinished proof terms. The file checks the finite complex algebra and denominator bound. The asymptotic spin estimates remain separate hypotheses of the written proof.

**2027-01-01T05:49:11Z** (+1:03:48) **CMD** (exit 0)

```
[wrote file .tmp/lean/Inspect2.lean, 18 lines]
source <path>
cd .tmp/lean
LEAN_NUM_THREADS=2 lake env lean -j 2 Inspect2.lean > inspect2.log
cat inspect2.log;date
```
→
```
Fri Jan  1 00:48:58 EST 2027
add_pow.{u_1} {R : Type u_1} [CommSemiring R] (x y : R) (n : ℕ) :
  (x + y) ^ n = ∑ m ∈ Finset.range (n + 1), x ^ m * y ^ (n - m) * ↑(n.choose m)
Finset.sum_le_sum_of_subset_of_nonneg.{u_1, u_5} {ι : Type u_1} {N : Type u_5} [AddCommMonoid N] [Preorder N]
  {f : ι → N} {s t : Finset ι} [AddLeftMono N] (h : s ⊆ t) (hf : ∀ i ∈ t, i ∉ s → 0 ≤ f i) : ∑ i ∈ s, f i ≤ ∑ i ∈ t, f i
Finset.range_mono : Monotone Finset.range
Finset.single_le_sum.{u_1, u_5} {ι : Type u_1} {N : Type u_5} [AddCommMonoid N] [Preorder N] {f : ι → N} {s : Finset ι}
[… 10 lines omitted …]
le_div_iff₀.{u_3} {G₀ : Type u_3} [GroupWithZero G₀] [PartialOrder G₀] [MulPosReflectLT G₀] {a b c : G₀} (hc : 0 < c) :
  a ≤ b / c ↔ a * c ≤ b
Nat.cast_le.{u_1} {α : Type u_1} [AddMonoidWithOne α] [PartialOrder α] [AddLeftMono α] [ZeroLEOneClass α] [CharZero α]
  {m n : ℕ} : ↑m ≤ ↑n ↔ m ≤ n
pow_le_pow_of_le_one.{u_2} {M₀ : Type u_2} [MonoidWithZero M₀] [Preorder M₀] {a : M₀} [PosMulMono M₀] (ha₀ : 0 ≤ a)
  (ha₁ : a ≤ 1) {m n : ℕ} (hmn : m ≤ n) : a ^ n ≤ a ^ m
Fri Jan  1 00:49:11 EST 2027
```

**2027-01-01T05:49:38Z** (+1:04:15) **MSG**

> A weighted binomial bound simplifies the degree calculation for both branches. It directly bounds the correction subsets and the closed occupation array by \(\exp(O(H))\), where \(H\) is logarithmic in the combined size and accuracy parameter. I’m adding the finite inequality and a Lean check.

**2027-01-01T05:49:38Z** (+1:04:15) **CMD** (exit 0)

```
[wrote file submission/code/Slots.lean, 78 lines]
date
```
→
```
Fri Jan  1 00:49:38 EST 2027
```

**2027-01-01T05:49:50Z** (+1:04:27) **CMD** (exit 0)

```
source <path> export LEAN_NUM_THREADS=2; cp submission/code/Slots.lean .tmp/lean/ && cd .tmp/lean; time lake env lean -j 2 Slots.lean >Slots.log 2>&1; cat Slots.log |head -95; date
```
→
```
real	0m12.315s
'W2.corrections' depends on axioms: [propext, Classical.choice, Quot.sound]
'W2.occupations' depends on axioms: [propext, Classical.choice, Quot.sound]
Fri Jan  1 00:49:50 EST 2027
```

**2027-01-01T05:51:22Z** (+1:05:59) **CMD** (exit 0)

```
date; tail -3 .tmp/closed_full.csv; cat .tmp/eight64.csv; ps -o pid,etime,time,rss,args -C python3 -C python | head; cat submission/code/Slots.lean; cp .tmp/lean/{Polar,Slots}.log submission/code; grep -n -E "S_0|exponent|X_0|enumerat|binom …
```
→
```
Fri Jan  1 00:51:22 EST 2027
2048,8,161,1.7117286e-14,5.0185985e+05,5.9016020e-01,8489,384,65.824,71.367
2048,12,161,2.4230366e-19,9.8228427e+07,3.2664546e-01,8489,564,65.824,72.374
2048,16,161,8.3239145e-24,1.2375653e+10,1.8578679e-01,8489,753,65.824,73.479
    PID     ELAPSED     TIME   RSS COMMAND
   1712       09:22 00:09:22 126348 ./files/python -B submission/code/closed_grid.py --max-m 4096
   1795       06:39 00:06:38 9559448 ./files/python -B submission/code/eight_scaling.py --sizes 64
[… 261 lines omitted …]
3550:\item The W2 local and exponentially small amplitude estimates and W10
3560:exponential bounds on the other exceptional records, localization
3563:\end{enumerate}
3574:$e^{C_2H}W_*$. The same cap preserves the fixed negative exponential
3577:lower side $M_0-\log m$. Consequently the terminal joint error
3585:As for \eqref{eq:w2exponent}, this sequential assertion gives some
3588:For the other inputs use the exponential-moment fallback, of cost
```

**2027-01-01T05:51:26Z** (+1:06:03) **MSG**

> Lean verified both binomial bounds. I’ll add their short proofs to the write-up and check that the stated runtime exponents cover the adaptive cutoffs.

**2027-01-01T05:51:51Z** (+1:06:28) **PATCH** apply_patch: submission/writeup.tex (update, +25/-16 lines)

**2027-01-01T05:51:55Z** (+1:06:32) **CMD** (exit 0)

```
date; cat .tmp/lean/Polar.log; cat submission/code/Polar.lean; tail -1 .tmp/closed_full.csv; tail -1 .tmp/eight64.csv; grep -n "fallback\|zero posterior\|least feasible\|least even\|In contrast\|uniform" submission/paper_changes.md
```
→
```
Fri Jan  1 00:51:55 EST 2027
'W2.polar_fourth_order' depends on axioms: [propext, Classical.choice, Quot.sound]
import Mathlib.Analysis.Complex.Norm
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
[… 96 lines omitted …]
#print axioms polar_fourth_order
end W2
2048,16,161,8.3239145e-24,1.2375653e+10,1.8578679e-01,8489,753,65.824,73.479
17:9. **`main.tex`, line 209.** Cite D1–D2 for the new growing-degree conclusion after C9. The fixed-degree statement of C9 alone has no uniform-in-degree constants.
19:11. **`main.tex`, line 215.** Replace the last sentence by the adaptive finite-test and exponential-moment fallback sentence of the transplant. Fallback may occur at large sizes when accuracy varies unrestrictedly.
21:13. **`main.tex`, line 299, scope.** Distinguish the mixed polynomial on `eq:strip`, the prescribed powers of the all-points theorem and the limitation proved at `eq:w2band`. Retain the lack of a practical cost calibr …
32:21. **`app_access.tex`, lines 1–27, `sec:localuniform`.** Use the P block through local uniformity. List the convergent-sequence dependencies on the pilot, transfer and spin work. Use actual dimensions and mean data i …
```

**2027-01-01T05:52:27Z** (+1:07:04) **MSG**

> The current end-to-end test uses two clicked modes. I’m adding a case with three matched modes, dark sites and a complex residual subspace to check the vacuum projection and conjugation order together.

**2027-01-01T05:53:23Z** (+1:08:00) **CMD** (exit 0)

```
[wrote file submission/code/matched.py, 206 lines]
date
```
→
```
Fri Jan  1 00:53:23 EST 2027
```

**2027-01-01T05:53:54Z** (+1:08:31) **CMD** (exit 0)

```
./files/python -B submission/code/closed_grid.py --max-m 4096 > .tmp/closed_full.csv && cp .tmp/closed_full.csv submission/code/closed_grid.csv && tail -4 .tmp/closed_full.csv; date
```
→
```
4096,6,256,4.8733054e-13,2.0326398e+05,9.4353596e-01,17048,302,582.575,611.235
4096,8,256,1.1199217e-15,6.1227918e+06,6.9604778e-01,17048,418,582.575,617.186
4096,12,256,3.4951907e-21,3.5835442e+09,3.9120710e-01,17048,615,582.575,623.278
4096,16,256,1.7020832e-26,1.3419110e+12,2.2617771e-01,17048,807,582.575,629.596
Fri Jan  1 00:53:54 EST 2027
```

**2027-01-01T05:53:56Z** (+1:08:33) **CMD** (exit 0)

```
date; ./files/python -B submission/code/matched.py >.tmp/matched.csv && cp .tmp/matched.csv submission/code/matched.csv; cat .tmp/matched.csv; date
```
→
```
Fri Jan  1 00:53:23 EST 2027
m,clicks,active,r,s,real,imag,tail_check,phase_check,kernel_check,abs_err,relative_err,elapsed_s
6,3,4,2,0,0.0022038,-0.00502873,1.244e-20,8.121e-10,1.579e-15,1.358e-17,2.473e-15,0.243
6,3,4,0,2,-0.0057768,-0.0011116,1.327e-21,6.243e-11,1.579e-15,9.661e-18,1.642e-15,0.454
6,3,4,2,2,0.000780271,1.46337e-06,3.852e-20,6.681e-11,1.579e-15,7.42e-17,9.51e-14,3.444
6,3,4,4,2,0.000435009,-0.000311084,3.009e-19,4.246e-11,1.579e-15,5.143e-19,9.616e-16,9.298
7,4,5,2,2,-6.75864e-05,-0.000235586,4.23e-28,1.101e-08,2.22e-14,1.532e-16,6.251e-13,16.619
7,4,5,2,4,-0.000211371,0.000477587,1.491e-27,8.539e-10,2.22e-14,2.294e-17,4.392e-14,32.564
Fri Jan  1 00:53:56 EST 2027
```

**2027-01-01T05:54:02Z** (+1:08:39) **PATCH** apply_patch: submission/writeup.tex (update, +8/-6 lines)

**2027-01-01T05:54:10Z** (+1:08:47) **MSG**

> All six matched-mode tests passed. The largest absolute difference from direct output amplitudes was \(1.54\times10^{-16}\). The exact rational spin checks also passed through 4,096 modes. They show why controlling the central spins alone would leave a substantial error in the full sector.

**2027-01-01T05:54:39Z** (+1:09:16) **CMD** (exit 0)

```
./files/python -B - [inline script, 16 lines]
date
```
→
```
Fri Jan  1 00:54:39 EST 2027
```

**2027-01-01T05:54:47Z** (+1:09:24) **CMD** (exit 0)

```
./files/python -B - [inline script, 10 lines]
date
```
→
```
Fri Jan  1 00:54:47 EST 2027
```

**2027-01-01T05:54:47Z** (+1:09:24) **CMD** (exit 0)

```
cp submission/report.md report.md; date; ./files/python -B submission/code/audit_labels.py; cat .tmp/eight64.csv; ps -o rss,time,etime,args -C python
```
→
```
Fri Jan  1 00:54:47 EST 2027
Source and new math verdicts 47 19
Edit groups 32
Result metadata agrees with the ledger.
  RSS     TIME     ELAPSED COMMAND
9545636 00:10:03     10:04 ./files/python -B submission/code/eight_scaling.py --sizes 64
[1 line(s) removed]
```

**2027-01-01T05:55:15Z** (+1:09:52) **MSG**

> I checked the growing-degree argument against the manuscript’s C4a, C4 and C9 hypotheses. The closed proof uses the actual finite-size curvature and searches a polynomial number of plane tests. I’ll now check how the cutoffs and precision requirements interact with the informative transfer.

**2027-01-01T05:56:04Z** (+1:10:41) **MSG**

> The conservative bit budget passes, and I found a way to sharpen it. The quadratic marker matrices have bounded operator norm even at large degree. Separating them from the site scalars should cut the W11 working precision to \(O(m^2)\) bits. I’ll verify the rounding and cancellation bounds before adding that claim.

**2027-01-01T05:56:38Z** (+1:11:15) **CMD** (exit 0)

```
./files/python -B submission/code/eight_scaling.py --sizes 64 >.tmp/eight64.csv && tail -1 .tmp/eight64.csv >submission/code/eight64.csv && cat .tmp/eight64.csv; date
```
→
```
m,B,r,s,d,ambient_subspace_indices,peak_power_slots,marker_s,factored_s,max_abs_error,max_reference,peak_rss_MiB
64,32,6,6,12,31022118677225,888,713.70661,0.07620,3.989e-16,0.2899,9344.07
Fri Jan  1 00:56:38 EST 2027
```

**2027-01-01T05:56:48Z** (+1:11:25) **CMD** (exit 0)

```
cp .tmp/eight64.csv submission/code/eight64.csv; cat submission/code/eight64.csv; date; cat submission/code/budget.py
```
→
```
m,B,r,s,d,ambient_subspace_indices,peak_power_slots,marker_s,factored_s,max_abs_error,max_reference,peak_rss_MiB
64,32,6,6,12,31022118677225,888,713.70661,0.07620,3.989e-16,0.2899,9344.07
Fri Jan  1 00:56:48 EST 2027
#!/usr/bin/env python3
"""Integer choices in the W2 bounds, conditional on supplied majorants.
This is NOT a calibration of the physical estimates. No inference about
the validity threshold follows by putting a small number in --C. It
[… 110 lines omitted …]
    # A_TV=2*a+1, B_E=A_TV+22 and D1=B_E+3+12.
    print(json.dumps({'illustrative_only':True,
         'fixed_power_exponents':w11_exponents(2*args.a+38,args.C),
         'mixed_schedule_exponents':w11_exponents(80,args.C),
         'closed_fixed_power':chain_degree(args.a,args.xi),
         'digit_example':inputs(256,64,Q(1,2),2,Q(1),Q(1,2**12)),
         'artificial_bit_example':bit_guard(16,2**16,37,1200,730)},indent=2))
```

**2027-01-01T05:58:06Z** (+1:12:43) **MSG**

> The 64-mode eight-marker run finished in 714 seconds, peaking at about 9.1 GiB. Its largest absolute discrepancy was \(4.0\times10^{-16}\). I also found a smaller arithmetic bound by using the constant number of marker terms in the matrix multiplied at each power step.

**2027-01-01T05:58:06Z** (+1:12:43) **CMD** (exit 0)

```
[wrote file .tmp/sharp.tex, 184 lines]
date
```
→
```
Fri Jan  1 00:58:06 EST 2027
```

**2027-01-01T05:58:14Z** (+1:12:51) **CMD** (exit 0)

```
./files/python -B - [inline script, 8 lines]
date; head -4 submission/verdicts.md; grep -n '3200\|W11a\|R\^' submission/paper_changes.md; head -5 .tmp/eight64.csv
```
→
```
Fri Jan  1 00:58:14 EST 2027
# W2 verdicts
**Overall verdict — airtight in the assigned scope**, conditional on the other appendices supplying the hypotheses stated in `writeup.tex`. No original theorem needs a weaker conclusion. The new mixed bound on the strip  …
5:The original fixed-power claim needs proof detail, without a weaker theorem. Items on the extended closed search, the adaptive power schedule and W11a are improvements. If retaining only the original theorem, keep the  …
30:19. **`app_cost.tex`, lines 114–168, `sec:w11-procedure` and `sec:w11-bits`.** Use the next N subsections through W11a. The box layout, loop order, perturbation recursion, numerical guards and marker powers specify fi …
m,B,r,s,d,ambient_subspace_indices,peak_power_slots,marker_s,factored_s,max_abs_error,max_reference,peak_rss_MiB
64,32,6,6,12,31022118677225,888,713.70661,0.07620,3.989e-16,0.2899,9344.07
```

**2027-01-01T05:58:19Z** (+1:12:56) **CMD** (exit 0)

```
if ! grep -Fq '\end{document}' submission/writeup.tex; then cat submission/writeup.tex > .tmp/tex/preview.tex; echo '\end{document}' >> .tmp/tex/preview.tex; file=.tmp/tex/preview.tex; else file=submission/writeup.tex; fi; name=$(basename " …
```
→
```
note: using only cached resource files
note: Running TeX ...
warning: writeup.tex:1824: Underfull \hbox (badness 1888) in paragraph at lines 1798--1824
warning: writeup.tex:2502: Underfull \hbox (badness 1838) in paragraph at lines 2492--2502
note: Rerunning TeX because "writeup.out" changed ...
warning: writeup.tex:1824: Underfull \hbox (badness 1888) in paragraph at lines 1798--1824
warning: writeup.tex:2502: Underfull \hbox (badness 1838) in paragraph at lines 2492--2502
[… 3 lines omitted …]
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/writeup.pdf` (405.27 KiB)
note: Writing `.tmp/tex/writeup.log` (14.38 KiB)
note: Skipped writing 3 intermediate files (use --keep-intermediates to keep them)
  3790 205362 205364 submission/writeup.tex
Fri Jan  1 00:58:19 EST 2027
```

**2027-01-01T05:59:01Z** (+1:13:38) **MSG**

> The sharper proof now bounds every intermediate and rounding multiplier by \(\exp(O(m\log m))\), before the exact quadrature weights. That leaves enough room for \(O(m^2)\) working bits and the original \(2^{-m^2}\) absolute error target. I’ll carry those bounds through the pilot, solver and sampling path.

**2027-01-01T05:59:01Z** (+1:13:38) **CMD** (exit 0)

```
[wrote file .tmp/sharpwhole.tex, 68 lines]
date
```
→
```
Fri Jan  1 00:59:01 EST 2027
```

**2027-01-01T05:59:01Z** (+1:13:38) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
date
```
→
```
Fri Jan  1 00:59:01 EST 2027
```

**2027-01-01T05:59:06Z** (+1:13:43) **CMD** (exit 0)

```
if ! grep -Fq '\end{document}' submission/writeup.tex; then cat submission/writeup.tex > .tmp/tex/preview.tex; echo '\end{document}' >> .tmp/tex/preview.tex; file=.tmp/tex/preview.tex; else file=submission/writeup.tex; fi; name=$(basename " …
```
→
```
note: using only cached resource files
note: Running TeX ...
warning: writeup.tex:1824: Underfull \hbox (badness 1888) in paragraph at lines 1798--1824
warning: writeup.tex:2502: Underfull \hbox (badness 1838) in paragraph at lines 2492--2502
note: Rerunning TeX because "writeup.aux" changed ...
warning: writeup.tex:1824: Underfull \hbox (badness 1888) in paragraph at lines 1798--1824
warning: writeup.tex:2502: Underfull \hbox (badness 1838) in paragraph at lines 2492--2502
[… 3 lines omitted …]
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/writeup.log` (14.39 KiB)
note: Writing `.tmp/tex/writeup.pdf` (410.53 KiB)
note: Skipped writing 3 intermediate files (use --keep-intermediates to keep them)
  3858 209320 209322 submission/writeup.tex
Fri Jan  1 00:59:06 EST 2027
```

**2027-01-01T05:59:58Z** (+1:14:35) **MSG**

> The eight-marker formula has a useful redundancy. Pairing the source slots forces three relations among the exponents, so five markers should recover each requested coefficient. I’ll test the compressed version against the original routine and an independent calculation with photon counts proportional to the mode count.

**2027-01-01T05:59:58Z** (+1:14:35) **PATCH** apply_patch: submission/code/markers.py (update, +22/-9 lines)

**2027-01-01T05:59:58Z** (+1:14:35) **CMD** (exit 0)

```
date; ./files/python -B submission/code/markers.py; cat submission/code/markers.csv; sed -n '32,49p' submission/code/eight_scaling.py
```
→
```
Fri Jan  1 00:59:58 EST 2027
m,B,r,s,bidegrees,max_power_slots,max_scaled_error,elapsed_s
3,2,0,2,1,4,6.2063e-17,0.002
3,2,2,0,1,3,2.0817e-17,0.003
4,2,2,2,3,38,1.1116e-17,0.026
4,3,4,2,3,73,2.1678e-16,0.079
5,3,2,4,3,102,1.2413e-16,0.143
[… 17 lines omitted …]
    D=min(r,s)
    shape=(r+1,s+1,D+1,D+1)
    dp=np.zeros(shape,complex)
    dp[0,0,0,0]=1
    for mode,t in enumerate(modes):
        def a(x):
            return (t/2)**(x//2)/fac(x//2) if x%2==0 else 0
```

**2027-01-01T06:00:29Z** (+1:15:06) **PATCH** apply_patch: submission/code/eight_scaling.py (update, +12/-7 lines)

**2027-01-01T06:00:29Z** (+1:15:06) **CMD** (exit 0)

```
[wrote file submission/code/compact.py, 86 lines]
date
```
→
```
Fri Jan  1 01:00:29 EST 2027
```

**2027-01-01T06:00:35Z** (+1:15:12) **CMD** (exit 0)

```
date; tail -12 .tmp/compact.csv; ps -o rss,time,etime,args -C python; cat submission/code/audit_labels.py | tail -40; git status --short 2>/dev/null | head
```
→
```
Fri Jan  1 01:00:35 EST 2027
m,B,r,s,d,retained,direct,five_box,eight_box,five_peak,five_s,eight_peak,eight_s,eight_five_diff,ref_s,max_abs_err,max_ref,scaled_err,peak_rss_MiB
4,2,2,2,2,2,15,108,256,13,0.0044,10,0.0028,0,0.0002,1.3878e-17,0.031783,4.3665e-16,48.53
4,2,2,4,2,1,15,20,54,5,0.0009,5,0.0010,0,0.0002,4.1879e-18,0.00063943,6.5494e-15,48.53
4,2,2,0,2,1,15,10,18,3,0.0006,3,0.0005,0,0.0001,5.0037e-17,0.09088,5.5058e-16,48.53
8,4,4,4,2,2,45,180,576,17,0.0154,14,0.0101,0,0.0005,1.2629e-17,0.037295,3.3862e-16,48.53
8,4,4,6,2,1,45,30,108,5,0.0027,6,0.0034,0,0.0004,1.6684e-17,0.0045843,3.6394e-15,48.53
[… 41 lines omitted …]
    assert meta["verdict"]=="airtight" and not meta["gaps"] and not meta["false_claims"]
    assert all(a in ("fixed","verified") for a in v.values())
    print("Result metadata agrees with the ledger.")
?? NOTES.md
?? progress.md
?? report.md
?? submission/
```

**2027-01-01T06:01:08Z** (+1:15:45) **CMD** (exit 0)

```
[wrote file .tmp/five.tex, 54 lines]
date
```
→
```
Fri Jan  1 01:01:08 EST 2027
```

**2027-01-01T06:01:08Z** (+1:15:45) **CMD** (exit 0)

```
./files/python -B - [inline script, 6 lines]
date; head -2 .tmp/compact.csv; tail -2 .tmp/compact.csv; tail -2 .tmp/compact_big.csv; ps -o rss,time,etime,args -C python
```
→
```
Fri Jan  1 01:01:08 EST 2027
# Occupation arrays and all three routes. 34 cases, max abs error 1.1663e-16
m,B,r,s,d,retained,direct,five_box,eight_box,five_peak,five_s,eight_peak,eight_s,eight_five_diff,ref_s,max_abs_err,max_ref,scaled_err,peak_rss_MiB
24,12,12,10,4,2,20475,1008,10752,57,2.0377,NA,NA,NA,0.0057,2.6162e-18,0.0017148,1.5256e-15,153.19
32,16,16,16,4,3,58905,3825,59049,99,13.7725,NA,NA,NA,0.0143,3.6522e-17,0.0094708,3.8563e-15,241.23
m,B,r,s,d,retained,direct,five_box,eight_box,five_peak,five_s,eight_peak,eight_s,eight_five_diff,ref_s,max_abs_err,max_ref,scaled_err,peak_rss_MiB
  RSS     TIME     ELAPSED COMMAND
152720 00:00:38      00:39 ./files/python -B submission/code/compact.py
355404 00:00:28      00:29 ./files/python -B submission/code/compact.py --no-small --sizes 40 48 56 64 --delta 0
```

**2027-01-01T06:01:16Z** (+1:15:53) **CMD** (exit 0)

```
date; ./files/python -B submission/code/compact.py > .tmp/compact.csv && cp .tmp/compact.csv submission/code/compact.csv; tail -8 .tmp/compact.csv; date
```
→
```
Fri Jan  1 01:00:29 EST 2027
20,10,10,12,4,2,10626,1008,10752,57,1.3234,NA,NA,NA,0.0047,3.3054e-17,0.0067722,4.8808e-15,117.79
20,10,10,8,4,2,10626,840,7680,57,1.0176,NA,NA,NA,0.0040,4.6942e-17,0.016529,2.84e-15,117.79
24,12,12,12,4,3,20475,2925,35721,99,4.5912,NA,NA,NA,0.0082,2.1446e-18,0.00065907,3.2539e-15,153.19
24,12,12,14,4,2,20475,1176,14336,57,2.6001,NA,NA,NA,0.0066,3.7319e-19,0.00015637,2.3865e-15,153.19
24,12,12,10,4,2,20475,1008,10752,57,2.0377,NA,NA,NA,0.0057,2.6162e-18,0.0017148,1.5256e-15,153.19
32,16,16,16,4,3,58905,3825,59049,99,13.7725,NA,NA,NA,0.0143,3.6522e-17,0.0094708,3.8563e-15,241.23
32,16,16,18,4,2,58905,1512,23040,57,7.6607,NA,NA,NA,0.0113,1.4954e-17,0.0030542,4.8962e-15,241.23
32,16,16,14,4,2,58905,1344,18432,57,6.1778,NA,NA,NA,0.0100,2.3496e-17,0.0068649,3.4225e-15,241.23
Fri Jan  1 01:01:16 EST 2027
```

**2027-01-01T06:01:23Z** (+1:16:00) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
date
```
→
```
Fri Jan  1 01:01:23 EST 2027
```

**2027-01-01T06:01:23Z** (+1:16:00) **CMD** (exit 0)

```
./files/python -B - [inline script, 19 lines]
date
```
→
```
Fri Jan  1 01:01:23 EST 2027
```

**2027-01-01T06:01:23Z** (+1:16:00) **CMD** (exit 0)

```
./files/python -B - [inline script, 9 lines]
./files/python -B submission/code/audit_labels.py; date; tail -2 .tmp/compact.csv; tail -2 .tmp/compact_big.csv
```
→
```
Source and new math verdicts 47 21
Edit groups 32
Result metadata agrees with the ledger.
Fri Jan  1 01:01:23 EST 2027
32,16,16,18,4,2,58905,1512,23040,57,7.6607,NA,NA,NA,0.0113,1.4954e-17,0.0030542,4.8962e-15,241.23
32,16,16,14,4,2,58905,1344,18432,57,6.1778,NA,NA,NA,0.0100,2.3496e-17,0.0068649,3.4225e-15,241.23
m,B,r,s,d,retained,direct,five_box,eight_box,five_peak,five_s,eight_peak,eight_s,eight_five_diff,ref_s,max_abs_err,max_ref,scaled_err,peak_rss_MiB
40,20,20,20,4,3,135751,4725,88209,99,33.3845,NA,NA,NA,0.0254,7.7366e-17,0.020094,3.8501e-15,349.48
```

**2027-01-01T06:01:51Z** (+1:16:28) **CMD** (exit 0)

```
[wrote file submission/code/Five.lean, 62 lines]
date
```
→
```
Fri Jan  1 01:01:51 EST 2027
```

**2027-01-01T06:01:59Z** (+1:16:36) **MSG**

> The five-marker extraction agrees with the occupation calculation across all 34 small truncation cases. It reduces the dense coefficient box from \(O(m^2D^6)\) to \(O(mD^4)\) slots per matrix entry. The sparse prototype sometimes keeps more intermediate terms after merging, so I’ll report those timings separately.

**2027-01-01T06:02:02Z** (+1:16:39) **CMD** (exit 0)

```
source <path> export LEAN_NUM_THREADS=2; cp submission/code/Five.lean .tmp/lean/ && cd .tmp/lean; time lake env lean -j 2 Five.lean >Five.log 2>&1; cat Five.log |head -95; date
```
→
```
real	0m10.571s
'W2.same_coefficient' depends on axioms: [propext, Classical.choice, Quot.sound]
Fri Jan  1 01:02:02 EST 2027
```

**2027-01-01T06:02:21Z** (+1:16:58) **CMD** (exit 0)

```
./files/python -B - [inline script, 28 lines]
date
```
→
```
Fri Jan  1 01:02:21 EST 2027
```

**2027-01-01T06:02:21Z** (+1:16:58) **CMD** (exit 0)

```
cp .tmp/lean/Five.log submission/code; tail -2 .tmp/compact_big.csv; date
```
→
```
40,20,20,20,4,3,135751,4725,88209,99,33.3845,NA,NA,NA,0.0254,7.7366e-17,0.020094,3.8501e-15,349.48
48,24,24,24,4,3,270725,5625,123201,99,67.8632,NA,NA,NA,0.0319,7.224e-19,5.9627e-05,1.2115e-14,486.09
Fri Jan  1 01:02:21 EST 2027
```

**2027-01-01T06:02:39Z** (+1:17:16) **CMD** (exit 0)

```
./files/python -B - [inline script, 22 lines]
date
```
→
```
Fri Jan  1 01:02:39 EST 2027
```

**2027-01-01T06:02:44Z** (+1:17:21) **CMD** (exit 0)

```
./files/python -B - [inline script, 9 lines]
date; tail -1 .tmp/compact_big.csv
```
→
```
submission/paper_changes.md
submission/report.md
submission/verdicts.md
submission/costs.md
Fri Jan  1 01:02:44 EST 2027
48,24,24,24,4,3,270725,5625,123201,99,67.8632,NA,NA,NA,0.0319,7.224e-19,5.9627e-05,1.2115e-14,486.09
```

**2027-01-01T06:03:02Z** (+1:17:39) **CMD** (exit 0)

```
[appended to file submission/costs.md, 18 lines]
date
```
→
```
Fri Jan  1 01:03:02 EST 2027
```

**2027-01-01T06:03:02Z** (+1:17:39) **CMD** (exit 0)

```
date; sed -i "s/Polar.lean) ,/Polar.lean),/" submission/report.md; cp submission/report.md report.md; ps -o etime,time,rss,args -C python
```
→
```
Fri Jan  1 01:03:02 EST 2027
    ELAPSED     TIME   RSS COMMAND
      02:23 00:02:23 658144 ./files/python -B submission/code/compact.py --no-small --sizes 40 48 56 64 --delta 0
```

**2027-01-01T06:03:13Z** (+1:17:50) **CMD** (exit 0)

```
./files/python -B - [inline script, 16 lines]
date
```
→
```
Fri Jan  1 01:03:13 EST 2027
```

**2027-01-01T06:03:13Z** (+1:17:50) **CMD** (exit 0)

```
./files/python -B - [inline script, 13 lines]
date
```
→
```
Fri Jan  1 01:03:13 EST 2027
```

**2027-01-01T06:03:14Z** (+1:17:51) **CMD** (exit 0)

```
date; ./files/python -B submission/code/transplant.py --name w2-paper3; ./files/python -B submission/code/audit_labels.py
```
→
```
Fri Jan  1 01:03:13 EST 2027
Scratch tree .tmp/w2-paper3
Original labels preserved 258
New labels eq:w2H eq:w2audit eq:w2band eq:w2correct eq:w2det eq:w2exponent eq:w2extract eq:w2far eq:w2finite eq:w2five eq:w2flatloss eq:w2joint eq:w2local eq:w2occupancy eq:w2one eq:w2positive eq:w2tight lem:w2bits lem:w …
Source and new math verdicts 47 21
Edit groups 32
Result metadata agrees with the ledger.
[1 line(s) removed]
```

**2027-01-01T06:03:17Z** (+1:17:54) **MSG**

> Lean verified that the five-marker extraction gives the same coefficient sum under the pairing identities. The refined whole-sampler bound now replaces the base exponent 3200 with 240. Both bounds still include the separate correction and sampling powers. I’m checking the updated manuscript build.

**2027-01-01T06:03:23Z** (+1:18:00) **CMD** (exit 0)

```
export XDG_CACHE_HOME=$PWD/.tmp; cd .tmp/w2-paper3; tectonic -C --keep-logs main.tex >build.log 2>&1; tail -20 build.log; if test -f main.log; then rg 'Overfull|Undefined control|^!|Reference .* undefined|There were undefined' main.log | he …
```
→
```
warning: app_cert:268: Underfull \hbox (badness 10000) in paragraph at lines 268--268
warning: app_status:36: Underfull \hbox (badness 1360) in paragraph at lines 35--36
warning: app_status:40: Underfull \hbox (badness 4913) in paragraph at lines 40--40
warning: app_status:46: Underfull \hbox (badness 1194) in paragraph at lines 45--46
warning: app_status:46: Underfull \hbox (badness 5260) in paragraph at lines 46--46
note: Rerunning TeX because "main.aux" changed ...
warning: main.tex:47: Underfull \hbox (badness 1173) in paragraph at lines 47--47
[… 7 lines omitted …]
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `main.log` (20.65 KiB)
note: Writing `main.pdf` (998.15 KiB)
note: Writing `main.blg` (934 B)
note: Skipped writing 4 intermediate files (use --keep-intermediates to keep them)
Fri Jan  1 01:03:23 EST 2027
```

**2027-01-01T06:03:31Z** (+1:18:08) **PATCH** apply_patch: submission/code/budget.py (update, +8/-1 lines)

**2027-01-01T06:03:31Z** (+1:18:08) **CMD** (exit 0)

```
date; ./files/python -B submission/code/budget.py > submission/code/budget.json; tail -3 .tmp/compact_big.csv; tail -5 .tmp/w2-paper3/build.log
```
→
```
Fri Jan  1 01:03:31 EST 2027
m,B,r,s,d,retained,direct,five_box,eight_box,five_peak,five_s,eight_peak,eight_s,eight_five_diff,ref_s,max_abs_err,max_ref,scaled_err,peak_rss_MiB
40,20,20,20,4,3,135751,4725,88209,99,33.3845,NA,NA,NA,0.0254,7.7366e-17,0.020094,3.8501e-15,349.48
48,24,24,24,4,3,270725,5625,123201,99,67.8632,NA,NA,NA,0.0319,7.224e-19,5.9627e-05,1.2115e-14,486.09
note: Running xdvipdfmx ...
note: Writing `main.log` (20.65 KiB)
note: Writing `main.pdf` (998.15 KiB)
note: Writing `main.blg` (934 B)
note: Skipped writing 4 intermediate files (use --keep-intermediates to keep them)
```

**2027-01-01T06:03:36Z** (+1:18:13) **CMD** (exit 0)

```
if ! grep -Fq '\end{document}' submission/writeup.tex; then cat submission/writeup.tex > .tmp/tex/preview.tex; echo '\end{document}' >> .tmp/tex/preview.tex; file=.tmp/tex/preview.tex; else file=submission/writeup.tex; fi; name=$(basename " …
```
→
```
note: using only cached resource files
note: Running TeX ...
warning: writeup.tex:1824: Underfull \hbox (badness 1888) in paragraph at lines 1798--1824
warning: writeup.tex:2556: Underfull \hbox (badness 1838) in paragraph at lines 2546--2556
note: Rerunning TeX because "writeup.toc" changed ...
warning: writeup.tex:1824: Underfull \hbox (badness 1888) in paragraph at lines 1798--1824
warning: writeup.tex:2556: Underfull \hbox (badness 1838) in paragraph at lines 2546--2556
[… 3 lines omitted …]
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/writeup.pdf` (413.81 KiB)
note: Writing `.tmp/tex/writeup.log` (14.39 KiB)
note: Skipped writing 3 intermediate files (use --keep-intermediates to keep them)
  3912 211985 211987 submission/writeup.tex
Fri Jan  1 01:03:36 EST 2027
```

**2027-01-01T06:03:45Z** (+1:18:22) **CMD** (exit 0)

```
date; cp .tmp/tex/writeup.pdf submission/writeup.pdf; pdfinfo submission/writeup.pdf | grep -E 'Pages|size'; pdfinfo .tmp/w2-paper3/main.pdf |grep -E 'Pages|size'; sed -n '3485,3697p' submission/writeup.tex
```
→
```
Fri Jan  1 01:03:45 EST 2027
Pages:           45
Page size:       612 x 792 pts (letter)
File size:       423744 bytes
Pages:           118
Page size:       612 x 792 pts (letter)
File size:       1022106 bytes
[… 197 lines omitted …]
\]
as the mixed exponent in Proposition~\ref{prop:degree}, by the last
cost table with the fixed $D_1=80$. Enlarge the first valid layer if
necessary for the prescribed power promise. The exponent is independent
of the promise given a fixed choice of the physical margins. This
explicit conversion from margins gives no claim of small exponents.
\item \emph{Excursion, switch and fallback.}
```

**2027-01-01T06:04:17Z** (+1:18:54) **MSG**

> Both the standalone proof and the scratch REVTeX copy compile, with all 258 original labels preserved. I’ll add an exact complex test of the five-marker formula and repeat it with fixed-point rounding to check absolute errors independently of binary64.

**2027-01-01T06:04:31Z** (+1:19:08) **CMD** (exit 0)

```
./files/python -B - [inline script, 10 lines]
date
```
→
```
Fri Jan  1 01:04:31 EST 2027
```

**2027-01-01T06:04:31Z** (+1:19:08) **CMD** (exit 0)

```
[appended to file NOTES.md, 5 lines]
date
```
First lines of `NOTES.md` (5 lines):
```
## 2027-01-01 01:04 EST
Added W11b with a small positive weight on the source and pair degrees in the sum of matrix operator norms. This makes the fixed multiplier contractive and the scalar trace-log norm O(m), with exponential-size suffix mul
```
→
```
Fri Jan  1 01:04:31 EST 2027
```

**2027-01-01T06:04:31Z** (+1:19:08) **CMD** (exit 0)

```
[appended to file progress.md, 5 lines]
date
```
→
```
Fri Jan  1 01:04:31 EST 2027
```

**2027-01-01T06:04:41Z** (+1:19:18) **CMD** (exit 0)

```
date; ./files/python -B - [inline script, 5 lines]
 tail -3 .tmp/compact_big.csv
```
→
```
Fri Jan  1 01:04:40 EST 2027
1/8 + I/4 1/8 <class 'sympy.external.pythonmpq.PythonMPQ'> 1/4 1 4
-1/8 + 3*I/8 1/4 + I/2 1/4 + I/2 0
40,20,20,20,4,3,135751,4725,88209,99,33.3845,NA,NA,NA,0.0254,7.7366e-17,0.020094,3.8501e-15,349.48
48,24,24,24,4,3,270725,5625,123201,99,67.8632,NA,NA,NA,0.0319,7.224e-19,5.9627e-05,1.2115e-14,486.09
56,28,28,28,4,3,487635,6525,164025,99,125.7237,NA,NA,NA,0.0452,2.3221e-20,7.6626e-06,3.0305e-15,647.63
```

**2027-01-01T06:06:03Z** (+1:20:40) **CMD** (exit 0)

```
[wrote file submission/code/complex_exact.py, 355 lines]
date
```
→
```
Fri Jan  1 01:06:03 EST 2027
```

**2027-01-01T06:06:09Z** (+1:20:46) **CMD** (exit 0)

```
date; head -3 .tmp/complex_exact.csv; tail -4 .tmp/complex_exact.csv; tail -1 .tmp/compact_big.csv; ps -o time,rss,etime,args -C python
```
→
```
Fri Jan  1 01:06:09 EST 2027
m,B,r,s,d,stress,markers,fractional_bits,products,max_sparse_entries,stored_numerator_bits,raw_bits,Z_denom_bits,reference_size,abs_error,below_target,ref_s,marker_s
4,2,2,0,2,0,8,exact,405,64,694,694,702,0.0047,0,1,0.0006,0.0038
4,2,2,0,2,0,5,exact,437,64,694,694,702,0.0047,0,1,0.0006,0.0040
4,3,4,4,6,0,5,16,201866,5820,17,33,17,0.03103,3.442e-05,0,0.0754,0.5787
4,3,4,4,6,0,5,32,202760,5848,33,65,33,0.03103,3.598e-10,1,0.0754,0.6520
4,3,4,4,6,0,5,64,202760,5848,65,129,65,0.03103,1.807e-20,1,0.0754,0.7255
4,3,4,4,6,0,5,128,202760,5848,129,257,129,0.03103,2.491e-39,1,0.0754,0.7876
56,28,28,28,4,3,487635,6525,164025,99,125.7237,NA,NA,NA,0.0452,2.3221e-20,7.6626e-06,3.0305e-15,647.63
    TIME   RSS     ELAPSED COMMAND
00:05:29 2353784     05:30 ./files/python -B submission/code/compact.py --no-small --sizes 40 48 56 64 --delta 0
00:00:05 55104       00:06 ./files/python -B submission/code/complex_exact.py --full
```

**2027-01-01T06:06:18Z** (+1:20:55) **MSG**

> The first exact complex cases agree coefficient by coefficient across the five-marker, eight-marker and occupation methods. Some 16-bit runs miss the requested absolute error. I’ll include those failures alongside the higher-precision results so the test shows where rounding matters.

**2027-01-01T06:06:57Z** (+1:21:34) **CMD** (exit 0)

```
date; ./files/python -B submission/code/complex_exact.py --full > .tmp/complex_exact.csv && cp .tmp/complex_exact.csv submission/code/complex_exact.csv; tail -8 .tmp/complex_exact.csv; date
```
→
```
Fri Jan  1 01:06:03 EST 2027
8,3,4,4,4,0,5,256,482049,9216,257,513,257,0.01911,3.454e-78,1,0.0232,2.1044
8,3,6,4,6,1,8,exact,1103961,13632,7615,7614,7606,0.6614,0,1,0.0833,2.9909
8,3,6,4,6,1,5,exact,1535610,17536,7617,7616,7606,0.6614,0,1,0.0833,4.1268
8,3,6,4,6,1,5,16,1535610,17536,30,43,17,0.6614,0.0006788,0,0.0833,4.3591
8,3,6,4,6,1,5,32,1535610,17536,46,75,33,0.6614,3.001e-10,0,0.0833,4.9344
8,3,6,4,6,1,5,64,1535610,17536,78,139,65,0.6614,2.168e-20,1,0.0833,5.3182
8,3,6,4,6,1,5,128,1535610,17536,142,267,129,0.6614,1.175e-39,1,0.0833,5.6682
8,3,6,4,6,1,5,256,1535610,17536,270,523,257,0.6614,3.454e-78,1,0.0833,6.6481
Fri Jan  1 01:06:57 EST 2027
```

**2027-01-01T06:07:04Z** (+1:21:41) **CMD** (exit 0)

```
date; tail -1 .tmp/compact_big.csv; tail -1 .tmp/complex_exact.csv; python3 -B - [inline script, 4 lines]
```
→
```
Fri Jan  1 01:07:03 EST 2027
56,28,28,28,4,3,487635,6525,164025,99,125.7237,NA,NA,NA,0.0452,2.3221e-20,7.6626e-06,3.0305e-15,647.63
8,3,6,4,6,1,5,256,1535610,17536,270,523,257,0.6614,3.454e-78,1,0.0833,6.6481
exact 14 11.137599999999999 14 0.0
16 7 6.781899999999999 3 0.0006788
32 7 7.6556 5 3.725e-10
64 7 8.249500000000001 7 2.168e-20
128 7 8.8096 7 2.491e-39
256 7 10.3783 7 3.454e-78
```

**2027-01-01T06:07:22Z** (+1:21:59) **CMD** (exit 0)

```
./files/python -B - [inline script, 10 lines]
date
```
→
```
Fri Jan  1 01:07:22 EST 2027
```

**2027-01-01T06:07:22Z** (+1:21:59) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
date
```
→
```
Fri Jan  1 01:07:22 EST 2027
```

**2027-01-01T06:07:22Z** (+1:21:59) **CMD** (exit 0)

```
date; cp submission/report.md report.md; tail -1 .tmp/compact_big.csv
```
→
```
Fri Jan  1 01:07:22 EST 2027
56,28,28,28,4,3,487635,6525,164025,99,125.7237,NA,NA,NA,0.0452,2.3221e-20,7.6626e-06,3.0305e-15,647.63
```

**2027-01-01T06:07:30Z** (+1:22:07) **MSG**

> All seven exact complex cases passed in both marker layouts. Three met the absolute component target with 16 fractional bits, and all seven met it with 64. These finite examples test the implementation. The general precision guarantee comes from the analytic norm bound.

**2027-01-01T06:09:13Z** (+1:23:50) **MSG**

> I’m adding a closed-branch check that compares the determinant score with direct occupations and verifies the finite fallback’s TV charge using exact comparisons, including cases with an irrational count normalization.

**2027-01-01T06:09:14Z** (+1:23:51) **CMD** (exit 0)

```
[wrote file submission/code/closed_score.py, 304 lines]
date
```
→
```
Fri Jan  1 01:09:14 EST 2027
```

**2027-01-01T06:09:26Z** (+1:24:03) **CMD** (exit 0)

```
date; ./files/python -B submission/code/closed_score.py --full > .tmp/closed_score.txt && cp .tmp/closed_score.txt submission/code/closed_score.txt; cat .tmp/closed_score.txt; date
```
→
```
Fri Jan  1 01:09:14 EST 2027
All comparisons exact. TV and tail columns in units of 2^-80, rounded up.
m | k | mean | Nmax | bU | high_bits | score_n | support | degrees | nonzero | final_score | joint_entries | draw_bits | TV | tail | seconds
4 | 3 | 1/4 | 7 | 21 | 309 | 6 | (1, 2, 3) | 7 | 25 | 12/25 | 101 | 18 | 39348288954617883944 | 9368079188966882050 | 0.5097
4 | 4 | 1/4 | 7 | 21 | 312 | 6 | (0, 1, 2) | 7 | 28 | 1239/2560 | 101 | 18 | 80595776966281887250 | 22901890726779535086 | 0.6728
8 | 5 | 1/8 | 5 | 22 | 233 | 8 | (4, 5, 6) | 9 | 45 | 176892779583/52613349376 | 955 | 21 | 81290942931376380906 | 28708394740166533617 | 3.6868
8 | 6 | 1/8 | 6 | 22 | 282 | 8 | (4, 6, 7) | 9 | 45 | 1873024853557/962072674304 | 1210 | 22 | 54295510606806491802 | 7417306917972460534 | 6.2726
Fri Jan  1 01:09:26 EST 2027
```

**2027-01-01T06:09:32Z** (+1:24:09) **PATCH** apply_patch: submission/code/closed_score.py (update, +1/-2 lines)

**2027-01-01T06:09:40Z** (+1:24:17) **MSG**

> The closed tests passed for four- and eight-mode circuits, including perturbed nonunitary readings. They check every retained determinant coefficient against occupation weights, then compute the output law of the finite draw exactly by counting its grid points.

**2027-01-01T06:09:44Z** (+1:24:21) **CMD** (exit 0)

```
date; ./files/python -B submission/code/closed_score.py --full > .tmp/closed_score.txt && cp .tmp/closed_score.txt submission/code/closed_score.txt; cat .tmp/closed_score.txt; date
```
→
```
Fri Jan  1 01:09:32 EST 2027
All comparisons exact. TV and tail columns in units of 2^-80, rounded up.
m | k | mean | Nmax | bU | high_bits | score_n | support | degrees | nonzero | final_score | joint_entries | draw_bits | TV | tail | seconds
4 | 3 | 1/4 | 7 | 21 | 313 | 6 | (0, 1, 2) | 7 | 28 | 5181/12800 | 101 | 18 | 59644347760985964027 | 9368079188966882050 | 0.6945
4 | 4 | 1/4 | 7 | 21 | 312 | 6 | (0, 1, 2) | 7 | 28 | 1239/2560 | 101 | 18 | 80595776966281887250 | 22901890726779535086 | 0.6829
8 | 5 | 1/8 | 5 | 22 | 232 | 8 | (2, 3, 5) | 9 | 45 | 107803008287/52613349376 | 955 | 21 | 87633281201673852451 | 28708394740166533617 | 3.7495
8 | 6 | 1/8 | 6 | 22 | 281 | 8 | (2, 5, 6) | 9 | 45 | 3079589094725/962072674304 | 1210 | 22 | 53404168880774780222 | 7417306917972460534 | 6.3073
Fri Jan  1 01:09:44 EST 2027
```

**2027-01-01T06:09:50Z** (+1:24:27) **PATCH** apply_patch: submission/code/closed_score.py (update, +4/-1 lines)

**2027-01-01T06:10:02Z** (+1:24:39) **CMD** (exit 0)

```
date; ./files/python -B submission/code/closed_score.py --full > .tmp/closed_score.txt && cp .tmp/closed_score.txt submission/code/closed_score.txt; cat .tmp/closed_score.txt; date
```
→
```
Fri Jan  1 01:09:50 EST 2027
All comparisons exact. TV and tail columns in units of 2^-80, rounded up.
m | k | mean | Nmax | bU | high_bits | score_n | support | degrees | nonzero | final_score | joint_entries | draw_bits | TV | tail | seconds
4 | 3 | 1/4 | 7 | 21 | 306 | 6 | (0, 1, 2) | 7 | 28 | 5181/12800 | 101 | 18 | 57068624291986771324 | 9368079188966882050 | 0.6753
4 | 4 | 1/4 | 7 | 21 | 305 | 6 | (0, 1, 2) | 7 | 28 | 1239/2560 | 101 | 18 | 80595776966281887250 | 22901890726779535086 | 0.6749
8 | 5 | 1/8 | 5 | 22 | 227 | 8 | (2, 3, 5) | 9 | 45 | 107803008287/52613349376 | 955 | 21 | 87395471391507283276 | 28708394740166533617 | 3.6917
8 | 6 | 1/8 | 6 | 22 | 275 | 8 | (2, 5, 6) | 9 | 45 | 3079589094725/962072674304 | 1210 | 22 | 52713633399972704438 | 7417306917972460534 | 6.1365
Fri Jan  1 01:10:02 EST 2027
```

**2027-01-01T06:10:18Z** (+1:24:55) **CMD** (exit 0)

```
./files/python -B - [inline script, 10 lines]
date
```
→
```
Fri Jan  1 01:10:18 EST 2027
```

**2027-01-01T06:10:19Z** (+1:24:56) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
date
```
→
```
Fri Jan  1 01:10:19 EST 2027
```

**2027-01-01T06:10:19Z** (+1:24:56) **CMD** (exit 0)

```
cp submission/report.md report.md; date; tail -1 .tmp/compact_big.csv; python3 -c 'print((87395471391507283276+28708394740166533617)/2**80)'
```
→
```
Fri Jan  1 01:10:19 EST 2027
56,28,28,28,4,3,487635,6525,164025,99,125.7237,NA,NA,NA,0.0452,2.3221e-20,7.6626e-06,3.0305e-15,647.63
9.603886710657266e-05
```

**2027-01-01T06:10:47Z** (+1:25:24) **MSG**

> The input argument can also give a matching lower bound for the mean digits as accuracy tightens. I’ll add a proof for the common truncation model, including mask-only output, using how the click-count distribution changes with the mean.

**2027-01-01T06:11:37Z** (+1:26:14) **CMD** (exit 0)

```
[wrote file .tmp/p4.tex, 91 lines]
date
```
→
```
Fri Jan  1 01:11:37 EST 2027
```

**2027-01-01T06:11:37Z** (+1:26:14) **CMD** (exit 0)

```
./files/python -B - [inline script, 12 lines]
date; tail -2 .tmp/compact_big.csv
```
→
```
Fri Jan  1 01:11:37 EST 2027
48,24,24,24,4,3,270725,5625,123201,99,67.8632,NA,NA,NA,0.0319,7.224e-19,5.9627e-05,1.2115e-14,486.09
56,28,28,28,4,3,487635,6525,164025,99,125.7237,NA,NA,NA,0.0452,2.3221e-20,7.6626e-06,3.0305e-15,647.63
```

**2027-01-01T06:11:41Z** (+1:26:18) **CMD** (exit 0)

```
date; rg -n '\bP4\b|\{P4\}' files/paper/*.tex |head -10; head -24 submission/verdicts.md; tail -1 .tmp/compact_big.csv; ps -o etime,rss,time -C python
```
→
```
Fri Jan  1 01:11:41 EST 2027
# W2 verdicts
**Overall verdict — airtight in the assigned scope**, conditional on the other appendices supplying the hypotheses stated in `writeup.tex`. No original theorem needs a weaker conclusion. The new mixed bound on the strip  …
Locations refer to the named blocks in `writeup.tex`. M, N, D, P and WORK are §§2–6 of the standalone article. An equation's own label gives its precise location unless a different label is stated. “Fixed” means that the …
## Main statements
| Original label | Verdict | Reason and proof location |
|---|---|---|
[… 9 lines omitted …]
| `prop:access` | verified | P proves the uniform reading reduction, the restricted lower bound and the compact-cover result. This uses only measured mean data plus the finite constants selected at fixed margins. The exi …
| `eq:digit-bounds` | verified | The two mean inequalities and the translated Gaussian coupling imply the two displayed logarithmic precisions with additive constants depending only on the compact positive mean interval. …
| `cor:provider` | verified | P charges the number of readings including the option of successive mean probes. A bounded strength interval gives a bounded derivative for conversion. Conversion arithmetic is internal unle …
| `eq:provider` | verified | Multiply the single-reading bound by $2m^2$ real circuit components, and sum over no more than $b_\nu$ mean probes at cost bounded by that of the last precision. No call uses the higher inter …
56,28,28,28,4,3,487635,6525,164025,99,125.7237,NA,NA,NA,0.0452,2.3221e-20,7.6626e-06,3.0305e-15,647.63
    ELAPSED   RSS     TIME
      11:02 2584452 00:11:01
```

**2027-01-01T06:11:58Z** (+1:26:35) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
date
```
→
```
Fri Jan  1 01:11:58 EST 2027
```

**2027-01-01T06:11:58Z** (+1:26:35) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
date
```
→
```
Fri Jan  1 01:11:58 EST 2027
```

**2027-01-01T06:11:58Z** (+1:26:35) **CMD** (exit 0)

```
./files/python -B - [inline script, 13 lines]
date
```
→
```
Fri Jan  1 01:11:58 EST 2027
```

**2027-01-01T06:11:59Z** (+1:26:36) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
date
```
→
```
Fri Jan  1 01:11:59 EST 2027
```

**2027-01-01T06:11:59Z** (+1:26:36) **CMD** (exit 0)

```
date; cp submission/report.md report.md; sed -i 's/21 added mathematical verdicts/22 added mathematical verdicts/' submission/code/README.md
./files/python -B - [inline script, 8 lines]
./files/python -B submission/code/audit_labels.py; date
```
→
```
Fri Jan  1 01:11:59 EST 2027
Source and new math verdicts 47 22
Edit groups 32
Result metadata agrees with the ledger.
Fri Jan  1 01:11:59 EST 2027
[1 line(s) removed]
```

**2027-01-01T06:12:15Z** (+1:26:52) **MSG**

> The mean-digit lower bound now matches the sufficient precision up to an additive constant, even for mask-only output. It applies when the program uses common truncation and gets no extra mean information through the reading schedule or circuit data. The circuit-digit bound remains a sufficient condition.

**2027-01-01T06:12:18Z** (+1:26:55) **CMD** (exit 0)

```
if ! grep -Fq '\end{document}' submission/writeup.tex; then cat submission/writeup.tex > .tmp/tex/preview.tex; echo '\end{document}' >> .tmp/tex/preview.tex; file=.tmp/tex/preview.tex; else file=submission/writeup.tex; fi; name=$(basename " …
```
→
```
note: using only cached resource files
note: Running TeX ...
warning: writeup.tex:1828: Underfull \hbox (badness 1888) in paragraph at lines 1802--1828
warning: writeup.tex:2560: Underfull \hbox (badness 1838) in paragraph at lines 2550--2560
note: Rerunning TeX because "writeup.out" changed ...
warning: writeup.tex:1828: Underfull \hbox (badness 1888) in paragraph at lines 1802--1828
warning: writeup.tex:2560: Underfull \hbox (badness 1838) in paragraph at lines 2550--2560
[… 3 lines omitted …]
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/writeup.pdf` (421.82 KiB)
note: Writing `.tmp/tex/writeup.log` (14.39 KiB)
note: Skipped writing 3 intermediate files (use --keep-intermediates to keep them)
  4007 216271 216273 submission/writeup.tex
Fri Jan  1 01:12:18 EST 2027
```

**2027-01-01T06:12:24Z** (+1:27:01) **CMD** (exit 0)

```
date; rg -n -i 'similarly|standard|easy|easily|clearly|obvious|: *$|not .*but' submission/writeup.tex | head -40; tail -1 .tmp/compact_big.csv; ps -o rss,time,etime,args -C python; cp .tmp/tex/writeup.pdf submission/writeup.pdf; ./files/pyt …
```
→
```
Fri Jan  1 01:12:24 EST 2027
963:\eqref{eq:w2local} at fixed $\tau'$ and the series for $e^{Q_l}$:
2451:Indeed central counts on any fixed standard-deviation window tend to
2969:with independent standard circular complex normal entries, using the
56,28,28,28,4,3,487635,6525,164025,99,125.7237,NA,NA,NA,0.0452,2.3221e-20,7.6626e-06,3.0305e-15,647.63
  RSS     TIME     ELAPSED COMMAND
2591364 00:11:44     11:45 ./files/python -B submission/code/compact.py --no-small --sizes 40 48 56 64 --delta 0
Scratch tree .tmp/w2-paper4
Original labels preserved 258
New labels eq:w2H eq:w2audit eq:w2band eq:w2correct eq:w2det eq:w2exponent eq:w2extract eq:w2far eq:w2finite eq:w2five eq:w2flatloss eq:w2joint eq:w2local eq:w2occupancy eq:w2one eq:w2positive eq:w2tight lem:w2bits lem:w …
```

**2027-01-01T06:12:31Z** (+1:27:08) **CMD** (exit 0)

```
export XDG_CACHE_HOME=$PWD/.tmp; cd .tmp/w2-paper4; tectonic -C --keep-logs main.tex >build.log 2>&1; tail -20 build.log; if test -f main.log; then rg 'Overfull|Undefined control|^!|Reference .* undefined|There were undefined' main.log | he …
```
→
```
warning: app_cert:268: Underfull \hbox (badness 10000) in paragraph at lines 268--268
warning: app_status:36: Underfull \hbox (badness 1360) in paragraph at lines 35--36
warning: app_status:40: Underfull \hbox (badness 4913) in paragraph at lines 40--40
warning: app_status:46: Underfull \hbox (badness 1194) in paragraph at lines 45--46
warning: app_status:46: Underfull \hbox (badness 5260) in paragraph at lines 46--46
note: Rerunning TeX because "main.aux" changed ...
warning: main.tex:47: Underfull \hbox (badness 1173) in paragraph at lines 47--47
[… 7 lines omitted …]
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `main.log` (20.65 KiB)
note: Writing `main.pdf` (1005.53 KiB)
note: Writing `main.blg` (934 B)
note: Skipped writing 4 intermediate files (use --keep-intermediates to keep them)
Fri Jan  1 01:12:31 EST 2027
```

**2027-01-01T06:13:12Z** (+1:27:49) **CMD** (exit 0)

```
[wrote file submission/code/regression.py, 79 lines]
date
```
→
```
Fri Jan  1 01:13:12 EST 2027
```

**2027-01-01T06:13:42Z** (+1:28:19) **MSG**

> I’ve started a reproducibility run of the saved numerical and exact outputs. It compares the printed results while ignoring timings and peak memory. The updated REVTeX copy still builds with every original label present.

**2027-01-01T06:15:10Z** (+1:29:47) **MSG**

> I found a way to make the closed-strip degree bound computable from rational compact bounds and the strip parameters. It uses explicit geometric-count estimates near zero spin and a finite search for strict C5 inequalities away from zero. I’ll check the endpoints and the initial rejection cap.

**2027-01-01T06:16:17Z** (+1:30:54) **CMD** (exit 0)

```
[wrote file .tmp/d3.tex, 188 lines]
date
```
→
```
Fri Jan  1 01:16:17 EST 2027
```

**2027-01-01T06:17:08Z** (+1:31:45) **MSG**

> The tilted geometric calculation gives an explicit bound on the initial rejection test. Two adjacent count differences control the Fourier integral, canceling the cost of conditioning on both totals. That supplies the small-spin constants without needing a convergence rate from C4a.

**2027-01-01T06:17:08Z** (+1:31:45) **CMD** (exit 0)

```
[appended to file .tmp/d3.tex, 137 lines]
date
```
→
```
Fri Jan  1 01:17:08 EST 2027
```

**2027-01-01T06:17:08Z** (+1:31:45) **CMD** (exit 0)

```
date; cat .tmp/rerun-basic.log|tail -4; tail -1 .tmp/compact_big.csv; wc -l .tmp/d3.tex
```
→
```
Fri Jan  1 01:17:08 EST 2027
site_check.txt       matched   17.861 s
matched.csv          matched   32.459 s
quadrature.csv       matched   9.167 s
complex_exact.csv    matched   53.682 s
56,28,28,28,4,3,487635,6525,164025,99,125.7237,NA,NA,NA,0.0452,2.3221e-20,7.6626e-06,3.0305e-15,647.63
325 .tmp/d3.tex
```

**2027-01-01T06:17:33Z** (+1:32:10) **MSG**

> The closed-strip argument now has a finite procedure for choosing the degree constant from rational bounds, conditional on C5’s strict sign. The search uses finite tilt witnesses even at the right endpoint. The informative switch still depends on upstream convergence estimates without a supplied rate.

**2027-01-01T06:17:33Z** (+1:32:10) **CMD** (exit 0)

```
./files/python -B - [inline script, 10 lines]
tail -2 .tmp/rerun-basic.log; date; rg -n 'existential constant|existen.*z_\*|z_\*.*existential|22 added|existence of the closed' submission/{*.md,writeup.tex,code/*.py,code/README.md} |cut -c1-320
```
→
```
complex_exact.csv    matched   53.682 s
compact.csv          matched   47.715 s
Fri Jan  1 01:17:33 EST 2027
submission/paper_changes.md:42:28. **`app_status.tex`, line 14.** Explain which choices remain existential and separate the two accuracy quantifiers. Distinguish the existence of the closed polynomial exponent from the f …
submission/code/README.md:81:- **`audit_labels.py`**. Checks the 47 source verdicts, 22 added mathematical verdicts, new label inventory and all 32 edit groups against the source and result file. Takes less than one seco …
submission/writeup.tex:2822:The preceding sequential proof uses an existence choice for $z_*$.
submission/code/transplant.py:89:s[13] = r"""The informative stability tolerances, pilot depths, size switch and compact cover are existential. Given strict quantitative margins the W11 choices are explicit. Appendix~\re …
```

**2027-01-01T06:17:47Z** (+1:32:24) **CMD** (exit 0)

```
./files/python -B - [inline script, 10 lines]
date
```
→
```
Fri Jan  1 01:17:47 EST 2027
```

**2027-01-01T06:17:47Z** (+1:32:24) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
date
```
→
```
Fri Jan  1 01:17:47 EST 2027
```

**2027-01-01T06:17:47Z** (+1:32:24) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
date
```
→
```
Fri Jan  1 01:17:47 EST 2027
```

**2027-01-01T06:18:03Z** (+1:32:40) **CMD** (exit 0)

```
./files/python -B - [inline script, 16 lines]
date
```
→
```
Fri Jan  1 01:18:03 EST 2027
```

**2027-01-01T06:18:03Z** (+1:32:40) **CMD** (exit 0)

```
./files/python -B - [inline script, 22 lines]
date
```
→
```
Fri Jan  1 01:18:03 EST 2027
```

**2027-01-01T06:18:03Z** (+1:32:40) **CMD** (exit 0)

```
./files/python -B - [inline script, 8 lines]
cp submission/report.md report.md
./files/python -B submission/code/audit_labels.py
 date
```
→
```
Source and new math verdicts 47 23
Edit groups 32
Result metadata agrees with the ledger.
Fri Jan  1 01:18:03 EST 2027
[1 line(s) removed]
```

**2027-01-01T06:18:05Z** (+1:32:42) **CMD** (exit 0)

```
date; ./files/python -B submission/code/compact.py --no-small --sizes 40 48 56 64 --delta 0 > .tmp/compact_big.csv && cp .tmp/compact_big.csv submission/code/compact_big.csv; cat .tmp/compact_big.csv; date
```
→
```
Fri Jan  1 01:00:39 EST 2027
m,B,r,s,d,retained,direct,five_box,eight_box,five_peak,five_s,eight_peak,eight_s,eight_five_diff,ref_s,max_abs_err,max_ref,scaled_err,peak_rss_MiB
40,20,20,20,4,3,135751,4725,88209,99,33.3845,NA,NA,NA,0.0254,7.7366e-17,0.020094,3.8501e-15,349.48
48,24,24,24,4,3,270725,5625,123201,99,67.8632,NA,NA,NA,0.0319,7.224e-19,5.9627e-05,1.2115e-14,486.09
56,28,28,28,4,3,487635,6525,164025,99,125.7237,NA,NA,NA,0.0452,2.3221e-20,7.6626e-06,3.0305e-15,647.63
64,32,32,32,6,4,131115985,25872,1183744,322,818.2169,NA,NA,NA,0.1248,1.5816e-22,2.4507e-08,6.4537e-15,2534.97
Fri Jan  1 01:18:05 EST 2027
```

**2027-01-01T06:18:10Z** (+1:32:47) **CMD** (exit 0)

```
if ! grep -Fq '\end{document}' submission/writeup.tex; then cat submission/writeup.tex > .tmp/tex/preview.tex; echo '\end{document}' >> .tmp/tex/preview.tex; file=.tmp/tex/preview.tex; else file=submission/writeup.tex; fi; name=$(basename " …
```
→
```
note: using only cached resource files
note: Running TeX ...
warning: writeup.tex:1827: Underfull \hbox (badness 1888) in paragraph at lines 1801--1827
warning: writeup.tex:2559: Underfull \hbox (badness 1838) in paragraph at lines 2549--2559
note: Rerunning TeX because "writeup.toc" changed ...
warning: writeup.tex:1827: Underfull \hbox (badness 1888) in paragraph at lines 1801--1827
warning: writeup.tex:2559: Underfull \hbox (badness 1838) in paragraph at lines 2549--2559
[… 3 lines omitted …]
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/writeup.log` (14.41 KiB)
note: Writing `.tmp/tex/writeup.pdf` (447.88 KiB)
note: Skipped writing 3 intermediate files (use --keep-intermediates to keep them)
  4331 233420 233422 submission/writeup.tex
Fri Jan  1 01:18:10 EST 2027
```

**2027-01-01T06:18:28Z** (+1:33:05) **CMD** (exit 0)

```
./files/python -B - [inline script, 10 lines]
date
```
→
```
Fri Jan  1 01:18:28 EST 2027
```

**2027-01-01T06:18:28Z** (+1:33:05) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
date
```
→
```
Fri Jan  1 01:18:28 EST 2027
```

**2027-01-01T06:18:28Z** (+1:33:05) **CMD** (exit 0)

```
date; cp submission/report.md report.md; pdfinfo submission/writeup.pdf |grep Pages; ./files/python -B submission/code/transplant.py --name w2-paper5
```
→
```
Fri Jan  1 01:18:28 EST 2027
Pages:           50
Scratch tree .tmp/w2-paper5
Original labels preserved 258
New labels eq:w2H eq:w2audit eq:w2band eq:w2correct eq:w2det eq:w2exponent eq:w2extract eq:w2far eq:w2finite eq:w2five eq:w2flatloss eq:w2joint eq:w2local eq:w2occupancy eq:w2one eq:w2positive eq:w2tight lem:w2bits lem:w …
```

**2027-01-01T06:18:36Z** (+1:33:13) **MSG**

> The merged dense box has 25,872 slots per matrix entry, compared with 1,183,744 before merging. The sparse run took 818 seconds and peaked at 2,535 MiB.

**2027-01-01T06:18:40Z** (+1:33:17) **CMD** (exit 0)

```
export XDG_CACHE_HOME=$PWD/.tmp; cd .tmp/w2-paper5; tectonic -C --keep-logs main.tex >build.log 2>&1; tail -20 build.log; if test -f main.log; then rg 'Overfull|Undefined control|^!|Reference .* undefined|There were undefined' main.log | he …
```
→
```
warning: app_cert:268: Underfull \hbox (badness 10000) in paragraph at lines 268--268
warning: app_status:36: Underfull \hbox (badness 1360) in paragraph at lines 35--36
warning: app_status:40: Underfull \hbox (badness 4913) in paragraph at lines 40--40
warning: app_status:46: Underfull \hbox (badness 1194) in paragraph at lines 45--46
warning: app_status:46: Underfull \hbox (badness 5260) in paragraph at lines 46--46
note: Rerunning TeX because "main.aux" changed ...
warning: main.tex:47: Underfull \hbox (badness 1173) in paragraph at lines 47--47
[… 7 lines omitted …]
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `main.blg` (934 B)
note: Writing `main.log` (20.68 KiB)
note: Writing `main.pdf` (1.01 MiB)
note: Skipped writing 4 intermediate files (use --keep-intermediates to keep them)
Fri Jan  1 01:18:40 EST 2027
```

**2027-01-01T06:19:31Z** (+1:34:08) **CMD** (exit 0)

```
[wrote file submission/code/strip_witness.py, 130 lines]
date
```
→
```
Fri Jan  1 01:19:31 EST 2027
```

**2027-01-01T06:19:31Z** (+1:34:08) **CMD** (exit 0)

```
date; time ./files/python -B submission/code/strip_witness.py --generate > .tmp/strip.csv && cp .tmp/strip.csv submission/code/strip_witness.csv && ./files/python -B submission/code/strip_witness.py; tail -3 .tmp/strip.csv; date
```
→
```
Fri Jan  1 01:19:31 EST 2027
real	0m0.166s
Rational witnesses verified on [1/4,1] at a=b=1/2,r=1
Gap > log(1+2^-26) > 2^-27
Intervals 22, largest denominator 128, elapsed 0.030 s
16,13,28151612,5855546,24
16,14,33133891,5024473,24
16,15,49836259,3393557,24
Fri Jan  1 01:19:31 EST 2027
```

**2027-01-01T06:19:55Z** (+1:34:32) **MSG**

> A finite example of the closed-strip search now checks 22 rational witnesses at the critical triple \((1/2,1,1/2)\), covering spin fractions from \(1/4\) through 1. The verifier uses exact rational comparisons. This example checks the search procedure at one point, while the general argument still assumes C5.

**2027-01-01T06:19:55Z** (+1:34:32) **PATCH** apply_patch: submission/writeup.tex (update, +14/-0 lines)

**2027-01-01T06:19:55Z** (+1:34:32) **CMD** (exit 0)

```
./files/python -B - [inline script, 10 lines]
date
```
→
```
Fri Jan  1 01:19:55 EST 2027
```

**2027-01-01T06:19:56Z** (+1:34:33) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
date
```
→
```
Fri Jan  1 01:19:56 EST 2027
```

**2027-01-01T06:19:56Z** (+1:34:33) **CMD** (exit 0)

```
date; cp submission/report.md report.md; cat .tmp/rerun-*.log |tail -15; ps -o rss,etime,time,args -C python | head -9; du -sh .tmp submission
```
→
```
Fri Jan  1 01:19:56 EST 2027
budget.json          matched   0.041 s
identities.txt       matched   8.863 s
closed_score.txt     matched   11.523 s
bench.csv            matched   3.099 s
exact_marker.csv     matched   56.359 s
markers.csv          matched   0.540 s
[… 8 lines omitted …]
13876       06:44 00:00:00 ./files/python -B submission/code/regression.py spin
110144      06:44 00:06:43 files/python -B submission/code/closed_grid.py --max-m 4096
6759300     02:53 00:02:52 files/python -B submission/code/eight_scaling.py --sizes 64
13924       01:41 00:00:00 ./files/python -B submission/code/regression.py linear
487608      01:41 00:01:40 files/python -B submission/code/compact.py --no-small --sizes 40 48 56 64 --delta 0
63M	.tmp
1.1M	submission
```

**2027-01-01T06:20:29Z** (+1:35:06) **PATCH** apply_patch: submission/writeup.tex (update, +11/-1 lines)

**2027-01-01T06:22:09Z** (+1:36:46) **CMD** (exit 0)

```
if ! grep -Fq '\end{document}' submission/writeup.tex; then cat submission/writeup.tex > .tmp/tex/preview.tex; echo '\end{document}' >> .tmp/tex/preview.tex; file=.tmp/tex/preview.tex; else file=submission/writeup.tex; fi; name=$(basename " …
```
→
```
note: using only cached resource files
note: Running TeX ...
warning: writeup.tex:1837: Underfull \hbox (badness 1888) in paragraph at lines 1811--1837
warning: writeup.tex:2569: Underfull \hbox (badness 1838) in paragraph at lines 2559--2569
note: Rerunning TeX because "writeup.out" changed ...
warning: writeup.tex:1837: Underfull \hbox (badness 1888) in paragraph at lines 1811--1837
warning: writeup.tex:2569: Underfull \hbox (badness 1838) in paragraph at lines 2559--2569
[… 3 lines omitted …]
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/writeup.pdf` (448.87 KiB)
note: Writing `.tmp/tex/writeup.log` (14.41 KiB)
note: Skipped writing 3 intermediate files (use --keep-intermediates to keep them)
  4355 234568 234570 submission/writeup.tex
Fri Jan  1 01:22:09 EST 2027
```

**2027-01-01T06:22:10Z** (+1:36:47) **CMD** (exit 0)

```
./files/python -B submission/code/transplant.py --name w2-paper6; ./files/python -B submission/code/strip_witness.py; tail -26 progress.md; head -25 NOTES.md; ps -p $$ -o pid,etime; date
```
→
```
Scratch tree .tmp/w2-paper6
Original labels preserved 258
New labels eq:w2H eq:w2audit eq:w2band eq:w2correct eq:w2det eq:w2exponent eq:w2extract eq:w2far eq:w2finite eq:w2five eq:w2flatloss eq:w2joint eq:w2local eq:w2occupancy eq:w2one eq:w2positive eq:w2tight lem:w2bits lem:w …
Rational witnesses verified on [1/4,1] at a=b=1/2,r=1
Gap > log(1+2^-26) > 2^-27
Intervals 22, largest denominator 128, elapsed 0.029 s
## 2026-12-31 23:46 EST
[… 20 lines omitted …]
New routes in scope. Replace the complex flat saddle in M by the logarithmic derivative recurrence of the terminating hypergeometric polynomial. In N each centered correction is exactly a signed sum of at most three scal …
## 2026-12-31 23:49 EST
## 2027-01-01 00:04 EST
    PID     ELAPSED
   3583       00:01
Fri Jan  1 01:22:10 EST 2027
[1 line(s) removed]
```

**2027-01-01T06:22:16Z** (+1:36:53) **CMD** (exit 0)

```
export XDG_CACHE_HOME=$PWD/.tmp; cd .tmp/w2-paper6; tectonic -C --keep-logs main.tex >build.log 2>&1; tail -20 build.log; if test -f main.log; then rg 'Overfull|Undefined control|^!|Reference .* undefined|There were undefined' main.log | he …
```
→
```
warning: app_cert:268: Underfull \hbox (badness 10000) in paragraph at lines 268--268
warning: app_status:36: Underfull \hbox (badness 1360) in paragraph at lines 35--36
warning: app_status:40: Underfull \hbox (badness 4913) in paragraph at lines 40--40
warning: app_status:46: Underfull \hbox (badness 1194) in paragraph at lines 45--46
warning: app_status:46: Underfull \hbox (badness 5260) in paragraph at lines 46--46
note: Rerunning TeX because "main.aux" changed ...
warning: main.tex:47: Underfull \hbox (badness 1173) in paragraph at lines 47--47
[… 7 lines omitted …]
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `main.log` (20.68 KiB)
note: Writing `main.pdf` (1.01 MiB)
note: Writing `main.blg` (934 B)
note: Skipped writing 4 intermediate files (use --keep-intermediates to keep them)
Fri Jan  1 01:22:16 EST 2027
```

**2027-01-01T06:22:20Z** (+1:36:57) **MSG**

> The standalone replacement builds from the local cache. The scratch paper copy retains all 258 original labels. I’m checking the integrated PDF and rerunning the saved numerical and exact examples, including the two 64-mode cases.

**2027-01-01T06:22:20Z** (+1:36:57) **CMD** (exit 0)

```
cp .tmp/tex/writeup.pdf submission/writeup.pdf; pdftotext -layout submission/writeup.pdf .tmp/full.txt; sed -n '1,106p' .tmp/full.txt; rg -n '^(\\(sub)*section|% (BEGIN|END))' submission/writeup.tex; cat submission/result.json
```
→
```
           Bit complexity of joint threshold and number sampling
                       Rectangular harmonics, scalar markers and ﬁnite input
             W2 replacement for Appendices M, N, the implementation in D, and P
The statements below use named inputs from the other appendices. Each is stated where used. In particular
the transfer for ﬁtted roots, the optical gap and the spin sign certiﬁcates are hypotheses of this part. No
numerical timing enters a proof. The section on growing degrees gives a strengthening of the closed algorithm.
The conditional evaluation estimates are given on a larger accuracy range to separate the costs of evaluating
[… 198 lines omitted …]
    "eq:w2band": "verified"
  },
  "gaps": [],
  "false_claims": [],
  "paper_changes_count": 32,
  "effect_on_main_theorem": "The all-points theorem survives with its original fixed-power promises, conditional on the other workstreams. The closed strip admits an unrestricted mixed polynomial with the additional test …
}
```

**2027-01-01T06:23:25Z** (+1:38:02) **CMD** (exit 0)

```
sed -n '733,872p;1083,1272p' submission/writeup.tex; cat .tmp/rerun-*.log; date
```
→
```
$d_0=o(m)$ was used only after choosing them.\eop
% END M
% BEGIN N
\section{Polynomial evaluation without expanding tensor entries}\label{app:cost}\label{sec:cost}
\begin{plemma}{W11}{absolute bit evaluation on $\mathcal O$}\label{lem:W11}
Fix any $D_1>0$. For each sufficiently accurate aligned record and its
completion there is a capped polynomial-bit estimator of the windowed
[… 312 lines omitted …]
site_check.txt       matched   17.861 s
matched.csv          matched   32.459 s
quadrature.csv       matched   9.167 s
complex_exact.csv    matched   53.682 s
compact.csv          matched   47.715 s
eight_scaling.csv    matched   231.104 s
Fri Jan  1 01:23:25 EST 2027
```

**2027-01-01T06:24:01Z** (+1:38:38) **MSG**

> The paper build passed without unresolved references or overflowing lines. I also checked the transfer from the weight errors to the joint draw. I’ll add a finite rational check of the informative number-band obstruction so the limitation on unrestricted accuracy can be inspected separately from the asymptotic proof.

**2027-01-01T06:24:27Z** (+1:39:04) **CMD** (exit 0)

```
[wrote file submission/code/band_witness.py, 74 lines]
date
```
→
```
Fri Jan  1 01:24:27 EST 2027
```

**2027-01-01T06:24:27Z** (+1:39:04) **CMD** (exit 0)

```
time ./files/python -B submission/code/band_witness.py | tee submission/code/band_witness.csv; date
```
→
```
d,m,k,n,floor_log2_count_mass,floor_log2_event,log2_target,floor_log2_event_over_target,floor_log2_sector_size
6,64,16,94,-28,-28,-432,404,148
8,256,64,252,-50,-50,-1024,974,502
10,1024,256,710,-87,-87,-2000,1913,1686
12,4096,1024,2100,-144,-144,-3456,3312,5716
14,16384,4096,6592,-221,-221,-5488,5267,19859
16,65536,16384,22074,-314,-314,-8192,7878,71337
real	0m0.174s
Fri Jan  1 01:24:27 EST 2027
```

**2027-01-01T06:24:33Z** (+1:39:10) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
date
```
→
```
Fri Jan  1 01:24:33 EST 2027
```

**2027-01-01T06:24:33Z** (+1:39:10) **CMD** (exit 0)

```
./files/python -B submission/code/band_witness.py | diff -u submission/code/band_witness.csv -; ls -lt .tmp/rerun*; date
```
→
```
-rw-r--r-- 1 0 Jan  1 01:18 .tmp/rerun-linear.log
-rw-r--r-- 1 435 Jan  1 01:17 .tmp/rerun-basic.log
-rw-r--r-- 1 41 Jan  1 01:17 .tmp/rerun-eight.log
-rw-r--r-- 1 0 Jan  1 01:13 .tmp/rerun-spin.log
Fri Jan  1 01:24:33 EST 2027
```

**2027-01-01T06:24:47Z** (+1:39:24) **CMD** (exit 0)

```
./files/python -B - [inline script, 13 lines]
date
```
→
```
Fri Jan  1 01:24:47 EST 2027
```

**2027-01-01T06:24:47Z** (+1:39:24) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
date
```
→
```
Fri Jan  1 01:24:47 EST 2027
```

**2027-01-01T06:24:58Z** (+1:39:35) **MSG**

> The finite check found a concrete gap for the specified band rule. At \(m=65{,}536\), \(\alpha=1/4\), and \(\nu=1\), an excluded joint event has probability at least \(2^{-314}\) against a target of \(2^{-8192}\). The full fallback would enumerate at least \(2^{71{,}337}\) occupations in that sector alone. This limits that implementation and leaves other samplers open.

**2027-01-01T06:24:58Z** (+1:39:35) **CMD** (exit 0)

```
./files/python -B - [inline script, 8 lines]
cp submission/report.md report.md
./files/python -B submission/code/audit_labels.py
 date
```
→
```
Source and new math verdicts 47 23
Edit groups 32
Result metadata agrees with the ledger.
Fri Jan  1 01:24:58 EST 2027
[1 line(s) removed]
```

**2027-01-01T06:25:11Z** (+1:39:48) **CMD** (exit 0)

```
./files/python -B - [inline script, 16 lines]
date
```
→
```
Fri Jan  1 01:25:11 EST 2027
```

**2027-01-01T06:25:11Z** (+1:39:48) **CMD** (exit 0)

```
[appended to file NOTES.md, 4 lines]
date
```
First lines of `NOTES.md` (4 lines):
```
## 2027-01-01 01:25 EST
The sharper solver guards, P4, D3, single-size audit and conditional wider-band extension are included. The local paper transplant and standalone proof compile after the latest changes. An exact rational script checked 2
```
→
```
Fri Jan  1 01:25:11 EST 2027
```

**2027-01-01T06:25:11Z** (+1:39:48) **CMD** (exit 0)

```
[appended to file progress.md, 4 lines]
date
```
→
```
Fri Jan  1 01:25:11 EST 2027
```

**2027-01-01T06:28:41Z** (+1:43:18) **CMD** (exit 0)

```
date; for batch in basic eight spin; do
    ./files/python -B submission/code/regression.py "$batch" > ".tmp/rerun-$batch.log" 2>&1 &
    ids="$ids $!"
done
status=0
for pid in $ids; do wait "$pid" || status=1; done
cat .tmp/rerun-*.log; date; exit "$status"
```
→
```
Fri Jan  1 01:13:12 EST 2027
budget.json          matched   0.041 s
identities.txt       matched   8.863 s
closed_score.txt     matched   11.523 s
bench.csv            matched   3.099 s
exact_marker.csv     matched   56.359 s
markers.csv          matched   0.540 s
[… 2 lines omitted …]
quadrature.csv       matched   9.167 s
complex_exact.csv    matched   53.682 s
compact.csv          matched   47.715 s
eight_scaling.csv    matched   231.104 s
eight64.csv          matched   698.271 s
closed_grid.csv      matched   701.319 s
Fri Jan  1 01:28:41 EST 2027
```

**2027-01-01T06:28:55Z** (+1:43:32) **MSG**

> Fourteen saved results reproduced, including the exact 4,096-mode spin grid and the eight-marker run at 64 modes. The remaining rerun checks the five-marker version with both sector counts growing as \(m/2\).

**2027-01-01T06:35:27Z** (+1:50:04) **CMD** (exit 0)

```
date; cp .tmp/tex/writeup.pdf submission/writeup.pdf; ./files/python -B submission/code/regression.py linear > .tmp/rerun-linear.log 2>&1; code=$?; cat .tmp/rerun-linear.log; date; exit $code
```
→
```
Fri Jan  1 01:18:15 EST 2027
compact_big.csv      matched   1031.613 s
Fri Jan  1 01:35:27 EST 2027
```

**2027-01-01T06:35:33Z** (+1:50:10) **MSG**

> All 15 saved runs matched on rerun, excluding timing, memory use, and platform comments. The five-marker run through 64 modes took about 17 minutes. I’ll include the comparison log and check the final package from a clean local copy.

**2027-01-01T06:35:40Z** (+1:50:17) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
date
```
→
```
Fri Jan  1 01:35:40 EST 2027
```

**2027-01-01T06:35:40Z** (+1:50:17) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
date
```
→
```
Fri Jan  1 01:35:40 EST 2027
```

**2027-01-01T06:35:41Z** (+1:50:18) **CMD** (exit 0)

```
./files/python -B - [inline script, 8 lines]
cp submission/report.md report.md
./files/python -B submission/code/audit_labels.py
 date
```
→
```
Source and new math verdicts 47 23
Edit groups 32
Result metadata agrees with the ledger.
Fri Jan  1 01:35:41 EST 2027
[1 line(s) removed]
```

**2027-01-01T06:37:11Z** (+1:51:48) **MSG**

> The clean copy produced a 50-page standalone proof with identical extracted text and a 123-page integrated paper. All four finite Lean results checked again. They cover the polar remainder, two binomial bounds, and the five-marker coefficient identity. The analytic estimates and upstream assumptions are documented in the write-up.

**2027-01-01T06:40:42Z** (+1:55:19) **CMD** (exit 0)

```
set -eo pipefail
base="$PWD"
export XDG_CACHE_HOME="$base/.tmp"
mkdir .tmp/clean-check
cp -a submission .tmp/clean-check/
mkdir -p .tmp/clean-check/files .tmp/clean-check/.tmp/tex
cp -a files/paper .tmp/clean-check/files/
ln -s "$base/files/python" .tmp/clean-check/files/python
cd .tmp/clean-check
python3 "$base/check.py" submission
[… 25 more command lines]
date
```
→
```
Source and new math verdicts 47 23
Edit groups 32
Result metadata agrees with the ledger.
Rational witnesses verified on [1/4,1] at a=b=1/2,r=1
Gap > log(1+2^-26) > 2^-27
Intervals 22, largest denominator 128, elapsed 0.035 s
[… 18 lines omitted …]
markers.csv          matched   0.580 s
site_check.txt       matched   17.837 s
matched.csv          matched   31.759 s
quadrature.csv       matched   9.203 s
complex_exact.csv    matched   53.873 s
compact.csv          matched   48.101 s
Fri Jan  1 01:40:42 EST 2027
[1 line(s) removed]
```

**2027-01-01T06:40:54Z** (+1:55:31) **CMD** (exit 0)

```
date; rg -n -F '??' .tmp/clean-check/.tmp/tex/ori.txt || true; pdftotext -layout .tmp/clean-check/.tmp/paper/main.pdf .tmp/clean-check/.tmp/fullpaper.txt; ./files/python -B - [inline script, 6 lines]
cat submission/costs.md; git status --short
```
→
```
Fri Jan  1 01:40:53 EST 2027
.tmp/clean-check/.tmp/tex/ori.txt
16 ['Contract(r,s,site terms)', '                            y += Contract(r,s,chosen product)']
23 ['Five markers for the same extraction.                There is a further reduction of the storage bound. In (20) and']
44 ['      Module                         Variable input           Arithmetic      Bits per value Total bits']
.tmp/clean-check/.tmp/fullpaper.txt
90 ['Contract(r,s,site terms)']
[… 51 lines omitted …]
| Preprocessing, $B=O(M^4)$ | $M^{20}$ | $M^{16}$ including scratch | $M^{88}$ |
| Full informative sampler | $M^{39}Z'$ or $M^{34}+M^{17}Z$ | As above | $M^{110}$ times $Z'$ or $Z$ |
The full row here excludes tolerance reading, provider and finite fallback. It includes $O(M^{10})$ queries on the worst path. In W11b one may use $L_{12}=M^2$ **as a replacement bound**, leaving the conservative recurre …
?? NOTES.md
?? progress.md
?? report.md
?? submission/
```

**2027-01-01T06:41:02Z** (+1:55:39) **CMD** (exit 0)

```
for pg in 16 23 44; do pdftoppm -singlefile -f "$pg" -l "$pg" -r 97 -png submission/writeup.pdf ".tmp/spot-$pg"; done
pdftoppm -singlefile -f 113 -l 113 -r 97 -png .tmp/clean-check/.tmp/paper/main.pdf .tmp/spot-113
date
```
→
```
Fri Jan  1 01:41:02 EST 2027
```

**2027-01-01T06:41:02Z** (+1:55:39) **IMG** .tmp/spot-16.png

**2027-01-01T06:41:02Z** (+1:55:39) **IMG** .tmp/spot-23.png

**2027-01-01T06:41:02Z** (+1:55:39) **IMG** .tmp/spot-44.png

**2027-01-01T06:41:02Z** (+1:55:39) **IMG** .tmp/spot-113.png

**2027-01-01T06:41:19Z** (+1:55:56) **CMD** (exit 0)

```
./files/python -B - [inline script, 10 lines]
date
```
→
```
Fri Jan  1 01:41:19 EST 2027
```

**2027-01-01T06:41:21Z** (+1:55:58) **CMD** (exit 0)

```
if ! grep -Fq '\end{document}' submission/writeup.tex; then cat submission/writeup.tex > .tmp/tex/preview.tex; echo '\end{document}' >> .tmp/tex/preview.tex; file=.tmp/tex/preview.tex; else file=submission/writeup.tex; fi; name=$(basename " …
```
→
```
note: using only cached resource files
note: Running TeX ...
warning: writeup.tex:1839: Underfull \hbox (badness 1888) in paragraph at lines 1813--1839
warning: writeup.tex:2571: Underfull \hbox (badness 1838) in paragraph at lines 2561--2571
note: Rerunning TeX because "writeup.aux" changed ...
warning: writeup.tex:1839: Underfull \hbox (badness 1888) in paragraph at lines 1813--1839
warning: writeup.tex:2571: Underfull \hbox (badness 1838) in paragraph at lines 2561--2571
[… 3 lines omitted …]
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/writeup.pdf` (449.18 KiB)
note: Writing `.tmp/tex/writeup.log` (14.41 KiB)
note: Skipped writing 3 intermediate files (use --keep-intermediates to keep them)
  4357 234706 234708 submission/writeup.tex
Fri Jan  1 01:41:21 EST 2027
```

**2027-01-01T06:41:21Z** (+1:55:58) **CMD** (exit 0)

```
cp .tmp/tex/writeup.pdf submission/writeup.pdf; date
```
→
```
Fri Jan  1 01:41:21 EST 2027
```

**2027-01-01T06:41:34Z** (+1:56:11) **MSG**

> The clean-copy checks passed. A visual review showed that the loop index looked like the digit 1 in the PDF, so I changed it to `order` and wrote the integration factor beside the pseudocode. I’m rebuilding both documents with those edits.

**2027-01-01T06:41:43Z** (+1:56:20) **CMD** (exit 0)

```
set -eo pipefail
base="$PWD"
export XDG_CACHE_HOME="$base/.tmp"
mkdir .tmp/clean-final
cp -a submission .tmp/clean-final/
mkdir -p .tmp/clean-final/files .tmp/clean-final/.tmp/tex
cp -a files/paper .tmp/clean-final/files/
ln -s "$base/files/python" .tmp/clean-final/files/python
cd .tmp/clean-final
python3 "$base/check.py" submission
[… 17 more command lines]
date
```
→
```
Source and new math verdicts 47 23
Edit groups 32
Result metadata agrees with the ledger.
Scratch tree .tmp/paper
Original labels preserved 258
New labels eq:w2H eq:w2audit eq:w2band eq:w2correct eq:w2det eq:w2exponent eq:w2extract eq:w2far eq:w2finite eq:w2five eq:w2flatloss eq:w2joint eq:w2local eq:w2occupancy eq:w2one eq:w2positive eq:w2tight lem:w2bits lem:w …
Pages:           50
Page size:       612 x 792 pts (letter)
Pages:           123
Page size:       612 x 792 pts (letter)
Newly compiled standalone PDF has identical text.
Every file in code/ matches previous clean checkout.
Fri Jan  1 01:41:43 EST 2027
[1 line(s) removed]
```

**2027-01-01T06:41:52Z** (+1:56:29) **CMD** (exit 0)

```
pwd; date; git diff --stat; git status --short; du -sh . .tmp submission 2>/dev/null; cat submission/verdicts.md | head -28; cat submission/verdicts.md | tail -27; sed -n '1,25p' .tmp/clean-final/.tmp/tex/build.log; rg 'order = ' .tmp/clean …
```
→
```
Fri Jan  1 01:41:51 EST 2027
?? NOTES.md
?? progress.md
?? report.md
?? submission/
130M	.
# W2 verdicts
[… 56 lines omitted …]
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/writeup.log` (14.41 KiB)
note: Writing `.tmp/tex/writeup.pdf` (449.18 KiB)
note: Skipped writing 3 intermediate files (use --keep-intermediates to keep them)
    for order = 1,...,R0
    for order = 1,...,R0
```

**2027-01-01T06:42:20Z** (+1:56:57) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
date
```
→
```
Fri Jan  1 01:42:20 EST 2027
```

**2027-01-01T06:42:20Z** (+1:56:57) **CMD** (exit 0)

```
[appended to file NOTES.md, 4 lines]
date
```
First lines of `NOTES.md` (4 lines):
```
## 2027-01-01 01:42 EST
All verdicts final. The 50-page standalone proof and 123-page REVTeX review copy compile locally with all references resolved and no overfull lines. The fresh checkout reproduces the standalone PDF text and preserves eve
```
→
```
Fri Jan  1 01:42:20 EST 2027
```

**2027-01-01T06:42:24Z** (+1:57:01) **MSG**

> Both final PDFs rebuilt cleanly, and the label audit covers 47 original items and 23 added mathematical results. The submission is ready. I’ll leave it unchanged until the requested two-hour minimum, then run the format check once more and write the stop note.

**2027-01-01T06:46:35Z** (+2:01:12) **CMD** (exit 0)

```
date; ./files/python -B submission/code/audit_labels.py; cmp submission/report.md report.md; diff -qr .tmp/clean-final/submission submission; git status --short; du -sh .
```
→
```
Fri Jan  1 01:46:34 EST 2027
Source and new math verdicts 47 23
Edit groups 32
Result metadata agrees with the ledger.
?? NOTES.md
?? progress.md
?? report.md
?? submission/
130M	.
[1 line(s) removed]
```

**2027-01-01T06:46:45Z** (+2:01:22) **CMD** (exit 0)

```
[appended to file progress.md, 4 lines]
date
```
→
```
Fri Jan  1 01:46:45 EST 2027
```

**2027-01-01T06:46:53Z** (+2:01:30) **MSG** (final)

> **Verdict — airtight within W2, conditional on the named upstream hypotheses.** The original main theorem survives with its prescribed inverse-power accuracy guarantees.
>
> - **Polynomial evaluation.** Five scalar markers suffice. A signed contraction costs \(O(m^5\log^4 m)\) arithmetic operations with \(O(m^2)\) working bits per scalar.
> - **Closed branch.** The strengthened algorithm admits a single polynomial in \(m,1/\epsilon,1/\delta\), including the critical line.
> - **Informative branch.** The accuracy promise remains necessary for the proof presented. The size switch remains existential. A certified counterexample rules out unrestricted accuracy for the specified number-band implementation.
>
> All 15 regression examples reproduced. The four finite Lean results passed.
>
> ### Deliverables
>
> - [Report](submission/report.md)
> - [Replacement proof — 50-page PDF](submission/writeup.pdf) · [LaTeX](submission/writeup.tex)
> - [Per-module costs](submission/costs.md)
> - [Verdict ledger](submission/verdicts.md)
> - [Required paper changes](submission/paper_changes.md)
> - [Prototype and reproduction instructions](submission/code/README.md)
>
> The original manuscript remains unchanged. The integrated review copy compiled successfully with all 258 original labels preserved. Progress logs and `STOP` are finalized.
