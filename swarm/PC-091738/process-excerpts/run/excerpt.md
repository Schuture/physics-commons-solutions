# Research process excerpt

- Agent: Codex CLI (0.177.3), model gpt-6.3-astra, reasoning effort "max"
- Run start 2027-01-01 02:02:41Z, end 2027-01-01 04:03:16Z (UTC; 2.01 h wall clock)
- Each entry: UTC timestamp, elapsed time since run start, then the item.
- Legend: **MSG** agent progress message · **CMD** command run (exit code, duration) with `→` output excerpt · **WEB** literature search/page open · **PATCH** file edit · **IMG** image viewed

**2027-01-01T02:02:46Z** (+0:00:05) **MSG**

> I’ll keep the inputs local and use short literature queries for the novelty check.

**2027-01-01T02:03:09Z** (+0:00:28) **WEB** open https://arxiv.org/pdf/2610.06724

**2027-01-01T02:03:14Z** (+0:00:33) **CMD** (exit 0)

```
for ar in 2610.06724 2611.26382 2611.10039 2612.19847 1701.05182; do (cd .tmp/papers; curl -fLsS --max-time 55 https://arxiv.org/pdf/$ar -o $ar.pdf && pdftotext -layout $ar.pdf $ar.txt && wc -l $ar.txt) & done; wait; date
```
→
```
Syntax Warning: Mismatch between font type and embedded font file
Syntax Warning: Mismatch between font type and embedded font file
Syntax Warning: Mismatch between font type and embedded font file
Syntax Warning: Mismatch between font type and embedded font file
1011 2612.19847.txt
2334 2611.26382.txt
1992 2611.10039.txt
4179 2610.06724.txt
3920 1701.05182.txt
Thu Dec 31 21:03:14 EST 2026
```

**2027-01-01T02:03:21Z** (+0:00:40) **CMD** (exit 0)

```
cd .tmp/papers; grep -nE 'Lemma 47|Theorem 48|spatially sparse|10.1 ' 1701.05182.txt; grep -nE '^([1-9][0-9]*|[A-Z])(\.| )|Theorem [0-9]' 2610.06724.txt | head -100; grep -n 'Appendix\|Eq. (A\|Appendix A\|APPENDIX' 2612.19847.txt | head -50 …
```
→
```
78:   10.1 QMA-completeness . . . . . . . . . . . . . . . . . . . . . . . . . . 66
437:More precisely, any interaction graph that is spatially sparse can be simulated
590:efficiency is recovered when the original Hamiltonian is spatially sparse [OT08]
3391:simulator. However, when the target Hamiltonian is spatially sparse (a class
3394:Definition 46 (Spatial sparsity [OT08]) A spatially sparse interaction graph
3419:Lemma 47 Let S be either {XX +Y Y +ZZ}, {XX +Y Y } or {XX, Z}. Then
3423:tonian is spatially sparse, then the weights need only be of size O(poly(nΛ0 (1/ǫ+
[… 130 lines omitted …]
904:Eq. (A26) also gives exponential decay in imaginary time, |Gij,σ (τ )| ≤ Cκ e−κd(i,j) e−∆+ τ . At B = 0 and µ = U/2,
912:time and the opposite spin backward. As in Appendix A 2, the partition-function ratios are bounded by e−εµ ℓγ . The
913:Zeeman factor is eB(τ +kβ) for spin up and e−B(τ +kβ) for spin down. Thus we obtain Eq. (A26) with U/2 + |B| replaced
919:                                 Appendix B: Sensitivity to boundary conditions
962:as before gives the same positive weight F (γ) as in Eq. (A6). Since each hop advances at most one column, a curve
1003:same relation between the flux-dependent amplitude and the spatial winding numbers holds. As in Appendix A 2,
Thu Dec 31 21:03:21 EST 2026
```

**2027-01-01T02:03:38Z** (+0:00:57) **MSG**

> The supplied scripts reproduce the four-site contact failure. That failure concerns a spin-level crossing. The wired route uses a different crossing, where a matched singlet carries exchange through the tree. I also found a size-dependent error in the isolated many-contact estimate and will check whether it affects the wired proof.

**2027-01-01T02:04:25Z** (+0:01:44) **CMD** (exit 0)

```
[wrote file submission/code/fermion.py, 47 lines]
```

**2027-01-01T02:04:25Z** (+0:01:44) **CMD** (exit 0)

```
[wrote file submission/code/square_exact.py, 70 lines]
```

**2027-01-01T02:04:28Z** (+0:01:47) **CMD** (exit 0)

```
./files/python -B submission/code/square_exact.py; date
```
→
```
Bracket verified by characteristic polynomials.
site 0 eigenvalue in -.38521 -.38 and one above .40672
Traceback (most recent call last):
  File "submission/code/square_exact.py", line 70, in <module>
    check()
  File "submission/code/square_exact.py", line 50, in check
    assert above(c)>above(d) and above(m)>0
           ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
AssertionError
Thu Dec 31 21:04:28 EST 2026
```

**2027-01-01T02:04:38Z** (+0:01:57) **CMD** (exit 0)

```
cd submission/code; ../../files/python -B - [inline script, 5 lines]
date
```
→
```
[-0.38519445  0.40221507  0.40673349]
[-0.20146722  0.19459037  0.33312274]
[-0.20146722  0.19459037  0.33312274]
[-0.38519445  0.40221507  0.40673349]
Thu Dec 31 21:04:38 EST 2026
```

**2027-01-01T02:04:52Z** (+0:02:11) **CMD** (exit 0)

```
sed -i "s/'.34467'/'.33311'/;s/int(u>0) if isinstance(u,int) else bool(u>0)/bool(u>0)/;s/p = (-H).charpoly().all_coeffs()/_, Hz = H.to_DM().clear_denoms(convert=True)\n    p = (-Hz).charpoly()/" submission/code/square_exact.py; time ./files …
```
→
```
Bracket verified by characteristic polynomials.
site 0 eigenvalue in -.38521 -.38 and one above .40672
site 1 eigenvalue in .19 .19461 and one above .33311
site 2 eigenvalue in .19 .19461 and one above .33311
site 3 eigenvalue in -.38521 -.38 and one above .40672
Rational filter and perturbation inequalities passed.
Uniform square at 24 verified by level counts.
[… 8 lines omitted …]
lst-cond-mat.str-el-2026-12-0.html
lst-cs.CC-2026-11-0.html
lst-cs.CC-2026-12-0.html
lst-cs.DS-2026-11-0.html
lst-cs.DS-2026-12-0.html
lst-math-ph-2026-11-0.html
lst-math-ph-2026-12-0.html
```

**2027-01-01T02:04:56Z** (+0:02:15) **MSG**

> An independent rational calculation confirms the four-site obstruction throughout the stated interval. It gives a lower bound of 0.01072 on the error at every site, in any logical basis. The same calculation verifies the uniform ring’s singlet-to-quartet selection rule.

**2027-01-01T02:05:36Z** (+0:02:55) **CMD** (exit 0)

```
[wrote file submission/code/spectra.py, 88 lines]
```

**2027-01-01T02:06:04Z** (+0:03:23) **MSG**

> I found a simpler way to control hole excursions. Removing the tree cuts every vertical wire, so the exterior is a forest. Each exterior walk between two ports carries the spin permutation of the unique simple path. This lets me bound unwanted returns with scalar Green functions, uniformly over the spin space.

**2027-01-01T02:06:43Z** (+0:04:02) **CMD** (exit 0)

```
[wrote file progress.md, 3 lines]
```

**2027-01-01T02:07:16Z** (+0:04:35) **CMD** (exit 0)

```
[wrote file submission/code/identities.py, 99 lines]
```

**2027-01-01T02:07:17Z** (+0:04:36) **CMD** (exit 0)

```
./files/python -B submission/code/identities.py; date; tail -3 .tmp/spectra.out
```
→
```
Traceback (most recent call last):
  File "submission/code/identities.py", line 97, in <module>
    interactions()
  File "submission/code/identities.py", line 42, in interactions
    bits=[int(Z[i][b,b]<0) for i in range(1,5)]
          ^^^^^^^^^^^^^^^^
TypeError: int() argument must be a string, a bytes-like object or a real number, not 'BooleanTrue'
Thu Dec 31 21:07:17 EST 2026
2 positive absolute values [0.194590368415, 0.201467223396, 0.333122740503, 0.34468304687] half range 0.07504633923
3 positive absolute values [0.385194444791, 0.402215068397, 0.40531695313, 0.406733490871] half range 0.01076952304
0.36 [0.996379997991, -0.0708734832976, 0.911711198174]
```

**2027-01-01T02:07:28Z** (+0:04:47) **CMD** (exit 0)

```
sed -i 's/int(Z\[i\]\[b,b\]<0)/int(bool(Z[i][b,b]<0))/' submission/code/identities.py; ./files/python -B submission/code/identities.py; date
```
→
```
Pauli exchange, signed projected hops, cyclic compression and Green entry passed.
2 sites, 3 slices, every signed trace, squared sum and full trace passed.
3 sites, 2 slices, every signed trace, squared sum and full trace passed.
Thu Dec 31 21:07:28 EST 2026
```

**2027-01-01T02:07:37Z** (+0:04:56) **MSG**

> The independent operator checks now pass, including the fermion signs around the square, the singlet-mediated exchange, and the neutral trace identity. I’m checking the geometry for both mark conventions in the inputs and testing a choice of hopping scales that could increase the encoded energy splitting.

**2027-01-01T02:08:14Z** (+0:05:33) **CMD** (exit 0)

```
[wrote file submission/code/layout.py, 185 lines]
```

**2027-01-01T02:08:25Z** (+0:05:44) **CMD** (exit 0)

```
./files/python -B submission/code/layout.py | tee .tmp/layout.log; date
```
→
```
(729, 607, (162, 486), (24, 12), 64) 2x2, distance histogram {284: 4, 120: 12}
3 4 (1,) (36086, 34, 9, 120)
3 4 (-1,) (30016, 17, 9, 284)
3 4 (-1, 1, 1) (33860, 28, 9, 120)
4 3 (1,) (36574, 34, 8, 120)
4 3 (-1,) (30030, 17, 8, 284)
4 3 (-1, 1, 1) (34348, 28, 8, 120)
[… 18 lines omitted …]
    results=Counter(audit(rectangle(2,2,p,config),config)[-1] for p in product((-1,1),repeat=4))
                    ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
  File "submission/code/layout.py", line 160, in audit
    assert sorted(short_returns(g,B))==sorted(expected)
           ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
AssertionError
Thu Dec 31 21:08:25 EST 2026
```

**2027-01-01T02:08:48Z** (+0:06:07) **MSG**

> Both 729-bond layouts passed all 16 sign patterns on a two-by-two grid and the larger test cases. A shorter layout I tried had an extra 14-step return. I moved its crossing two rows and am testing that version separately. The original layouts remain available for the proof.

**2027-01-01T02:08:49Z** (+0:06:08) **CMD** (exit 0)

```
date; tail -7 .tmp/layout.log; tail -3 .tmp/spectra.out; ls -al submission; du -sh .; ls <path>
```
→
```
Thu Dec 31 21:08:49 EST 2026
(729, 607, (162, 486), (24, 12), 64) 2x2, distance histogram {284: 4, 120: 12}
3 4 (1,) (36086, 34, 9, 120)
3 4 (-1,) (30016, 17, 9, 284)
3 4 (-1, 1, 1) (33860, 28, 9, 120)
4 3 (1,) (36574, 34, 8, 120)
4 3 (-1,) (30030, 17, 8, 284)
[… 8 lines omitted …]
drwxr-xr-x 2 7 Dec 31 21:08 code
46M	.
Challenge.lean
comparator.json
lake-manifest.json
lakefile.toml
lean-toolchain
```

**2027-01-01T02:08:54Z** (+0:06:13) **CMD** (exit 0)

```
sed -i -e 's/short=(81,67/short=(81,69/' -e 's/12 if config==short/14 if config==short/' -e '/import sys/d' submission/code/layout.py
./files/python -B submission/code/layout.py > .tmp/layout.log; tail -8 .tmp/layout.log; date
```
→
```
4 3 (-1, 1, 1) (33708, 28, 8, 120)
(81, 69, (18, 54), (6, 4), 12) 2x2, distance histogram {30: 4, 14: 12}
3 4 (1,) (4184, 34, 9, 14)
3 4 (-1,) (3444, 17, 9, 30)
3 4 (-1, 1, 1) (3914, 28, 9, 14)
4 3 (1,) (4226, 34, 8, 14)
4 3 (-1,) (3436, 17, 8, 30)
4 3 (-1, 1, 1) (3956, 28, 8, 14)
Thu Dec 31 21:08:54 EST 2026
```

**2027-01-01T02:09:19Z** (+0:06:38) **CMD** (exit 0)

```
date; tail -4 .tmp/spectra.out; cat .tmp/papers/2611.26382.txt | sed -n '107,157p'; which latexmk; tectonic --version; cat <path> cat <path> | head -80
```
→
```
Thu Dec 31 21:09:19 EST 2026
2 positive absolute values [0.194590368415, 0.201467223396, 0.333122740503, 0.34468304687] half range 0.07504633923
3 positive absolute values [0.385194444791, 0.402215068397, 0.40531695313, 0.406733490871] half range 0.01076952304
0.36 [0.996379997991, -0.0708734832976, 0.911711198174]
0.3 [1.01832186421, -0.0322046509847, 0.941665056471]
satisfying q = q † , gα ≥ 0, and bars denote conjugation in the occupation basis. The orbital vectors uα , vα may be
complex, unnormalized, and nonorthogonal, and the channels need not commute. The orbital transition operator
[… 50 lines omitted …]
name = "Challenge"
[[lean_lib]]
name = "Solution"
leanprover/lean4:v4.35.0# source me: shared Lean env (read-only for agents/judges)
export LEAN_ENV=<path>
export ELAN_HOME=$LEAN_ENV/elan
export PATH=$LEAN_ENV/elan/toolchains/leanprover--lean4---v4.35.0/bin:$LEAN_ENV/bin:$PATH
```

**2027-01-01T02:09:57Z** (+0:07:16) **CMD** (exit 1)

```
date; tail -5 .tmp/spectra.out; python3 - [inline script, 2 lines]
ls ~/.cache/Tectonic 2>/dev/null || true; which biber
```
→
```
Thu Dec 31 21:09:57 EST 2026
2 positive absolute values [0.194590368415, 0.201467223396, 0.333122740503, 0.34468304687] half range 0.07504633923
3 positive absolute values [0.385194444791, 0.402215068397, 0.40531695313, 0.406733490871] half range 0.01076952304
0.36 [0.996379997991, -0.0708734832976, 0.911711198174]
0.3 [1.01832186421, -0.0322046509847, 0.941665056471]
0.25 [1.02220791276, -0.0148330965112, 0.959979003435]
None None
files
formats
indexes
manifests
redirects
urls
```

**2027-01-01T02:10:01Z** (+0:07:20) **MSG**

> The revised 81-bond layout passed the short-return checks. I also found a deterministic shortcut for the neutral reference. Working backwards through the subdivisions removes every original edge in the cut instance and leaves only computable singlet shifts, with a bound on the accumulated error.

**2027-01-01T02:10:08Z** (+0:07:27) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 2 lines]
```
First lines of `submission/NOTES.md` (2 lines):
```
- 21:04–21:10. A new exact Descartes-sign and rational-filter certificate verifies the ring contact and dark-threshold claims. All sites fail by more than 0.01072. Direct sector diagonalization with mpmath agrees on the 
```

**2027-01-01T02:11:31Z** (+0:08:50) **CMD** (exit 0)

```
[appended to file submission/proofs.tex, 62 lines]
```

**2027-01-01T02:11:37Z** (+0:08:56) **MSG**

> I’m writing the neutral estimator as a self-contained proof. The key counting problem selects one column from each pair in a rational matrix. I can specialize the recent mixing argument to that case and use an exactly computable determinant to start the estimate.

**2027-01-01T02:12:38Z** (+0:09:57) **CMD** (exit 0)

```
[appended to file submission/proofs.tex, 64 lines]
```

**2027-01-01T02:12:45Z** (+0:10:04) **MSG**

> The neutral estimator proof now covers mixing, finite-bit transitions, and the probability of selecting the desired columns. I’m adding the verifier’s soundness argument for arbitrary witnesses, including particle-number checks and simulation error.

**2027-01-01T02:13:05Z** (+0:10:24) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; time ./files/python -B -u submission/code/spectra.py > .tmp/spectra.out; cat .tmp/spectra.out
```
→
```
real	7m29.627s
r   closing    Q-min     D     d1-Q      d2-Q
12 1 [0.0117253120192, 0.399863404225, -0.0117253120192, -0.0117253120192]
24 1 [0.0, 0.43715080449, 0.00248741498415, 0.00248741498415]
24 0 [0.00882177532644, 0.44007973149, -0.00882177532644, -0.00297169637414]
28 .5 [3.94783422085e-6, 0.449036349406, -3.94783422085e-6, 0.00316167989868]
30 .5 [0.0, 0.45166391975, 0.000387695817567, 0.00315180941654]
[… 4 lines omitted …]
3 positive absolute values [0.385194444791, 0.402215068397, 0.40531695313, 0.406733490871] half range 0.01076952304
0.36 [0.996379997991, -0.0708734832976, 0.911711198174]
0.3 [1.01832186421, -0.0322046509847, 0.941665056471]
0.25 [1.02220791276, -0.0148330965112, 0.959979003435]
0.2 [1.01892442402, -0.00583529945518, 0.974282988999]
0.17 [1.01528600597, -0.00298337410594, 0.981298711088]
0.14 [1.01125963898, -0.00134793505852, 0.987219901106]
```

**2027-01-01T02:13:56Z** (+0:11:15) **CMD** (exit 0)

```
date; ls .tmp; wc -c submission/proofs.tex; if [ ! -d .tmp/cache ]; then mkdir -p .tmp/cache && cp -a "$HOME/.cache/Tectonic" .tmp/cache/; fi; tectonic --help | head -60
```
→
```
Thu Dec 31 21:13:53 EST 2026
layout.log
lst-cond-mat.stat-mech-2026-11-0.html
lst-cond-mat.stat-mech-2026-12-0.html
lst-cond-mat.str-el-2026-11-0.html
lst-cond-mat.str-el-2026-12-0.html
lst-cs.CC-2026-11-0.html
[… 44 lines omitted …]
                                        bibtex_first]
    -f, --format <path>                 The name of the "format" file used to initialize the TeX engine [default: latex]
    -w, --web-bundle <url>              Use this URL to find resource files instead of the default
        --color <when>                  Enable/disable colorful log output [default: auto]  [possible values: always,
                                        auto, never]
ARGS:
    <input>    The file to process, or "-" to process the standard input stream
```

**2027-01-01T02:14:02Z** (+0:11:21) **CMD** (exit 0)

```
{ cat submission/proofs.tex; printf '\\end{document}\n'; } > .tmp/draft.tex; export XDG_CACHE_HOME="$PWD/.tmp/cache" TEXMFVAR="$PWD/.tmp/texmf-var" TEXMFCONFIG="$PWD/.tmp/texmf-config" TEXMFCACHE="$PWD/.tmp/texmfcache"; tectonic -C --keep-l …
```
→
```
note: using only cached resource files
note: Running TeX ...
warning: draft.tex:197: Overfull \hbox (41.05309pt too wide) detected at line 197
note: Rerunning TeX because "draft.out" changed ...
warning: draft.tex:197: Overfull \hbox (41.05309pt too wide) detected at line 197
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
warning: Tectonic unable to generate PK font "cmbsy10.pfb" (dpi 600) on-the-fly
warning: Could not locate a virtual/physical font for TFM "cmbsy10".
warning: >> This font is mapped to a physical font "cmbsy10.pfb".
warning: >> Please check if kpathsea library can find this font: cmbsy10.pfb
note: Writing `.tmp/draft.log` (22.84 KiB)
error: Cannot proceed without .vf or "physical" font for PDF output...
Thu Dec 31 21:14:02 EST 2026
```

**2027-01-01T02:14:08Z** (+0:11:27) **MSG**

> The 42-digit six-site diagonalizations are complete. They confirm the sign and leading coefficient. At the smallest test value, the supplied double-precision calculation loses a few final digits. I’ll report the higher-precision numbers separately from the analytic error bounds.

**2027-01-01T02:14:12Z** (+0:11:31) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T02:14:14Z** (+0:11:33) **CMD** (exit 0)

```
{ cat submission/proofs.tex; printf '\\end{document}\n'; } > .tmp/draft.tex; export XDG_CACHE_HOME="$PWD/.tmp/cache" TEXMFVAR="$PWD/.tmp/texmf-var" TEXMFCONFIG="$PWD/.tmp/texmf-config" TEXMFCACHE="$PWD/.tmp/texmfcache"; tectonic -C --keep-l …
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "draft.out" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/draft.pdf` (120.67 KiB)
note: Writing `.tmp/draft.log` (22.77 KiB)
note: Skipped writing 3 intermediate files (use --keep-intermediates to keep them)
Thu Dec 31 21:14:14 EST 2026
```

**2027-01-01T02:15:36Z** (+0:12:55) **CMD** (exit 0)

```
[appended to file submission/proofs.tex, 129 lines]
```

**2027-01-01T02:15:40Z** (+0:12:59) **CMD** (exit 0)

```
{ cat submission/proofs.tex; printf '\\end{document}\n'; } > .tmp/draft.tex; export XDG_CACHE_HOME="$PWD/.tmp/cache" TEXMFVAR="$PWD/.tmp/texmf-var" TEXMFCONFIG="$PWD/.tmp/texmf-config" TEXMFCACHE="$PWD/.tmp/texmfcache"; tectonic -C --keep-l …
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "draft.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/draft.pdf` (147.67 KiB)
note: Writing `.tmp/draft.log` (23.05 KiB)
note: Skipped writing 3 intermediate files (use --keep-intermediates to keep them)
Thu Dec 31 21:15:40 EST 2026
```

**2027-01-01T02:15:43Z** (+0:13:02) **MSG**

> The orbital calculation gives a stronger gap bound by using the private dimer as the reference point in the variance estimate. That extra margin helps with repeated returns. I’m now bounding the coupling out of the orbital and tracking where each scalar shift enters the two sectors.

**2027-01-01T02:16:33Z** (+0:13:52) **CMD** (exit 0)

```
[appended to file submission/proofs.tex, 56 lines]
```

**2027-01-01T02:16:33Z** (+0:13:52) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T02:16:46Z** (+0:14:05) **MSG**

> The projected one-hole proof now gives a single isometry for the whole spin band, including simultaneous contact bounds. The next calculation keeps the full two-hop operator before approximating the private dimer, so processes involving three sites are included in the error estimate.

**2027-01-01T02:17:56Z** (+0:15:15) **MSG**

> The two-hop calculation shows why the private dimer approximation works. A single use of its outgoing link changes the particle count on the pair. Returning to the same subspace requires a second use, which makes the error quadratic in the small hopping amplitude.

**2027-01-01T02:18:24Z** (+0:15:43) **CMD** (exit 0)

```
[appended to file submission/proofs.tex, 43 lines]
```

**2027-01-01T02:19:02Z** (+0:16:21) **CMD** (exit 0)

```
[appended to file submission/proofs.tex, 53 lines]
```

**2027-01-01T02:19:05Z** (+0:16:24) **CMD** (exit 0)

```
{ cat submission/proofs.tex; printf '\\end{document}\n'; } > .tmp/draft.tex; export XDG_CACHE_HOME="$PWD/.tmp/cache" TEXMFVAR="$PWD/.tmp/texmf-var" TEXMFCONFIG="$PWD/.tmp/texmf-config" TEXMFCACHE="$PWD/.tmp/texmfcache"; tectonic -C --keep-l …
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "draft.toc" changed ...
note: Rerunning TeX because "draft.toc" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/draft.log` (23.08 KiB)
note: Writing `.tmp/draft.pdf` (179.82 KiB)
note: Skipped writing 3 intermediate files (use --keep-intermediates to keep them)
Thu Dec 31 21:19:05 EST 2026
```

**2027-01-01T02:19:22Z** (+0:16:41) **MSG**

> The two band calculations give the proposed energy difference, including the private-dimer shift. The revised hierarchy gives a signal of \(x^{20}\) with a relative error bounded by a polynomial in the site count times \(x^2\). I’m checking the rational output and whether a second hole could lower the cost per charge on these instances.

**2027-01-01T02:20:18Z** (+0:17:37) **CMD** (exit 0)

```
[appended to file submission/proofs.tex, 60 lines]
```

**2027-01-01T02:20:21Z** (+0:17:40) **CMD** (exit 0)

```
{ cat submission/proofs.tex; printf '\\end{document}\n'; } > .tmp/draft.tex; export XDG_CACHE_HOME="$PWD/.tmp/cache" TEXMFVAR="$PWD/.tmp/texmf-var" TEXMFCONFIG="$PWD/.tmp/texmf-config" TEXMFCACHE="$PWD/.tmp/texmfcache"; tectonic -C --keep-l …
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "draft.toc" changed ...
note: Rerunning TeX because "draft.toc" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/draft.pdf` (197.52 KiB)
note: Writing `.tmp/draft.log` (23.09 KiB)
note: Skipped writing 3 intermediate files (use --keep-intermediates to keep them)
Thu Dec 31 21:20:21 EST 2026
```

**2027-01-01T02:20:24Z** (+0:17:43) **CMD** (exit 0)

```
pdfinfo .tmp/draft.pdf | head -18; grep -E 'LaTeX Warning|Overfull|undefined' .tmp/draft.log | head -50; date; wc -wl submission/proofs.tex
```
→
```
Creator:         LaTeX with hyperref
Producer:        xdvipdfmx (0.1)
CreationDate:    Thu Dec 31 21:20:18 2026 EST
Custom Metadata: no
Metadata Stream: no
Tagged:          no
UserProperties:  no
[… 16 lines omitted …]
LaTeX Warning: Citation `Yang' on page 5 undefined on input line 159.
LaTeX Warning: Citation `Ray' on page 5 undefined on input line 159.
LaTeX Warning: Citation `CL' on page 5 undefined on input line 159.
LaTeX Warning: There were undefined references.
Thu Dec 31 21:20:24 EST 2026
  660  9918 submission/proofs.tex
[1 line(s) removed]
```

**2027-01-01T02:20:48Z** (+0:18:07) **MSG**

> I’ve proved that on the constructed instances, two or more holes cost strictly more per charge than one. The proof uses the scalar orbital gap and the fact that two holes cannot occupy the same site. It also lets the reduction fill out a complete even-sided square with small positive hoppings on every edge.

**2027-01-01T02:21:15Z** (+0:18:34) **WEB** search: "Hubbard" "one hole" QMA-complete square charge gap | "Hubbard" canonical QMA hardness half filled square grid 2026 | "QMA" Hubbard "charge gap" complexity removal energy bipartite | sign problem 2026 Hubbard Kramers QMA arxiv repulsive hole

**2027-01-01T02:21:20Z** (+0:18:39) **WEB** search: QMA completeness Hubbard canonical fermion removal energy | Kramers symmetry Hubbard sign problem doping quantum complexity | QMA hardness Hubbard model 2026

**2027-01-01T02:21:28Z** (+0:18:47) **WEB** GitHub search: "Hubbard" "QMA-hard"

**2027-01-01T02:21:31Z** (+0:18:50) **WEB** GitHub search: "one-hole" "QMA"

**2027-01-01T02:21:32Z** (+0:18:51) **WEB** GitHub search: "Hubbard" "Kramers" "FPRAS"

**2027-01-01T02:21:38Z** (+0:18:57) **WEB** GitHub search: "Hubbard" "QMA" "half-filling"

**2027-01-01T02:21:40Z** (+0:18:59) **WEB** GitHub search: "Hubbard" "QMA" "repulsive"

**2027-01-01T02:21:45Z** (+0:19:04) **WEB** GitHub search: "Nagaoka" "QMA"

**2027-01-01T02:21:51Z** (+0:19:10) **WEB** open https://harvest.aps.org/v2/journals/articles/10.1103/PRXQuantum.3.020322/fulltext

**2027-01-01T02:21:58Z** (+0:19:17) **WEB** find in page: Theorem 2

**2027-01-01T02:22:29Z** (+0:19:48) **MSG**

> The closest field-free theorem I’ve checked so far is O’Gorman and coauthors’ Theorem 2. It treats an absolute half-filled energy on a general graph. The December chain result uses site-dependent magnetic fields. I’m extending the repository and recent-paper searches while keeping the search terms short.

**2027-01-01T02:23:46Z** (+0:21:05) **CMD** (exit 0)

```
[appended to file submission/proofs.tex, 36 lines]
```

**2027-01-01T02:24:00Z** (+0:21:19) **MSG**

> The expanded November–December screen covered 17,676 distinct arXiv titles across 12 categories. It flagged a late-December result on unweighted two-local Hamiltonians, which I’m checking for overlap.

**2027-01-01T02:24:18Z** (+0:21:37) **CMD** (exit 0)

```
[appended to file submission/proofs.tex, 21 lines]
```

**2027-01-01T02:24:24Z** (+0:21:43) **WEB** open https://arxiv.org/pdf/2612.45598

**2027-01-01T02:24:36Z** (+0:21:55) **CMD** (exit 0)

```
date; ./files/python - [inline script, 9 lines]
wc -l .tmp/screened.tsv; head -16 .tmp/recent.json; grep -n 'Theorem 1\|Theorem 2\|Theorem 7\|Theorem 5\|half.fill' .tmp/papers/w.txt | head -30
```
→
```
Thu Dec 31 21:24:36 EST 2026
arxiv1 ['2103.08215', '1503.07083', '1411.6614', '1311.3297', '0712.0483', '0704.3142']
hxroot 302437 <!DOCTYPE html><html lang="en"><head><meta charSet="utf-8"/><meta name="viewport" content="width=device-width, initial-scale=1"/><link rel="stylesheet" crossorigin="anonymous" href="/_next/static/css/CKnpcz …
hxhub 2497963 <!DOCTYPE html><html lang="en"><head><meta charSet="utf-8"/><meta name="viewport" content="width=device-width, initial-scale=1"/><link rel="stylesheet" crossorigin="anonymous" href="/_next/static/css/CKnpcz …
crossref [['The Bose-Hubbard Model is QMA-complete'], ['Fast amplification of QMA'], ['QMA vs QCMA and Pseudorandomness'], ['QMA-complete problems'], ['Total functions in QMA'], ['QMA with Subset State Witnesses']]
154 .tmp/screened.tsv
{
[… 33 lines omitted …]
1551:and GLH, using a classical description.8 The requirement for               results for fermionic Hamiltonians beyond the half-filled Mott
1907:Local Hamiltonian problem is NP-complete, see Theorem 10.
2058:  To prove Theorem 1, we require the following lemma that unifies the ideas of Lemma 8 and Lemma 2.
2132:   The proof of Theorem 1 now follows directly from Lemma 9 by taking Rσ,µ to be the subset used to define the state |R̂σ,µ ⟩ in
2806:Theorem 10. The Gauss Local Hamiltonian problem is NP-complete.
2930:  We provide the details supporting Theorem 6; the local-field case (Theorem 7) follows an identical argument once the
2941:   At half-filling in the singly-occupied subspace L− := j span{|10⟩j , |01⟩j }, we define the local isometry Jj : C2 → C4 by
```

**2027-01-01T02:24:41Z** (+0:22:00) **CMD** (exit 0)

```
./files/python - [inline script, 7 lines]
date
```
→
```
.tmp/screen/hxhub > Skip to main content HEXAGON beta Submit Guidelines About Who we are Sign in Browse Search results Browse the Hexagon catalog. Search Hexagon ⌕ Search Advanced search Matching works 57 works Order Bes …
hits 50
more ['/search?advanced=1', '/search?q=Hubbard&amp;per_page=50&amp;sort=newest', '/search?q=Hubbard&amp;per_page=10', '/search?q=Hubbard&amp;per_page=100', '/search?q=Hubbard&amp;cursor=m1000.eyJ2IjoxLCJzb3J0RGF0ZSI6IjIw …
.tmp/screen/hxroot > Skip to main content HEXAGON beta Submit Guidelines About Who we are Sign in Hexagon is a repository for the preservation, dissemination, study, and evaluation of research-level works in the mathemat …
hits 1
more ['/search?advanced=1', '/search?advanced=1']
.tmp/screen/hxqma > Skip to main content HEXAGON beta Submit Guidelines About Who we are Sign in Browse Search results Browse the Hexagon catalog. Search Hexagon ⌕ Search Advanced search Matching works 10 works Order Bes …
hits 10
more ['/search?advanced=1', '/search?q=QMA&amp;per_page=50&amp;sort=newest', '/search?q=QMA&amp;per_page=10', '/search?q=QMA&amp;per_page=100']
Thu Dec 31 21:24:41 EST 2026
```

**2027-01-01T02:24:48Z** (+0:22:07) **CMD** (exit 0)

```
./files/python -B - [inline script, 17 lines]
date
```
→
```
hxhub > Skip to main content HEXAGON beta Submit Guidelines About Who we are Sign in Browse Search results Browse the Hexagon catalog. Search Hexagon ⌕ Search Advanced search Matching works 57 works Order Best match Newe …
2612.11052 v 1 math-ph — Mathematical Physics Light Doping Splits the Hubbard Model into Hole-Poor and Hole-Rich Phases at Every Fixed Strong Repulsion U
2612.11615 v 1 math-ph — Mathematical Physics d d d -Wave Berezinskii–Kosterlitz–Thouless Order and Superfluid Stiffness in Purely Repulsive Plaquette Hubbard Models
2612.09761 v 1 math-ph — Mathematical Physics Strong Enough Repulsion Gathers Any Fixed Number of Holes in the Hubbard Model into One Connected Ferromagnetic Region
2612.10813 v 1 math-ph — Mathematical Physics Strong Enough Repulsion Makes Large Drops of Holes Round in the Square and Cubic Hubbard Models
[… 64 lines omitted …]
2612.08674 v 1 cs.CC — Computational Complexity A transverse field makes the StoqMA phase of symmetric two-qubit interactions QMA-complete
2612.06351 v 1 quant-ph — Quantum Physics QMA-completeness of unweighted Quantum Max-Cut
2612.08451 v 2 quant-ph — Quantum Physics Reusable Non-Interactive Classical Verification of QMA from LWE
2612.08068 v 1 cs.CC — Computational Complexity Pure unweighted PXP ground-energy estimation is StoqMA-complete
2612.03011 v 3 quant-ph — Quantum Physics Classical Verification of Quantum Computation in the Quantum Random Oracle Model
2612.05342 v 1 cs.CC — Computational Complexity Locality-Preserving Quantum Gap Amplification with Spectral Soundness
Thu Dec 31 21:24:48 EST 2026
[2 line(s) removed]
```

**2027-01-01T02:25:31Z** (+0:22:50) **CMD** (exit 0)

```
[appended to file submission/proofs.tex, 44 lines]
```

**2027-01-01T02:26:15Z** (+0:23:34) **CMD** (exit 0)

```
[appended to file submission/proofs.tex, 29 lines]
```

**2027-01-01T02:26:20Z** (+0:23:39) **CMD** (exit 0)

```
{ cat submission/proofs.tex; printf '\\end{document}\n'; } > .tmp/draft.tex; export XDG_CACHE_HOME="$PWD/.tmp/cache" TEXMFVAR="$PWD/.tmp/texmf-var" TEXMFCONFIG="$PWD/.tmp/texmf-config" TEXMFCACHE="$PWD/.tmp/texmfcache"; tectonic -C --keep-l …
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "draft.out" changed ...
note: Rerunning TeX because "draft.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/draft.log` (23.19 KiB)
note: Writing `.tmp/draft.pdf` (235.41 KiB)
note: Skipped writing 3 intermediate files (use --keep-intermediates to keep them)
Thu Dec 31 21:26:20 EST 2026
```

**2027-01-01T02:26:23Z** (+0:23:42) **MSG**

> I repaired the size bound for the isolated array without changing its hoppings. Counting the ways a doublon can be created and healed gives a linear bound in the path length. That removes the growing error in the original estimate and keeps the spectator doublet isolated for every array size.

**2027-01-01T02:28:03Z** (+0:25:22) **MSG**

> I found a promising strengthening. Replacing each site by a three-site chain could keep a positive fraction of the hoppings at constant strength and move the decision threshold away from the atomic limit. I’ll check the chain’s exact spin sectors, the sign of the induced exchange, and the threshold calculation before including it.

**2027-01-01T02:28:57Z** (+0:26:16) **MSG**

> The three-site calculation has the signs needed for the reduction. The neutral chain carries spin \(1/2\), the chain with one missing electron is a singlet, and the exchange between neutral chains is strictly antiferromagnetic. I’m working through the full error budget for a fixed rational removal threshold.

**2027-01-01T02:30:04Z** (+0:27:23) **CMD** (exit 0)

```
[appended to file .tmp/trimer.tex, 83 lines]
```

**2027-01-01T02:30:10Z** (+0:27:29) **MSG**

> The exchange sign has an analytic proof using the order of fermion modes on a path. I also have explicit uniform lower bounds on the three-site excitation gap and the endpoint matrix element. These bounds keep the reduction polynomial when the internal hopping is tuned.

**2027-01-01T02:31:15Z** (+0:28:34) **CMD** (exit 0)

```
[appended to file .tmp/trimer.tex, 77 lines]
```

**2027-01-01T02:31:20Z** (+0:28:39) **CMD** (exit 0)

```
./files/python -B - [inline script, 4 lines]
{ cat submission/proofs.tex; printf '\\end{document}\n'; } > .tmp/draft.tex; export XDG_CACHE_HOME="$PWD/.tmp/cache" TEXMFVAR="$PWD/.tmp/texmf-var" TEXMFCONFIG="$PWD/.tmp/texmf-config" TEXMFCACHE="$PWD/.tmp/texmfcache"; tectonic -C --keep-l …
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "draft.out" changed ...
note: Rerunning TeX because "draft.toc" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/draft.log` (23.22 KiB)
note: Writing `.tmp/draft.pdf` (270.38 KiB)
note: Skipped writing 3 intermediate files (use --keep-intermediates to keep them)
Thu Dec 31 21:31:20 EST 2026
```

**2027-01-01T02:31:23Z** (+0:28:42) **MSG**

> The fixed-threshold proof is now in the draft. It covers every fixed rational threshold from \(9/20\) up to, but excluding, \(1/2\). I’ll independently calculate the chain coefficients and check the calibration numerically, including the virtual states where the vacancy has moved to the neighboring chain.

**2027-01-01T02:31:28Z** (+0:28:47) **CMD** (exit 0)

```
date; grep -inn 'Theorem 1\|Corollary 1\|Theorem 2\|Theorem 3' .tmp/papers/kim.txt | head; grep -n 'Theorem 1' .tmp/papers/bob.txt | head; grep 'arXiv:' .tmp/papers/{2611.10039,2611.26382,2612.19847,2610.06724}.txt | head -1; head -25 .tmp/ …
```
→
```
Thu Dec 31 21:31:28 EST 2026
139:Theorem 1 The Hamiltonian in Eq. (1) on a graph G
158:lem where every vertex has a distinct label. Hence, for          Theorem 1 ensures Nagaoka ferromagnetism for all reg-
279:Theorem 1. This extends Nagaoka’s theorem to the 2D
.tmp/papers/2611.10039.txt:arXiv:2611.10039v1 [cs.DS] 5 Nov 2026
                                                 Efficient classical simulation of Fermi-Hubbard models
                                                                  with Kramers symmetry
[… 43 lines omitted …]
is the potential term representing on-site Coulomb repulsion         model [21, 22]. This mapping uses a well-known result of Liu
with interaction strength U > 0. See Section A 3 for details         et al. [75] showing that fermionic occupation numbers at a site
on fermionic operators.                                              can encode a logical qubit. More specific mathematical details
   At half-filling, the number of electrons equals the number        can be found in Section I.
of lattice sites. In the Mott insulating phase the interaction          We summarise the implications of the duality mapping as
strength U dominates the hopping amplitude t, leading to a           follows.
regime where electron mobility is suppressed due to strong
```

**2027-01-01T02:32:04Z** (+0:29:23) **CMD** (exit 0)

```
[appended to file submission/proofs.tex, 42 lines]
```

**2027-01-01T02:32:38Z** (+0:29:57) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T02:32:47Z** (+0:30:06) **CMD** (exit 0)

```
export XDG_CACHE_HOME="$PWD/.tmp/cache" TEXMFVAR="$PWD/.tmp/texmf-var" TEXMFCONFIG="$PWD/.tmp/texmf-config" TEXMFCACHE="$PWD/.tmp/texmfcache"; tectonic -C --keep-logs -o .tmp submission/proofs.tex >.tmp/tect.out 2>&1 && cp .tmp/proofs.pdf s …
```
→
```
note: using only cached resource files
note: Running TeX ...
warning: proofs.tex:1006: Underfull \hbox (badness 1082) in paragraph at lines 1005--1006
note: Rerunning TeX because "proofs.out" changed ...
warning: proofs.tex:1006: Underfull \hbox (badness 1082) in paragraph at lines 1005--1006
note: Rerunning TeX because "proofs.toc" changed ...
warning: proofs.tex:1006: Underfull \hbox (badness 1082) in paragraph at lines 1005--1006
[… 14 lines omitted …]
Form:            none
JavaScript:      no
Pages:           35
Encrypted:       no
Page size:       612 x 792 pts (letter)
Page rot:        0
Thu Dec 31 21:32:47 EST 2026
```

**2027-01-01T02:32:59Z** (+0:30:18) **MSG**

> The proof draft builds as a 35-page PDF. I’m testing the three-site extension against explicit six-site matrices and preparing an executable version of the spin subdivision and threshold calculation so the construction can be checked independently.

**2027-01-01T02:33:24Z** (+0:30:43) **CMD** (exit 0)

```
[wrote file submission/code/trimers.py, 119 lines]
```

**2027-01-01T02:33:25Z** (+0:30:44) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; ./files/python -B submission/code/trimers.py | tee .tmp/trimers.out; date
```
→
```
s Delta alpha J_c c c23 gamma
0.015625 0.4786386516 0.4497245493 1.777345681 -1.000487087 -43.08488856 10.86239349
0.03125 0.4587560288 0.4662658215 1.776072451 -1.001933916 -14.55666566 9.394341851
0.04166666667 0.4463217276 0.4771213998 1.774788253 -1.003411208 -9.782161907 8.561916153
0.0358995933 0.453125 0.4711319538 1.775540138 -1.002544035 -11.96609398 9.0094911
0.0625 0.4233961337 0.4982231575 1.771317768 -1.007499937 -5.937110421 7.186887534
All four orientations checked at each s.
Thu Dec 31 21:33:25 EST 2026
```

**2027-01-01T02:33:54Z** (+0:31:13) **MSG**

> The six-site matrix checks passed for all four choices of chain endpoints. They reproduce the same exchange and charge-sector scalars in each orientation. For a boundary of \(29/64\), the isolated chain reaches that cost near an internal hopping of 0.0358996. The reduction then corrects for the weak links.

**2027-01-01T02:33:55Z** (+0:31:14) **CMD** (exit 0)

```
date; ./files/python -B -m venv --system-site-packages .tmp/tools && .tmp/tools/bin/python -m pip --disable-pip-version-check --no-cache-dir install gmpy2
```
→
```
Thu Dec 31 21:33:50 EST 2026
Collecting gmpy2
  Downloading gmpy2-2.3.2-cp312-cp312-manylinux2014_x86_64.manylinux_2_17_x86_64.manylinux_2_28_x86_64.whl.metadata (2.7 kB)
Downloading gmpy2-2.3.2-cp312-cp312-manylinux2014_x86_64.manylinux_2_17_x86_64.manylinux_2_28_x86_64.whl (1.8 MB)
   ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━ 1.8/1.8 MB 49.4 MB/s eta 0:00:00
Installing collected packages: gmpy2
Successfully installed gmpy2-2.3.2
```

**2027-01-01T02:34:07Z** (+0:31:26) **CMD** (exit 0)

```
.tmp/tools/bin/python -B - [inline script, 6 lines]
date; du -sh .tmp/tools
```
→
```
916 929 580 6 2
Thu Dec 31 21:34:07 EST 2026
15M	.tmp/tools
```

**2027-01-01T02:35:09Z** (+0:32:28) **CMD** (exit 0)

```
[wrote file submission/code/compile_grid.py, 284 lines]
```

**2027-01-01T02:35:11Z** (+0:32:30) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1; time .tmp/tools/bin/python -B submission/code/compile_grid.py | tee .tmp/compile.out; date
```
→
```
vertices, marks, crossings, separation: (916, 6, 2, 14)
edge count, subdivision exponents, x exponent: 929 [39, 121, 367, 1105] 3560
denominator exponent: 128160 gap numerator bits: 53696
output SHA256: 4010cc970867efaf2c97a9590cc7ed7abd50526a1a721411f0daf128dfdbe032
real	0m1.422s
Thu Dec 31 21:35:11 EST 2026
```

**2027-01-01T02:35:21Z** (+0:32:40) **CMD** (exit 0)

```
time ./files/python -B submission/code/compile_grid.py > .tmp/out_base; diff -u .tmp/compile.out .tmp/out_base; date
```
→
```
real	0m4.112s
Thu Dec 31 21:35:21 EST 2026
```

**2027-01-01T02:35:22Z** (+0:32:41) **MSG**

> The executable reduction produced a 916-site instance from a four-spin example. It verified the hopping intervals, anchor masses, row bound, and threshold budget using integer arithmetic. I’m rerunning it with the supplied Python environment to check that the output is identical without the optional arithmetic accelerator.

**2027-01-01T02:35:29Z** (+0:32:48) **CMD** (exit 0)

```
ls -la <path> cp -a <path> .tmp/leanwork; source <path> cd .tmp/leanwork; lean --version; cat Challenge.lean | head -50; cat lakefile.toml; lake env lean --version; date
```
→
```
total 57
drwxr-xr-x  2 7 Nov  3 21:57 .
drwxr-xr-x 11 11 Nov 26 23:26 ..
-rw-r--r--  1 332 Nov  3 21:49 Challenge.lean
-rw-r--r--  1 211 Nov  3 21:49 comparator.json
-rw-r--r--  1 3378 Nov  3 21:57 lake-manifest.json
-rw-r--r--  1 321 Nov  3 21:49 lakefile.toml
[… 13 lines omitted …]
path = "<path>"
[[lean_lib]]
name = "Challenge"
[[lean_lib]]
name = "Solution"
Lean (version 4.35.0, x86_64-unknown-linux-gnu, commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc, Release)
Thu Dec 31 21:35:29 EST 2026
```

**2027-01-01T02:35:48Z** (+0:33:07) **CMD** (exit 0)

```
source <path> cd .tmp/leanwork; lake env printenv LEAN_PATH > LEANPATH; wc -c LEANPATH; head -c 700 LEANPATH; date
```
→
```
924 LEANPATH
<path> Dec 31 21:35:48 EST 2026
```

**2027-01-01T02:35:53Z** (+0:33:12) **CMD** (exit 0)

```
mkdir -p submission/lean; cat .tmp/leanwork/LEANPATH; date
```
→
```
<path>
Thu Dec 31 21:35:53 EST 2026
```

**2027-01-01T02:36:16Z** (+0:33:35) **CMD** (exit 0)

```
[wrote file submission/lean/Contacts.lean, 65 lines]
```

**2027-01-01T02:36:19Z** (+0:33:38) **CMD** (exit 0)

```
source <path> export LEAN_NUM_THREADS=3 LEAN_PATH=$(cat .tmp/leanwork/LEANPATH); time lean -j 3 submission/lean/Contacts.lean >.tmp/Contacts.out 2>&1; code=$?; head -60 .tmp/Contacts.out; date; exit $code
```
→
```
real	0m2.422s
'Contacts.compressed_cycle' does not depend on any axioms
'Contacts.opposite_ends' does not depend on any axioms
'Contacts.common_end' does not depend on any axioms
Thu Dec 31 21:36:19 EST 2026
```

**2027-01-01T02:36:24Z** (+0:33:43) **MSG**

> The standard Python run produced the same instance hash. Lean also checked the cyclic exchange and both singlet-mediated exchange signs without additional axioms. I’ll add a separate formal check of the walk cancellation that underlies the forest argument.

**2027-01-01T02:36:48Z** (+0:34:07) **CMD** (exit 0)

```
[wrote file submission/lean/Transport.lean, 68 lines]
```

**2027-01-01T02:36:51Z** (+0:34:10) **CMD** (exit 0)

```
source <path> export LEAN_NUM_THREADS=3 LEAN_PATH=$(cat .tmp/leanwork/LEANPATH); time lean -j 3 submission/lean/Transport.lean >.tmp/Transport.out 2>&1; code=$?; head -60 .tmp/Transport.out; date; exit $code
```
→
```
real	0m3.000s
'Transport.equal_routes' depends on axioms: [propext]
'Transport.closed' depends on axioms: [propext]
Thu Dec 31 21:36:51 EST 2026
```

**2027-01-01T02:37:42Z** (+0:35:01) **MSG**

> Lean verified that any two walks with the same endpoints in a rooted forest give the same transport, even for noncommuting labels. I’ve also found a way to handle the original triangle-strip test for odd lengths by binding the private spin into a singlet with one extra site.

**2027-01-01T02:38:39Z** (+0:35:58) **CMD** (exit 0)

```
[wrote file .tmp/strip.tex, 53 lines]
```

**2027-01-01T02:38:44Z** (+0:36:03) **CMD** (exit 0)

```
./files/python -B - [inline script, 4 lines]
export XDG_CACHE_HOME="$PWD/.tmp/cache" TEXMFVAR="$PWD/.tmp/texmf-var" TEXMFCONFIG="$PWD/.tmp/texmf-config" TEXMFCACHE="$PWD/.tmp/texmfcache"; tectonic -C --keep-logs -o .tmp submission/proofs.tex >.tmp/tect.out 2>&1 && cp .tmp/proofs.pdf s …
```
→
```
note: using only cached resource files
note: Running TeX ...
warning: proofs.tex:1060: Underfull \hbox (badness 1082) in paragraph at lines 1059--1060
note: Rerunning TeX because "proofs.out" changed ...
warning: proofs.tex:1060: Underfull \hbox (badness 1082) in paragraph at lines 1059--1060
note: Rerunning TeX because "proofs.toc" changed ...
warning: proofs.tex:1060: Underfull \hbox (badness 1082) in paragraph at lines 1059--1060
[… 14 lines omitted …]
Form:            none
JavaScript:      no
Pages:           38
Encrypted:       no
Page size:       612 x 792 pts (letter)
Page rot:        0
Thu Dec 31 21:38:44 EST 2026
```

**2027-01-01T02:38:49Z** (+0:36:08) **MSG**

> The draft now includes the triangle-strip construction for both parities. Its geometry uses a staircase of spin sites. A singlet on the unused corner of each step mediates the distance-two exchange, and the odd-length case removes the spectator spin at the root.

**2027-01-01T02:38:53Z** (+0:36:12) **WEB** find in page https://arxiv.org/pdf/2612.45598: Hubbard

**2027-01-01T02:38:57Z** (+0:36:16) **WEB** search: "Fermi-Hubbard" QMA doped "bipartite" hardness | "Hubbard" "QMA-completeness" square lattice no magnetic fields | QMA-complete Hubbard quantum Hamiltonian complexity charge gap 2026 December

**2027-01-01T02:40:10Z** (+0:37:29) **MSG**

> I’m testing a second spin subdivision that could improve the dependence on the source promise gap. It treats each wire’s interior as one fixed spin chain. The simpler recursive subdivision remains the executable version and already supplies the deterministic reduction.

**2027-01-01T02:40:41Z** (+0:38:00) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T02:40:41Z** (+0:38:00) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T02:40:43Z** (+0:38:02) **CMD** (exit 0)

```
grep -oE '.{0,10}N\^[468].{0,18}' submission/proofs.tex; time ./files/python -B submission/code/compile_grid.py | tee .tmp/compile2.out; date
```
→
```
st $2^{16}N^6 x^{2m_*-u_*}$ in
7$. Thus $N^6 x^{2m_*-u_*}\le N
\le 2^{20}N^4 x^{2a_*},
le 2^{30} N^4 x^6,\qquad k=0,1.
st $2^{31}N^4x^6$. The total is
x^4+2^{31}N^4x^6)$. Together wi
ow $2^{36}N^4x^6$. The gap abov
[… 5 lines omitted …]
ed $2^{42}N^4 x^2$ suffices bef
vertices, marks, crossings, separation: (916, 6, 2, 14)
edge count, subdivision exponents, x exponent: 929 [39, 121, 367, 1105] 1752
denominator exponent: 63072 gap numerator bits: 24768
output SHA256: 9343f7b75dc7e1e41ae280d299fa74aa6f0b5dc03eca2ea3e01b0f29d995fa27
real	0m2.023s
Thu Dec 31 21:40:43 EST 2026
```

**2027-01-01T02:41:46Z** (+0:39:05) **MSG**

> I can tighten the size dependence by counting which virtual charge states a hop can reach. For a fixed doublon location, only the incident bonds can create it. This gives a linear operator bound and lets the orbital estimate use the part of the perturbation that actually leaves the low band.

**2027-01-01T02:41:46Z** (+0:39:05) **CMD** (exit 0)

```
cp submission/proofs.tex .tmp/baseproof.tex; cp submission/code/compile_grid.py .tmp/basecompile.py; date
```
→
```
Thu Dec 31 21:41:46 EST 2026
```

**2027-01-01T02:42:35Z** (+0:39:54) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T02:42:35Z** (+0:39:54) **CMD** (exit 0)

```
./files/python -B - [inline script, 6 lines]
```

**2027-01-01T02:42:35Z** (+0:39:54) **CMD** (exit 0)

```
./files/python -B - [inline script, 6 lines]
```

**2027-01-01T02:42:35Z** (+0:39:54) **CMD** (exit 0)

```
./files/python -B - [inline script, 6 lines]
```

**2027-01-01T02:42:36Z** (+0:39:55) **CMD** (exit 0)

```
./files/python -B - [inline script, 6 lines]
```

**2027-01-01T02:42:36Z** (+0:39:55) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T02:42:36Z** (+0:39:55) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T02:42:42Z** (+0:40:01) **CMD** (exit 0)

```
./files/python -B submission/code/compile_grid.py | tee .tmp/compile-final.out; export XDG_CACHE_HOME="$PWD/.tmp/cache" TEXMFVAR="$PWD/.tmp/texmf-var" TEXMFCONFIG="$PWD/.tmp/texmf-config" TEXMFCACHE="$PWD/.tmp/texmfcache"; tectonic -C --kee …
```
→
```
vertices, marks, crossings, separation: (916, 6, 2, 14)
edge count, subdivision exponents, x exponent: 929 [39, 121, 367, 1105] 1742
denominator exponent: 62712 gap numerator bits: 24608
output SHA256: 7088dd04ab33386ab09a51284cb4d2a64d3576f2fd2c1062915782cb497f0db9
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "proofs.aux" changed ...
[… 13 lines omitted …]
Form:            none
JavaScript:      no
Pages:           38
Encrypted:       no
Page size:       612 x 792 pts (letter)
Page rot:        0
Thu Dec 31 21:42:42 EST 2026
```

**2027-01-01T02:44:50Z** (+0:42:09) **CMD** (exit 0)

```
date; ls -lah submission/; ls -lah submission/code; grep -n 'eq:leak\|D_c=B_c\|x\\le 2\^\|^\\section' submission/proofs.tex; tail -20 .tmp/compile-final.out
```
→
```
Thu Dec 31 21:44:50 EST 2026
total 462K
drwxr-xr-x 4 7 Dec 31 21:35 .
drwxr-xr-x 8 11 Dec 31 21:06 ..
-rw-r--r-- 1 3.7K Dec 31 21:28 NOTES.md
drwxr-xr-x 2 10 Dec 31 21:35 code
drwxr-xr-x 2 4 Dec 31 21:36 lean
[… 27 lines omitted …]
890:\section{Six sites and many contacts with one hole}\label{sec:six}
962:\section{A band simulation and the triangle-strip test}\label{sec:strip}
1016:\section{What fails on the four-site ring}\label{sec:ring}
vertices, marks, crossings, separation: (916, 6, 2, 14)
edge count, subdivision exponents, x exponent: 929 [39, 121, 367, 1105] 1742
denominator exponent: 62712 gap numerator bits: 24608
output SHA256: 7088dd04ab33386ab09a51284cb4d2a64d3576f2fd2c1062915782cb497f0db9
```

**2027-01-01T02:44:57Z** (+0:42:16) **MSG**

> The revised estimates now give an error proportional to \(N^2x^2\) in units of the encoded spin energy. I’ll check that bound in both constructions and work on reducing the loss of precision in the spin subdivision.

**2027-01-01T02:45:45Z** (+0:43:04) **MSG**

> I found a simpler way to reduce the loss from subdivision. Each old spin can keep an even number of auxiliary spins on each arm, leaving one spin doublet per old vertex. A single weak marked bond between neighboring blocks then carries the desired exchange at first order. I’ll prove the signs and bound the error when all the blocks interact.

**2027-01-01T02:46:45Z** (+0:44:04) **CMD** (exit 0)

```
[wrote file .tmp/star.tex, 62 lines]
```

**2027-01-01T02:46:49Z** (+0:44:08) **CMD** (exit 0)

```
./files/python -B - [inline script, 5 lines]
export XDG_CACHE_HOME="$PWD/.tmp/cache" TEXMFVAR="$PWD/.tmp/texmf-var" TEXMFCONFIG="$PWD/.tmp/texmf-config" TEXMFCACHE="$PWD/.tmp/texmfcache"; tectonic -C --keep-logs -o .tmp submission/proofs.tex >.tmp/tect.out 2>&1 && cp .tmp/proofs.pdf s …
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "proofs.out" changed ...
note: Rerunning TeX because "proofs.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/proofs.log` (22.45 KiB)
note: Writing `.tmp/proofs.pdf` (318.81 KiB)
[… 9 lines omitted …]
Form:            none
JavaScript:      no
Pages:           40
Encrypted:       no
Page size:       612 x 792 pts (letter)
Page rot:        0
Thu Dec 31 21:46:49 EST 2026
```

**2027-01-01T02:46:58Z** (+0:44:17) **MSG**

> The star construction gives a spin promise of at least \(c_L\eta^2/m\), where \(\eta\) is the normalized source gap and \(m\) counts the old bonds. The exponent is independent of wire length. The constant can be extremely small, so I’m keeping the recursive rational construction as the reproducible implementation.

**2027-01-01T02:49:47Z** (+0:47:06) **MSG**

> I’m testing a larger signal for square source grids. At this scale, moving the hole shifts the spin labels along its path and changes the virtual exchange energy. That contribution can exceed the error budget, so I’ll calculate its scalar part explicitly and bound any coupling it leaves to the logical spins.

**2027-01-01T02:50:44Z** (+0:48:03) **CMD** (exit 0)

```
[wrote file .tmp/sharp.tex, 73 lines]
```

**2027-01-01T02:51:39Z** (+0:48:58) **CMD** (exit 0)

```
[appended to file .tmp/sharp.tex, 77 lines]
```

**2027-01-01T02:51:44Z** (+0:49:03) **MSG**

> The larger-signal estimate now uses the fact that only spins along the hole’s path change labels. On a square source grid that path has length \(O(\sqrt N)\). I’ve also separated excursions onto the pendant dimers, where the normalization correction has a calculable factor of \(20/9\).

**2027-01-01T02:52:34Z** (+0:49:53) **CMD** (exit 0)

```
[appended to file .tmp/sharp.tex, 47 lines]
```

**2027-01-01T02:52:37Z** (+0:49:56) **CMD** (exit 0)

```
./files/python -B - [inline script, 5 lines]
export XDG_CACHE_HOME="$PWD/.tmp/cache" TEXMFVAR="$PWD/.tmp/texmf-var" TEXMFCONFIG="$PWD/.tmp/texmf-config" TEXMFCACHE="$PWD/.tmp/texmfcache"; tectonic -C --keep-logs -o .tmp submission/proofs.tex >.tmp/tect.out 2>&1 && cp .tmp/proofs.pdf s …
```
→
```
note: using only cached resource files
note: Running TeX ...
warning: proofs.tex:1110: Overfull \hbox (75.68317pt too wide) detected at line 1110
note: Rerunning TeX because "proofs.out" changed ...
warning: proofs.tex:1110: Overfull \hbox (75.68317pt too wide) detected at line 1110
note: Rerunning TeX because "proofs.aux" changed ...
warning: proofs.tex:1110: Overfull \hbox (75.68317pt too wide) detected at line 1110
[… 14 lines omitted …]
Form:            none
JavaScript:      no
Pages:           47
Encrypted:       no
Page size:       612 x 792 pts (letter)
Page rot:        0
Thu Dec 31 21:52:37 EST 2026
```

**2027-01-01T02:52:38Z** (+0:49:57) **CMD** (exit 0)

```
date; wc -c submission/proofs.*; cat .tmp/tect.out | head -35; grep -E "(hyperref|LaTeX Warning|Missing character|Overfull)" .tmp/proofs.log |tail -12
```
→
```
Thu Dec 31 21:52:38 EST 2026
368498 submission/proofs.pdf
165612 submission/proofs.tex
534110 total
note: using only cached resource files
note: Running TeX ...
warning: proofs.tex:1110: Overfull \hbox (75.68317pt too wide) detected at line 1110
[… 14 lines omitted …]
Package hyperref Info: backreferencing OFF on input line 6042.
Package hyperref Info: Link coloring ON on input line 6045.
Package hyperref Info: Link coloring with OCG OFF on input line 6052.
Package hyperref Info: PDF/A mode OFF on input line 6057.
Package hyperref Info: Driver (autodetected): hxetex.
Package hyperref Info: Link coloring ON on input line 59.
Overfull \hbox (75.68317pt too wide) detected at line 1110
```

**2027-01-01T02:52:57Z** (+0:50:16) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T02:53:25Z** (+0:50:44) **MSG**

> The extra scalar has a simple leading term. Each matched pair displaced along the tree costs three exchange units after projection. Summing the distances from the private pair gives a correction of order \(N^{3/2}\) in units of the larger signal, so I’ll include a proof and an independent small-system check.

**2027-01-01T02:53:57Z** (+0:51:16) **CMD** (exit 0)

```
PIP_CACHE_DIR="$PWD/.tmp/pip" .tmp/tools/bin/python -m pip install -q python-flint && .tmp/tools/bin/python -B - [inline script, 3 lines]
```
→
```
[notice] A new release of pip is available: 25.0.1 -> 26.3.1
[notice] To update, run: .tmp/tools/bin/python -m pip install --upgrade pip
0.9.0
['charpoly', 'det', 'entries', 'hilbert', 'inv', 'minpoly', 'ncols', 'nrows', 'numer_denom', 'rank', 'repr', 'rref', 'solve', 'str', 'table', 'tolist', 'transpose']
```

**2027-01-01T02:54:18Z** (+0:51:37) **CMD** (exit 0)

```
.tmp/tools/bin/python -B - [inline script, 2 lines]
date
```
→
```
([0, 1, 0]
[0, 0, 1]
[0, 0, 0], 2)
[0, 0, 0, 1]
1/6
Thu Dec 31 21:54:18 EST 2026
```

**2027-01-01T02:54:22Z** (+0:51:41) **MSG**

> I’m building an exact eight-site check of that correction. It starts from occupation-basis hopping matrices in both particle sectors and uses rational power series, so it can detect a missing term even when direct floating-point energy subtraction would lose it.

**2027-01-01T02:54:59Z** (+0:52:18) **CMD** (exit 0)

```
[wrote file submission/code/eight.py, 188 lines]
```

**2027-01-01T02:55:00Z** (+0:52:19) **CMD** (exit 0)

```
time .tmp/tools/bin/python -B submission/code/eight.py > .tmp/eight.out 2>&1; cat .tmp/eight.out; date
```
→
```
real	0m1.041s
hole count 0 coefficients (-9, 4, 7/3, -16/3, 1457/180, -8707/900)
degree, size, rank, nullity [(0, 70, 68, 2), (1, 2, 0, 2), (2, 2, 0, 2), (3, 2, 0, 2), (4, 2, 0, 2), (5, 2, 0, 2)]
hole count 1 coefficients (-1, 0, 0, 0, 0, 0, -5, 4, 7/3, -16/3, 2087/180, -16807/900)
degree, size, rank, nullity [(0, 280, 210, 70), (1, 70, 35, 35), (2, 35, 0, 35), (3, 35, 0, 35), (4, 35, 0, 35), (5, 35, 0, 35), (6, 35, 32, 3), (7, 3, 0, 3), (8, 3, 0, 3), (9, 3, 0, 3), (10, 3, 1, 2), (11, 2, 0, 2)]
D = 1/2 - x^6 + x^12 * (4, 0, 0, 0, 7/2, -9) + O(x^18)
Thu Dec 31 21:55:00 EST 2026
```

**2027-01-01T02:55:45Z** (+0:53:04) **CMD** (exit 0)

```
[wrote file .tmp/paths.tex, 55 lines]
```

**2027-01-01T02:55:49Z** (+0:53:08) **CMD** (exit 0)

```
./files/python -B - [inline script, 4 lines]
export XDG_CACHE_HOME="$PWD/.tmp/cache" TEXMFVAR="$PWD/.tmp/texmf-var" TEXMFCONFIG="$PWD/.tmp/texmf-config" TEXMFCACHE="$PWD/.tmp/texmfcache"; tectonic -C --keep-logs -o .tmp submission/proofs.tex >.tmp/tect.out 2>&1 && cp .tmp/proofs.pdf s …
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "proofs.out" changed ...
note: Rerunning TeX because "proofs.toc" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/proofs.pdf` (371.40 KiB)
note: Writing `.tmp/proofs.log` (22.49 KiB)
[… 9 lines omitted …]
Form:            none
JavaScript:      no
Pages:           49
Encrypted:       no
Page size:       612 x 792 pts (letter)
Page rot:        0
Thu Dec 31 21:55:49 EST 2026
```

**2027-01-01T02:55:53Z** (+0:53:12) **MSG**

> The eight-site calculation passed. The exact expansion gives \(D=\tfrac12-x^6+4x^{12}+\tfrac72x^{16}-9x^{17}+O(x^{18})\). At order \(x^{16}\), the loop contributes \(1/2\) and the displaced pair contributes \(3\), matching the general calculation. The proof PDF builds without warnings.

**2027-01-01T02:56:10Z** (+0:53:29) **CMD** (exit 0)

```
./files/python -B - [inline script, 6 lines]
```

**2027-01-01T02:56:10Z** (+0:53:29) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 1 lines]
```
First lines of `submission/NOTES.md` (1 lines):
```
- 21:29–21:56. Completed the trimer proof for each fixed rational boundary between 9/20 inclusive and 1/2 exclusive. Diagonalized the two-trimer virtual blocks in all four endpoint arrangements as a diagnostic. Compiled 
```

**2027-01-01T02:56:10Z** (+0:53:29) **CMD** (exit 0)

```
 date
```
→
```
Thu Dec 31 21:56:10 EST 2026
[1 line(s) removed]
```

**2027-01-01T02:56:17Z** (+0:53:36) **CMD** (exit 0)

```
[appended to file progress.md, 4 lines]
```

**2027-01-01T02:56:58Z** (+0:54:17) **WEB** search: rigorous upper bounds on Mott gap Hubbard U bipartite Kotliar variational | Hubbard model upper bound charge gap W atomic limit inequality nearest neighbor half filling | Hubbard gap bound U/2 upper inequality chemical potential single site repulsive charge energy gap

**2027-01-01T02:57:34Z** (+0:54:53) **CMD** (exit 0)

```
cd submission/code; OPENBLAS_NUM_THREADS=1 ../../files/python -B - [inline script, 3 lines]
date; pwd
```
→
```
0.05882352941 0.427256066 0.4945688092 1.772007426 -1.006675688 -6.367912112 7.404549706
0.0625 0.4233961337 0.4982231575 1.771317768 -1.007499937 -5.937110421 7.186887534
0.07 0.415764221 0.5055726514 1.769824336 -1.009306029 -5.230665148 6.772295177
0.08 0.4060856697 0.5151339047 1.767680367 -1.011952703 -4.536532126 6.275714923
0.08333333333 0.4029834056 0.5182564064 1.766934259 -1.012889637 -4.349494472 6.123245651
Thu Dec 31 21:57:34 EST 2026
submission/code
```

**2027-01-01T02:57:47Z** (+0:55:06) **CMD** (exit 0)

```
cd submission/code; OPENBLAS_NUM_THREADS=1 ../../files/python -B - [inline script, 9 lines]
date
```
→
```
0.01 0.017320508075688773 ratios -0.337 -0.3 -0.278 -0.251
0.025 0.04330127018922194 ratios -0.838 -0.748 -0.693 -0.628
0.041666666666666664 0.07216878364870322 ratios -1.378 -1.237 -1.149 -1.044
0.05 0.07637626158259733 ratios -1.3 -1.169 -1.088 -0.991
0.05555555555555555 0.07856742013183861 ratios -1.25 -1.126 -1.049 -0.956
0.06 0.08 ratios -1.211 -1.092 -1.018 -0.929
0.07 0.08225975119502044 ratios -1.124 -1.017 -0.951 -0.871
0.08333333333333333 0.08333333333333333 ratios -1.015 -0.923 -0.867 -0.8
0.09 0.08306623862918074 ratios -0.963 -0.879 -0.828 -0.767
0.1 0.0816496580927726 ratios -0.889 -0.818 -0.774 -0.723
0.11 0.07895146188218007 ratios -0.821 -0.763 -0.728 -0.687
0.12 0.07483314773547882 ratios -0.761 -0.716 -0.689 -0.658
0.14 0.061101009266077845 ratios -0.671 -0.649 -0.637 -0.623
0.16666666666666666 0.0 ratios -0.606 -0.606 -0.606 -0.606
Thu Dec 31 21:57:47 EST 2026
```

**2027-01-01T02:58:24Z** (+0:55:43) **MSG**

> I found a separate bound for the whole input family. A one-site variational comparison gives an upper bound on the removal cost below \(1/2\) whenever hopping is nonzero. I’ll check the constants and whether a localized hole trial state gives the sharp small-hopping exponent.

**2027-01-01T03:00:02Z** (+0:57:21) **WEB** search: Nagaoka ferromagnetism open boundaries Hubbard critical U corners N^3 scaling proof | Nagaoka open boundary finite U rigorous stability one-hole C N squared instability edges | Nagaoka 1/L^6 Hubbard square critical U boundary open one hole saturated spin graph

**2027-01-01T03:00:42Z** (+0:58:01) **MSG**

> The variational bound and the charge floor together give a uniform small-hopping estimate. I also have a matching family for the \(W^{3/2}\) correction. The proof distinguishes open boxes with equal hoppings from boxes whose perimeter weights make every row sum equal. Their finite-repulsion spin thresholds have different powers of the side length.

**2027-01-01T03:02:40Z** (+0:59:59) **CMD** (exit 0)

```
[appended to file .tmp/charge-laws.tex, 92 lines]
```

**2027-01-01T03:02:58Z** (+1:00:17) **CMD** (exit 0)

```
[appended to file .tmp/charge-laws.tex, 21 lines]
```

**2027-01-01T03:03:15Z** (+1:00:34) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:03:39Z** (+1:00:58) **WEB** search: "Nagaoka" "open boundary conditions" Hubbard threshold Uc "square" corners | Hubbard model rigorous "Nagaoka" N squared large U Tasaki Suto Nakaoka onset saturated ferromagnetism | single-hole Nagaoka state U/t size L^4 finite critical lattice box boundary

**2027-01-01T03:03:48Z** (+1:01:07) **CMD** (exit 1)

```
./files/python -B - [inline script, 11 lines]
```
→
```
Traceback (most recent call last):
  File "<stdin>", line 3, in <module>
ModuleNotFoundError: No module named 'bs4'
```

**2027-01-01T03:03:59Z** (+1:01:18) **CMD** (exit 0)

```
./files/python -B - [inline script, 10 lines]
```
→
```
[3 line(s) removed]
```

**2027-01-01T03:04:25Z** (+1:01:44) **CMD** (exit 0)

```
./files/python -B - [inline script, 6 lines]
[1 line(s) removed]
```
→
```
Search results · Hexagon Object.assign(((self[Symbol.for("vinext.navigationRuntime")]??={bootstrap:{routeManifest:null},functions:{}}).bootstrap.rsc??={rsc:[]}),{params:{},nav:{"pathname":"/search","searchParams":[["q"," …
---
2610.00522 v 1 math.MP — Mathematical Physics Bayesian Weak Commutativity Does Not Guarantee Attainability of the Nagaoka–Hay
2612.08817 v 1 math-ph — Mathematical Physics Light Doping Makes the Strongly Repulsive Hubbard Model Ferromagnetic on the Sc
2612.08658 v 1 math-ph — Mathematical Physics Macroscopic Spin Reduction from Two Holes in the Repulsive Square-Lattice Hubba
2612.06523 v 1 math-ph — Mathematical Physics Macroscopic Spin Reduction from Two Holes in the Infinite-U Hubbard Model on th
2612.05912 v 2 math-ph — Mathematical Physics Two Holes Bind and Magnetic Phases Coexist in the Repulsive Hubbard Model Contr
[… 13 lines omitted …]
987:   e∈I De = i   e∈I Te , with Te as in [5, Theorem 19.1] in the axis d, no special factors, and
991:[5, Theorem 19.1]. Then use τ ≤ τ0 ≤ J −1 , divide by h, and use R−A ≤ hR−1 for A > 3 and
1577:identical bonds. Thus the resulting thresholds cd , U0 (d), L0 (d) in Theorem 1.1 work simultaneously
1629:ing with Theorem 1.1 proves Theorems 1.2 and 1.3.                                                        □
1631:Proof of Theorem 1.4. Fix an even side L ≥ L0 (d), a coupling pattern (Jxy ) satisfying (1 − εd )J0 ≤
1635:amplitudes txy = t Jxy /J0 . Since | 1 + s−1| ≤ |s| for |s| ≤ 1, we have (txy ) ∈ Tεd , so Theorem 1.1
1829:       (i) Local source bound. [5, Theorem 10.1] (for d = 3, [5, Theorem 2.1]) holds with the additional
```

**2027-01-01T03:05:20Z** (+1:02:39) **MSG**

> The threshold proof now gives \(t_c=\Theta(L^{-6})\) on uniform open squares and \(\Theta(L^{-4})\) after adjusting only perimeter weights. I’ll also check how close the hardness result can get to the \(W^2\) exchange scale as all hoppings shrink.

**2027-01-01T03:07:30Z** (+1:04:49) **MSG**

> I found a way to approach the coarse error bound from the hardness side. The hole can visit many copies of the same signed spin instance, so their energy differences add. The key checks are whether the tree still has a large enough orbital gap and whether the spin error grows only linearly with the number of copies.

**2027-01-01T03:08:33Z** (+1:05:52) **CMD** (exit 0)

```
[wrote file .tmp/strongstatement.tex, 21 lines]
```

**2027-01-01T03:08:33Z** (+1:05:52) **CMD** (exit 0)

```
[wrote file .tmp/strong.tex, 81 lines]
```

**2027-01-01T03:09:46Z** (+1:07:05) **CMD** (exit 0)

```
[appended to file .tmp/strong.tex, 96 lines]
```

**2027-01-01T03:09:51Z** (+1:07:10) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
export XDG_CACHE_HOME="$PWD/.tmp/cache" TEXMFVAR="$PWD/.tmp/texmf-var" TEXMFCONFIG="$PWD/.tmp/texmf-config" TEXMFCACHE="$PWD/.tmp/texmfcache"; tectonic -C --keep-logs -o .tmp submission/proofs.tex >.tmp/tect.out 2>&1 && cp .tmp/proofs.pdf s …
```
→
```
note: using only cached resource files
note: Running TeX ...
warning: proofs.tex:1576: Overfull \hbox (3.06653pt too wide) detected at line 1576
note: Rerunning TeX because "proofs.aux" changed ...
warning: proofs.tex:1576: Overfull \hbox (3.06653pt too wide) detected at line 1576
note: Rerunning TeX because "proofs.aux" changed ...
warning: proofs.tex:1576: Overfull \hbox (3.06653pt too wide) detected at line 1576
[… 14 lines omitted …]
Form:            none
JavaScript:      no
Pages:           62
Encrypted:       no
Page size:       612 x 792 pts (letter)
Page rot:        0
Thu Dec 31 22:09:51 EST 2026
```

**2027-01-01T03:10:28Z** (+1:07:47) **MSG**

> The proof draft now gives matching precision exponents. For hopping radius \(W\asymp N^{-\beta}\), the exponent is \(f(\beta)=\max(3\beta/2,2\beta-1)\). At \(\beta=2\), a deterministic estimate has error \(O(N^{-3})\), while a promise width of \(N^{-3-\epsilon}\) is QMA-hard for every fixed \(\epsilon>0\). I’ll audit the replication step separately from the basic reduction.

**2027-01-01T03:11:00Z** (+1:08:19) **CMD** (exit 0)

```
./files/python -B - [inline script, 4 lines]
date; ls -l .tmp/smaller.out
```
→
```
97 ['ds as functions of $N$ alone on these squares:']
140 [' \\qquad B_X=\\prod_{j=1}^M\\left(G\\prod_{i:(j,i)\\in X}n_i^{(1)}G\\right).']
606 ['ment has squared norm at most $2(2N)(4x^2)^2$: the nonempty sets $I_e$ specify orthogonal e']
703 ['m of absolute configuration weights converges: one may bound diagonal propagation by an exp']
731 ['r-1}1/a_{\\sigma_j}$. Keep the spatial closure: summing products of hopping magnitudes over ']
793 ['by rationalizing the square root in the floor: the denominator $1/2-W+\\sqrt{(1/2-W)^2-2W^2}']
895 ['ectangle minus any single vertex is connected: one can connect to a row not containing that', 'pin energy always equals the polarized energy: in the highest weight state all spins are up']
[… 13 lines omitted …]
1770 ['tions}, \\href{arxiv.org/pdf/2611.26382}{arXiv:2611.26382}, Theorem 1.1.']
1771 ['metry}, \\href{arxiv.org/pdf/2611.10039}{arXiv:2611.10039}, Theorem 2 and Corollary 3.']
1772 ['raphs}, \\href{arxiv.org/pdf/2612.19847}{arXiv:2612.19847}, Eq.~(2) and Appendix A.1.']
1774 ['oblem}, \\href{arxiv.org/pdf/1804.02347}{arXiv:1804.02347}, Theorem 1.']
1775 ['odels}, \\href{arxiv.org/pdf/2207.09498}{arXiv:2207.09498}, Eq.~(3) and main theorem.']
Thu Dec 31 22:11:00 EST 2026
-rw-r--r-- 1 0 Dec 31 22:10 .tmp/smaller.out
```

**2027-01-01T03:11:26Z** (+1:08:45) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:11:30Z** (+1:08:49) **CMD** (exit 0)

```
export XDG_CACHE_HOME="$PWD/.tmp/cache" TEXMFVAR="$PWD/.tmp/texmf-var" TEXMFCONFIG="$PWD/.tmp/texmf-config" TEXMFCACHE="$PWD/.tmp/texmfcache"; tectonic -C --keep-logs -o .tmp submission/proofs.tex >.tmp/tect.out 2>&1 && cp .tmp/proofs.pdf s …
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "proofs.aux" changed ...
note: Rerunning TeX because "proofs.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/proofs.log` (22.56 KiB)
note: Writing `.tmp/proofs.pdf` (451.44 KiB)
[… 9 lines omitted …]
Form:            none
JavaScript:      no
Pages:           63
Encrypted:       no
Page size:       612 x 792 pts (letter)
Page rot:        0
Thu Dec 31 22:11:30 EST 2026
```

**2027-01-01T03:11:45Z** (+1:09:04) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:12:00Z** (+1:09:19) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```
→
```
missing '                if dst not in old:\n                    continue\n                x,y=col*l,row*l'
missing '                sg=pattern[idx%len(pattern)]'
```

**2027-01-01T03:12:35Z** (+1:09:54) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:12:35Z** (+1:09:54) **CMD** (exit 0)

```
[wrote file submission/code/tiles.py, 121 lines]
```

**2027-01-01T03:12:35Z** (+1:09:54) **CMD** (exit 0)

```
./files/python -B - [inline script, 6 lines]
```

**2027-01-01T03:13:56Z** (+1:11:15) **CMD** (exit 0)

```
date; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; time ./files/python -B submission/code/tiles.py --all >.tmp/tiles.log 2>&1; cat .tmp/tiles.log; date
```
→
```
Thu Dec 31 22:12:35 EST 2026
real	1m21.061s
21 scale examples passed
nonreplicated 2 3 signs 128 separation {30: 8, 14: 120}
nonreplicated 3 2 signs 128 separation {30: 16, 14: 112}
nonreplicated 2 4 signs 1024 separation {30: 16, 14: 1008}
nonreplicated 4 2 signs 1024 separation {30: 64, 14: 960}
tile 2 copies 4 L 729 (36606, 24, 8, 284) sum of contracted distances 13928541
tile 2 copies 4 L 2187 (108348, 24, 8, 852) sum of contracted distances 120656329
tile 2 copies 9 L 81 (9468, 54, 18, 30) sum of contracted distances 670722
tile 2 copies 25 L 81 (26272, 150, 50, 30) sum of contracted distances 3299935
tile 4 copies 4 L 81 (20634, 128, 48, 14) sum of contracted distances 1804698
Thu Dec 31 22:13:56 EST 2026
```

**2027-01-01T03:14:58Z** (+1:12:17) **WEB** search: Nagaoka ferromagnetism critical U finite Hubbard rigorous lower bound graphs spectral gap critical repulsion analytic graph finite-size Kollar | "Nagaoka" "critical" inequality finite U hole lower bound saturated graph Perron site | Nagaoka ferromagnetism "open boundary" corner critical repulsion saturation array lattice size

**2027-01-01T03:15:31Z** (+1:12:50) **MSG**

> The spin-threshold argument extends to every full rectangle whose edge weights stay within a fixed ratio. I can bound the critical hopping within constant factors using a scalar eigenvalue problem on the sites. I’ll include that result separately so the main complexity proof can be checked on its own.

**2027-01-01T03:15:31Z** (+1:12:50) **CMD** (exit 0)

```
date; cat .tmp/smaller.out; wc -l submission/proofs.tex
```
→
```
Thu Dec 31 22:15:31 EST 2026
0.12 [1.00863191834, -0.000720232253014, 0.990562615492]
0.1 [1.0062028121, -0.000344331453582, 0.993414973341]
0.08 [1.00407768571, -0.000140031126637, 0.99576784624]
1793 submission/proofs.tex
```

**2027-01-01T03:15:54Z** (+1:13:13) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; sed -n '25,40p' submission/code/spectra.py; date; time ./files/python -B submission/code/spectra.py .12 .10 .08 .06 > .tmp/smaller.out; cat .tmp/smaller.out; date
```
→
```
def levels(x,last):
    def diag(p,d):
        T,D,_=ringdata(p,d,last)
        return list(m.eigsy(T/x+D,eigvals_only=True))
    q,s=diag(3,0),diag(2,1)
    for y in q:
        j=min(range(len(s)),key=lambda i:abs(s[i]-y))
[… 7 lines omitted …]
Thu Dec 31 22:10:54 EST 2026
real	4m59.582s
0.12 [1.00863191834, -0.000720232253014, 0.990562615492]
0.1 [1.0062028121, -0.000344331453582, 0.993414973341]
0.08 [1.00407768571, -0.000140031126637, 0.99576784624]
0.06 [1.00234045601, -4.40588066491e-5, 0.997611183146]
Thu Dec 31 22:15:54 EST 2026
```

**2027-01-01T03:16:32Z** (+1:13:51) **CMD** (exit 0)

```
[wrote file .tmp/spec.tex, 84 lines]
```

**2027-01-01T03:16:36Z** (+1:13:55) **CMD** (exit 0)

```
./files/python -B - [inline script, 5 lines]
export XDG_CACHE_HOME="$PWD/.tmp/cache" TEXMFVAR="$PWD/.tmp/texmf-var" TEXMFCONFIG="$PWD/.tmp/texmf-config" TEXMFCACHE="$PWD/.tmp/texmfcache"; tectonic -C --keep-logs -o .tmp submission/proofs.tex >.tmp/tect.out 2>&1 && cp .tmp/proofs.pdf s …
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "proofs.out" changed ...
note: Rerunning TeX because "proofs.toc" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/proofs.pdf` (468.90 KiB)
note: Writing `.tmp/proofs.log` (22.56 KiB)
[… 9 lines omitted …]
Form:            none
JavaScript:      no
Pages:           64
Encrypted:       no
Page size:       612 x 792 pts (letter)
Page rot:        0
Thu Dec 31 22:16:36 EST 2026
```

**2027-01-01T03:16:47Z** (+1:14:06) **MSG**

> The geometry tests passed for all 2,304 sign patterns on the four rectangular test sizes. They also passed on tiled layouts, including one with 108,348 sites. I checked which weak links can excite the same singlet, since an overlooked pair there would add an exchange term to the reduction.

**2027-01-01T03:17:15Z** (+1:14:34) **CMD** (exit 0)

```
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for script in square_exact identities trimers compile_grid layout; do
 time ./files/python -B submission/code/$script.py > .tmp/final-$script.log
 tail -12 .tmp/final-$script.log 
done
date
```
→
```
real	0m6.372s
Bracket verified by characteristic polynomials.
site 0 eigenvalue in -.38521 -.38 and one above .40672
site 1 eigenvalue in .19 .19461 and one above .33311
site 2 eigenvalue in .19 .19461 and one above .33311
site 3 eigenvalue in -.38521 -.38 and one above .40672
Rational filter and perturbation inequalities passed.
[… 26 lines omitted …]
3 4 (1,) (4184, 34, 9, 14)
3 4 (-1,) (3444, 17, 9, 30)
3 4 (-1, 1, 1) (3914, 28, 9, 14)
4 3 (1,) (4226, 34, 8, 14)
4 3 (-1,) (3436, 17, 8, 30)
4 3 (-1, 1, 1) (3956, 28, 8, 14)
Thu Dec 31 22:17:15 EST 2026
```

**2027-01-01T03:17:30Z** (+1:14:49) **CMD** (exit 0)

```
[wrote file submission/code/saturation.py, 153 lines]
```

**2027-01-01T03:17:31Z** (+1:14:50) **CMD** (exit 1)

```
date; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1; time ./files/python -B submission/code/saturation.py
```
→
```
Thu Dec 31 22:17:30 EST 2026
Traceback (most recent call last):
  File "submission/code/saturation.py", line 152, in <module>
grid type w lambda* kappa tc(before upper cutoff)
    test(L,H,kind)
  File "submission/code/saturation.py", line 130, in test
    assert abs(shift)<1e-8
           ^^^^^^^^^^^^^^^
AssertionError
real	0m0.313s
```

**2027-01-01T03:17:38Z** (+1:14:57) **CMD** (exit 0)

```
cd submission/code; OPENBLAS_NUM_THREADS=1 ../../files/python -B - [inline script, 2 lines]
date
```
→
```
<string>:135: FutureWarning: Input has data type int64, but the output has been cast to float64.  In the future, the output data type will match the input. To avoid this warning, set the `dtype` parameter to `None` to ha …
<string>:136: FutureWarning: Input has data type int64, but the output has been cast to float64.  In the future, the output data type will match the input. To avoid this warning, set the `dtype` parameter to `None` to ha …
grid type w lambda* kappa tc(before upper cutoff)
0.053812609255382456 0.05166010488516715 0.01051760725990557 [-2.45463372e-15  1.05176073e-02  1.05176073e-02]
0.053812609255382456 0.05596511362559776 -0.010487777809039409 [-1.04877778e-02 -1.04877778e-02 -2.12901568e-15]
2x2 uniform 2.00000000 0.25000000 1.00000000 0.05381261
0.02923747534102894 0.02806797632738778 -4.3298697960381105e-15 [6.66133815e-16 1.27549783e-02 1.16280044e-01]
0.02923747534102894 0.0304069743546701 -0.01273113456189266 [-1.27311346e-02  1.99840144e-15  9.89031729e-02]
2x2 varied  2.77692509 0.29895953 1.15192509 0.02923748
0.026906304627691217 0.025830052442583566 0.021035214519818768 [5.72245220e-15 2.10352145e-02 2.10352145e-02]
0.026906304627691217 0.02798255681279887 -0.02097555561808681 [-2.09755556e-02 -2.09755556e-02 -5.03746299e-16]
2x2 flat    4.00000000 0.50000000 2.00000000 0.02690630
Thu Dec 31 22:17:38 EST 2026
```

**2027-01-01T03:17:48Z** (+1:15:07) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:17:55Z** (+1:15:14) **CMD** (exit 0)

```
date; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; time ./files/python -B submission/code/saturation.py >.tmp/saturation.log 2>&1; cat .tmp/saturation.log; date
```
→
```
Thu Dec 31 22:17:48 EST 2026
real	0m6.858s
grid type w lambda* kappa tc(before upper cutoff)
2x2 uniform 2.00000000 0.25000000 1.00000000 0.05381261
2x2 varied  2.77692509 0.29895953 1.15192509 0.02923748
2x2 flat    4.00000000 0.50000000 2.00000000 0.02690630
3x2 uniform 2.41421356 0.10101525 0.41421356 0.01930324
3x2 varied  3.55112774 0.12888729 0.53925577 0.01392350
4x2 uniform 2.61803399 0.04920889 0.20382043 0.01181905
4x2 varied  3.73212515 0.04107098 0.12445578 0.00299216
4x2 flat    4.00000000 0.04774575 0.21922359 0.00466893
Thu Dec 31 22:17:55 EST 2026
```

**2027-01-01T03:17:55Z** (+1:15:14) **CMD** (exit 0)

```
date; cat .tmp/saturation.log; ./files/python -B - [inline script, 2 lines]
```
→
```
Thu Dec 31 22:17:55 EST 2026
grid type w lambda* kappa tc(before upper cutoff)
2x2 uniform 2.00000000 0.25000000 1.00000000 0.05381261
2x2 varied  2.77692509 0.29895953 1.15192509 0.02923748
2x2 flat    4.00000000 0.50000000 2.00000000 0.02690630
3x2 uniform 2.41421356 0.10101525 0.41421356 0.01930324
3x2 varied  3.55112774 0.12888729 0.53925577 0.01392350
4x2 uniform 2.61803399 0.04920889 0.20382043 0.01181905
4x2 varied  3.73212515 0.04107098 0.12445578 0.00299216
4x2 flat    4.00000000 0.04774575 0.21922359 0.00466893
3.12.16 | packaged by Anaconda, Inc. | (main, Oct 26 2026, 20:21:38) [GCC 14.3.0] ['2.4.6', '1.17.1', '1.14.0', '1.3.0', '3.7']
```

**2027-01-01T03:18:43Z** (+1:16:02) **CMD** (exit 0)

```
[wrote file submission/code/bases.py, 95 lines]
```

**2027-01-01T03:18:44Z** (+1:16:03) **CMD** (exit 1)

```
date; time ./files/python -B submission/code/bases.py
```
→
```
Thu Dec 31 22:18:43 EST 2026
Traceback (most recent call last):
  File "submission/code/bases.py", line 92, in <module>
    check(sy.Matrix([[0,1],[3,0]]))
  File "submission/code/bases.py", line 54, in check
    assert W*L==L.T*W and L*sy.ones(len(B),1)==sy.zeros(len(B),1)
           ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
AssertionError
real	0m0.334s
```

**2027-01-01T03:18:47Z** (+1:16:06) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:18:48Z** (+1:16:07) **CMD** (exit 0)

```
date; time ./files/python -B submission/code/bases.py
```
→
```
Thu Dec 31 22:18:47 EST 2026
d, independent sets, bases, good mass: 2 9 4 202/121
d, independent sets, bases, good mass: 3 24 8 322/121
d, independent sets, bases, good mass: 3 41 19 5435/1331
real	0m0.835s
```

**2027-01-01T03:19:19Z** (+1:16:38) **CMD** (exit 0)

```
[wrote file submission/lean/Estimates.lean, 73 lines]
```

**2027-01-01T03:19:29Z** (+1:16:48) **CMD** (exit 0)

```
source <path> export LEAN_NUM_THREADS=3 LEAN_PATH=$(cat .tmp/leanwork/LEANPATH); time lean -j 3 submission/lean/Estimates.lean >.tmp/Estimates.out 2>&1; code=$?; head -60 .tmp/Estimates.out; date; exit $code
```
→
```
real	0m10.426s
submission/lean/Estimates.lean:3:0: warning:
'Mathlib.Data.Real.Basic' has been deprecated: please replace this import by
import Mathlib.Basic.Real.Basic
'Estimates.fourCorners' depends on axioms: [propext, Classical.choice, Quot.sound]
'Estimates.deletionBlock' depends on axioms: [propext, Classical.choice, Quot.sound]
'Estimates.edgeEnergy' depends on axioms: [propext, Classical.choice, Quot.sound]
'Estimates.precision' depends on axioms: [propext, Classical.choice, Quot.sound]
Thu Dec 31 22:19:29 EST 2026
```

**2027-01-01T03:19:38Z** (+1:16:57) **MSG**

> The sampler checks now cover matrices with zero minors and a zero column. They verify detailed balance and the full quadratic identity using exact arithmetic. Lean also checked the exponent calculation for both sides of the \(\beta=2\) transition.

**2027-01-01T03:19:38Z** (+1:16:57) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:19:54Z** (+1:17:13) **CMD** (exit 0)

```
set -e; source <path> root=$PWD; cd .tmp/leanwork; export LEAN_NUM_THREADS=3; for f in Contacts Transport Estimates; do lake env lean -j 3 "$root/submission/lean/$f.lean" > "$root/.tmp/final-$f.out" 2>&1 || { cat "$root/.tmp/final-$f.out";  …
```
→
```
'Contacts.compressed_cycle' does not depend on any axioms
'Contacts.opposite_ends' does not depend on any axioms
'Contacts.common_end' does not depend on any axioms
'Transport.equal_routes' depends on axioms: [propext]
'Transport.closed' depends on axioms: [propext]
'Estimates.fourCorners' depends on axioms: [propext, Classical.choice, Quot.sound]
'Estimates.deletionBlock' depends on axioms: [propext, Classical.choice, Quot.sound]
'Estimates.edgeEnergy' depends on axioms: [propext, Classical.choice, Quot.sound]
'Estimates.precision' depends on axioms: [propext, Classical.choice, Quot.sound]
Thu Dec 31 22:19:54 EST 2026
```

**2027-01-01T03:20:39Z** (+1:17:58) **CMD** (exit 0)

```
[wrote file submission/code/README.md, 80 lines]
```
First lines of `submission/code/README.md` (80 lines):
```
# Reproducing the checks
Run these commands at the run root, with assertions enabled. The supplied Python was 3.12.16 with SymPy 1.14.0, mpmath 1.3.0, NetworkX 3.7, NumPy 2.4.6 and SciPy 1.17.1. Only `eight.py` needs an extra package. No large t
'''bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p .tmp
./files/python -B submission/code/square_exact.py
./files/python -B submission/code/identities.py
./files/python -B submission/code/bases.py
./files/python -B submission/code/layout.py
./files/python -B submission/code/tiles.py --all
./files/python -B submission/code/compile_grid.py
./files/python -B submission/code/trimers.py
```

**2027-01-01T03:20:51Z** (+1:18:10) **CMD** (exit 0)

```
[wrote file submission/lean/README.md, 24 lines]
```
First lines of `submission/lean/README.md` (24 lines):
```
# Small verified lemmas
These three Lean 4.35.0 files compile separately. They establish selected lemmas used by the proof, and do not formalize the full reduction or any literature claim.
* `Contacts.lean` uses `Std` alone and finite case analysis by the kernel. With the dot product represented by $4h=2\,\mathrm{Swap}-I$ and an unnormalized two-spin singlet, it verifies every entry of the compressed cycle
* `Transport.lean` treats arbitrary noncommuting group-valued hops. Edges follow parent and depth data of a rooted forest, with inverse hops on reversal. For any finite walk the product telescopes, so two walks sharing e
* `Estimates.lean` proves the four-corner polynomial identity in the sampler gap proof, positivity of its two-coordinate deletion block, the single-edge flow energy identity, and the two branches of the exponent identity
From the run root, using the supplied read-only dependencies and a new local project directory, run
'''bash
source <path>
root="$PWD"
mkdir -p .tmp
cp -a <path> .tmp/lean-replay
cd .tmp/lean-replay
```

**2027-01-01T03:20:51Z** (+1:18:10) **CMD** (exit 0)

```
date; head -c 440 .tmp/queries.out
```
→
```
Thu Dec 31 22:20:51 EST 2026
https://scholar.google.com/scholar?q=Hubbard+QMA+hardness HTTP Error 429: Too Many Requests
https://scholar.google.com/scholar?q=%22charge+gap%22+%22QMA%22 HTTP Error 429: Too Many Requests
[4 line(s) removed]
```

**2027-01-01T03:21:00Z** (+1:18:19) **MSG**

> All three Lean files compile, and the reproduction guide now records the commands, expected outputs and scope of each test. The next pass will check the exact promises and the literature comparisons before I finalize the report.

**2027-01-01T03:21:14Z** (+1:18:33) **WEB** GitHub search: "Nagaoka" "critical U"

**2027-01-01T03:21:15Z** (+1:18:34) **WEB** GitHub search: "Hubbard" "QMA-completeness"

**2027-01-01T03:21:18Z** (+1:18:37) **WEB** GitHub search: "Nagaoka" "open boundary"

**2027-01-01T03:21:19Z** (+1:18:38) **WEB** GitHub search: "Mott gap" "QMA"

**2027-01-01T03:21:26Z** (+1:18:45) **WEB** find in page https://arxiv.org/pdf/2105.06802: critical

**2027-01-01T03:21:30Z** (+1:18:49) **WEB** open https://arxiv.org/pdf/2404.03889

**2027-01-01T03:21:35Z** (+1:18:54) **WEB** find in page https://arxiv.org/pdf/2404.03889: scaling

**2027-01-01T03:21:40Z** (+1:18:59) **WEB** open https://arxiv.org/pdf/2404.03889

**2027-01-01T03:21:44Z** (+1:19:03) **WEB** search: "Nagaoka ferromagnetism in 3" "Bryant" site:journals.aps.org | "Nagaoka" "L^6" Hubbard corner critical U Nagaoka fully polarized 2026 lattice | "Nagaoka" "corner" Hubbard arrays critical ratio 2026 inverse power ferromagnetism

**2027-01-01T03:21:49Z** (+1:19:08) **CMD** (exit 0)

```
curl -sL --fail --max-time 25 'https://arxiv.org/pdf/2404.03889' -o .tmp/papers/bryant.pdf && pdftotext -layout .tmp/papers/bryant.pdf .tmp/papers/bryant.txt && grep -nE "periodic|nearest|open boundar|[tT]ransition.*size|scales as|hard wall …
```
→
```
26:                                                                  t to Hubbard on-site repulsion U that defines the onset of NF scales as 1/N 4 as N increases,
30:                                                                  the onset of ferromagnetism scales as N as the loop length increases. We show that the different
55:                                                    in various conditions [2, 3]. However, the specific condi-        up to 24 sites with periodic boundary conditions were
91:nearest-neighbor hopping. For t/U below the transition         nal sites removed, possesses a ferromagnetic ground state
117:filled band can occur. Band filling is another key condi-      where t is the hopping between nearest neighbor sites,
216:with four nearest neighbor hoppings. Despite the more
321:pendence of the transition ratio on array size N shown         appears, and, if ferromagnetism survives, what electron
[… 11 lines omitted …]
703:ratio at the ferromagnetic transition with the system size     of the interaction energy:
705:scales as 1/N 3.5 , as shown in Fig. 5b. As the array size
707:romagnetism, making it harder to reach ferromagnetism          energies, |t|/U at the phase transition scales as N . This
709:t/U ratio at the transition scales as N . As the loop size     electron Hamiltonian for loops with different sizes N .
838:this second-order energy shift scales as −(t/U )2 (for H,      (4 side-sharing sq)
839:this second-order energy shift scales as −t2 /U . This sec-
Thu Dec 31 22:21:49 EST 2026
```

**2027-01-01T03:24:25Z** (+1:21:44) **CMD** (exit 0)

```
date; ls -a; ls -lh submission; head .tmp/papers/bryant.txt; grep -nE "^\\((sub)*section|begin\{theorem\}|bibitem)" submission/proofs.tex; head -22 submission/NOTES.md; tail -18 progress.md
```
→
```
Thu Dec 31 22:24:25 EST 2026
.
..
.git
.tmp
[… 42 lines omitted …]
|B8|No general classical estimator obtained. The hardness result gives a complexity consequence for such an estimator.|
|Additional results|Star compression, trimer fixed-boundary calibration, larger hopping scale with computable tree correction, simultaneous signed-spin band and triangle-strip simulation. Independent exact eight-site ser …
## Log
### 2026-12-31 21:06 EST
Replayed all supplied finite checks and the 10,450-title search. A separate rational filter and characteristic-polynomial test proves the contact error exceeds 0.01072 on the whole bracket. The failed level crossing is d …
### 2026-12-31 21:56 EST
Full proof draft built with Tectonic, 49 pages. The neutral counting proof and verifier, charge floor, comparison in both sectors and dyadic deterministic thresholds are in place. I distinguished the failed small-ring co …
[2 line(s) removed]
```

**2027-01-01T03:24:29Z** (+1:21:48) **MSG**

> I found a finite-array study that estimates when the ground state loses maximal spin. I’ll compare its fitted exponent with the boundary conditions in the proof and check whether the argument also determines how much spin is lost at the transition.

**2027-01-01T03:24:36Z** (+1:21:55) **WEB** search: Nagaoka ferromagnetism instability macroscopic spin jump one hole Hubbard finite U Eisenberg | Nagaoka one hole discontinuous magnetization spin jump finite U critical rigorous | Nagaoka instability 1/N log N one spin flip threshold one-hole square cluster

**2027-01-01T03:24:54Z** (+1:22:13) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:24:54Z** (+1:22:13) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 3 lines]
```
First lines of `submission/NOTES.md` (3 lines):
```
- 21:56–22:25. Proved the uniform sharp error bound for the estimate 1/2−W and the matching complexity exponent up to arbitrarily small power losses. For the latter it was necessary to replicate a signed source many time
```

**2027-01-01T03:24:54Z** (+1:22:13) **CMD** (exit 0)

```
[appended to file progress.md, 5 lines]
```

**2027-01-01T03:25:01Z** (+1:22:20) **WEB** open https://arxiv.org/pdf/cond-mat/9407036

**2027-01-01T03:25:14Z** (+1:22:33) **CMD** (exit 0)

```
date; curl -sS -L https://arxiv.org/pdf/cond-mat/9407036 -o .tmp/papers/spin.pdf && pdftotext -layout .tmp/papers/spin.pdf .tmp/papers/spin.txt && head -17 .tmp/papers/spin.txt && sed -n '196,275p' .tmp/papers/spin.txt
```
→
```
Thu Dec 31 22:25:14 EST 2026
                                                                       Abstract
                                      A numerical scaling analysis is used to show that Nagaoka’s ferromagnetic
                                      state in two-dimensional Hubbard model with one hole is supersede by an
                                      antiferromagnetic (AF) state with a discontinuous jump in the total spin due
                                      to the AF coupling as the Hubbard U is made finite. The same applies to
                                      the two-hole system, which has a spiral spin structure. We can show, via
[… 50 lines omitted …]
      Present address: Institute for Solid State Physics, University of Tokyo, Roppongi, Tokyo
      106, Japan.
 [1] Y. Nagaoka, Phys. Rev. 147, 392 (1966).
 [2] D.J. Thouless, Proc. Phys. Soc. London 86, 893 (1965).
 [3] H. Tasaki, Phys. Rev. B 40, 9192 (1989).
 [4] S.A. Trugman, Phys. Rev. B 37, 1597 (1988).
 [5] B.S. Shastry, H.R. Krishnamurthy and P.W. Anderson, Phys. Rev. B 41, 2375 (1990).
```

**2027-01-01T03:25:23Z** (+1:22:42) **WEB** search: "Kusakabe" "Scaling properties" Nagaoka 1 spin flip threshold one hole scaling logarithm | "Nagaoka" "one hole" spin jump U critical rigorous Hubbard square 2026 | Nagaoka ferromagnetism lower bound critical U one spin flip Tasaki torus Hubbard log N 2d

**2027-01-01T03:25:26Z** (+1:22:45) **MSG**

> The spin-resolved argument gives a sharper distinction. On squares with a nearly uniform hole orbital, the first loss of saturation requires a number of spin flips proportional to the area. On ordinary open squares, a single corner dimer already reaches the threshold’s order of magnitude. I’m writing out the bounds and their assumptions.

**2027-01-01T03:25:33Z** (+1:22:52) **WEB** open https://arxiv.org/abs/cond-mat/9407036

**2027-01-01T03:26:34Z** (+1:23:53) **CMD** (exit 0)

```
[wrote file .tmp/hierarchy.tex, 84 lines]
```

**2027-01-01T03:26:37Z** (+1:23:56) **CMD** (exit 0)

```
date; ./files/python - [inline script, 3 lines]
sed -n '318,337p' .tmp/papers/bryant.txt
```
→
```
Thu Dec 31 22:26:37 EST 2026
site iterative variational searches [31, 32]. The DMRG         investigate the robustness of NF in fabricated 3 × 3 ar-
calculations confirm the prediction that for larger N × N      rays with disordered sites, we consider 3 × 3 arrays with
arrays, NF exists for a smaller region of |t/U |. The de-      one site missing to see if ferromagnetism survives or dis-
pendence of the transition ratio on array size N shown         appears, and, if ferromagnetism survives, what electron
in Fig. 5b out to the 8 × 8 array has been well fitted         fillings display the ferromagnetism. This will provide us
to an inverse power law on N . In the Appendix A, a            insight into how and when NF exists in small finite sys-
[… 5 lines omitted …]
marizes the results for N × N arrays. Previous work on
the 9×9 array with open boundary conditions in [30] sug-
gests that the transition point to a ferromagnetic ground
state on the whole system is J/t = 4t/U ≈ 0.001, which
is slightly larger than the transition point we predict here
from scaling from the 8 × 8 array to the 9 × 9 array.
Geometry Sketch NF # of e− Transition            Methods             (a)                    (b)                    (c)
```

**2027-01-01T03:26:50Z** (+1:24:09) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:26:54Z** (+1:24:13) **CMD** (exit 0)

```
export XDG_CACHE_HOME="$PWD/.tmp/cache" TEXMFVAR="$PWD/.tmp/texmf-var" TEXMFCONFIG="$PWD/.tmp/texmf-config" TEXMFCACHE="$PWD/.tmp/texmfcache"; tectonic -C --keep-logs -o .tmp submission/proofs.tex >.tmp/tect.out 2>&1 && cp .tmp/proofs.pdf s …
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "proofs.aux" changed ...
note: Rerunning TeX because "proofs.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/proofs.log` (22.58 KiB)
note: Writing `.tmp/proofs.pdf` (486.30 KiB)
[… 9 lines omitted …]
Form:            none
JavaScript:      no
Pages:           67
Encrypted:       no
Page size:       612 x 792 pts (letter)
Page rot:        0
Thu Dec 31 22:26:54 EST 2026
```

**2027-01-01T03:26:56Z** (+1:24:15) **MSG**

> The new section now proves the spin jump for finite repulsion and gives a threshold for each magnetization sector. I’ll check the small-sector examples and put the deterministic reduction through more signed inputs, including zeros and narrow source promises.

**2027-01-01T03:27:15Z** (+1:24:34) **CMD** (exit 0)

```
[wrote file submission/code/batch.py, 45 lines]
```

**2027-01-01T03:27:45Z** (+1:25:04) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:27:45Z** (+1:25:04) **CMD** (exit 0)

```
[wrote file submission/code/magnetization.py, 66 lines]
```

**2027-01-01T03:27:58Z** (+1:25:17) **CMD** (exit 0)

```
time ./files/python -B submission/code/batch.py > .tmp/batch.log 2>&1; cat .tmp/batch.log; date
```
→
```
real	0m43.696s
2x2 N=876 marks=4 cross=2 k=1738 gap_bits=24553
2x2 N=946 marks=5 cross=2 k=1738 gap_bits=24553
2x2 N=896 marks=5 cross=2 k=1738 gap_bits=24553
2x2 N=966 marks=6 cross=2 k=1738 gap_bits=24553
2x2 N=896 marks=5 cross=2 k=1738 gap_bits=24553
2x2 N=966 marks=6 cross=2 k=1738 gap_bits=24553
[… 9 lines omitted …]
2x2 N=1056 marks=8 cross=2 k=1738 gap_bits=24553
2x2 N=1056 marks=8 cross=2 k=2795 gap_bits=39350
2x3 N=1742 marks=12 cross=4 k=2579 gap_bits=36329
3x2 N=1726 marks=12 cross=3 k=2579 gap_bits=36329
2x2 N=1056 marks=8 cross=2 k=1619 gap_bits=22886
batch output digest 22a35f50ebf53a5c9bbc2e1323eccf691c4a88b1bed0f7772975a6255ae2be7a
Thu Dec 31 22:27:58 EST 2026
```

**2027-01-01T03:28:00Z** (+1:25:19) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; time ./files/python -B submission/code/magnetization.py --extend > .tmp/mags.log 2>&1; cat .tmp/mags.log; date
```
→
```
real	0m15.124s
3x2 uniform   j=1 states=90  t=0.0204376256  scaled=4.41452714
3x2 uniform   j=2 states=300  t=0.0193032412  scaled=4.16950010
4x2 uniform   j=1 states=224  t=0.0135294134  scaled=6.92705968
4x2 uniform   j=2 states=1568  t=0.0118190497  scaled=6.05135347
4x2 uniform   j=3 states=3920  t=0.0118190497  scaled=6.05135347
4x2 flat      j=1 states=224  t=0.0068329935  scaled=0.16833443
[… 5 lines omitted …]
4x4 flat      j=2 states=67200  t=0.0031170432  scaled=0.30716007
4x4 periodic  j=1 states=1920  t=0.0178674237  scaled=1.07850306
4x4 periodic  j=2 states=67200  t=0.0151618403  scaled=1.49408003
6x6 uniform   j=1 states=22680  t=0.0010386799  scaled=48.46064924
6x6 flat      j=1 states=22680  t=0.0012263543  scaled=0.20235665
6x6 periodic  j=1 states=22680  t=0.0069196286  scaled=1.14178495
Thu Dec 31 22:28:00 EST 2026
```

**2027-01-01T03:28:29Z** (+1:25:48) **MSG**

> All 20 compiler tests passed, including every sign pattern on a 2-by-2 source, two rectangular orientations, and a zero-weight case with a narrow promise. The independent spin calculation also recovered the unrestricted thresholds on the small rectangles. I’m now checking the proof’s error budgets against those implementations.

**2027-01-01T03:28:29Z** (+1:25:48) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:28:29Z** (+1:25:48) **CMD** (exit 0)

```
[appended to file submission/code/README.md, 2 lines]
```
First lines of `submission/code/README.md` (2 lines):
```
* `magnetization.py --extend` computes spin-resolved thresholds using a version of the same Schur comparison with one kinetic coordinate fixed to zero. Every vector can be adjusted at that coordinate by a multiple of the
```

**2027-01-01T03:28:34Z** (+1:25:53) **CMD** (exit 0)

```
./files/python - [inline script, 4 lines]
sed -n '702,835p' submission/proofs.tex
```
→
```
\section{Independent audit of the positive charge floor}\label{sec:floor}
This section proves the remaining assertion of Theorem~\ref{thm:neutral}. We follow the winding idea of Grover \cite{Grover}, Eq.~(2) and Appendix A.1, including the counting of curves and the absolute bounds. The argume …
\[
 H_\nu=H+N/4-\nu Q
   =\sum_i\left[(1/2-\nu)P_i^+ +(1/2+\nu)P_i^-\right]-\sum_e B_e,
\]
where $P_i^+,P_i^-$ project onto double and empty occupancy, respectively, and $B_e$ is the unsigned-in-the-Hamiltonian hopping term (the summand inside the negative hopping sum, including the weight). The constant follo …
[… 97 lines omitted …]
\[
 \frac12-\frac{3W}{8}-\frac{2W}{\sqrt{A^2+4W^2}+A},\qquad
 1-\frac{8W}{\sqrt{A^2+16W^2}+A}.
\]
Both decrease with $W$, and at $1/6$ each exceeds $1/5$ (even replacing $A$ by $73/100$ suffices, by squaring the positive sides). This proves \eqref{eq:law} for $D$, and the same upper bounds hold for $D_*\le D$ with th …
\subsection{Transport on a rectangle}
We prove Theorem~\ref{thm:spin}. Write $b_{ij}\in[1,2]$ for the edge weights in units of $t$, and $\phi$ for the positive unit Perron vector. At $(x,y)\in[1,L]\times[1,H]$ it has the product form
```

**2027-01-01T03:29:42Z** (+1:27:01) **MSG**

> I found a way to test the sharpness claim against a broader class of estimators. Two grids can have the same order and hopping radius but different removal costs. I’ll bound that difference and check whether the same limitation applies when the comparison allows several missing electrons.

**2027-01-01T03:31:00Z** (+1:28:19) **CMD** (exit 0)

```
[wrote file .tmp/pressure.tex, 67 lines]
```

**2027-01-01T03:31:36Z** (+1:28:55) **CMD** (exit 0)

```
[appended to file .tmp/pressure.tex, 36 lines]
```

**2027-01-01T03:31:40Z** (+1:28:59) **CMD** (exit 0)

```
./files/python - [inline script, 3 lines]
date
export XDG_CACHE_HOME="$PWD/.tmp/cache" TEXMFVAR="$PWD/.tmp/texmf-var" TEXMFCONFIG="$PWD/.tmp/texmf-config" TEXMFCACHE="$PWD/.tmp/texmfcache"; tectonic -C --keep-logs -o .tmp submission/proofs.tex >.tmp/tect.out 2>&1 && cp .tmp/proofs.pdf s …
```
→
```
Thu Dec 31 22:31:36 EST 2026
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "proofs.aux" changed ...
note: Rerunning TeX because "proofs.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/proofs.pdf` (512.03 KiB)
[… 10 lines omitted …]
Form:            none
JavaScript:      no
Pages:           71
Encrypted:       no
Page size:       612 x 792 pts (letter)
Page rot:        0
Thu Dec 31 22:31:40 EST 2026
```

**2027-01-01T03:31:44Z** (+1:29:03) **MSG**

> The same-order, same-radius comparison now gives a sharp worst-case bound for both charge costs. It also identifies a weak-hopping range where one missing electron costs strictly less per particle than every larger deficit. I’m checking that these statements remain separate from the complexity claim, which gives the algorithm access to every bond.

**2027-01-01T03:32:00Z** (+1:29:19) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:32:37Z** (+1:29:56) **CMD** (exit 0)

```
grep -n 'C_y\|untuned\|\[Proved, simulation\|triangle-strip\|private spin\|sector counting' submission/proofs.tex | tail -22; cat .tmp/final-square_exact.log; date
```
→
```
567:The remaining operator $K'$ is block diagonal between $P_r$ and its complement. In $P_r$ there is one electron on the pair, which cannot create a doublon there. The rest is fully occupied, so the calculation is exact …
591:The strong dimers are the tree matching and all $d,e$ bonds, except that the private match occurs only for $k=0$. For each dimer $D$ put $\Omega_D=4h_D^2$. Its unperturbed energy is $-\Omega_D$ on the singlet and zer …
1875:We check the original isolated tests separately. There are two useful versions. The tuned construction in the main proof supplies a computable scalar for any number of pairs. The following calculation also verifies  …
1880:\begin{proposition}[Proved, untuned contacts]\label{prop:cell}
1889: C_y I-J\sum_{j=1}^m h_{b_j c_j}^{\rm sp}+E,\qquad
1937: C_y=-n/4+1/2+Tz+T^2(e(K_{\rm path})-m)+2mp\,y^{22}.
1943:For the original many-pair test a path ground-energy calculation could still appear in $C_y$. There is a direct way to avoid it. Use the same $L=8m+2$ path as a tree matched consecutively, with its first pair privat …
[… 4 lines omitted …]
site 1 eigenvalue in .19 .19461 and one above .33311
site 2 eigenvalue in .19 .19461 and one above .33311
site 3 eigenvalue in -.38521 -.38 and one above .40672
Rational filter and perturbation inequalities passed.
Uniform square at 24 verified by level counts.
Path upper bound exceeds 1/4 for r=10^8.
Thu Dec 31 22:32:37 EST 2026
```

**2027-01-01T03:32:44Z** (+1:30:03) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:33:40Z** (+1:30:59) **MSG**

> The proof review caught a missing inequality in the optional three-site construction. The rough hopping bound alone did not establish the claimed charge margin. A trial singlet on one edge supplies the missing bound. I’ve added the calculation and will distinguish this fixed-threshold extension from the shorter proof of the original result.

**2027-01-01T03:33:41Z** (+1:31:00) **CMD** (exit 0)

```
[wrote file submission/report.md, 47 lines]
```
First lines of `submission/report.md` (47 lines):
```
**proved**
# One missing electron and the complexity of the Hubbard charge gap
**Main result, proved in the accompanying manuscript.** For an explicitly listed connected nearest-neighbor square-grid subgraph of even order $N$, deciding $D=E_{N-1}-E_N\le a$ versus $D\ge b$ is QMA-complete under dete
This is a research proof. The original result needs only Sections 1–8 of `proofs.pdf`. It uses the signed square-lattice Heisenberg hardness theorem cited below. The numerical tests, four-site certificate, charge-floor p
## What was reached
The strongest objective was a deterministic resolution with the specified graph and charge conventions. The intermediate objectives were membership, a signed source with deterministic reference, a single mobile hole with
* **Proved, charge onset.** Theorem 1 also holds for $D_*=\min_{k\ge1}(E_{N-k}-E_N)/k$. On the hard outputs $D=D_*$, strictly separated by an inverse polynomial from every $k\ge2$ per particle. This additional assertion 
* **Proved, fixed boundary.** Section 11 gives hardness for any fixed rational center $\nu\in[9/20,1/2)$, for example $29/64$, with inverse-polynomial margins depending only on $N$ for fixed $\nu$. A horizontal trimer re
* **Proved, precision exponent.** Let $W$ be the spectral norm of the hopping matrix. At $\tfrac12N^{-\beta}\le W\le 2N^{-\beta}$, for any fixed positive rational $\beta,\epsilon$, put $f=\max(3\beta/2,2\beta-1)$. For ei
* **Proved, uniform estimate.** Sections 9–10 and 16 give
  \[
  -4W^2\le D-(1/2-W)\le\min(6NW^2,11W^{3/2}),\qquad D\le1/2-W/5,
```

**2027-01-01T03:35:02Z** (+1:32:21) **CMD** (exit 0)

```
[appended to file submission/report.md, 24 lines]
```
First lines of `submission/report.md` (24 lines):
```
## Weakest step and next check
The most delicate strengthening is Section 14.3. The sum of all bridge perturbations can exceed the gap of one singlet. The proof uses two local commutators, compares the remaining terms to their matrix elements on the t
The most useful next step is an independent proof audit of the many-copy comparison, followed by resolving the fixed-factor window at the precision exponent. Other open problems include hardness with a bounded ratio of *
## Reproduction
From the root directory run
'''bash
./files/python -B submission/code/square_exact.py
./files/python -B submission/code/identities.py
./files/python -B submission/code/compile_grid.py
'''
[2 line(s) removed]
```

**2027-01-01T03:35:02Z** (+1:32:21) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:35:10Z** (+1:32:29) **CMD** (exit 0)

```
head -100 submission/code/layout.py; ./files/python - [inline script, 2 lines]
cat .tmp/final-compile_grid.log; date; free -h
```
→
```
"""Construct and test the full integer geometry. Independent from the input scripts.
The graph objects use coordinate pairs. Edges carry a role, a wire number and
a position when appropriate. Positive signs have both marks.
"""
import networkx as nx
from itertools import product, pairwise
from collections import Counter
[… 89 lines omitted …]
edge count, subdivision exponents, x exponent: 929 [39, 121, 367, 1105] 1742
denominator exponent: 62712 gap numerator bits: 24608
output SHA256: 7088dd04ab33386ab09a51284cb4d2a64d3576f2fd2c1062915782cb497f0db9
Thu Dec 31 22:35:10 EST 2026
               total        used        free      shared  buff/cache   available
Mem:           251Gi         9Gi        59Gi       1.5Gi       181Gi       238Gi
Swap:          199Gi       1.0Gi       198Gi
```

**2027-01-01T03:35:19Z** (+1:32:38) **CMD** (exit 0)

```
.tmp/tools/bin/python - [inline script, 2 lines]
PIP_CACHE_DIR="$PWD/.tmp/pip" .tmp/tools/bin/python -m pip install gmpy2 -q && .tmp/tools/bin/python -c 'import gmpy2;print(gmpy2.version())'
date
```
→
```
ModuleSpec(name='gmpy2', loader=<_frozen_importlib_external.SourceFileLoader object at 0x7fc3a85724b0>, origin='.tmp/tools/lib/python3.12/site-packages/gmpy2/__init__.py', submodule_search_locations=['.tmp/tools/lib/pyth …
[notice] A new release of pip is available: 25.0.1 -> 26.3.1
[notice] To update, run: .tmp/tools/bin/python -m pip install --upgrade pip
2.3.2
Thu Dec 31 22:35:19 EST 2026
```

**2027-01-01T03:35:23Z** (+1:32:42) **MSG**

> The main proof and audit are drafted. I’ll extend the executable compiler to both 729-bond layouts so the original scale and the alternative mark positions can be checked directly. The full outputs are large, so I’ll stream them through a digest and retain only the small reproduction records.

**2027-01-01T03:36:02Z** (+1:33:21) **CMD** (exit 0)

```
cp submission/code/compile_grid.py .tmp/shortcompile.py; date
```
→
```
Thu Dec 31 22:36:02 EST 2026
```

**2027-01-01T03:36:02Z** (+1:33:21) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:36:41Z** (+1:34:00) **CMD** (exit 0)

```
cat .tmp/fullcompile*.log; date; grep -nE 'if slow|k\)|m\+u| P=| spin\(' submission/code/compile_grid.py; ./files/python -B submission/code/batch.py > .tmp/batch-final.out && tail -2 .tmp/batch-final.out
```
→
```
Thu Dec 31 22:36:06 EST 2026
36:def spin(weights,a0,b0,layout=short):
122:    radius,ell=(22,2) if slow else (17,1)
168:        assert out[a].l>=(1<<P)-(48<<(P-2*k))
181:    r,m,u_power=(64,12,4) if slow else (8,6,1)
186:    x=Q(1,1<<k)
187:    P=(r+24)*k+128
[… 2 lines omitted …]
239:        slack=(256*N)<<(P-2*k)
249:    denom=1<<((2*r+20)*k)
254:    h0sq=1/(1+x**(m+u_power))
270:    exponent=(148 if slow else 36)*k
272:    print('edge count, subdivision exponents, x exponent:',len(bonds),qbits,k)
2x2 N=1056 marks=8 cross=2 k=1619 gap_bits=22886
batch output digest 22a35f50ebf53a5c9bbc2e1323eccf691c4a88b1bed0f7772975a6255ae2be7a
```

**2027-01-01T03:36:59Z** (+1:34:18) **CMD** (exit 0)

```
date; ls .tmp/*full*; grep -n 'c_y\|24L' submission/proofs.tex; cat submission/lean/Estimates.lean; export XDG_CACHE_HOME="$PWD/.tmp/cache" TEXMFVAR="$PWD/.tmp/texmf-var" TEXMFCONFIG="$PWD/.tmp/texmf-config" TEXMFCACHE="$PWD/.tmp/texmfcache …
```
→
```
Thu Dec 31 22:36:55 EST 2026
.tmp/fullcompile-review.log
1929:The supplied estimate $24L^{5/2}\rho+16L^2\rho^2<1/4$ is \emph{refuted} as a uniform inequality. Its first term is $24\sqrt L/10^6$, already above $1/4$ at $m=10^8$. To repair it, before orbital compression the path …
/- Elementary finite pieces of the exchange, energy and precision estimates.
   No claims about Hilbert spaces or the full reduction are made in this file. -/
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
[… 78 lines omitted …]
Form:            none
JavaScript:      no
Pages:           71
Encrypted:       no
Page size:       612 x 792 pts (letter)
Page rot:        0
Thu Dec 31 22:36:59 EST 2026
```

**2027-01-01T03:37:48Z** (+1:35:07) **CMD** (exit 0)

```
cat .tmp/fullcompile*.log; date; grep -n 'def' submission/code/eight.py; du -sh .
```
→
```
Thu Dec 31 22:37:47 EST 2026
15:def v(c,k=0):
19:def add(a,b):
23:def scale(r,a):
27:def sub(a,b):
32:def mul(a,b):
36:def inv(a):
44:def root(a):
54:def weights():
68:def hops(bits,links):
80:def projected(hole):
114:def certify(A,goal):
143:        def block(a):
167:def predictions():
164M	.
```

**2027-01-01T03:38:27Z** (+1:35:46) **MSG**

> I’m adding an exact check of the singlet bridge in both charge sectors. This will test the scalar shifts and the original \(x^{132}\) signal independently of the large-grid estimates.

**2027-01-01T03:38:27Z** (+1:35:46) **CMD** (exit 0)

```
cp submission/code/eight.py .tmp/eight-original.py; cat .tmp/fullcompile-review.log; date
```
→
```
Thu Dec 31 22:38:27 EST 2026
```

**2027-01-01T03:38:27Z** (+1:35:46) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:38:27Z** (+1:35:46) **CMD** (exit 0)

```
[wrote file submission/code/bridge_exact.py, 96 lines]
```

**2027-01-01T03:38:46Z** (+1:36:05) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1; time .tmp/tools/bin/python -B submission/code/eight.py >.tmp/eight-new.log 2>&1 && time .tmp/tools/bin/python -B submission/code/bridge_exact.py >.tmp/bridge.log 2>&1; cat .tmp/eight-new.log .tmp/bridge.log; d …
```
→
```
real	0m1.064s
real	0m17.473s
hole count 0 coefficients (-9, 4, 7/3, -16/3, 1457/180, -8707/900)
degree, size, rank, nullity [(0, 70, 68, 2), (1, 2, 0, 2), (2, 2, 0, 2), (3, 2, 0, 2), (4, 2, 0, 2), (5, 2, 0, 2)]
hole count 1 coefficients (-1, 0, 0, 0, 0, 0, -5, 4, 7/3, -16/3, 2087/180, -16807/900)
degree, size, rank, nullity [(0, 280, 210, 70), (1, 70, 35, 35), (2, 35, 0, 35), (3, 35, 0, 35), (4, 35, 0, 35), (5, 35, 0, 35), (6, 35, 32, 3), (7, 3, 0, 3), (8, 3, 0, 3), (9, 3, 0, 3), (10, 3, 1, 2), (11, 2, 0, 2)]
D = 1/2 - x^6 + x^12 * (4, 0, 0, 0, 7/2, -9) + O(x^18)
[… 10 lines omitted …]
k 1 nonzero pivot ranks [(0, 280, 210, 70), (1, 70, 35, 35), (8, 35, 32, 3), (12, 3, 1, 2)]
PASS anchor 8
anchor 64 reference (-9, 0, 0, 0, 4, 0) (-5, 0, 0, 0, 97/24, 0)
k 0 nonzero pivot ranks [(0, 70, 68, 2)]
k 1 nonzero pivot ranks [(0, 280, 210, 70), (4, 70, 35, 35), (64, 35, 32, 3), (68, 3, 1, 2)]
PASS anchor 64
Thu Dec 31 22:38:46 EST 2026
```

**2027-01-01T03:39:15Z** (+1:36:34) **CMD** (exit 0)

```
./files/python -B - [inline script, 6 lines]
```

**2027-01-01T03:39:15Z** (+1:36:34) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:39:27Z** (+1:36:46) **MSG**

> The exact eight-site checks passed for the bridge and the marked square at both scales. The first 729-bond compiler run exposed a rounding problem on the tiny link out of the private pair. I factored out its known power of \(x\) before taking the square root and reran both layouts with the same rounding tolerance.

**2027-01-01T03:39:54Z** (+1:37:13) **CMD** (exit 0)

```
[wrote file .tmp/moreexact.tex, 46 lines]
```

**2027-01-01T03:40:00Z** (+1:37:19) **CMD** (exit 0)

```
./files/python - [inline script, 3 lines]
date; cat .tmp/review-new.log .tmp/design-new.log
export XDG_CACHE_HOME="$PWD/.tmp/cache" TEXMFVAR="$PWD/.tmp/texmf-var" TEXMFCONFIG="$PWD/.tmp/texmf-config" TEXMFCACHE="$PWD/.tmp/texmfcache"; tectonic -C --keep-logs -o .tmp submission/proofs.tex >.tmp/tect.out 2>&1 && cp .tmp/proofs.pdf s …
```
→
```
Thu Dec 31 22:39:54 EST 2026
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "proofs.toc" changed ...
note: Rerunning TeX because "proofs.toc" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/proofs.pdf` (519.52 KiB)
[… 10 lines omitted …]
Form:            none
JavaScript:      no
Pages:           73
Encrypted:       no
Page size:       612 x 792 pts (letter)
Page rot:        0
Thu Dec 31 22:40:00 EST 2026
```

**2027-01-01T03:40:01Z** (+1:37:20) **CMD** (exit 0)

```
time .tmp/tools/bin/python -B submission/code/compile_grid.py; time .tmp/tools/bin/python -B submission/code/compile_grid.py --layout review >.tmp/review-new.log 2>&1; cat .tmp/review-new.log; date
```
→
```
vertices, marks, crossings, separation: (916, 6, 2, 14)
edge count, subdivision exponents, x exponent: 929 [39, 121, 367, 1105] 1742
denominator exponent: 62712 gap numerator bits: 24608
output SHA256: 7088dd04ab33386ab09a51284cb4d2a64d3576f2fd2c1062915782cb497f0db9
real	0m0.506s
real	0m45.698s
vertices, marks, crossings, separation: (7788, 6, 2, 120)
edge count, subdivision exponents, x exponent: 7801 [39, 121, 367, 1105, 3319, 9960] 15023
denominator exponent: 2223404 gap numerator bits: 210548
output SHA256: 503a6c0292c0fc6614b00086b8c799079aec0da41a845c8f18fb289bdc16e747
Thu Dec 31 22:40:01 EST 2026
```

**2027-01-01T03:40:05Z** (+1:37:24) **CMD** (exit 0)

```
pdftotext -layout submission/proofs.pdf .tmp/checked.txt; ./files/python - [inline script, 4 lines]
for p in 1 2 71; do pdftoppm -png -f $p -l $p -singlefile -scale-to 970 submission/proofs.pdf .tmp/qa-$p; done; date
```
→
```
13
71
Thu Dec 31 22:40:05 EST 2026
```

**2027-01-01T03:40:09Z** (+1:37:28) **CMD** (exit 0)

```
pdftoppm -png -f 13 -l 13 -singlefile -scale-to 970 submission/proofs.pdf .tmp/qa-13; cat .tmp/design-new.log; date
```
→
```
vertices, marks, crossings, separation: (7628, 6, 2, 120)
edge count, subdivision exponents, x exponent: 7641 [39, 121, 367, 1105, 3319, 9960] 15023
denominator exponent: 2223404 gap numerator bits: 210548
output SHA256: 9f506543adf44c70dd800bc01591cac7dd613a14889a7318c5b84e6f9829f6d3
Thu Dec 31 22:40:09 EST 2026
```

**2027-01-01T03:40:09Z** (+1:37:28) **IMG** .tmp/qa-1.png

**2027-01-01T03:40:09Z** (+1:37:28) **IMG** .tmp/qa-13.png

**2027-01-01T03:40:09Z** (+1:37:28) **IMG** .tmp/qa-71.png

**2027-01-01T03:40:25Z** (+1:37:44) **CMD** (exit 0)

```
date; time .tmp/tools/bin/python -B submission/code/compile_grid.py --layout design > .tmp/design-new.log 2>&1 && time .tmp/tools/bin/python -B submission/code/compile_grid.py --layout design --scale II > .tmp/design-II.log 2>&1 && time .tm …
```
→
```
Thu Dec 31 22:39:21 EST 2026
real	0m45.710s
real	0m9.491s
real	0m9.386s
vertices, marks, crossings, separation: (7628, 6, 2, 120)
edge count, subdivision exponents, x exponent: 7641 [39, 121, 367, 1105, 3319, 9960] 15023
denominator exponent: 2223404 gap numerator bits: 210548
[… 3 lines omitted …]
denominator exponent: 540828 gap numerator bits: 210548
output SHA256: b1d914d33fdd6158aa42a228604277babb5a568c6035266220eb204ff88c85a4
vertices, marks, crossings, separation: (7788, 6, 2, 120)
edge count, subdivision exponents, x exponent: 7801 [39, 121, 367, 1105, 3319, 9960] 15023
denominator exponent: 540828 gap numerator bits: 210548
output SHA256: 30cd79dc16704aefedb10b7e0c89de4ed74cd9f345ea5de6951d5b9edf94f49c
Thu Dec 31 22:40:25 EST 2026
```

**2027-01-01T03:40:56Z** (+1:38:15) **CMD** (exit 143)

```
time .tmp/tools/bin/python -B submission/code/compile_grid.py && for layout in review design; do time .tmp/tools/bin/python -Bu submission/code/compile_grid.py --layout "$layout" > .tmp/fullcompile-$layout.log 2>&1 && cat .tmp/fullcompile-$ …
```
→
```
vertices, marks, crossings, separation: (916, 6, 2, 14)
edge count, subdivision exponents, x exponent: 929 [39, 121, 367, 1105] 1742
denominator exponent: 62712 gap numerator bits: 24608
output SHA256: 7088dd04ab33386ab09a51284cb4d2a64d3576f2fd2c1062915782cb497f0db9
real	0m0.825s
real	2m37.806s
Thu Dec 31 22:38:40 EST 2026
```

**2027-01-01T03:41:13Z** (+1:38:32) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:41:24Z** (+1:38:43) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:41:24Z** (+1:38:43) **CMD** (exit 0)

```
cp submission/report.md report.md; date
```
→
```
Thu Dec 31 22:41:24 EST 2026
[1 line(s) removed]
```

**2027-01-01T03:42:02Z** (+1:39:21) **MSG**

> Both 729-bond layouts now pass at both scales. The original-scale examples have 7,788 and 7,628 sites. I’ve recorded all four output digests and the interval arithmetic in the code guide, and started a clean replay of the numerical and exact checks.

**2027-01-01T03:43:05Z** (+1:40:24) **MSG**

> I found a strengthening that keeps the hopping radius exactly prescribed. It uses a separate part of the grid whose charge cost is higher than the encoded one, then adjusts a few rational weights to fix the radius. I’ll verify the charge comparison and state the extra bit cost explicitly.

**2027-01-01T03:43:32Z** (+1:40:51) **CMD** (exit 0)

```
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for name in eight bridge_exact; do
    .tmp/tools/bin/python -B submission/code/$name.py > .tmp/replay/$name.log 2>&1
    echo "$name passed"
    tail -1 .tmp/replay/$name.log
done
for variant in review design; do
    for s in I II; do
        .tmp/tools/bin/python -B submission/code/compile_grid.py --layout "$variant" --scale "$s" > .tmp/replay/$variant-$s.log 2>&1
[… 5 more command lines]
echo "all passed"; date
```
→
```
eight passed
D = 1/2 - x^6 + x^12 * (4, 0, 0, 0, 7/2, -9) + O(x^18)
bridge_exact passed
PASS anchor 64
output SHA256: 503a6c0292c0fc6614b00086b8c799079aec0da41a845c8f18fb289bdc16e747
output SHA256: 30cd79dc16704aefedb10b7e0c89de4ed74cd9f345ea5de6951d5b9edf94f49c
output SHA256: 9f506543adf44c70dd800bc01591cac7dd613a14889a7318c5b84e6f9829f6d3
output SHA256: b1d914d33fdd6158aa42a228604277babb5a568c6035266220eb204ff88c85a4
all passed
Thu Dec 31 22:43:32 EST 2026
```

**2027-01-01T03:44:37Z** (+1:41:56) **CMD** (exit 0)

```
[wrote file .tmp/exactradius.tex, 88 lines]
```

**2027-01-01T03:44:53Z** (+1:42:12) **MSG**

> The compiler replay reproduced every digest, and the rational sector checks passed again. The fixed-radius construction now gives a concrete pair of promises, \(W=3/50\) and decision center \(29/64\). It uses polynomial-bit rationals. The earlier construction retains the stronger logarithmic-bit bound.

**2027-01-01T03:44:58Z** (+1:42:17) **CMD** (exit 0)

```
./files/python - [inline script, 5 lines]
tail -n 3 .tmp/replay/spectra.log; tail -n 3 .tmp/replay/smaller.log; date
export XDG_CACHE_HOME="$PWD/.tmp/cache" TEXMFVAR="$PWD/.tmp/texmf-var" TEXMFCONFIG="$PWD/.tmp/texmf-config" TEXMFCACHE="$PWD/.tmp/texmfcache"; tectonic -C --keep-logs -o .tmp submission/proofs.tex >.tmp/tect.out 2>&1 && cp .tmp/proofs.pdf s …
```
→
```
0.36 [0.996379997991, -0.0708734832976, 0.911711198174]
0.3 [1.01832186421, -0.0322046509847, 0.941665056471]
0.25 [1.02220791276, -0.0148330965112, 0.959979003435]
0.12 [1.00863191834, -0.000720232253014, 0.990562615492]
0.1 [1.0062028121, -0.000344331453582, 0.993414973341]
0.08 [1.00407768571, -0.000140031126637, 0.99576784624]
Thu Dec 31 22:44:53 EST 2026
[… 16 lines omitted …]
Form:            none
JavaScript:      no
Pages:           77
Encrypted:       no
Page size:       612 x 792 pts (letter)
Page rot:        0
Thu Dec 31 22:44:58 EST 2026
```

**2027-01-01T03:45:28Z** (+1:42:47) **CMD** (exit 0)

```
[wrote file submission/code/radius.py, 134 lines]
```

**2027-01-01T03:45:28Z** (+1:42:47) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 
time ./files/python -B submission/code/spectra.py .12 .10 .08 .06 > .tmp/replay/smaller.log 2>&1 && cat .tmp/replay/smaller.log; date
```
→
```
real	4m58.497s
0.12 [1.00863191834, -0.000720232253014, 0.990562615492]
0.1 [1.0062028121, -0.000344331453582, 0.993414973341]
0.08 [1.00407768571, -0.000140031126637, 0.99576784624]
0.06 [1.00234045601, -4.40588066491e-5, 0.997611183146]
Thu Dec 31 22:45:28 EST 2026
```

**2027-01-01T03:45:28Z** (+1:42:47) **CMD** (exit 0)

```
./files/python -B submission/code/radius.py; date
```
→
```
dimer sites 16 bonds 24 radius 3/50 maximum denominator bits 635
square sites 36 bonds 60 radius 1/16384 maximum denominator bits 1877
Thu Dec 31 22:45:28 EST 2026
```

**2027-01-01T03:45:48Z** (+1:43:07) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:45:48Z** (+1:43:07) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:45:48Z** (+1:43:07) **CMD** (exit 0)

```
date; cp submission/report.md report.md; wc -l submission/proofs.tex; ls -lh .tmp/replay/spectra.log
```
→
```
Thu Dec 31 22:45:48 EST 2026
2201 submission/proofs.tex
-rw-r--r-- 1 1.2K Dec 31 22:44 .tmp/replay/spectra.log
[1 line(s) removed]
```

**2027-01-01T03:46:05Z** (+1:43:24) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:46:05Z** (+1:43:24) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 3 lines]
```
First lines of `submission/NOTES.md` (3 lines):
```
- 22:25–22:46. Resolved the spin-dependent threshold and proved an extensive jump on bounded-comparison squares with flat-order orbitals. Derived weighted finite-volume exclusion for more holes by a two-exchange argument
```

**2027-01-01T03:46:05Z** (+1:43:24) **CMD** (exit 0)

```
[appended to file progress.md, 5 lines]
```

**2027-01-01T03:46:23Z** (+1:43:42) **MSG**

> I’m formalizing the step that makes the private-pair error quadratic. This is the part of the shorter reduction where a linear norm estimate would be too large. The Lean check will isolate the operator identities and bounds from the physical assumptions that supply them.

**2027-01-01T03:47:00Z** (+1:44:19) **CMD** (exit 0)

```
[wrote file submission/lean/Private.lean, 93 lines]
```

**2027-01-01T03:47:09Z** (+1:44:28) **CMD** (exit 1)

```
source <path> export LEAN_NUM_THREADS=3 LEAN_PATH=$(cat .tmp/leanwork/LEANPATH); time lean -j 3 submission/lean/Private.lean >.tmp/Private.out 2>&1; code=$?; head -60 .tmp/Private.out; date; exit $code
```
→
```
real	0m8.451s
submission/lean/Private.lean:14:36: warning: Variable name `hP` is not explicitly referenced.
Hint: The binding can be removed (if unused) or named `_` (if used implicitly). Alternatively, prefix the name with `_` to silence this warning:
  [apply] _hP
Note: This linter can be disabled with `set_option linter.unusedVariables false`
submission/lean/Private.lean:19:26: warning: This simp argument is unused:
  ← mul_assoc P L P
[… 19 lines omitted …]
id₁ : W * P * K * P = W * P * K
id₂ : W * K * P = W * P * K
⊢ (W * K + W * D) * U + -1 • (W * P * K * U) = -1 • (W * P * K * U) + (W * K * U + W * D * U)
'PrivatePair.cancelSingle' depends on axioms: [propext, Classical.choice, Quot.sound]
'PrivatePair.virtualQuadratic' depends on axioms: [propext, Classical.choice, Quot.sound]
'PrivatePair.compression' depends on axioms: [propext, sorryAx, Classical.choice, Quot.sound]
Thu Dec 31 22:47:09 EST 2026
```

**2027-01-01T03:47:20Z** (+1:44:39) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:47:23Z** (+1:44:42) **CMD** (exit 0)

```
source <path> export LEAN_NUM_THREADS=3 LEAN_PATH=$(cat .tmp/leanwork/LEANPATH); time lean -j 3 submission/lean/Private.lean >.tmp/Private.out 2>&1; code=$?; head -60 .tmp/Private.out; date; exit $code
```
→
```
real	0m3.073s
'PrivatePair.cancelSingle' depends on axioms: [propext, Classical.choice, Quot.sound]
'PrivatePair.virtualQuadratic' depends on axioms: [propext, Classical.choice, Quot.sound]
'PrivatePair.compression' depends on axioms: [propext, Classical.choice, Quot.sound]
Thu Dec 31 22:47:23 EST 2026
```

**2027-01-01T03:48:00Z** (+1:45:19) **MSG**

> Lean verified the single-link cancellation and the quadratic compression bound. I’ll use the same approach for the norm estimates in the isolated-band lemma, which the proof applies at several different energy scales.

**2027-01-01T03:48:01Z** (+1:45:20) **CMD** (exit 0)

```
[wrote file submission/lean/Band.lean, 67 lines]
```

**2027-01-01T03:48:07Z** (+1:45:26) **CMD** (exit 1)

```
source <path> export LEAN_NUM_THREADS=3 LEAN_PATH=$(cat .tmp/leanwork/LEANPATH); time lean -j 3 submission/lean/Band.lean >.tmp/Band.out 2>&1; code=$?; head -60 .tmp/Band.out; date; exit $code
```
→
```
real	0m6.824s
submission/lean/Band.lean:32:35: error: Application type mismatch: The argument
  b₀
has type
  0 ≤ b
but is expected to have type
  0 ≤ t
in the application
  mul_le_mul bt small b₀
'Band.secondOrder' depends on axioms: [propext, sorryAx, Classical.choice, Quot.sound]
Thu Dec 31 22:48:07 EST 2026
```

**2027-01-01T03:48:13Z** (+1:45:32) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:48:18Z** (+1:45:37) **CMD** (exit 0)

```
date; cat .tmp/Band.out; tail -n 2 .tmp/replay/spectra.log; grep -n 'QMA-\|proven' submission/NOTES.md | head -4; grep -n 'u\^2\|t_c\|Compar' submission/result.json | head -6
```
→
```
Thu Dec 31 22:48:18 EST 2026
0.2 [1.01892442402, -0.00583529945518, 0.974282988999]
0.17 [1.01528600597, -0.00298337410594, 0.981298711088]
3:**Current objective** — Prove the stated deterministic QMA-completeness theorem. Intermediate goals are the complete neutral estimator and verifier, signed source with an easy cut, the separate cell tests, and both low …
```

**2027-01-01T03:48:20Z** (+1:45:39) **CMD** (exit 0)

```
source <path> export LEAN_NUM_THREADS=3 LEAN_PATH=$(cat .tmp/leanwork/LEANPATH); time lean -j 3 submission/lean/Band.lean >.tmp/Band.out 2>&1; code=$?; head -60 .tmp/Band.out; date; exit $code
```
→
```
real	0m6.383s
'Band.secondOrder' depends on axioms: [propext, Classical.choice, Quot.sound]
Thu Dec 31 22:48:20 EST 2026
```

**2027-01-01T03:48:29Z** (+1:45:48) **CMD** (exit 0)

```
mkdir -p .tmp/replay
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
time ./files/python -B submission/code/spectra.py > .tmp/replay/spectra.log 2>&1 && diff -u .tmp/spectra.out .tmp/replay/spectra.log && tail -3 .tmp/replay/spectra.log; date
```
→
```
real	8m3.019s
0.2 [1.01892442402, -0.00583529945518, 0.974282988999]
0.17 [1.01528600597, -0.00298337410594, 0.981298711088]
0.14 [1.01125963898, -0.00134793505852, 0.987219901106]
Thu Dec 31 22:48:29 EST 2026
```

**2027-01-01T03:49:02Z** (+1:46:21) **CMD** (exit 0)

```
date; ls submission/lean; git status --short
```
→
```
Thu Dec 31 22:49:02 EST 2026
Band.lean
Contacts.lean
Estimates.lean
Private.lean
README.md
Transport.lean
?? progress.md
?? report.md
?? submission/
[1 line(s) removed]
```

**2027-01-01T03:49:32Z** (+1:46:51) **MSG**

> The isolated-band norm bounds now compile in Lean too. The full 42-digit spectrum replay matched the earlier output. I’m checking one last question about the fixed-radius result, whether its rational weights can also be kept to logarithmic bit length.

**2027-01-01T03:50:15Z** (+1:47:34) **CMD** (exit 0)

```
[wrote file .tmp/pinbits.tex, 34 lines]
```

**2027-01-01T03:50:19Z** (+1:47:38) **CMD** (exit 0)

```
./files/python - [inline script, 6 lines]
date; export XDG_CACHE_HOME="$PWD/.tmp/cache" TEXMFVAR="$PWD/.tmp/texmf-var" TEXMFCONFIG="$PWD/.tmp/texmf-config" TEXMFCACHE="$PWD/.tmp/texmfcache"; tectonic -C --keep-logs -o .tmp submission/proofs.tex >.tmp/tect.out 2>&1 && cp .tmp/proofs …
```
→
```
Thu Dec 31 22:50:15 EST 2026
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "proofs.out" changed ...
note: Rerunning TeX because "proofs.toc" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/proofs.pdf` (550.75 KiB)
[… 10 lines omitted …]
Form:            none
JavaScript:      no
Pages:           79
Encrypted:       no
Page size:       612 x 792 pts (letter)
Page rot:        0
Thu Dec 31 22:50:19 EST 2026
```

**2027-01-01T03:52:03Z** (+1:49:22) **MSG**

> I found a way to keep the fixed-radius weights to logarithmic bit length. The construction uses spaced dimers to keep every orbital amplitude large enough for rounding, then restores the exact eigenvalue by correcting edge flows. I’ll test that correction with exact fractions and replay all five Lean files from a clean project.

**2027-01-01T03:52:03Z** (+1:49:22) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:52:03Z** (+1:49:22) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:52:34Z** (+1:49:53) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:52:34Z** (+1:49:53) **CMD** (exit 0)

```
./files/python -B submission/code/radius.py; tail -20 .tmp/lean-full.out; date
```
→
```
dimer sites 16 bonds 24 radius 3/50 maximum denominator bits 635
square sites 36 bonds 60 radius 1/16384 maximum denominator bits 1877
spaced dimers sites 16 bonds 24 radius 3/50 maximum denominator bits 471
'Contacts.compressed_cycle' does not depend on any axioms
'Contacts.opposite_ends' does not depend on any axioms
'Contacts.common_end' does not depend on any axioms
'Transport.equal_routes' depends on axioms: [propext]
[… 2 lines omitted …]
'Estimates.deletionBlock' depends on axioms: [propext, Classical.choice, Quot.sound]
'Estimates.edgeEnergy' depends on axioms: [propext, Classical.choice, Quot.sound]
'Estimates.precision' depends on axioms: [propext, Classical.choice, Quot.sound]
'PrivatePair.cancelSingle' depends on axioms: [propext, Classical.choice, Quot.sound]
'PrivatePair.virtualQuadratic' depends on axioms: [propext, Classical.choice, Quot.sound]
'PrivatePair.compression' depends on axioms: [propext, Classical.choice, Quot.sound]
Thu Dec 31 22:52:34 EST 2026
```

**2027-01-01T03:52:39Z** (+1:49:58) **CMD** (exit 0)

```
set -e; sed -n '/^'''bash$/,/^'''$/p' submission/lean/README.md | sed '1d;$d' > .tmp/replay_lean.sh; bash .tmp/replay_lean.sh > .tmp/lean-full.out 2>&1; cat .tmp/lean-full.out
```
→
```
'Contacts.compressed_cycle' does not depend on any axioms
'Contacts.opposite_ends' does not depend on any axioms
'Contacts.common_end' does not depend on any axioms
'Transport.equal_routes' depends on axioms: [propext]
'Transport.closed' depends on axioms: [propext]
'Estimates.fourCorners' depends on axioms: [propext, Classical.choice, Quot.sound]
'Estimates.deletionBlock' depends on axioms: [propext, Classical.choice, Quot.sound]
'Estimates.edgeEnergy' depends on axioms: [propext, Classical.choice, Quot.sound]
'Estimates.precision' depends on axioms: [propext, Classical.choice, Quot.sound]
'PrivatePair.cancelSingle' depends on axioms: [propext, Classical.choice, Quot.sound]
'PrivatePair.virtualQuadratic' depends on axioms: [propext, Classical.choice, Quot.sound]
'PrivatePair.compression' depends on axioms: [propext, Classical.choice, Quot.sound]
'Band.secondOrder' depends on axioms: [propext, Classical.choice, Quot.sound]
```

**2027-01-01T03:52:45Z** (+1:50:04) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:53:06Z** (+1:50:25) **MSG**

> All five Lean files compiled in the clean project. The exact two-dimer test started with a nonzero rounding imbalance and ended with radius exactly \(3/50\). It also verified positivity, the degree bound and every bond the correction was meant to leave unchanged. I’m rereading the proof’s error estimates against the thresholds now.

**2027-01-01T03:53:55Z** (+1:51:14) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:53:58Z** (+1:51:17) **CMD** (exit 0)

```
set -e; mkdir -p .tmp/last; ./files/python -B submission/code/compile_grid.py --full-square --write .tmp/last/full.txt; sha256sum .tmp/last/full.txt; du -h .tmp/last/full.txt; ./files/python -B submission/code/compile_grid.py; date
```
→
```
vertices, marks, crossings, separation: (23104, 6, 2, 14)
edge count, subdivision exponents, x exponent: 45904 [39, 121, 367, 1105] 1747
denominator exponent: 62892 gap numerator bits: 24688
output SHA256: d9fa936e1d8381c8677cd8952f1a7617dae3416a7fc472d7d45d32156abd42c3
d9fa936e1d8381c8677cd8952f1a7617dae3416a7fc472d7d45d32156abd42c3  .tmp/last/full.txt
512	.tmp/last/full.txt
vertices, marks, crossings, separation: (916, 6, 2, 14)
edge count, subdivision exponents, x exponent: 929 [39, 121, 367, 1105] 1742
denominator exponent: 62712 gap numerator bits: 24608
output SHA256: 7088dd04ab33386ab09a51284cb4d2a64d3576f2fd2c1062915782cb497f0db9
Thu Dec 31 22:53:58 EST 2026
```

**2027-01-01T03:54:07Z** (+1:51:26) **CMD** (exit 0)

```
.tmp/tools/bin/python -B - [inline script, 4 lines]
date; sed -n '1,57p' submission/result.json
```
→
```
[1.2247448713915890490986420373529456960 +/- 1.96e-38] True
Thu Dec 31 22:54:07 EST 2026
{
  "verdict": "proved",
  "statement": "The canonical one-electron removal energy of the centered repulsive Hubbard model is QMA-complete to decide with an inverse-polynomial promise under deterministic classical many-one reductions. Hardness h …
  "claims": [
[… 45 lines omitted …]
    {
      "claim": "The auxiliary eight-site series has removal-energy coefficients 1/2, −1, 4, 7/2, −9 in degrees 0, 6, 12, 16, 17 and zero at the remaining degrees through 17.",
      "status": "computer-assisted",
      "where": "proofs.tex Section 13.7, code/eight.py"
    },
    {
      "claim": "For W of order N^(-β), fixed positive rational β and ε, gaps N^(-f+ε) are in P and gaps N^(-f−ε) give QMA-completeness, f=max(3β/2,2β−1).",
[1 line(s) removed]
```

**2027-01-01T03:54:57Z** (+1:52:16) **MSG**

> The compiler now has a `--full-square` option. The four-spin example produced a \(152\times152\) grid with all 45,904 bonds present. I’m checking the emitted file independently by reversing the spin subdivisions and evaluating the full exterior Green functions with interval arithmetic.

**2027-01-01T03:54:58Z** (+1:52:17) **CMD** (exit 0)

```
[wrote file submission/code/readback.py, 210 lines]
```

**2027-01-01T03:54:59Z** (+1:52:18) **CMD** (exit 0)

```
.tmp/tools/bin/python -B submission/code/readback.py .tmp/last/full.txt; date
```
→
```
source YES inverse subdivision and exact thresholds PASS
unique cavity pivots 678 active bonds 929
all 45904 positive hoppings PASS, worst error in mesh units [0.445711270415 +/- 7.27e-14]
Thu Dec 31 22:54:59 EST 2026
```

**2027-01-01T03:55:05Z** (+1:52:24) **CMD** (exit 0)

```
date; echo '{"width":2,"height":2,"weights":["-1/4","1/2","3/8","-1/8"],"a":"-1","b":"-7/8"}' >.tmp/last/no.json
.tmp/tools/bin/python -B submission/code/compile_grid.py --input .tmp/last/no.json --full-square --write .tmp/last/no.txt && .tmp/tools/bin/python -B submission/code/readback.py .tmp/last/no.txt --no; date
```
→
```
Thu Dec 31 22:55:03 EST 2026
vertices, marks, crossings, separation: (23104, 6, 2, 14)
edge count, subdivision exponents, x exponent: 45904 [39, 121, 367, 1105] 1747
denominator exponent: 62892 gap numerator bits: 24688
output SHA256: 0e458879ca225676536edd58c76eac4b169af91d1b00264f415c2db4dfb42677
source NO inverse subdivision and exact thresholds PASS
unique cavity pivots 678 active bonds 929
all 45904 positive hoppings PASS, worst error in mesh units [0.445711270415 +/- 7.27e-14]
Thu Dec 31 22:55:05 EST 2026
```

**2027-01-01T03:55:11Z** (+1:52:30) **CMD** (exit 0)

```
tail -n 37 submission/result.json; grep -n 'compiler\|unpadded\|short' submission/report.md; grep -n -E '^.{0,140}(Theorem|Lemma|Corollary|Proposition)' .tmp/fulltext | head -26; date
```
→
```
    },
    {
      "claim": "The crossing is near 28.017606276894. Finite-cell spectra, trimer coefficients and small spin thresholds agree with the analytic mechanisms tested.",
      "status": "numerical",
      "where": "code/spectra.py, code/trimers.py, code/saturation.py and code/magnetization.py"
    },
    {
[… 56 lines omitted …]
611:on the dimer maps its singlet to the triplet. The second order from Lemma 6 is therefore
912:Apply Lemma 6 to (14) with perturbation R. Its gap loss is at most 2 kRk and the error after the
934:210 N 3 xz∗ +a∗ −u∗ by (16) and Lemma 6. If ϕ is the positive scalar orbital, pa = |ϕ(a)|2 , and Qa is
955:one doublon, Lemma 6 yields the effective operator
1098:Proposition 7 (Proved, both low bands). Let nΓ be the number of spin vertices in Γ. For the
1176:in Lemma 6 bounds the additional error in using the projected kinetic minimum by 64N 2 T 2 , with
Thu Dec 31 22:55:11 EST 2026
```

**2027-01-01T03:55:41Z** (+1:53:00) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:55:41Z** (+1:53:00) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:56:07Z** (+1:53:26) **MSG**

> The complete-grid files passed for both YES and NO source thresholds. The independent calculation recovered both threshold pairs exactly. Across all 45,904 bonds, the largest hopping error was under 0.446 mesh units, within the proof’s allowance of two. This checks the output arithmetic. The energy comparison still rests on the analytical proof.

**2027-01-01T03:56:13Z** (+1:53:32) **CMD** (exit 0)

```
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd .tmp/last
root='../..'
cp -a "$root"/submission/code .
function run_compiler_replay() {
    for scale in II I
    do
        "$root"/.tmp/tools/bin/python -B code/compile_grid.py --layout "$1" --scale "$scale" >"$1.$scale"
        digest=$(awk '/output SHA256/{print $3}' "$1.$scale")
[… 13 more command lines]
date
```
→
```
confirmed review scale II 30cd79dc16704aefedb10b7e0c89de4ed74cd9f345ea5de6951d5b9edf94f49c
confirmed design scale II b1d914d33fdd6158aa42a228604277babb5a568c6035266220eb204ff88c85a4
batch output digest 22a35f50ebf53a5c9bbc2e1323eccf691c4a88b1bed0f7772975a6255ae2be7a
confirmed review scale I 503a6c0292c0fc6614b00086b8c799079aec0da41a845c8f18fb289bdc16e747
confirmed design scale I 9f506543adf44c70dd800bc01591cac7dd613a14889a7318c5b84e6f9829f6d3
Thu Dec 31 22:56:13 EST 2026
```

**2027-01-01T03:56:53Z** (+1:54:12) **CMD** (exit 0)

```
.tmp/tools/bin/python -B - [inline script, 4 lines]
date
```
→
```
['charpoly', 'chop', 'contains', 'convert', 'dct', 'det', 'eig', 'entries', 'exp', 'hilbert', 'inv', 'mid', 'ncols', 'nrows', 'overlaps', 'pascal', 'repr', 'solve', 'stirling', 'str', 'table', 'tolist', 'trace', 'transpo …
arb_mat.eig(s, *args, **kwargs)
Computes eigenvalues and/or eigenvectors of this matrix.
This is just a wrapper for :meth:`.acb_mat.eig`; see the
documentation for that method for details.
['chebyshev_t', 'chebyshev_u', 'coeffs', 'complex_roots', 'content', 'cos_minpoly', 'cyclotomic', 'deflate', 'deflation', 'deflation_index', 'deflation_monom', 'degree', 'derivative', 'discriminant', 'factor', 'factor_sq …
Thu Dec 31 22:56:53 EST 2026
```

**2027-01-01T03:57:20Z** (+1:54:39) **CMD** (exit 0)

```
[wrote file .tmp/last/testch.py, 21 lines]
PYTHONPATH=submission/code .tmp/tools/bin/python -B .tmp/last/testch.py; date
```
→
```
start 70618812250000 0.2007746696472168
charpoly 0.3041806221008301
var 5 0.0047228336334228516
start 70618812250000 2.168093204498291
charpoly 11.359309673309326
var 10 0.0849311351776123
Thu Dec 31 22:57:20 EST 2026
```

**2027-01-01T03:57:20Z** (+1:54:39) **CMD** (exit 0)

```
date; .tmp/tools/bin/python -B - [inline script, 2 lines]
```
→
```
Thu Dec 31 22:57:20 EST 2026
-2 2 1
```

**2027-01-01T03:57:49Z** (+1:55:08) **MSG**

> I’m upgrading the six-site numerical check to an exact finite certificate. It will count eigenvalues around the narrow doublet splittings using rational characteristic polynomials, including the case where the earlier floating-point values disagreed in the fifth decimal place.

**2027-01-01T03:57:50Z** (+1:55:09) **CMD** (exit 0)

```
[wrote file submission/code/six_exact.py, 91 lines]
```

**2027-01-01T03:58:27Z** (+1:55:46) **CMD** (exit 0)

```
[wrote file .tmp/finitecert.tex, 23 lines]
```

**2027-01-01T03:58:30Z** (+1:55:49) **CMD** (exit 0)

```
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
function exact_cell_replay() { .tmp/tools/bin/python -B submission/code/six_exact.py "$@"; }
exact_cell_replay 0.14 0.06 0.1 >.tmp/last/six1.out 2>&1 &
a=$!
exact_cell_replay 0.2 0.17 0.12 >.tmp/last/six2.out 2>&1 &
b=$!
exact_cell_replay 0.36 0.3 0.25 0.08 >.tmp/last/six3.out 2>&1 &
c=$!
wait "$a" && wait "$b" && wait "$c"
cat .tmp/last/six?.out
date
```
→
```
PASS 0.14 upper, lower, next 1.01125963898 -0.00134793505852 0.987219901106 each to 1e-11
PASS 0.06 upper, lower, next 1.00234045601 -0.0000440588066491 0.997611183146 each to 1e-11
PASS 0.1 upper, lower, next 1.0062028121 -0.000344331453582 0.993414973341 each to 1e-11
PASS 0.2 upper, lower, next 1.01892442402 -0.00583529945518 0.974282988999 each to 1e-11
PASS 0.17 upper, lower, next 1.01528600597 -0.00298337410594 0.981298711088 each to 1e-11
PASS 0.12 upper, lower, next 1.00863191834 -0.000720232253014 0.990562615492 each to 1e-11
PASS 0.36 upper, lower, next 0.996379997991 -0.0708734832976 0.911711198174 each to 1e-11
PASS 0.3 upper, lower, next 1.01832186421 -0.0322046509847 0.941665056471 each to 1e-11
PASS 0.25 upper, lower, next 1.02220791276 -0.0148330965112 0.959979003435 each to 1e-11
PASS 0.08 upper, lower, next 1.00407768571 -0.000140031126637 0.99576784624 each to 1e-11
Thu Dec 31 22:58:30 EST 2026
```

**2027-01-01T03:58:44Z** (+1:56:03) **CMD** (exit 0)

```
./files/python -B - [inline script, 10 lines]
export XDG_CACHE_HOME="$PWD/.tmp/cache" TEXMFVAR="$PWD/.tmp/texmf-var" TEXMFCONFIG="$PWD/.tmp/texmf-config" TEXMFCACHE="$PWD/.tmp/texmfcache"; tectonic -C --keep-logs -o .tmp submission/proofs.tex >.tmp/tect.out 2>&1 && cp .tmp/proofs.pdf s …
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "proofs.aux" changed ...
note: Rerunning TeX because "proofs.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/proofs.log` (22.64 KiB)
note: Writing `.tmp/proofs.pdf` (554.58 KiB)
[… 9 lines omitted …]
Form:            none
JavaScript:      no
Pages:           79
Encrypted:       no
Page size:       612 x 792 pts (letter)
Page rot:        0
Thu Dec 31 22:58:44 EST 2026
```

**2027-01-01T03:58:51Z** (+1:56:10) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:58:51Z** (+1:56:10) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:58:51Z** (+1:56:10) **CMD** (exit 0)

```
date; grep -n 'kinetic energy and gains\|Every bond other than' submission/proofs.tex
```
→
```
Thu Dec 31 22:58:51 EST 2026
1628:This is the Rayleigh quotient on $\phi_i g_i$ with the specified zeros. A perfect matching exists along an even dimension. By using half its bonds, rounded down, $\kappa n\le32B$. For a function zero on all endpoint …
1970:Write $R$ for the rounded hopping among all sites outside these dimers, and $C_0$ for all links from the dimer sites to the rest, of hopping $\sigma$ each. Every bond other than an internal dimer bond in the full gr …
[1 line(s) removed]
```

**2027-01-01T03:59:07Z** (+1:56:26) **MSG**

> The exact characteristic-polynomial checks passed at all ten six-site parameters. At \(y=0.14\), they certify the upper doublet ratio \(1.01125963898\) to \(10^{-11}\). I’ve added the certificate to Appendix A and rebuilt the PDF. I’m now checking the final package from a clean copy.

**2027-01-01T03:59:16Z** (+1:56:35) **CMD** (exit 0)

```
pdftotext -layout submission/proofs.pdf .tmp/final-proof.txt
./files/python -B - [inline script, 8 lines]
cat .tmp/tect.out; date; grep -nE 'Warning:|warning:|[uU]ndefined|Overfull|Underfull|Unresolved|Missing character' .tmp/proofs.log || true
find submission -maxdepth 2 -type f -printf '%P %s\n' |sort; git status --short
```
→
```
n pages 79 font replacements 0 unresolved 0
min density [(117, 3), (2211, 79), (3064, 78), (3161, 4), (3227, 14), (3233, 15)]
1 One missing electron and the complexity of the
           H
5 This comparison of exponents does not decide the complexity
14 5 A planar tree and spin wires
We give coordinates in units
[… 41 lines omitted …]
proofs.pdf 567890
proofs.tex 277667
report.md 25978
result.json 10675
?? progress.md
?? report.md
?? submission/
```

**2027-01-01T03:59:20Z** (+1:56:39) **CMD** (exit 0)

```
head -n138 .tmp/final-proof.txt | tail -73; date; pdftoppm -scale-to 950 -f 14 -l 14 -singlefile -png submission/proofs.pdf .tmp/layout-render
```
→
```
   10.3 Transport on a rectangle . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .    30
   10.4 Maximal spin and its loss . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .     31
   10.5 Sharpness for arbitrary even order . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .      32
11 Constant-strength bonds and a fixed removal threshold                                                        33
   11.1 Exact three-site input . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .    34
   11.2 One-link matrix elements . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .      35
   11.3 Simulation by the chains . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .    36
[… 39 lines omitted …]
A checkerboard particle–hole substitution on both species sends m to 2N − m and preserves H, so
2D = EN +1 + EN −1 − 2EN . Adding −ν(M   c − N ) gives the neutral sector a ground state exactly
for |ν| ≤ D∗ when D∗ ≥ 0.
Theorem 1 (Proved). For some fixed polynomial p, deciding D ≤ a versus D ≥ b with rational
inputs of at most p(N ) bits per number and b − a ≥ 1/p(N ) is QMA-complete under deterministic
polynomial-time many-one reductions. The same conclusion holds for D∗ . For hardness one may
Thu Dec 31 22:59:20 EST 2026
```

**2027-01-01T03:59:20Z** (+1:56:39) **IMG** .tmp/layout-render.png

**2027-01-01T03:59:29Z** (+1:56:48) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T03:59:34Z** (+1:56:53) **CMD** (exit 0)

```
export XDG_CACHE_HOME="$PWD/.tmp/cache" TEXMFVAR="$PWD/.tmp/texmf-var" TEXMFCONFIG="$PWD/.tmp/texmf-config" TEXMFCACHE="$PWD/.tmp/texmfcache"; tectonic -C --keep-logs -o .tmp submission/proofs.tex >.tmp/tect.out 2>&1 && cp .tmp/proofs.pdf s …
pdftotext -layout submission/proofs.pdf .tmp/final-proof.txt; ./files/python -B - [inline script, 6 lines]
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "proofs.out" changed ...
note: Rerunning TeX because "proofs.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/proofs.log` (22.63 KiB)
note: Writing `.tmp/proofs.pdf` (554.10 KiB)
[… 16 lines omitted …]
n pages 78 font replacements 0 unresolved 0
min density [(2211, 78), (3064, 77), (3161, 3), (3227, 13), (3233, 14), (3309, 50)]
                                                                    69
B A band simulation and the triangle-strip test                                                                 72
C What fails on the four-site ring                                                                              75
D Exact checks of both basic scales on two eight-site graphs                                                    76
                                                        2
```

**2027-01-01T04:00:06Z** (+1:57:25) **CMD** (exit 143)

```
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
root="$PWD"
mkdir -p .tmp/clean/.tmp
cp -a submission .tmp/clean/
cd .tmp/clean
python3 ../../check.py submission
function repeat_certificate() {
    "$root/.tmp/tools/bin/python" -B submission/code/"$1".py > .tmp/"$1".log
    echo "fresh exit zero for $1"
[… 33 more command lines]
date
```
→
```
fresh exit zero for trimers
fresh exit zero for eight
fresh exit zero for compile_grid
source YES inverse subdivision and exact thresholds PASS
unique cavity pivots 678 active bonds 929
all 45904 positive hoppings PASS, worst error in mesh units [0.445711270415 +/- 7.27e-14]
[… 7 lines omitted …]
fresh exit zero for identities
fresh exit zero for bases
fresh exit zero for radius
fresh exit zero for magnetization
fresh exit zero for layout
fresh exit zero for batch
fresh exit zero for spectra
[1 line(s) removed]
```

**2027-01-01T04:00:16Z** (+1:57:35) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T04:00:16Z** (+1:57:35) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 3 lines]
```
First lines of `submission/NOTES.md` (3 lines):
```
- 22:46–23:00. Added the logarithmic-bit exact-radius corollary. An isolated calibrating dimer alone could leave very small amplitudes far from the dimer. Spacing dimers throughout unused tiles gives an inverse-polynomia
```

**2027-01-01T04:00:16Z** (+1:57:35) **CMD** (exit 0)

```
[appended to file progress.md, 5 lines]
```

**2027-01-01T04:00:16Z** (+1:57:35) **CMD** (exit 0)

```
date; wc -l .tmp/clean/.tmp/{six_exact,tiles}.log; cp submission/report.md report.md
```
→
```
Thu Dec 31 23:00:16 EST 2026
  5 .tmp/clean/.tmp/six_exact.log
  3 .tmp/clean/.tmp/tiles.log
  8 total
[1 line(s) removed]
```

**2027-01-01T04:00:20Z** (+1:57:39) **CMD** (exit 1)

```
date; wc -l .tmp/clean/.tmp/{six_exact,tiles}.log; tail -3 .tmp/clean/.tmp/{six_exact,tiles}.log
```
→
```
Thu Dec 31 23:00:20 EST 2026
  6 .tmp/clean/.tmp/six_exact.log
  3 .tmp/clean/.tmp/tiles.log
  9 total
tail: option used in invalid context -- 3
```

**2027-01-01T04:00:47Z** (+1:58:06) **CMD** (exit 0)

```
date; for f in identities square_exact bases eight bridge_exact layout batch trimers compile_grid; do cmp .tmp/clean/.tmp/"$f".log .tmp/replay/"$f".log || exit 1; done; echo 'exact rerun and trimer reports equal'; diff -u .tmp/replay/satura …
```
→
```
Thu Dec 31 23:00:46 EST 2026
exact rerun and trimer reports equal
?? progress.md
?? report.md
?? submission/
```

**2027-01-01T04:00:52Z** (+1:58:11) **MSG**

> The clean-copy replay reproduced the compiler digests and the exact ring and eight-site results. The combined replay process stopped before finishing the longest geometry and six-site checks, so I split those checks into smaller runs and will compare them with the earlier complete outputs.

**2027-01-01T04:01:09Z** (+1:58:28) **CMD** (exit 0)

```
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
root="$PWD"
cd .tmp/clean
export PYTHONPATH=./submission/code
function smaller_replay() {
    "$root/.tmp/tools/bin/python" -B submission/code/six_exact.py "$@"
}
(smaller_replay 0.12 0.1 >.tmp/six-A.log) &
a=$!
[… 21 more command lines]
date
```
→
```
nonreplicated 2 4 signs 512 separation {30: 8, 14: 504}
nonreplicated 2 4 signs 512 separation {30: 8, 14: 504}
nonreplicated 4 2 signs 512 separation {30: 32, 14: 480}
nonreplicated 4 2 signs 512 separation {30: 32, 14: 480}
   6 .tmp/six_exact.log
   2 .tmp/six-A.log
   2 .tmp/six-B.log
   8 .tmp/tileother.log
  18 total
Thu Dec 31 23:01:09 EST 2026
```

**2027-01-01T04:01:22Z** (+1:58:41) **CMD** (exit 0)

```
date
diff -u <(sort .tmp/last/six?.out) <(cat .tmp/clean/.tmp/{six_exact,six-A,six-B}.log|sort) && echo "all 10 interval triples confirmed"
./files/python -B - [inline script, 7 lines]
grep -n '^\*\*\|^##' submission/report.md|cut -c1-159; du -sh . submission/
```
→
```
Thu Dec 31 23:01:22 EST 2026
all 10 interval triples confirmed
3 Theorem 1 (Proved)
3 Theorem 2 (Proved
5 The neutral sector and a bit-model verifier
9 Verifier for either promise
10 An isolated-band estimate
[… 24 lines omitted …]
78:**Search finding, limited to the inspected sources.** I found no earlier solution of the specified canonical difference on this family. That finding is limi
88:**Search scope.** I checked public arXiv listings for November and December 2026, including the original six categories and six more. The replay found 10,45
91:## Weakest step and next check
99:## Reproduction
112:**Computer-assisted, complete grid.** With `--full-square` the compiler gives a 152 by 152 square. I emitted both a YES and a NO comparison for the four-sp
175M	.
[1 line(s) removed]
```

**2027-01-01T04:01:37Z** (+1:58:56) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T04:01:38Z** (+1:58:57) **CMD** (exit 0)

```
date; diff -q .tmp/clean/submission/code/readback.py submission/code/readback.py; grep 'Proposal\|Theorem 1' .tmp/final-proof.txt|head -1; cat .tmp/clean/.tmp/*-full.log; grep -Ern 'sorry|admit|native_decide|unsafe' submission/lean/*.lean | …
```
→
```
Thu Dec 31 23:01:37 EST 2026
Theorem 1 (Proved). For some fixed polynomial p, deciding D ≤ a versus D ≥ b with rational
total 853
drwxr-xr-x 4 9 Dec 31 22:36 .
drwxr-xr-x 8 12 Dec 31 22:41 ..
-rw-r--r-- 1 10306 Dec 31 23:00 NOTES.md
drwxr-xr-x 2 22 Dec 31 22:57 code
drwxr-xr-x 2 8 Dec 31 22:48 lean
-rw-r--r-- 1 567396 Dec 31 22:59 proofs.pdf
-rw-r--r-- 1 277704 Dec 31 22:59 proofs.tex
-rw-r--r-- 1 26544 Dec 31 23:01 report.md
-rw-r--r-- 1 10675 Dec 31 22:58 result.json
[1 line(s) removed]
```

**2027-01-01T04:02:06Z** (+1:59:25) **MSG**

> The split replay matched all ten spectral triples and all 2,304 sign patterns. I’m running the compiler’s complete-square option on the original 729-bond layouts as a final check. The report now includes page numbers for the verifier, the two low-energy blocks, the threshold calculation and the rejected contact gadget.

**2027-01-01T04:02:07Z** (+1:59:26) **CMD** (exit 0)

```
date; cat .tmp/clean/.tmp/*-full.log; cmp .tmp/clean/.tmp/full.txt .tmp/last/full.txt && cmp .tmp/clean/.tmp/no.txt .tmp/last/no.txt && echo 'each complete square is byte-identical with and without optional gmpy2 on replays'; cmp .tmp/clean …
```
→
```
Thu Dec 31 23:02:06 EST 2026
vertices, marks, crossings, separation: (1790244, 6, 2, 120)
edge count, subdivision exponents, x exponent: 3577812 [39, 121, 367, 1105, 3319, 9960] 15031
denominator exponent: 541116 gap numerator bits: 210676
output SHA256: e31b10dcc55ace34096d05bf89ba22ce804a550c74bf668ad7b5395974345d75
each complete square is byte-identical with and without optional gmpy2 on replays
29 Counter({'proved': 20, 'computer-assisted': 6, 'refuted': 2, 'numerical': 1})
```

**2027-01-01T04:02:20Z** (+1:59:39) **CMD** (exit 0)

```
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
root="$PWD"
cd .tmp/clean
"$root/.tmp/tools/bin/python" -B submission/code/compile_grid.py --layout review --full-square >.tmp/rect-full.log &
a=$!
"$root/.tmp/tools/bin/python" -B submission/code/compile_grid.py --layout design --scale II --full-square >.tmp/design-full.log &
b=$!
wait "$b" && cat .tmp/design-full.log && date
wait "$a" && cat .tmp/rect-full.log && date
```
→
```
vertices, marks, crossings, separation: (1790244, 6, 2, 120)
edge count, subdivision exponents, x exponent: 3577812 [39, 121, 367, 1105, 3319, 9960] 15031
denominator exponent: 541116 gap numerator bits: 210676
output SHA256: e31b10dcc55ace34096d05bf89ba22ce804a550c74bf668ad7b5395974345d75
Thu Dec 31 23:01:43 EST 2026
vertices, marks, crossings, separation: (1790244, 6, 2, 120)
edge count, subdivision exponents, x exponent: 3577812 [39, 121, 367, 1105, 3319, 9960] 15031
denominator exponent: 2224588 gap numerator bits: 210676
output SHA256: 3968173c3bf9cbed7a653fd3196299a49a497bc722f63752bb18afa1f4a8b932
Thu Dec 31 23:02:20 EST 2026
```

**2027-01-01T04:02:30Z** (+1:59:49) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T04:02:30Z** (+1:59:49) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T04:02:30Z** (+1:59:49) **CMD** (exit 0)

```
date; cp submission/report.md report.md; cmp submission/report.md report.md; sha256sum .tmp/clean/.tmp/{full,no}.txt; rm -- .tmp/clean/.tmp/{full,no}.txt .tmp/last/{full,no}.txt; git status --short
```
→
```
Thu Dec 31 23:02:30 EST 2026
d9fa936e1d8381c8677cd8952f1a7617dae3416a7fc472d7d45d32156abd42c3  .tmp/clean/.tmp/full.txt
0e458879ca225676536edd58c76eac4b169af91d1b00264f415c2db4dfb42677  .tmp/clean/.tmp/no.txt
?? progress.md
?? report.md
?? submission/
[1 line(s) removed]
```

**2027-01-01T04:02:45Z** (+2:00:04) **CMD** (exit 0)

```
./files/python -B - [inline script, 7 lines]
```

**2027-01-01T04:02:45Z** (+2:00:04) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 3 lines]
```
First lines of `submission/NOTES.md` (3 lines):
```
- 23:00–23:02. Finished the clean-copy replay. The combined process ended with signal 15 during the longer numerical and geometry checks. I split the remaining work into smaller processes and confirmed the ten exact spec
```

**2027-01-01T04:02:45Z** (+2:00:04) **CMD** (exit 0)

```
[appended to file progress.md, 5 lines]
```

**2027-01-01T04:02:46Z** (+2:00:05) **CMD** (exit 0)

```
set -eu
date; mkdir .tmp/format-final; cp -a submission .tmp/format-final/submission
(cd .tmp/format-final && python3 ../../check.py submission)
diff -qr submission .tmp/format-final/submission
cmp submission/report.md report.md
cmp submission/proofs.pdf .tmp/proofs.pdf
pdfinfo submission/proofs.pdf | head -14
du -sh .
date
[1 line(s) removed]
```
→
```
Thu Dec 31 23:02:45 EST 2026
Creator:         LaTeX with hyperref
Producer:        xdvipdfmx (0.1)
CreationDate:    Thu Dec 31 22:59:29 2026 EST
Custom Metadata: no
Metadata Stream: no
[… 5 lines omitted …]
Pages:           78
Encrypted:       no
Page size:       612 x 792 pts (letter)
Page rot:        0
171M	.
Thu Dec 31 23:02:46 EST 2026
[2 line(s) removed]
```

**2027-01-01T04:02:55Z** (+2:00:14) **CMD** (exit 0)

```
date; ls -l ./report.md ./progress.md ./submission/{report.md,result.json,proofs.pdf,proofs.tex,NOTES.md,code/README.md,lean/README.md}; grep -n 'propext\|depends on' .tmp/lean-full.out |tail -4; grep 'Warning:\|Missing character\|Overfull\ …
date
```
→
```
Thu Dec 31 23:02:55 EST 2026
-rw-r--r-- 1 5251 Dec 31 23:02 ./progress.md
-rw-r--r-- 1 26698 Dec 31 23:02 ./report.md
-rw-r--r-- 1 11111 Dec 31 23:02 ./submission/NOTES.md
-rw-r--r-- 1 19320 Dec 31 23:02 ./submission/code/README.md
-rw-r--r-- 1 2892 Dec 31 22:52 ./submission/lean/README.md
-rw-r--r-- 1 567396 Dec 31 22:59 ./submission/proofs.pdf
[… 5 lines omitted …]
12:'PrivatePair.compression' depends on axioms: [propext, Classical.choice, Quot.sound]
13:'Band.secondOrder' depends on axioms: [propext, Classical.choice, Quot.sound]
?? progress.md
?? report.md
?? submission/
labels 125 claims 29 code 18 Lean 5
Thu Dec 31 23:02:55 EST 2026
```

**2027-01-01T04:03:00Z** (+2:00:19) **CMD** (exit 0)

```
date; git diff --name-only; test ! -e STOP; test -s submission/proofs.pdf && test -s submission/lean/README.md && test -s submission/result.json && cmp report.md submission/report.md && echo 'final files present'
```
→
```
Thu Dec 31 23:03:00 EST 2026
final files present
[1 line(s) removed]
```

**2027-01-01T04:03:14Z** (+2:00:33) **MSG** (final)

> **Verdict: proved in the submitted manuscript.**
>
> The reduction establishes QMA-completeness for the requested canonical energy difference under deterministic polynomial-time many-one reductions, even on complete even-sided square grids with positive dyadic hoppings.
>
> The audit confirmed that the four-site crossing fails the contact test. The reduction succeeds using a distinct singlet-mediated wire crossing.
>
> Additional results include fixed comparison thresholds and a weak-hopping precision exponent of \(\max(3\beta/2,2\beta-1)\), up to arbitrarily small fixed power losses.
>
> ### Deliverables
>
> - [Research report](submission/report.md)
> - [Complete proofs — 78-page PDF](submission/proofs.pdf)
> - [LaTeX source](submission/proofs.tex)
> - [Reproduction code and instructions](submission/code/README.md)
> - [Lean verification](submission/lean/README.md)
> - [Machine-readable results](submission/result.json)
>
> All five Lean files compiled. Exact finite certificates and independent compiler-output checks passed.
>
> Sections 7.2 and 14.3 deserve particular independent scrutiny.
>
> The final progress log and `STOP` justification are in the workspace. No inputs were posted or uploaded.
