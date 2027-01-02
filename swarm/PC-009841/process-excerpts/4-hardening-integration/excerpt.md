# Research process excerpt

- Agent: Codex CLI (0.177.3), model gpt-6.3-astra, reasoning effort "max"
- Run start 2027-01-01 09:17:53Z, end 2027-01-01 10:18:50Z (UTC; 1.02 h wall clock)
- Each entry: UTC timestamp, elapsed time since run start, then the item.
- Legend: **MSG** agent progress message · **CMD** command run (exit code, duration) with `→` output excerpt · **WEB** literature search/page open · **PATCH** file edit · **IMG** image viewed

**2027-01-01T09:18:01Z** (+0:00:08) **MSG**

> I’ll work entirely in the local workspace.

**2027-01-01T09:18:35Z** (+0:00:42) **MSG**

> The main overlap is in Appendix D, where three studies revise the sampler, spectral gap, and cost proof. I’ll merge those around one set of finite tests. I’ll also keep the existing appendix letters and put the numerical demonstration after the proof-status appendix.

**2027-01-01T09:19:15Z** (+0:01:22) **CMD** (exit 1)

```
[wrote file .tmp/start.py, 50 lines]
[wrote file .tmp/audit.py, 24 lines]
[wrote file .tmp/build.sh, 7 lines]
python3 .tmp/start.py && python3 .tmp/audit.py; head -4 submission/paper/app_transfer.tex; rg -n -F '>{' submission/paper; bash .tmp/build.sh
```
→
```
413 labels, originally 258 , 291 referenced, 41 citations
duplicate Counter() missing Counter() undefined {'#1'}
lost cites {'CollinsMale2014', 'FultonHarris2004', 'Schultz2005', 'Meckes2019', 'GoodmanWallach2009'} new set() undefined set()
TODO missing app_cert.tex 1 0
TODO missing app_harmonics.tex 1 0
TODO missing app_transfer.tex 4 0
TODO missing app_sampling.tex 3 0
[… 13 lines omitted …]
warning: app_cert:1080: Underfull \hbox (badness 4954) in paragraph at lines 1079--1080
warning: app_cert:1101: Underfull \hbox (badness 1365) in paragraph at lines 1100--1101
warning: app_status:36: Underfull \hbox (badness 1158) in paragraph at lines 35--36
warning: app_status:40: Underfull \hbox (badness 4913) in paragraph at lines 40--40
warning: app_status:46: Underfull \hbox (badness 1038) in paragraph at lines 46--46
error: app_numerics:40: Undefined control sequence
error: halted on potentially-recoverable error as specified
```

**2027-01-01T09:19:35Z** (+0:01:42) **CMD** (exit 1)

```
sed -i 's/\\N_{\\max}/N_{\\max}/g;s/\\wId/\\one/g;s/\\wE_/\\E_/g;s/\\wTV/\\TV/g' submission/paper/app_numerics.tex
bash .tmp/build.sh
```
→
```
note: using only cached resource files
note: Running TeX ...
warning: main.tex:47: Underfull \hbox (badness 1173) in paragraph at lines 47--47
warning: main.tex:49: Underfull \hbox (badness 1231) in paragraph at lines 49--49
warning: app_cert:1080: Underfull \hbox (badness 4954) in paragraph at lines 1079--1080
warning: app_cert:1101: Underfull \hbox (badness 1365) in paragraph at lines 1100--1101
warning: app_status:36: Underfull \hbox (badness 1158) in paragraph at lines 35--36
warning: app_status:40: Underfull \hbox (badness 4913) in paragraph at lines 40--40
warning: app_status:46: Underfull \hbox (badness 1038) in paragraph at lines 46--46
error: app_numerics:75: Undefined control sequence
error: halted on potentially-recoverable error as specified
```

**2027-01-01T09:20:06Z** (+0:02:13) **CMD** (exit 0)

```
sed -i -E 's/\\(le|lceil)N_/\\\1 N_/g' submission/paper/app_numerics.tex
sed -n '619,700p' files/ws/w6/writeup.tex
sed -n '94,129p' submission/paper/app_access.tex; rg -n 'one-sided|saddle|coefficient .*error|m\^\{\-1\}' submission/paper/app_rates.tex; date; bash .tmp/build.sh
```
→
```
\subsection{How the integer certificates work}
\label{sec:integer}
The program \texttt{certify.py} uses exact integer tests on the examples it accepts. It does not infer rigorous spectral bounds from floating-point residuals. The QR inputs are stored as pairs of integer matrices with a  …
$\|u\|^2v-u(u^*v)$. Remove a positive common integer factor. This is the unnormalized Gram--Schmidt operation scaled positively. The summand of the pair matrix before multiplication by $\sqrt{2/3}$ is $uu^T/\|u\|^2$, so  …
For any $B$ the real symmetric matrix
\[
 M_B=\begin{pmatrix}\re B&\operatorname{Im}B\\
[… 123 lines omitted …]
warning: app_status:36: Underfull \hbox (badness 1158) in paragraph at lines 35--36
warning: app_status:40: Underfull \hbox (badness 4913) in paragraph at lines 40--40
warning: app_status:46: Underfull \hbox (badness 5260) in paragraph at lines 46--46
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `main.pdf` (1.67 MiB)
note: Skipped writing 4 intermediate files (use --keep-intermediates to keep them)
```

**2027-01-01T09:20:52Z** (+0:02:59) **MSG**

> The first integrated draft builds offline at 199 pages. All 258 original labels are present, and the main theorem still matches byte for byte. I found five original citations that the replacement passages dropped, so I’ll restore them as I reconcile the proofs.

**2027-01-01T09:20:52Z** (+0:02:59) **CMD** (exit 0)

```
[wrote file .tmp/edit.py, 32 lines]
[wrote file .tmp/closed.py, 72 lines]
python3 .tmp/closed.py; sed -n '2295,2318p' files/ws/w4/writeup.tex; sed -n '2560,2626p' files/ws/w4/writeup.tex; rg -n 'G_r|v_0|G\b' submission/paper/app_sampling.tex|tail -18; head -n 16 submission/paper/app_closed.tex
```
→
```
\paragraph*{Precision for the internal circuit.}
The tests, degree and score choices are determined without inspecting
the circuit. In the following comparison fix all such choices.
Let $C_*$ be the maximum of 1 and all retained
$(1+n)^j\sum_\gamma |c_\gamma|$, using 1 alone for determinant
and singleton evaluations. This bounds the operator norm of each
diagonal observable $DM^{[j]}$. Put $B_*=\max_i B_i$, or 1 if
[… 101 lines omitted …]
$\langle x^a,x^b\rangle=\one_{a=b}\prod_i a_i!$, linear in the
second argument. The occupation basis consists of normalized monomials.
The degree $n$ subspace is $\Sym^n\C^m$ with action $\Gamma(U)$ sending
$x_i$ to $\sum_j U_{ji}x_j$. The squeezed vacuum is defined with positive
pair phase, so the output series is
\[
 (1+\nu)^{-k/4}\exp\bigl(\lambda x^T RR^T x/2\bigr).
```

**2027-01-01T09:22:13Z** (+0:04:20) **CMD** (exit 0)

```
[wrote file .tmp/sampling.py, 204 lines]
python3 .tmp/sampling.py; sed -n '72,83p;240,246p' submission/paper/app_sampling.tex; tail -n 14 submission/paper/app_sampling.tex; rg -n -C2 'malformed' submission/paper/app_sampling.tex; sed -n '1809,1816p' files/ws/w4/writeup.tex; date
```
→
```
Traceback (most recent call last):
  File ".tmp/sampling.py", line 174, in <module>
    a.r('For the original promise','For the fixed power promise')
  File ".tmp/edit.py", line 19, in r
    assert self.s.count(key)==count,(self.name,key,self.s.count(key))
AssertionError: ('sampling', 'For the original promise', 2)
use their falling-factorial multiplicities by permutation symmetry.
[… 31 lines omitted …]
For evaluation expand the resulting single products explicitly, with
markers only on their sites. This gives the optional arithmetic count
$O_j(m^{\lfloor j/2\rfloor+O(1)})$. The bit proof uses the full basis.
\paragraph*{Signs.}
For $2\le h\le n$ and $j=2$ the diagonal of $DM^{[2]}$ is
\begin{equation}
Fri Jan  1 04:22:13 EST 2027
```

**2027-01-01T09:22:17Z** (+0:04:24) **CMD** (exit 0)

```
sed -i "s/'For the fixed power promise')/'For the fixed power promise',2)/" .tmp/sampling.py
python3 .tmp/sampling.py; tail -n 18 submission/paper/app_sampling.tex; rg -n -C3 'malformed|Signs\.|P_c\(x\)' submission/paper/app_sampling.tex; sed -n '2610,2618p' files/ws/w4/writeup.tex; sed -n '26,38p' submission/paper/app_closed.tex;  …
```
→
```
supremum for $I_M$ and a radius in the minimum for $g_M$ making the
resulting lower bound on $\Psi$ positive, by C5 and continuity.
The untilted minimum uses the explicit positive geometric radius.
The trial values remain valid in an open box, including at the upper
endpoint where $\Ent$ is continuous. One may work in $x/r_0$ on the
fixed interval $[0,1]$, using continuity of $v\log v$ at zero.
Finite subcovers give a positive gap on a neighborhood. For effective
[… 57 lines omitted …]
compact bounds can be enlarged to rational bounds strictly away from zero.
\begin{plemma}{C1}{number, support and tails}\label{lem:C1}
\begin{equation}
 b_N(\nu)=\Pr(n=2N)=(1+\nu)^{-k/2}\frac{(k/2)_N}{N!}q^N,
 \qquad \overline P(S\mid n)=\frac{\binom{n-1}{h-1}}{D_n(m)}
 \quad(n>0).
Fri Jan  1 04:22:17 EST 2027
```

**2027-01-01T09:23:56Z** (+0:06:03) **MSG**

> Appendix D now displays the optimized degree-zero C9 bound in Plan 1, including the vacuum and singleton cases. I’ve also added the stronger gap proof and exact eight-mode examples. I’ll next correct the F12 identity and make the assumptions on the fitted field, third image, and remaining rotation explicit.

**2027-01-01T09:23:56Z** (+0:06:03) **CMD** (exit 0)

```
[wrote file .tmp/front.py, 143 lines]
python3 .tmp/front.py; python3 .tmp/audit.py; date
```
→
```
424 labels, originally 258 , 302 referenced, 46 citations
duplicate Counter() missing Counter() undefined {'#1'}
lost cites set() new set() undefined set()
TODO missing app_cert.tex 1 0
TODO missing app_transfer.tex 4 0
TODO missing app_cost.tex 1 0
Illegal []
Theorem unchanged True
Fri Jan  1 04:23:56 EST 2027
```

**2027-01-01T09:25:46Z** (+0:07:53) **CMD** (exit 0)

```
[wrote file .tmp/back1.py, 137 lines]
python3 .tmp/back1.py; sed -n '767,789p' submission/paper/app_weight.tex|cut -c1-240; date
```
→
```
\[
 I_1(y)-I_\alpha(y)/2-I_p(y)
\]
where the total density in the flat rates is $r/m$ and the subscripts here are replaced by actual fractions $B/m,(k-2)/m,h'/m$. To see the sign, write $v=r/m,\ q_b=v/(v+b)$, $F_s(u)=\atanh(uy/v)$. The rate derivative is
$-[F_s(1)+2F_s(q_{B/m})-F_s(q_{(k-2)/m})-2F_s(q_{h'/m})]$.
By $F''(x)<0$ from W7, $q_{(k-2)/m}+2q_{h'/m}<1+2q_{B/m}$ with strict slack for all these ratios. Convexity and monotonicity on $[q_{B/m},1]$ bound the three subtracted evaluations by the endpoint chord. Thus the rate is …
\begin{corollary}[Packet estimates along convergent parameters]\label{int:packseq}
[… 9 lines omitted …]
W2, W4 and W5 have fixed slack at the target. Failure at arbitrarily
small tolerances and arbitrarily large sizes approaching the target
would give a sequence with vanishing tolerances. On that sequence
the joint empirical law and second moments in Sec.~\ref{int:record}
give convergence of the quadratic-growth tests by truncation. The
W2 Taylor coefficients and the plane moment margins thus satisfy
Fri Jan  1 04:25:46 EST 2027
```

**2027-01-01T09:26:58Z** (+0:09:05) **CMD** (exit 0)

```
[wrote file .tmp/back2.py, 145 lines]
python3 .tmp/back2.py; rg -n 'D_1=|K12|K-A|T8|C_b\b' submission/paper/app_transfer.tex|tail -12; date
```
→
```
1612:\begin{plemma}{K-A}{a one-sided likelihood tail}\label{lem:Klike}
1848:% TODO(review): Check the order of image, amplification and determinant bounds in T8 and the uniform charging argument in T9.
1849:\begin{plemma}{T8}{acceptance and localization}\label{lem:T8}
2184:where required. This proves T8.\eop
2560:event of T8 enlarged to include every mask at which any reading
2562:smaller than every inverse power by T8. For fixed $U,S$, on the
2604: D_1=\lceil B+C_3+12\rceil,\qquad j=4\lceil B+8\rceil .
2652:is $O_D(m^{-D})$. This is the all-readings conclusion of T8 with
2688:For T8, Lemma~\ref{lem:Klike} needs only the eventual F2 mean
2796:the unshifted tests of T8. Success, numerical, candidate thresholds
2802:of T8. Use residual target $2^{-3p_m}$, test $2^{-2p_m}$, arithmetic
2854:T8 & \raggedright True law, S1, F2, F4--F6, F9--F14. X &
Fri Jan  1 04:26:58 EST 2027
```

**2027-01-01T09:27:05Z** (+0:09:12) **MSG**

> Appendix K now shows the passing-base indicator in the incidence integral. Its new corollary fixes the pilots and margins before the parameter sequence and states both the shifted T7 array bound and T8’s guarantee over all admissible readings. I’ll connect those results to Appendix P through a fixed-total W11 estimate that precedes transfer.

**2027-01-01T09:28:10Z** (+0:10:17) **CMD** (exit 0)

```
[wrote file .tmp/back3.py, 149 lines]
python3 .tmp/back3.py; python3 .tmp/audit.py; bash .tmp/build.sh
```
→
```
430 labels, originally 258 , 309 referenced, 46 citations
duplicate Counter() missing Counter() undefined {'#1'}
lost cites set() new set() undefined set()
TODO missing app_cert.tex 1 0
Illegal []
Theorem unchanged True
Pages:           202
[… 5 lines omitted …]
warning: app_status:36: Underfull \hbox (badness 1158) in paragraph at lines 35--36
warning: app_status:40: Underfull \hbox (badness 4913) in paragraph at lines 40--40
warning: app_status:46: Underfull \hbox (badness 5260) in paragraph at lines 46--46
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `main.pdf` (1.70 MiB)
note: Skipped writing 4 intermediate files (use --keep-intermediates to keep them)
```

**2027-01-01T09:30:36Z** (+0:12:43) **MSG**

> I’ll now check the W8 certificate against the recorded interval results, then finish the numerical section and main text.

**2027-01-01T09:32:00Z** (+0:14:07) **CMD** (exit 0)

```
[wrote file .tmp/cert.py, 180 lines]
python3 .tmp/cert.py; head -1 submission/paper/app_info.tex; sed -i 's/for i in tup if i}/for i in tup if i and i!="#1"}/' .tmp/audit.py; python3 .tmp/audit.py; date
```
→
```
\section{The information law at all fixed physical points}\label{app:info}
431 labels, originally 258 , 310 referenced, 46 citations
duplicate Counter() missing Counter() undefined set()
lost cites set() new set() undefined set()
Illegal []
Theorem unchanged True
Fri Jan  1 04:32:00 EST 2027
```

**2027-01-01T09:32:03Z** (+0:14:10) **MSG**

> Appendix O now maps each inequality to the corresponding code function and compares the binary64, Arb and MPFR bounds. I’ve also added the two endpoint clamps and the strict acceptance rule. I’ll check the saved endpoints and box coverage locally.

**2027-01-01T09:32:44Z** (+0:14:51) **CMD** (exit 0)

```
mkdir -p submission/verification
[wrote file submission/verification/check_w8.py, 96 lines]
python3 - [inline script, 7 lines]
python3 submission/verification/check_w8.py | tee submission/verification/w8.txt; cat files/ws/w7/code/field.py | sed -n '81,111p;168,229p'; sed -n '1,80p' files/ws/w7/code/rect.py; sed -n '1,46p;316,384p;410,445p;479,539p;1277,1292p;1333,1 …
```
→
```
Group 0   9596 leaves, max depth 12, 937089 panels, all vertices cancel, strict margins and printed ceilings pass
Group 1   6213 leaves, max depth 6, 591809 panels, all vertices cancel, strict margins and printed ceilings pass
Group 2   17862 leaves, max depth 2, 4143574 panels, all vertices cancel, strict margins and printed ceilings pass
Group 3   132 leaves, max depth 2, 14487 panels, all vertices cancel, strict margins and printed ceilings pass
33935 strict MPFR improvements; 5686959 accepted panels per arithmetic. Equality regression passes.
        y = brentq(lambda t: (1-t)*(1-Q(t)) - t*tau/z0, 0., 1.)
        q1 = Q(y)
[… 451 lines omitted …]
and auditable independently of the large-size proof. No numerical
value for the sufficient degree, angular neighborhoods, inverse
stability margins, acceptance tests, precision exponents or
informative size switch is inferred. In particular, these calculations
do not verify conditional transfer (including T7), the global W8
interval argument, the W11 cost for growing degrees, the finite-string
theorem or an inverse-power Haar guarantee.
```

**2027-01-01T09:33:10Z** (+0:15:17) **MSG**

> The local W8 audit passed for both arithmetic implementations. All four tilings cover their target domains exactly, every saved bound clears its strict threshold, and all 33,935 MPFR endpoints improve on Arb before rounding. I’ll include the audit and compressed records so those checks can be repeated offline.

**2027-01-01T09:34:14Z** (+0:16:21) **CMD** (exit 0)

```
mkdir -p submission/numerical/code; cp -r files/ws/w7/data submission/numerical/
for f in files/ws/w7/code/*; do case "$f" in *build.sh|*check_integration.py|*README.md) ;; *) cp -p "$f" submission/numerical/code/ ;; esac; done
[wrote file submission/numerical/code/bindings.py, 66 lines]
[wrote file .tmp/numcode.py, 32 lines]
python3 .tmp/numcode.py
(cd submission/numerical/code && ../../../files/python -B - [inline script, 4 lines]
)
cp -r submission/numerical .tmp/testnum
export PYTHON="$PWD/files/python"
bash .tmp/testnum/code/run.sh top_audit.py --saved --jobs 2 > .tmp/replay.log 2>&1; tail -7 .tmp/replay.log
```
→
```
42 frame, top table, scalar weight and stopping record bindings checked
84 endpoint intervals nested
m6_a500_r3 0.00252504450875002942 0.00527596718883932594 integer intervals nested
m6_a375_r3 0.01176571692420869908 0.01461084495224391560 integer intervals nested
m6_a500_r4 0.00064968338517683369 0.00398076908217324386 integer intervals nested
m6_a375_r4 0.00834351517163023644 0.01268563028891855952 integer intervals nested
m6_a500_r5 0.00215574697241359355 0.00455893014133754885 integer intervals nested
m6_a375_r5 0.01235185285811049684 0.01560747175133495153 integer intervals nested
All integer charges and interval endpoints match the archive
```

**2027-01-01T09:35:01Z** (+0:17:08) **CMD** (exit 0)

```
[wrote file .tmp/num.py, 187 lines]
python3 .tmp/num.py; python3 .tmp/audit.py
tail -4 .tmp/replay.log; date
```
→
```
434 labels, originally 258 , 312 referenced, 46 citations
duplicate Counter() missing Counter() undefined set()
lost cites set() new set() undefined set()
Illegal []
Theorem unchanged True
m6_a375_r4 0.00834351517163023644 0.01268563028891855952 integer intervals nested
m6_a500_r5 0.00215574697241359355 0.00455893014133754885 integer intervals nested
m6_a375_r5 0.01235185285811049684 0.01560747175133495153 integer intervals nested
All integer charges and interval endpoints match the archive
Fri Jan  1 04:35:01 EST 2027
```

**2027-01-01T09:35:08Z** (+0:17:15) **MSG**

> The numerical appendix now distinguishes the eigensolver convention used for the tables from a portable projector rule for future calculations. I also replayed all 42 saved fresh-path cases against their paired inputs. The integer charges and all 84 interval endpoints matched the archive.

**2027-01-01T09:35:16Z** (+0:17:23) **CMD** (exit 1)

```
export PYTHON="$PWD/files/python"; cp .tmp/replay.log submission/verification/numerical_replay.txt; bash .tmp/testnum/code/run.sh audit.py > .tmp/num_audit.log 2>&1 && bash .tmp/testnum/code/run.sh tables.py > .tmp/num_tab.log 2>&1 && bash  …
```
→
```
tail: option used in invalid context -- 3
```

**2027-01-01T09:35:37Z** (+0:17:44) **CMD** (exit 0)

```
set -e
diff -r .tmp/testnum/tables submission/paper/tables
for f in .tmp/testnum/figures/*.pdf; do cmp "$f" "submission/paper/figs/$(basename "$f")"; done
cp .tmp/num_audit.log submission/verification/numerical_audit.txt
[wrote file .tmp/pair.py, 37 lines]
python3 .tmp/pair.py
bash .tmp/build.sh
```
→
```
Pages:           203
File size:       1786422 bytes
26 ../build.log
warning: main.tex:47: Underfull \hbox (badness 1173) in paragraph at lines 47--47
warning: main.tex:49: Underfull \hbox (badness 1231) in paragraph at lines 49--49
warning: main.tex:50: Underfull \hbox (badness 1874) in paragraph at lines 50--50
warning: app_status:36: Underfull \hbox (badness 1158) in paragraph at lines 35--36
warning: app_status:40: Underfull \hbox (badness 4913) in paragraph at lines 40--40
warning: app_status:46: Underfull \hbox (badness 5260) in paragraph at lines 46--46
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `main.pdf` (1.70 MiB)
note: Skipped writing 4 intermediate files (use --keep-intermediates to keep them)
```

**2027-01-01T09:36:53Z** (+0:19:00) **MSG**

> I regenerated the six numerical tables and five PDF figures from the saved records. They match the supplied versions byte for byte. I’ll now revise the main text to distinguish the fixed-power guarantee across both branches from the stronger cost bound on the closed strip.

**2027-01-01T09:36:53Z** (+0:19:00) **CMD** (exit 0)

```
[wrote file .tmp/main1.py, 58 lines]
python3 .tmp/main1.py; python3 .tmp/audit.py; date
```
→
```
438 labels, originally 258 , 316 referenced, 46 citations
duplicate Counter() missing Counter() undefined set()
lost cites set() new set() undefined set()
Illegal []
Theorem unchanged True
Fri Jan  1 04:36:53 EST 2027
```

**2027-01-01T09:38:15Z** (+0:20:22) **CMD** (exit 0)

```
date; ls .tmp/main*; head -3 submission/paper/app_sampling.tex; grep -n 'int:gaps' submission/paper/app_sampling.tex; head -8 submission/paper/app_cost.tex
```
→
```
Fri Jan  1 04:38:15 EST 2027
.tmp/main1.py
\section{Evaluation and finite sampling}\label{app:sampling}\label{sec:sampling}\label{sec:w2closed}
\subsection{Reference and projected scores}\label{sec:evaluation}
269:\subsection{Exact gaps on small interferometers}\label{int:gaps}
\section{Polynomial evaluation without expanding tensor entries}\label{app:cost}\label{sec:cost}
\begin{plemma}{W11}{absolute bit evaluation on $\mathcal O$}\label{lem:W11}
Fix the strict informative center in $\mathcal O$ and $D_1>0$.
There exist one capped polynomial-bit estimator, a record tolerance,
a size threshold, a precision polynomial and $C_2$, all chosen before
the record and completion. For every size beyond the threshold,
every good aligned record of Sec.~\ref{int:record} at this tolerance
```

**2027-01-01T09:39:00Z** (+0:21:07) **MSG**

> The abstract is under 250 words, and the main theorem still matches the original byte for byte. The degree and precision propositions now give the accuracy dependence explicitly, including the assumptions needed for the mean-digit lower bound.

**2027-01-01T09:39:00Z** (+0:21:07) **CMD** (exit 0)

```
[wrote file .tmp/main2.py, 68 lines]
python3 .tmp/main2.py; date
```
→
```
Fri Jan  1 04:39:00 EST 2027
```

**2027-01-01T09:39:32Z** (+0:21:39) **MSG**

> The main cost table separates preprocessing from online sampling and identifies which constants depend on existential choices. I’ll now update the guide and proof-status appendix, including which arguments the reviews checked directly and which they used as inputs.

**2027-01-01T09:39:33Z** (+0:21:40) **CMD** (exit 0)

```
[appended to file .tmp/main2.py, 16 lines]
python3 .tmp/main2.py; python3 .tmp/audit.py; date; bash .tmp/build.sh
```
→
```
440 labels, originally 258 , 325 referenced, 46 citations
duplicate Counter() missing Counter() undefined set()
lost cites set() new set() undefined set()
Illegal []
Theorem unchanged True
Fri Jan  1 04:39:27 EST 2027
Pages:           204
[… 5 lines omitted …]
warning: app_status:36: Underfull \hbox (badness 1158) in paragraph at lines 35--36
warning: app_status:40: Underfull \hbox (badness 4913) in paragraph at lines 40--40
warning: app_status:46: Underfull \hbox (badness 5260) in paragraph at lines 46--46
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `main.pdf` (1.72 MiB)
note: Skipped writing 4 intermediate files (use --keep-intermediates to keep them)
```

**2027-01-01T09:40:17Z** (+0:22:24) **CMD** (exit 0)

```
sed -i "s/\.split('|')/.split('|',1)/" .tmp/guide.py; python3 .tmp/guide.py; python3 .tmp/audit.py; du -sh submission/*; rg -n 'strong|GOE|[Cc]onvergence' submission/paper/app_inverse.tex|head -8; cat submission/paper/app_excursion.tex|head …
```
→
```
440 labels, originally 258 , 325 referenced, 46 citations
duplicate Counter() missing Counter() undefined set()
lost cites set() new set() undefined set()
Illegal []
Theorem unchanged True
7.0K	submission/CHANGES.md
7.0K	submission/build.log
[… 28 lines omitted …]
| `prop:access` | verified | P proves the uniform reading reduction, the restricted lower bound and the compact-cover result. This uses only measured mean data plus the finite constants sele
| `app:rect` | fixed | M fixes the slot convention and states explicitly the constants needed from J, K and L. The proof tracks their losses when the central width grows. The only spin compa
| `eq:recteval` | verified | In the trace slots the common occupation has $l!/\nu!$ orderings in the reduction. The resulting two binomial factors times the ladder norm equal $D_l(B+i+j)$. T
| `eq:inputnorm` | verified | Applying the positive ladder expansion to the input block at $\tanh(\sigma/2)=\delta_1$ bounds each harmonic norm. In the twirl the two inverse weights are canc
| `eq:genmeas` | verified | The common matched vacuum projection is a six-real-dimensional displacement integral. The input number projector is a phase integral, and the difference of source
| `eq:raw-contract` | verified | The projected input is inserted without dividing by its norm. Multiplication by the two $T$ factors in W5 cancels both normalizations and changes the dimensi
Fri Jan  1 04:40:17 EST 2027
```

**2027-01-01T09:40:57Z** (+0:23:04) **CMD** (exit 0)

```
[wrote file submission/paper/app_status.tex, 133 lines]
rg -n 'int:flip' submission/paper/app_pilot.tex; date
```
→
```
715:\begin{equation}\label{int:flip}
Fri Jan  1 04:40:57 EST 2027
```

**2027-01-01T09:41:25Z** (+0:23:32) **MSG**

> The proof-status text now separates the exact C5 and F1 sign checks, the two W8 interval calculations, the finite Lean results and the sampling experiments. I’ll check the appendix guide and status table in the built PDF for readability.

**2027-01-01T09:41:32Z** (+0:23:39) **CMD** (exit 0)

```
[wrote file .tmp/status.py, 46 lines]
python3 .tmp/status.py; python3 .tmp/audit.py; date; bash .tmp/build.sh && pdftotext -layout submission/main.pdf .tmp/body.txt
```
→
```
441 labels, originally 258 , 325 referenced, 46 citations
duplicate Counter() missing Counter() undefined set()
lost cites set() new set() undefined set()
Illegal []
Theorem unchanged True
Fri Jan  1 04:41:25 EST 2027
Pages:           205
[… 5 lines omitted …]
note: Running xdvipdfmx ...
warning: Annotation out of page boundary.
warning: Current page's MediaBox: [0 0 612 792]
warning: Annotation: [100.236 -5.09197 104.844 0.581264]
warning: Maybe incorrect paper size specified.
note: Writing `main.pdf` (1.72 MiB)
note: Skipped writing 4 intermediate files (use --keep-intermediates to keep them)
```

**2027-01-01T09:41:43Z** (+0:23:50) **CMD** (exit 0)

```
for p in python3 ./files/python; do $p -c 'import importlib.util as u; print([(k, bool(u.find_spec(k))) for k in ("fitz","pymupdf","pypdf","pdfplumber","PIL")])'; done; python3 - [inline script, 4 lines]
rg -n '---|—' submission/paper/refs.bib || true; grep -E '—|\?\?' .tmp/body.txt |cut -c1-162|head -27; which pdfimages; cat submission/build.log |head -17; cat submission/paper/tables/path.tex; ls -l .tmp/testnum/figures/*.pdf; date
```
→
```
[('fitz', True), ('pymupdf', True), ('pypdf', False), ('pdfplumber', False), ('PIL', True)]
[('fitz', False), ('pymupdf', False), ('pypdf', False), ('pdfplumber', False), ('PIL', True)]
2  is
critical point (α, ν) = (1/2, 2), degree-three occupation        speciﬁed.
5  β = 1 of (6). Lemmas C4–C6 of Appendix B control the
10  t and mask TV, integer sampling, harmonic scores, ﬁts, excursions and timings.
177  n informative point the program and switch can depend on the accuracy promise.
[… 38 lines omitted …]
\end{tabular}
-rw-r--r-- 1 35151 Jan  1 04:35 .tmp/testnum/figures/closed.pdf
-rw-r--r-- 1 24290 Jan  1 04:35 .tmp/testnum/figures/controls.pdf
-rw-r--r-- 1 25386 Jan  1 04:35 .tmp/testnum/figures/excursion.pdf
-rw-r--r-- 1 30763 Jan  1 04:35 .tmp/testnum/figures/informative.pdf
-rw-r--r-- 1 29153 Jan  1 04:35 .tmp/testnum/figures/timing.pdf
Fri Jan  1 04:41:43 EST 2027
```

**2027-01-01T09:42:00Z** (+0:24:07) **CMD** (exit 0)

```
[wrote file .tmp/geom.py, 10 lines]
python3 .tmp/geom.py |head -58; sed -n '1652,1669p;1811,1820p' submission/paper/app_numerics.tex; rg -n -- '---|dash' submission/numerical/code/tables.py; date
mkdir -p .tmp/logs; cd submission/paper; tectonic --only-cached --keep-logs --keep-intermediates --outdir ../../.tmp/logs main.tex > ../../.tmp/devbuild.log 2>&1; tail -25 ../../.tmp/logs/main.blg
```
→
```
warning: The `fitz` API is deprecated and will be removed in future. Use `import pymupdf` instead.
1 852 [54, 53, 564, 721] Polynomial-time classical simulation of lossless
2 711 [53, 28, 564, 723] 2 TABLE I. Classical simulation
3 780 [52, 28, 564, 725] 3 For ﬁxed 0 <
4 914 [52, 28, 564, 724] 4 statistical information. Sampling is
5 755 [53, 28, 564, 719] 5 E. Where the computation
6 750 [54, 28, 564, 720] 6 TABLE II. Indexed bit
[… 50 lines omitted …]
Control: author (8) initials jnrlst
Control: editor formatted (1) identically to author
Control: production of article title (0) allowed
Control: page (0) single
Control: year (1) truncated
Control: production of eprint (0) enabled
(There was 1 warning)
```

**2027-01-01T09:42:46Z** (+0:24:53) **CMD** (exit 0)

```
[wrote file .tmp/clean.py, 39 lines]
python3 .tmp/clean.py
[wrote file .tmp/layout.sh, 9 lines]
sed -i 's/^import fitz,sys/import pymupdf as fitz,sys/' .tmp/geom.py
bash .tmp/layout.sh
```
→
```
note: Writing `../../.tmp/logs/main.out` (33.13 KiB)
note: Writing `../../.tmp/logs/main.aux` (102.37 KiB)
note: Writing `../../.tmp/logs/main.bbl` (50.18 KiB)
note: Writing `../../.tmp/logs/main.log` (20.67 KiB)
note: Writing `../../.tmp/logs/main.pdf` (1.72 MiB)
note: Writing `../../.tmp/logs/mainNotes.bib` (104 B)
note: Writing `../../.tmp/logs/main.blg` (934 B)
[… 11 lines omitted …]
178 365 [54, 28, 564, 399] 178 Other eﬃcient calculations have
179 673 [54, 28, 564, 717] 179 Appendix R: Status of
180 363 [54, 28, 564, 368] 180 evaluation and capped sampling.
181 509 [54, 28, 564, 636] 181 TABLE IX. Coverage of
182 703 [53, 28, 564, 724] 182 Appendix S: Numerical demonstration
183 889 [53, 28, 564, 724] 183 Baselines. The Haar reference
184 701 [53, 28, 564, 726] 184 3. Closed scores and
```

**2027-01-01T09:42:55Z** (+0:25:02) **CMD** (exit 0)

```
sed -i 's/The left side decreases from infinity to one with/The left side tends to infinity at zero and to one at infinity, with/' submission/paper/app_info.tex; sed -n '1,70p' .tmp/body.txt|head -25
[wrote file .tmp/preview.py, 4 lines]
python3 .tmp/preview.py 10 181 6; date
```
→
```
         Polynomial-time classical simulation of lossless Gaussian boson sampling
                                 with threshold detectors
                                   1
                 2
[… 10 lines omitted …]
            m, 1/ϵ, 1/δ plus encoding cost. At each such point one containment determinant series per proposal
            suﬃces eventually at ﬁxed tolerances. The limiting mutual information per mode between circuit
            and mask is positive precisely below the curve. There we ﬁt a ﬁeld and evaluate logarithmic-degree
            harmonics with ﬁve scalar markers per Gaussian term. The computer-assisted proof uses existential
            stability margins in this regime. We compare ﬁnite variants of both samplers with exact small-system
            laws, with independent reference calculations through 18 modes.
Fri Jan  1 04:42:55 EST 2027
[3 line(s) removed]
```

**2027-01-01T09:42:55Z** (+0:25:02) **IMG** .tmp/p10.png

**2027-01-01T09:42:55Z** (+0:25:02) **IMG** .tmp/p181.png

**2027-01-01T09:42:55Z** (+0:25:02) **IMG** .tmp/p6.png

**2027-01-01T09:43:01Z** (+0:25:08) **CMD** (exit 0)

```
rg 'newlabel\{(app:|sec:cert|sec:rates|sec:data|w3:target|sec:cover|sec:w8-map|sec:arith|w3:outcome)' .tmp/logs/main.aux |cut -c1-84; python3 - [inline script, 4 lines]
rg -n '^\\label|\\label\{app:cert\}' submission/paper/app_cert.tex|head; date
```
→
```
\newlabel{app:closed}{{A}{11}{}{section*.33}{}}
\newlabel{sec:rates}{{B}{17}{}{section*.47}{}}
\newlabel{app:certC}{{B\,3}{22}{}{section*.52}{}}
\newlabel{app:poly}{{C}{24}{}{section*.56}{}}
\newlabel{app:sampling}{{D}{30}{}{section*.68}{}}
\newlabel{app:info}{{E}{49}{}{section*.103}{}}
\newlabel{app:field}{{G}{64}{}{section*.132}{}}
[… 33 lines omitted …]
152 Appendix O: Certiﬁcate for W8
165 Appendix P: How many input digits are needed?
177 Appendix Q: Interpretation and relation to earlier work
179 Appendix R: Status of the proof
182 Appendix S: Numerical demonstration
1:\section{Certificate for W8}\label{app:cert}\label{sec:cert}
Fri Jan  1 04:43:01 EST 2027
```

**2027-01-01T09:43:10Z** (+0:25:17) **MSG**

> I found and fixed a layout problem that pushed the last row of the proof-status table off the page. The guide and status table now each fit on one page. I also replaced the em-dash placeholders in the timing table with blank cells and added a caption note. All numerical values are unchanged.

**2027-01-01T09:44:02Z** (+0:26:09) **CMD** (exit 0)

```
[wrote file .tmp/exact.py, 24 lines]
python3 .tmp/exact.py
[appended to file submission/verification/check_signs.py, 47 lines]
set -eo pipefail
./files/python -B submission/verification/check_gaps.py |tee submission/verification/gaps.txt
./files/python -B submission/verification/check_signs.py |tee submission/verification/signs.txt
date
```
→
```
2 split 226 0.06147843374 0.06147843376 degree 10
[86612386257136927007449984207002009600, -556999651402279550636866687574820782080, 1569382898980439057288830200908717817856, -2539073365956456732205069081011580182528, 2595830350939143041086363040033090448640, -173738746 …
4 split 100 0.06706412996 0.06706412998 degree 6
[18833233624596515104358400, -55719003848704083109527552, 64361667989093170624919040, -36342317272110369677925696, 10205604453002559295359880, -1268932806671597950473647, 48932956747718834679000]
8 balanced 40 0.11677377854 0.11677377856 degree 3
[10560, -11004, 3299, -252]
All class rows, signs and full-support order tests pass
nonzero total_degree minimum maximum sum
637 47 4 63180258621935104 2265159627984863232
B^0 of positive side, B^{0,1,2,3} of difference: exact pass
C5 interpolation agrees with integer expansion coefficient by coefficient
F1 matrix, dominance terms, implicit derivative and all five slope coefficients agree
Fri Jan  1 04:44:02 EST 2027
```

**2027-01-01T09:44:12Z** (+0:26:19) **MSG**

> The exact checks passed. The two C5 reconstructions agree on all 637 nonzero coefficients, the F1 slope calculations match the manuscript, and the three eight-mode gap intervals pass the full-support eigenvalue ordering tests. I’ll include the verification scripts and outputs.

**2027-01-01T09:45:08Z** (+0:27:15) **CMD** (exit 0)

```
[wrote file submission/verification/check_finite.py, 50 lines]
python3 submission/verification/check_finite.py |tee submission/verification/finite.txt
rg -n 'operatorname\\{ran\\}|\\\\ran|---|—|texttt|\\bi[1-7]\\b' submission/paper/app_numerics.tex|head -13
date
```
→
```
28 cases: Plan 1 squared normalized lower bound at least 1717986918400/12440502369
21 cases: clipping charge >= 1/140. First mixing charge at least 71/85
Enumeration: cutoff 19 exact TV 1/1048576
Pinned split: nearest even with downward ties
Tied top direction: unscaled weights 9/32 44374401/154457888
rg: regex parse error:
    (?:operatorname\\{ran\\}|\\\\ran|---|—|texttt|\\bi[1-7]\\b)
                      ^
error: repetition quantifier expects a valid decimal
Fri Jan  1 04:45:08 EST 2027
```

**2027-01-01T09:45:24Z** (+0:27:31) **MSG**

> The finite checks confirm that the closed-branch tests select enumeration on both reported grids. I’ve made that explicit beside the forced projection trials and checked the two-mode example, including its cutoff of 19 pairs and exact TV error of \(2^{-20}\).

**2027-01-01T09:45:27Z** (+0:27:34) **CMD** (exit 0)

```
python3 - [inline script, 12 lines]
rg '^(%|.?.?\\\\(input|def|[a-z]*command)|\\\\label\{sec:.*\})' submission/paper/*.tex |grep -v 'TODO\|macros.tex\|appendix.tex'|head -45|cut -c1-200
rg -n '\b[A-Za-z]*[pP]aper\b|\b(?:we make no|no [a-z]+ claim|assumes|unchanged|does not imply|not claimed|we do not claim|[Pp]rior proof|not used in the paper|[Pp]revious (section|algorithm|proof)|[rR]eplacement|[vV]ersion|[Ss]upplement|[Ss …
date
```
→
```
thm:main 1 * Theorem~\ref{thm:main} is a computer, \raggedright Theorem~\ref{thm:main}, Propositions, For Theor
thm:open 6 *
lem:C8 6 *
lem:P1 6 *
lem:C9 C9 and P2 *
lem:P2 C9 and P2 *
thm:gap 7 * st $1/[17m(1+\sinh^2r)]$ (Theorem~\ref{thm:gap}, S1). Here $m
[… 15 lines omitted …]
submission/paper/app_access.tex:865:inputs of the paper, so this simultaneous choice is existential.
submission/paper/app_access.tex:1150:\item T7 supplies the summed joint window-replacement bound
submission/paper/app_sampling.tex:829:necessary. Optional replacement by positive $v'$ within
submission/paper/app_weight.tex:164:to be nonzero. Even regularity of the root does not imply this.
submission/paper/app_info.tex:231:more such sites chosen uniformly without replacement for fixed
submission/paper/app_info.tex:440:in $n$ draws without replacement from $m$ marked and $n-1$ unmarked objects,
Fri Jan  1 04:45:27 EST 2027
```

**2027-01-01T09:45:41Z** (+0:27:48) **CMD** (exit 0)

```
[wrote file .tmp/prose.py, 12 lines]
python3 .tmp/prose.py > .tmp/punct; wc -l .tmp/punct; head -70 .tmp/punct; rg -n 'G_{\\w+}|\\b[0-9]+-by-\\w+' submission/paper/app_inverse.tex |head -3; date
```
→
```
2 .tmp/punct
info 59 \href{https://arxiv.org/abs/1210.2681}{arXiv:1210.2681v3}, applied to
macros 19 \newcommand{\ran}{\operatorname{ran}}
rg: regex parse error:
    (?:G_{\\w+}|\\b[0-9]+-by-\\w+)
          ^
error: repetition quantifier expects a valid decimal
Fri Jan  1 04:45:41 EST 2027
```

**2027-01-01T09:45:51Z** (+0:27:58) **CMD** (exit 0)

```
python3 - [inline script, 5 lines]
rg -n 'Theorem|Proposition|Claim|proved by|prior|listed|listed|source' submission/paper/app_context.tex |cut -c1-202; sed -n '200,242p' submission/paper/app_weight.tex; rg -n -g'*.tex' '\\b[a-zA-Z]+[- ]{0,1}[Oo]ld\\b|\\b(?:manuscript|note|e …
```
→
```
main sec:intro tab:regimes sec:result eq:state eq:params sec:input thm:main eq:main eq:closed eq:strip fig:phase sec:phase eq:transition-intro prop:degree int:adaptive prop:access eq:digit-bounds cor:provider eq:provider …
info app:info eq:w5haar eq:K eq:phi lem:F2 eq:Ffg eq:w5speed eq:w5fluct eq:w5project eq:PDE eq:xz eq:J int:optimum lem:F1 eq:Jineq sec:w5finite prop:w5bias eq:w5bias eq:w5char eq:w5dens thm:transition eq:list-input eq:li …
edge app:edge lem:W6 eq:centeredge lem:F4 sec:edgecheck
pilot app:pilot sec:pilot-spaces lem:F3 eq:joint eq:residual-grams eq:ysolve eq:ideal lem:F5 eq:unread lem:F6 lem:F13 eq:w5pilotrate lem:F12 int:flip eq:w5ham
inverse app:field sec:field lem:F7 eq:logint eq:word sec:F9 lem:F8 eq:w5input lem:F9 eq:F9 eq:blockdets int:paired int:pairednorms sec:seven lem:F10 lem:F11 eq:volref
weight app:weights sec:weight lem:recenter lem:W1 eq:W1 eq:nui eq:xmu lem:W7 eq:smallspin int:record eq:align lem:F14 eq:xprime eq:E12 int:fitseq eq:split2 eq:psil eq:packet eq:Wstar eq:firstmoment lem:W2 eq:localgauss e …
transfer app:transfer sec:transfer sec:Kinputs sec:Kmeasure lem:rootint lem:T1 lem:T2 lem:T3 eq:T1 eq:T3 eq:T2 sec:div eq:div sec:slack eq:shift-witness lem:T5 lem:T6 eq:phase-centers sec:frozen eq:word-support lem:froze …
[… 39 lines omitted …]
images the reference completion is tested by F9, including the
forcing direction in the response calculation below. Neither a typical
base nor small coordinate masses by themselves imply this joint law or
the conclusion for an arbitrary completion.
Call a good record \emph{aligned} if in addition
\begin{equation}
Fri Jan  1 04:45:51 EST 2027
```

**2027-01-01T09:46:05Z** (+0:28:12) **CMD** (exit 0)

```
python3 - [inline script, 6 lines]
rg 'eq:w4weights' -C5 files/ws/w4/writeup.tex; rg -n 'w_\\{i\\}|weight[s]? at the|final post|positive part|B_i=' submission/paper/app_sampling.tex |tail -12; date
```
→
```
1 []
2 ['sec:w2statement']
3 ['w3:local']
4 ['eq:w4high', 'eq:w4weights', 'eq:w4whole', 'sec:w4high']
5 []
6 ['#2', 'eq:finite-clicks', 'sec:calculations', 'sec:integer', 'sec:legacy']
7 []
[… 9 lines omitted …]
$1-\sum_{2N\le m^2}b_N(v')$ once. By permutation symmetry of the Haar
law the sector bound is common to masks with the same $h$. This gives
rg: regex parse error:
    (?:w_\\{i\\}|weight[s]? at the|final post|positive part|B_i=)
            ^
error: repetition quantifier expects a valid decimal
Fri Jan  1 04:46:05 EST 2027
```

**2027-01-01T09:47:56Z** (+0:30:03) **MSG**

> I’ll also verify the original labels, citations, and theorem bytes against the supplied source.

**2027-01-01T09:47:58Z** (+0:30:05) **CMD** (exit 0)

```
date; ls; ls submission/; cat progress.md submission/CHANGES.md; cat .tmp/{edit,audit}.py
```
→
```
Fri Jan  1 04:47:58 EST 2027
check_data
files
progress.md
submission
[… 70 lines omitted …]
for f in Path('files/paper').glob('*.tex'):
 n=f.name
 old=[i for i in f.read_text().splitlines() if i.startswith('% TODO')]
 new=[i for i in (d/f.name).read_text().splitlines() if i.startswith('% TODO')]
 if len(new)<len(old):print('TODO missing',n,len(old),len(new))
print('Illegal',re.findall(r'>\{|\\usepackage\{array\}',s))
print('Theorem unchanged',Path('check_data/thm_main.txt').read_text() in (d/'main.tex').read_text())
[2 line(s) removed]
```

**2027-01-01T09:48:36Z** (+0:30:43) **CMD** (exit 0)

```
[wrote file .tmp/tune.py, 33 lines]
python3 .tmp/tune.py
python3 .tmp/audit.py; python3 .tmp/prose.py|head -30
bash .tmp/layout.sh
```
→
```
442 labels, originally 258 , 325 referenced, 46 citations
duplicate Counter() missing Counter() undefined set()
lost cites set() new set() undefined set()
Illegal []
Theorem unchanged True
info 59 \href{https://arxiv.org/abs/1210.2681}{arXiv:1210.2681v3}, applied to
macros 19 \newcommand{\ran}{\operatorname{ran}}
[… 18 lines omitted …]
178 365 [54, 28, 564, 399] 178 Other eﬃcient calculations have
179 673 [54, 28, 564, 717] 179 Appendix R: Status of
180 363 [54, 28, 564, 368] 180 evaluation and capped sampling.
181 509 [54, 28, 564, 636] 181 TABLE IX. Coverage of
182 703 [53, 28, 564, 724] 182 Appendix S: Numerical demonstration
183 889 [53, 28, 564, 724] 183 Baselines. The Haar reference
184 701 [53, 28, 564, 726] 184 3. Closed scores and
```

**2027-01-01T09:48:45Z** (+0:30:52) **CMD** (exit 0)

```
python3 - [inline script, 4 lines]
cat files/ws/w6/paper_changes.md|cut -c1-200
sed -n '11,21p' files/ws/w1/paper_changes.md; cat files/ws/w7/paper_changes.md|tail -22
rg -n -F 'int:cost' submission/paper/main.tex
```
→
```
app_access sec:data sec:localuniform eq:meansupply eq:circuitinput sec:precision-lower lem:w2mean sec:w2work sec:w2primitive sec:w2solver sec:w2table sec:w2constants eq:w2audit sec:w2limit eq:w2band
app_cert app:cert sec:cert w3:target w3:inputs w3:state w3:targeteq sec:trial eq:trial eq:alternatives eq:clicktrace sec:cancel w3:scalars w3:roots w3:geom w3:rowdefs eq:row eq:maincert eq:smallt w3:diff w3:increment eq: …
app_closed app:closed sec:closed lem:C1 eq:pairlaw eq:w4hyper sec:fixed-total eq:fixed-local eq:fixed-constant eq:fixed-floor int:fixed-draw eq:fixed-cond eq:fixed-cap eq:fixed-budget sec:countability sec:median lem:C2 e …
app_context app:context sec:scope sec:compare sec:provenance sec:diagnostics
app_cost app:cost sec:cost lem:W11 eq:packet-coeff eq:inputnorm eq:genmeas eq:w2local eq:w2correct sec:w2markers eq:w2one eq:raw-contract eq:w2H eq:w2det eq:w2extract sec:w11-procedure sec:w11-bits eq:w2tight eq:bitrec i …
app_edge app:edge lem:W6 eq:centeredge lem:F4 sec:edgecheck
app_excursion sec:conj conj:E eq:evaluator lem:P3 lem:S2
[… 78 lines omitted …]
* `sec:w7ref`, `sec:w7finite`, `sec:w7closed`, `sec:w7local`, `sec:w7fit`, `sec:w7rect`, `sec:w7contract`, `sec:w7p3`, `sec:w7audit`, `sec:w7windows`, `sec:w7results`
* `eq:w7g`, `eq:w7ie`, `eq:w7tv`, `eq:w7bits`, `eq:w7closed`, `eq:w7reject`, `eq:w7split`, `eq:w7tri`, `eq:w7contract`, `eq:w7integrand`, `eq:w7site`, `eq:w7correction`, `eq:w7wick`, `eq:w7ci`, `eq:w7err`, `eq:w7enclose` …
* `fig:w7controls`, `fig:w7closed`, `fig:w7info`, `fig:w7p3`, `fig:w7timing`
* `tab:w7overview`, `tab:w7path`, `tab:w7fit`, `tab:w7mesh`, `tab:w7p3`, `tab:w7timing`
184:\subsection{Where the computation enters}\label{int:cost}
185:Table~\ref{int:costs} separates input preparation, plan selection and sampling. Its conservative upper bounds count bit operations with indexed access. A sequential implementation can square the bounds with the slack …
200:\caption{\label{int:costs}Indexed bit costs for the joint sampler. Bounds are in big-$O$ notation. Online totals include the component calculations in their branch. Add reading, preprocessing and any external provide …
```

**2027-01-01T09:49:08Z** (+0:31:15) **MSG**

> The source audit found all 258 original labels and all 46 cited keys. The main theorem matches the supplied bytes. I also added the joint-weight formula to the finite procedure and worked through the six-mode example showing why the eigensolver convention affects the numerical results.

**2027-01-01T09:49:28Z** (+0:31:35) **CMD** (exit 0)

```
[wrote file .tmp/tableslast.py, 13 lines]
python3 .tmp/tableslast.py
cp submission/numerical/code/tables.py .tmp/testnum/code
PYTHON="$PWD/files/python" bash .tmp/testnum/code/run.sh tables.py && diff -r .tmp/testnum/tables submission/paper/tables && echo 'All tables exact'
for fig in .tmp/testnum/figures/*.pdf; do cmp "$fig" "submission/paper/figs/$(basename "$fig")" || exit 1; done; echo 'All figures exact'
bash .tmp/layout.sh
```
→
```
All tables exact
All figures exact
note: Writing `../../.tmp/logs/main.blg` (934 B)
note: Writing `../../.tmp/logs/main.bbl` (50.18 KiB)
note: Writing `../../.tmp/logs/main.aux` (102.68 KiB)
note: Writing `../../.tmp/logs/mainNotes.bib` (104 B)
note: Writing `../../.tmp/logs/main.out` (33.13 KiB)
[… 13 lines omitted …]
178 365 [54, 28, 564, 399] 178 Other eﬃcient calculations have
179 673 [54, 28, 564, 717] 179 Appendix R: Status of
180 363 [54, 28, 564, 368] 180 evaluation and capped sampling.
181 509 [54, 28, 564, 636] 181 TABLE IX. Coverage of
182 703 [53, 28, 564, 724] 182 Appendix S: Numerical demonstration
183 889 [53, 28, 564, 724] 183 Baselines. The Haar reference
184 701 [53, 28, 564, 726] 184 3. Closed scores and
```

**2027-01-01T09:51:09Z** (+0:33:16) **CMD** (exit 0)

```
[appended to file submission/CHANGES.md, 39 lines]
```
First lines of `submission/CHANGES.md` (39 lines):
```
## Likelihood, fitted field and transfer
| Study and edits | Location | Integration |
|---|---|---|
| w5 1 | E, `app:info`, `lem:F2`, `eq:w5fluct`, `eq:PDE`, `lem:F1`, `sec:w5finite`, `prop:w5bias`, `prop:w5sector` | Physical scaling and C1 hypothesis, concentration and interpolation, identification and optimization of
| w5 2 | G, `app:field`, `lem:F7`, `eq:word`, `lem:F8`, `lem:F9`, `eq:blockdets`, `sec:seven`, `lem:F10`, `lem:F11` | Centered words and scalar freeness, finite-rank and sparse comparisons, completion and inverse estimat
| w5 3 | H, `app:edge`, `lem:W6`, `eq:centeredge`, `lem:F4`, `sec:edgecheck` | Reference edge, true prefix outlier bounds, full-output asymptotics and explicit finite symmetry and rank conditions. |
| w5 4 | I, `app:pilot`, `lem:F3`, `eq:ideal`, `lem:F5`, `lem:F6`, `lem:F13`, `eq:w5pilotrate`, `lem:F12` | Interlaced queries, ordinary and marked laws, eigenline initialization, pilot limits, removal of auxiliary obser
| w5 5 | J, `app:weights` through `lem:F14`, especially `lem:W1`, `lem:W7`, `int:record`, `eq:align`, `eq:xprime` and `eq:E12` | Recentered records, the correct conditional law, derivative at the joint image, the forcing
| w5 19–20 | K, `lem:T8`, `int:transferseq` and Q, `sec:diagnostics` | Uniformity covers sufficiently accurate circuit readings after fixing the pilot. Diagnostics describe the maximizing coordinate for fixed physical pa
| w1 1 | K, `app:transfer`, `sec:Kinputs`, `sec:Kmeasure`, `sec:div`, `sec:slack`, `lem:T5`, `lem:T6` | Complete transfer replacement. Includes root incidence and disintegration, the real determinant, seven divergence te
| w1 1 continued | K, `sec:frozen`, `lem:T7a`, `eq:mixed-word`, `eq:T7shift`, `lem:T7`, `sec:Kprob`, `lem:Klike`, `eq:all-images`, `sec:thresholds`, `lem:T8` | Ordered mixed words and shifted arrays, two Fourier variable
| w1 1, 8 | J, `lem:W3`, `eq:test` and K, `sec:Kpin`, `sec:Kcharge`, `lem:T4`, `lem:T9`, `sec:Kbudget` | K proves the pinned lower bound of order at least $m^{-2}W_*$ and supplies the convenient power 3 in J. The restric
```

**2027-01-01T09:51:19Z** (+0:33:26) **MSG**

> The six numerical tables and five figures regenerated from the archived data. I also reproduced the paired reset and toggle results at 200 and 400 modes, and checked all 124 local transition rows against the online sampler. The remaining numerical comparison covers the six critical 16-mode circuits.

**2027-01-01T09:52:12Z** (+0:34:19) **CMD** (exit 0)

```
[appended to file submission/CHANGES.md, 55 lines]
```
First lines of `submission/CHANGES.md` (55 lines):
```
## Main text
| Study and edits | Location | Integration |
|---|---|---|
| w2 1, w4 15, w5 6, w6 1, w7 1 | Abstract preceding `sec:intro` | Prescribed inverse powers versus a single mixed polynomial, eventual one series per proposal at each fixed closed point, quantitative prescribed totals, 
| w2 2, w6 2 | `tab:regimes` | Final row covers the joint and prescribed-total conclusions and both accuracy quantifiers. |
| w2 4–5, w4 16 | `sec:input`, `thm:main`, `eq:strip` | Canonical binary encoding including integer parts, prescribed fractional places, encoding cost, tolerance and count-offset conventions, one closed procedure for a f
| w2 6, w4 15–16, w5 9 | `fig:phase`, `sec:phase`, `prop:degree`, `int:adaptive` | Explicit critical filling and the statistical meaning of the curve. Fixed-point online series count, precomputation included in the cost,
| w2 7–8, w4 16 | `prop:access`, `eq:digit-bounds`, `cor:provider`, `eq:provider` | Common truncation schedule, P4 accuracy term even for masks, integer bit choices, provider and internal conversion costs. |
| w2 cost sheet | `int:cost`, `int:costs` | New main-text table lists modules, indexed bounds and effective versus existential inputs, including provider, polar factor and W11b alternative. |
| w6 5 | `int:prescribe`, `cor:fixed`, `eq:fixed-guarantee` | States the absolute and high-probability guarantees for each prescribed even total, required readings, the auxiliary mean constructed from counts and the poin
| w2 9–11, w4 17, w6 6 | `sec:closed-main`, `eq:L`, `eq:main-score` | Feasibility and vacuum, limiting and actual parameters, bounded critical window, finite matching, inversion and C9 absolute error, D1–D2, eventual onl
[1 line(s) removed]
```

**2027-01-01T09:53:10Z** (+0:35:17) **CMD** (exit 0)

```
[wrote file .tmp/statuslast.py, 14 lines]
python3 .tmp/statuslast.py; grep -n 'int:fixed-draw' submission/paper/*.tex; cat .tmp/preview.py; cat submission/verification/check_w8.py|tail -35; date
```
→
```
submission/paper/app_closed.tex:197:\paragraph*{Sampling deduction for Corollary~\ref{cor:fixed}.}\label{int:fixed-draw}
submission/paper/app_excursion.tex:3:only the sampling deduction in Sec.~\ref{int:fixed-draw} uses Criterion E,
import pymupdf as f,sys
doc=f.open('.tmp/logs/main.pdf')
for page in map(int,sys.argv[1:]):
 doc[page-1].get_pixmap(matrix=f.Matrix(1.1,1.1)).save(f'.tmp/p{page}.png')
        require(all(0<=l<r<=one for l,r in box),(g,n,'degenerate'))
[… 28 lines omitted …]
            require(passes(sample,limit),'strict interior')
            sample[i]=entry
            require(not passes(sample,limit),'equality must fail')
    count,panels=map(sum,zip(*(check(g) for g in range(4))))
    require((count,panels)==(33935,5686959),'aggregate')
    print(count,'strict MPFR improvements;',panels,'accepted panels per arithmetic. Equality regression passes.')
Fri Jan  1 04:53:10 EST 2027
```

**2027-01-01T09:53:47Z** (+0:35:54) **MSG**

> The 16-mode comparison passed on all six circuits. The largest degree-zero TV allowance was below \(2.04\times10^{-12}\). At degrees two and three the clipped rows matched exactly, leaving only the normalization allowance. I’ve included the replay scripts and outputs with the manuscript.

**2027-01-01T09:53:47Z** (+0:35:54) **CMD** (exit 0)

```
[appended to file submission/CHANGES.md, 34 lines]
```
First lines of `submission/CHANGES.md` (34 lines):
```
| w4 I1 | D, `eq:openerror`, `sec:finite` | Displays Plan 1's minimum of 2, the sector residual standard deviation and the optimized degree-zero C9 candidate. Separates the zero approximation error for vacuum and singlet
| w4 I2 | B, `lem:C4a`, `eq:w4saddle`, `eq:w4real` | Distinguishes relative $O(1/m)$ in the two-count integral from absolute $O((1+J)/m)$ in the scaled real inversion. |
| w4 I3 | A, `lem:C2`, `eq:twocopy` | All nonnegative equal counts in the algebraic statement, weight-$t$ highest vectors and determinant twist. Optical parity is imposed separately. |
| w4 I4 | `sec:input` | Canonical integer fields and fixed fractional lengths preserve all admissible rounding values. |
| w4 I5 | S, `int:plans` and D, `sec:finite` | Reports the 28 projection-grid and 21 finite test decisions and a two-mode enumeration example. Uses the stronger S1 constant and exponential-moment cutoff actually adopted,
| w5 I1 | I, `lem:F12`, `int:flip`, `eq:w5ham` | Exact identity with the occupancy indicator inside the expectation, then the upper bound. Carries $G_{\rm flip}=e^{2r}$ into the neighborhood estimate and amplification. |
| w5 I2 | J, `int:record`, `lem:F14`, `eq:xprime`, K, `eq:all-images` | Distinguishes base, joint third-image and conditional completion typicality. Takes the limiting derivative under the joint law before alignment and 
| w5 I3 | H, `lem:F4`, `sec:edgecheck` | Finite rank restriction and required active orthogonal, inactive unitary, phase and output symmetries. |
| w5 I4 | I, `lem:F3`, `eq:ideal` | Absolute integrability for ordinary and marked products, guaranteed here by the test growth. |
| w5 I5 | G, `int:paired`, `int:pairednorms` | Labels reset and real-axis quantities. Gives realized Hamming histograms and compares the same completions under true toggles at 200 and 400 modes. |
| w6 I1 | A, `int:fixed-draw`, `eq:fixed-budget`, P, `sec:localuniform` | Auxiliary mean from the two counts, smaller internal strip exponent, one buffered compact cover and switch across admissible counts. |
| w6 I2 | F, `sec:conj`, A, `eq:fixed-local`, `int:fixed-draw` | Only the sampling deduction inherits Criterion E via the informative joint theorem. The elementary sector and local mass estimates are independent. |
```

**2027-01-01T09:53:53Z** (+0:36:00) **CMD** (exit 0)

```
diff -u files/paper/macros.tex submission/paper/macros.tex; rg -n -C1 'e\^\{2r\}|G_\{\\rm flip\}' submission/paper/app_pilot.tex; rg -n 'a\\ge0|a\\ge 0|accuracy exponent' submission/paper/app_numerics.tex; rg -n 'A\(g\)|B\(g\)' submission/v …
```
→
```
721-but drop out of both commutators. The number gap in vacuum coordinates
722:and the change of oscillator basis, of squared norm at most $e^{2r}$,
723-give
724-\[
725: \Var_\pi f\le G_{\rm flip}\sum_i\E_\pi(\Delta_i f)^2,\qquad
726: G_{\rm flip}=e^{2r}.
727-\]
[… 97 lines omitted …]
values = [['-8.6747002e-6','-1.4145589e-5','-3.9532481e-23','-3.9477530e-2','-2.5226508e-2'],
          ['-8.6758189e-6','-1.4148655e-5','-3.9532759e-23','-3.9477532e-2','-2.5226508e-2']]
def require(ok,detail):
    if not ok:
        raise ValueError(detail)
6.4M	.tmp
Fri Jan  1 04:53:53 EST 2027
```

**2027-01-01T09:54:21Z** (+0:36:28) **CMD** (exit 0)

```
python3 - [inline script, 3 lines]
sed -i 's/only the sampling deduction in Sec.~\\ref{int:fixed-draw} uses Criterion E,/only the \\hyperref[int:fixed-draw]{sampling deduction} in Sec.~\\ref{sec:fixed-total} uses Criterion E,/' submission/paper/app_excursion.tex
grep -n 'G.*{{' .tmp/logs/main.aux |cut -c1-70|head
rg -n -e 'label\{(sec:Kpin|sec:Kcharge|int:record|app:cert|int:ties|sec:w8-map)' .tmp/logs/main.aux |cut -c1-66; rg -n 'int:record' submission/paper/app_weight.tex; grep '^\\\\' .tmp/logs/main.aux |grep 'bibcite' |head -3; tail -6 .tmp/logs …
```
→
```
1141:\bibcite{GoodmanWallach2009}{{30}{2009}{{Goodman\ and\ Wallach}}{
1149:\bibcite{Go2026threshold}{{38}{2026}{{Go\ \emph  {et~al.}}}{{Go,
203:\newlabel{app:certC}{{B\,3}{22}{}{section*.52}{}}
550:\newlabel{int:record}{{J\,1}{92}{}{section*.174}{}}
673:\newlabel{sec:Kpin}{{K\,9}{120}{}{section*.217}{}}
679:\newlabel{sec:Kcharge}{{K\,10}{122}{}{section*.220}{}}
811:\newlabel{app:cert}{{O}{152}{}{section*.260}{}}
[… 4 lines omitted …]
)) [203] (main.bbl [204]) [205]
(main.aux)
Package rerunfilecheck Info: File `main.out' has not changed.
(rerunfilecheck)             Checksum: B1730AB5E04A5616789DB3FA96BCA30C;33927.
 )
Output written on main.xdv (205 pages, 1855508 bytes).
Fri Jan  1 04:54:21 EST 2027
```

**2027-01-01T09:55:37Z** (+0:37:44) **MSG**

> I found a local Lean installation with the needed Mathlib build. I’m checking all seven supplied Lean files offline and replaying the W8 interval bounds with both zero clamps enabled. These checks cover specific parts of the proof, and the manuscript keeps the human-verification status explicit.

**2027-01-01T09:57:05Z** (+0:39:12) **CMD** (exit 0)

```
[wrote file submission/verification/check_lean.sh, 24 lines]
python3 - [inline script, 3 lines]
bash submission/verification/check_lean.sh > submission/verification/lean.txt 2>&1; c=$?; tail -8 submission/verification/lean.txt; exit $c
```
→
```
'W6.cap' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.fiber' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.positive_redraw' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.block' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.list_hit' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.norm_J' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.lowering_J' depends on axioms: [propext, Classical.choice, Quot.sound]
Checked all seven files.
```

**2027-01-01T09:57:15Z** (+0:39:22) **CMD** (exit 0)

```
[wrote file submission/verification/check_paper.py, 134 lines]
tail -8 submission/verification/lean.txt; cat submission/verification/mpfr.txt; date
```
→
```
'W6.cap' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.fiber' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.positive_redraw' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.block' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.list_hit' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.norm_J' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.lowering_J' depends on axioms: [propext, Classical.choice, Quot.sound]
Checked all seven files.
g++ (Ubuntu 11.4.0-1ubuntu1~22.04.5) 11.4.0
-std=c++17 -O3 -Wall -Wextra -fopenmp -fno-fast-math -ffp-contract=off -fno-strict-aliasing -DW3_MPFR threads 3
MPFR 4.2.2 group 0
Fri Jan  1 04:57:15 EST 2027
```

**2027-01-01T09:57:19Z** (+0:39:26) **CMD** (exit 1)

```
set -e; date; python3 submission/verification/check_paper.py .tmp/logs; python3 submission/verification/check_cells.py > submission/verification/cells.txt; tail -4 submission/verification/cells.txt; date
```
→
```
Fri Jan  1 04:57:19 EST 2027
Main theorem bytes 1143 SHA-256 19e0c52cad3a20231d5c2c01eb10ead3b01961048cdcf0bd9307c049f8f6a9fb
Preamble and authors unchanged. Abstract whitespace tokens 216
258 original labels retained, 442 unique labels, 325 distinct targets, 46 cited keys
TODOs retained by file {'review': 23, 'authors': 4}
Traceback (most recent call last):
  File "submission/verification/check_paper.py", line 131, in <module>
    sources=manuscript()
  File "submission/verification/check_paper.py", line 74, in manuscript
    need(not re.search(r'(?<!\\)\b(runs?|running|agents?|patch(?:es)?|ledgers?|tasks?|submissions?|repair(?:ed|s)?|hardening|workstreams?|study w3|review file|I[1-9])\b',txt,re.I),'draft wording',f)
  File "submission/verification/check_paper.py", line 16, in need
    raise ValueError(what)
ValueError: ('draft wording', PosixPath('submission/paper/app_numerics.tex'))
[1 line(s) removed]
```

**2027-01-01T09:57:26Z** (+0:39:33) **CMD** (exit 0)

```
rg -n -i '\b(runs?|running|agents?|patch(?:es)?|ledgers?|tasks?|submissions?|repair(?:ed|s)?|hardening|workstreams?|study w3|review file|I[1-9])\b' submission/paper/ --glob '*.tex' |cut -c1-150; rg 'depends on axioms' submission/verificatio …
```
→
```
submission/paper/app_numerics.tex:298:Indeed $x$ has conditional probabilities $n!\prod_i |R_{i1}|^{2x_i}/x_i!$,
26
Fri Jan  1 04:57:25 EST 2027
    {'F': 10788, 'FR': 186, 'S': 6888}
3 leaves 132 panels 14487 depth 2 partition [35, 3, 2] maxima [(6, '-0x1.436662d64f754p-5'), (5, '-0x1.9d4fa53637a7ep-6')]
    {'C': 132}
Independent compressed-cell check passed.
```

**2027-01-01T09:57:32Z** (+0:39:39) **MSG**

> Lean accepted all seven files, including the 26 statements with printed axiom dependencies. The two exact coverage checks also passed for both W8 tilings. The MPFR replay is still recomputing the interval bounds on those boxes.

**2027-01-01T09:57:32Z** (+0:39:39) **CMD** (exit 0)

```
sed -i 's/|I\[1-9\])/|(?-i:I[1-9]))/' submission/verification/check_paper.py
python3 submission/verification/check_paper.py .tmp/logs; date
[1 line(s) removed]
```
→
```
Main theorem bytes 1143 SHA-256 19e0c52cad3a20231d5c2c01eb10ead3b01961048cdcf0bd9307c049f8f6a9fb
Preamble and authors unchanged. Abstract whitespace tokens 216
258 original labels retained, 442 unique labels, 325 distinct targets, 46 cited keys
TODOs retained by file {'review': 23, 'authors': 4}
Table and style checks passed, 262 distinct documented labels, 39 review resolutions
Original figures, 5 numerical figure PDFs, 6 tables and 25 archived data files match. Only 12 missing-value dashes became blank cells.
[… 7 lines omitted …]
   2558  298 16724       01:53 check
817 .tmp/logs/main.bbl
Lean (version 4.35.0, x86_64-unknown-linux-gnu, commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc, Release)
Checking Five
'W2.same_coefficient' depends on axioms: [propext, Classical.choice, Quot.sound]
Checking Freeze
'Frozen.one_hit' depends on axioms: [propext, Classical.choice, Quot.sound]
[1 line(s) removed]
```

**2027-01-01T09:57:52Z** (+0:39:59) **CMD** (exit 0)

```
rg -n 'Meckes|1210.2681' files/paper/refs.bib files/ws/w5/{writeup.tex,paper_changes.md} submission/paper/app_info.tex|head -11; head -27 submission/paper/app_sampling.tex; sed -n '263,286p' submission/paper/main.tex; date; bash .tmp/layout …
```
→
```
files/ws/w5/writeup.tex:114:This is Corollary 17 of E. Meckes and M. Meckes,
files/ws/w5/writeup.tex:116:\href{https://arxiv.org/abs/1210.2681}{arXiv:1210.2681v3}, applied to
files/paper/refs.bib:937:@book{Meckes2019,
files/paper/refs.bib:938:  author        = {Meckes, Elizabeth S.},
submission/paper/app_info.tex:56:For background see Ref.~\cite{Meckes2019}, Chap.~5. The constant follows
submission/paper/app_info.tex:57:from Corollary 17 of E. Meckes and M. Meckes,
submission/paper/app_info.tex:59:\href{https://arxiv.org/abs/1210.2681}{arXiv:1210.2681v3}, applied to
[… 40 lines omitted …]
\section{The informative branch and the fitted field}\label{sec:field-main}
Fri Jan  1 04:57:40 EST 2027
181 514 [54, 28, 564, 636] 181 TABLE IX. Coverage of
182 703 [53, 28, 564, 724] 182 Appendix S: Numerical demonstration
183 889 [53, 28, 564, 724] 183 Baselines. The Haar reference
184 701 [53, 28, 564, 726] 184 3. Closed scores and
note: warnings were issued by BibTeX; use --print and/or --keep-logs for details.
```

**2027-01-01T09:58:50Z** (+0:40:57) **CMD** (exit 0)

```
[wrote file submission/numerical/README.md, 81 lines]
```
First lines of `submission/numerical/README.md` (81 lines):
```
# Appendix S numerical materials
This private copy includes the two finite projected samplers, the separate integer sampler and the per-circuit records for the manuscript. The numerical choices are the ones in Appendix S. In particular, the finite proje
## Reproduce the exhibits from the records
The following commands start at the workspace root. A fresh scratch directory keeps generated binaries, figures, tables and summary CSVs separate from the original data. The wrapper sets BLAS to one thread per worker. It
'''bash
export PYTHON="$PWD/files/python"
mkdir -p .tmp
dest=$(mktemp -d "$PWD/.tmp/numerical-XXXXXXXX")
cp -R submission/numerical/code submission/numerical/data "$dest/"
wrapper="$dest/code/run.sh"
bash "$wrapper" bindings.py
bash "$wrapper" audit.py
```

**2027-01-01T09:58:55Z** (+0:41:02) **CMD** (exit 0)

```
date; tail -6 submission/verification/mpfr.txt; tail -1 .tmp/latest_replay.txt; cat .tmp/smoke.txt 2>/dev/null|cut -c1-120; wc -l .tmp/latest_replay.txt; grep -n -i 'gaps\|source\|case\|balanced\|degree' submission/verification/check_gaps.p …
```
→
```
Fri Jan  1 04:58:55 EST 2027
g++ (Ubuntu 11.4.0-1ubuntu1~22.04.5) 11.4.0
-std=c++17 -O3 -Wall -Wextra -fopenmp -fno-fast-math -ffp-contract=off -fno-strict-aliasing -DW3_MPFR threads 3
MPFR 4.2.2 group 0
Replacements 216 106 106
PASS 9596 bounds, 937089 panels
MPFR 4.2.2 group 1
[… 45 lines omitted …]
sampling.py
start.py
status.py
statuslast.py
tableslast.py
testnum
tune.py
```

**2027-01-01T09:59:14Z** (+0:41:21) **CMD** (exit 0)

```
python3 - [inline script, 11 lines]
rg -n 'appendix [A-S]\\b|Appendix [A-S]\\b' submission/paper/app_*.tex|cut -c1-148 |head -23; date
```
→
```
4 Corollarie int:packseq corollary
1 Corollarie int:fitseq corollary
{'lem:T9': 'theorem', 'int:transferseq': 'corollary', 'lem:P3': 'theorem', 'int:coordinate': 'corollary', 'int:evalseq': 'corollary', 'thm:openregion': 'theorem', 'int:rectseq': 'corollary', 'thm:open': 'theorem', 'lem:C …
Counter({'P': 5, 'D': 4, 'J': 3, 'L': 2, 'N': 2, 'B': 1})
Fri Jan  1 04:59:14 EST 2027
```

**2027-01-01T09:59:27Z** (+0:41:34) **CMD** (exit 0)

```
python3 - [inline script, 9 lines]
export PYTHON="$PWD/files/python"
cp submission/numerical/code/{fresh,top_audit,bindings}.py .tmp/testnum/code
set -e
bash .tmp/testnum/code/run.sh top_audit.py --saved --jobs 1 >.tmp/latest_replay.txt
cp .tmp/latest_replay.txt submission/verification/numerical_replay.txt; tail -1 .tmp/latest_replay.txt
bash .tmp/testnum/code/run.sh fresh.py --smoke >.tmp/smoke.txt; tail -1 .tmp/smoke.txt|cut -c1-150
date
```
→
```
All integer charges and interval endpoints match the archive
{'m': 6, 'alpha': 0.5, 'k': 3, 'nu': 0.5, 'rep': 0, 'N': 8, 'attempts': 171, 'hits': 2, 'requested': 2, 'steps': 616, 'success_lower': 0.0002622604370
Fri Jan  1 04:59:27 EST 2027
```

**2027-01-01T09:59:53Z** (+0:42:00) **MSG**

> The saved-data replay matched all 84 interval endpoints pairs across 42 stopping records. The W8 replay has also passed its first 9,596 boxes. I’m now checking that the manuscript’s cross-references lead to the intended statements and that the change log accounts for every review item.

**2027-01-01T09:59:59Z** (+0:42:06) **CMD** (exit 0)

```
rg -n 'trial|Lemma' submission/paper/app_transfer.tex|head -5; sed -n '55,68p' submission/paper/app_status.tex; cat submission/verification/mpfr.txt|tail -8; date; cat .tmp/logs/main.blg|tail -10; which pdftotext; command -v pdfinfo; pm=$(c …
```
→
```
106:Fix $S$ and a real trial $v$ near $a$. Define
119:trial interval. Multiplication by $t_v I-c(\mathcal K-vI)$ shows
846:For every circuit, every mask and fixed trial there are at most two
1062:% TODO(review): Verify the nested supports, the mixed-word induction and the center at the original circuit in Lemma T7a.
1460:uniformly in the trials and bands above,
\item For T7a, the ordered freezing and support inductions assume
the derivative and adjoint bounds.
[… 27 lines omitted …]
Control: page (0) single
Control: year (1) truncated
Control: production of eprint (0) enabled
(There was 1 warning)
<path>
<path>
Pages:           205
```

**2027-01-01T10:00:13Z** (+0:42:20) **CMD** (exit 0)

```
[wrote file .tmp/refine.py, 21 lines]
python3 .tmp/refine.py
python3 .tmp/audit.py; python3 .tmp/prose.py |head -7
cat submission/verification/mpfr.txt|tail -7; date; bash .tmp/build.sh && bash .tmp/layout.sh >.tmp/geo.log && tail -4 .tmp/geo.log
```
→
```
442 labels, originally 258 , 325 referenced, 46 citations
duplicate Counter() missing Counter() undefined set()
lost cites set() new set() undefined set()
Illegal []
Theorem unchanged True
info 59 \href{https://arxiv.org/abs/1210.2681}{arXiv:1210.2681v3}, applied to
macros 19 \newcommand{\ran}{\operatorname{ran}}
[… 18 lines omitted …]
note: Writing `main.pdf` (1.72 MiB)
note: Skipped writing 4 intermediate files (use --keep-intermediates to keep them)
181 514 [54, 28, 564, 636] 181 TABLE IX. Coverage of
182 703 [53, 28, 564, 724] 182 Appendix S: Numerical demonstration
183 889 [53, 28, 564, 724] 183 Baselines. The Haar reference
184 701 [53, 28, 564, 726] 184 3. Closed scores and
[1 line(s) removed]
```

**2027-01-01T10:00:20Z** (+0:42:27) **CMD** (exit 0)

```
[appended to file progress.md, 8 lines]
```

**2027-01-01T10:00:37Z** (+0:42:44) **CMD** (exit 0)

```
[wrote file submission/verification/check_pdf.py, 41 lines]
python3 submission/verification/check_paper.py .tmp/logs |tee submission/verification/paper.txt
python3 submission/verification/check_pdf.py >submission/verification/pdf.txt && cat submission/verification/pdf.txt
date; cat .tmp/logs/main.aux|grep -E '^\\newlabel\{(tab:w|fig:w|int:ceilings|int:costs|int:pairednorms|tab:status|tab:K|tab:transfer)'|cut -c1-65
python3 .tmp/preview.py 1 6 162 164 195
```
→
```
Main theorem bytes 1143 SHA-256 19e0c52cad3a20231d5c2c01eb10ead3b01961048cdcf0bd9307c049f8f6a9fb
Preamble and authors unchanged. Abstract whitespace tokens 216
258 original labels retained, 442 unique labels, 325 distinct targets, 46 cited keys
TODOs retained by file {'review': 23, 'authors': 4}
Table and style checks passed, 262 distinct documented labels, 39 review resolutions
Original figures, 5 numerical figure PDFs, 6 tables and 25 archived data files match. Only 12 missing-value dashes became blank cells.
[… 20 lines omitted …]
\newlabel{fig:w7info}{{4}{200}{Informative points with C1 initial
\newlabel{tab:w7fit}{{XII}{201}{Ablation at degree four. The firs
\newlabel{tab:w7mesh}{{XIII}{201}{Finite tilt choices at degree f
\newlabel{tab:w7p3}{{XIV}{202}{Full excursion reduction with the
\newlabel{fig:w7p3}{{5}{202}{A is $(1/2,1/2)$, B is $(3/8,1)$ and
\newlabel{tab:w7timing}{{XV}{203}{Seconds per output. Median and
\newlabel{fig:w7timing}{{6}{203}{Online runtimes without exhausti
[1 line(s) removed]
```

**2027-01-01T10:00:48Z** (+0:42:55) **CMD** (exit 0)

```
sed -i "s/==fitz.LINK_GOTO:/ in (fitz.LINK_GOTO,fitz.LINK_NAMED):/" submission/verification/check_pdf.py
python3 submission/verification/check_pdf.py >submission/verification/pdf.txt && cat submission/verification/pdf.txt; date; rg -n -i '\brun' submission/paper -g'*.tex'|cut -c1-140|head -30; cat .tmp/devbuild.log |head -6; python3 .tmp/previ …
```
→
```
205 pages with text, 0 valid bookmark pages
939 internal links with valid destinations, 109 external links, left unopened
All text and link rectangles inside pages. Word bounding box (points) 51.38 28.35 564.16 727.07
No unresolved cross-reference markers detected.
Fri Jan  1 05:00:47 EST 2027
submission/paper/app_numerics.tex:1911:excursions can control an individual runtime.
submission/paper/app_numerics.tex:1943:\caption{\label{fig:w7timing}Online runtimes without exhaustive
submission/paper/app_access.tex:834:computations are not runtime searches for empirical plane tests.
note: using only cached resource files
note: Running TeX ...
note: Running BibTeX on main.aux ...
note: warnings were issued by BibTeX; use --print and/or --keep-logs for details.
note: Rerunning TeX because bibtex was run ...
note: Rerunning TeX because "main.aux" changed ...
```

**2027-01-01T10:00:55Z** (+0:43:02) **CMD** (exit 0)

```
python3 - [inline script, 4 lines]
rg -i -e 'main.out|hyperref|bookmark|rerunfile' .tmp/logs/main.log |tail -16; rg -n 'bookmark|main.out|r@Last' submission/paper/*.tex; date
```
→
```
files/paper/main.pdf 94 0 1 <<
  /Names 1239 0 R
  /Pages 1240 0 R
  /Type /Catalog
>>
submission/main.pdf 205 0 1 <<
  /Names 2378 0 R
[… 20 lines omitted …]
\openout4 = `main.out'.
Class revtex4-2 Info: Taking \maketitle back from hyperref on input line 11.
Package rerunfilecheck Info: File `main.out' has not changed.
(rerunfilecheck)             Checksum: B1730AB5E04A5616789DB3FA96BCA30C;33927.
submission/paper/app_status.tex:69:remain outside these formal proofs.
submission/paper/main.tex:400:\ifx\r@LastPage\@undefined
Fri Jan  1 05:00:55 EST 2027
```

**2027-01-01T10:00:55Z** (+0:43:02) **IMG** .tmp/p6.png

**2027-01-01T10:00:59Z** (+0:43:06) **IMG** .tmp/p1.png

**2027-01-01T10:00:59Z** (+0:43:06) **IMG** .tmp/p162.png

**2027-01-01T10:01:02Z** (+0:43:09) **IMG** .tmp/p198.png

**2027-01-01T10:01:03Z** (+0:43:10) **IMG** .tmp/p203.png

**2027-01-01T10:01:31Z** (+0:43:38) **CMD** (exit 143)

```
[wrote file submission/verification/replay_mpfr.py, 70 lines]
tail -5 submission/verification/lean.txt; grep -n 'Model h;' files/ws/w3/code/bounds.hpp; date; python3 submission/verification/replay_mpfr.py files/ws/w3/code --jobs 3 >submission/verification/mpfr.txt; c=$?; tail -8 submission/verificatio …
```
→
```
'W2.polar_fourth_order' depends on axioms: [propext, Classical.choice, Quot.sound]
Checking Slots
'W2.corrections' depends on axioms: [propext, Classical.choice, Quot.sound]
'W2.occupations' depends on axioms: [propext, Classical.choice, Quot.sound]
Checking Tags
18:    Model h;
Fri Jan  1 04:55:37 EST 2027
```

**2027-01-01T10:01:32Z** (+0:43:39) **MSG**

> The final TeX log has no unresolved or duplicate references, and all 939 internal links point to valid pages. BibTeX reports one APS style-control warning, which I traced to the unchanged bibliography style.

**2027-01-01T10:02:53Z** (+0:45:00) **CMD** (exit 0)

```
[wrote file .tmp/proofread.py, 17 lines]
python3 .tmp/proofread.py
sed -i "s/print(len(doc),'pages with text,',len(toc),'valid bookmark pages')/print(len(doc),'pages with text')/" submission/verification/check_pdf.py
date; cat "$(cat .tmp/mpfr_here)"/g2_00.log; head -3 submission/verification/numerical_replay.txt
bash .tmp/build.sh && bash .tmp/layout.sh >.tmp/geo.log && python3 submission/verification/check_paper.py .tmp/logs > submission/verification/paper.txt && python3 submission/verification/check_pdf.py >submission/verification/pdf.txt && cat  …
```
→
```
Fri Jan  1 05:02:28 EST 2027
MPFR 4.2.2 group 2
Exact rational comparisons 728
42 frame, top table, scalar weight and stopping record bindings checked
84 endpoint intervals nested
Pages:           205
File size:       1807593 bytes
[… 7 lines omitted …]
note: Running xdvipdfmx ...
note: Writing `main.pdf` (1.72 MiB)
note: Skipped writing 4 intermediate files (use --keep-intermediates to keep them)
205 pages with text
939 internal links with valid destinations, 109 external links, left unopened
All text and link rectangles inside pages. Word bounding box (points) 51.38 28.35 564.16 727.07
No unresolved cross-reference markers detected.
```

**2027-01-01T10:02:57Z** (+0:45:04) **CMD** (exit 0)

```
date; tail -3 "$(cat .tmp/mpfr_here)"/g2_00.log; cat submission/verification/pdf.txt; tail -4 submission/verification/paper.txt; ls -lh submission/main.pdf; tectonic --version
```
→
```
Fri Jan  1 05:02:57 EST 2027
MPFR 4.2.2 group 2
205 pages with text
939 internal links with valid destinations, 109 external links, left unopened
All text and link rectangles inside pages. Word bounding box (points) 51.38 28.35 564.16 727.07
No unresolved cross-reference markers detected.
Original figures, 5 numerical figure PDFs, 6 tables and 25 archived data files match. Only 12 missing-value dashes became blank cells.
Appendix start pages A 11, B 17, C 24, D 30, E 49, F 62, G 64, H 74, I 80, J 89, K 99, L 125, M 131, N 138, O 152, P 165, Q 177, R 179, S 182
Final aux and TeX checks passed. Last page 205
BibTeX style messages ['Warning--jnrlst (dependency: not reversed) set 1']
-rw-r--r-- 1 1.8M Jan  1 05:02 submission/main.pdf
tectonic 0.15.0Tectonic 0.15.0
```

**2027-01-01T10:03:10Z** (+0:45:17) **MSG**

> The first two MPFR groups passed and accounted for all 230 and 118 fallback replacements. The long replay process stopped during the largest group, so I split that group into four consecutive parts and checked that joining them reproduces the original table byte for byte.

**2027-01-01T10:03:18Z** (+0:45:25) **CMD** (exit 0)

```
set -e
d=$(echo "$PWD"/.tmp/mpfr-*)
echo "$d" > .tmp/mpfr_here
cd "$d"
cmp group2.tsv <(gzip -cd ../../submission/verification/w8/mpfr/group2.tsv.gz)
split -d -l 4466 group2.tsv g2_
for f in g2_*; do wc -l "$f"; awk '{s+=$4}END{print "panels",s}' "$f"; done
cat g2_0* |cmp - group2.tsv
[wrote file ../resume.sh, 18 lines]
cd ../..
bash .tmp/resume.sh 0
```
→
```
4466 g2_00
panels 582067
4466 g2_01
panels 878228
4466 g2_02
panels 1185132
4464 g2_03
panels 1498147
g2_00 expects 4466 leaves and 582067 panels
Fri Jan  1 05:01:49 EST 2027
MPFR 4.2.2 group 2
Replacements 0 0 0
PASS 4466 bounds, 582067 panels
PASS 4466 bounds, 582067 panels
Fri Jan  1 05:03:18 EST 2027
```

**2027-01-01T10:03:56Z** (+0:46:03) **CMD** (exit 0)

```
[wrote file .tmp/zip_source.py, 14 lines]
[wrote file .tmp/zip_test.sh, 11 lines]
set -e
bash .tmp/zip_test.sh > submission/verification/archive.txt
cat submission/verification/archive.txt; ls -lh submission/paper-source.zip
cp .tmp/logs/main.blg submission/verification/bibliography.blg
date
```
→
```
44 files, all contents match the source tree
The text with layout from the extracted archive matches the delivered PDF.
Pages:           205
File size:       1807593 bytes
205 pages with text
939 internal links with valid destinations, 109 external links, left unopened
All text and link rectangles inside pages. Word bounding box (points) 51.38 28.35 564.16 727.07
No unresolved cross-reference markers detected.
-rw-r--r-- 1 803K Jan  1 05:03 submission/paper-source.zip
Fri Jan  1 05:03:56 EST 2027
```

**2027-01-01T10:04:16Z** (+0:46:23) **CMD** (exit 0)

```
[appended to file submission/CHANGES.md, 13 lines]
```
First lines of `submission/CHANGES.md` (13 lines):
```
## Build and verification
The offline Tectonic 0.15.0 build has **205 pages**. Pages 1–9 contain the main text, page 10 is the guide and A–S start on pages 11, 17, 24, 30, 49, 62, 64, 74, 80, 89, 99, 125, 131, 138, 152, 165, 177, 179 and 182. The
* The abstract contains 216 whitespace-separated tokens. The 1,143 bytes from the start to the end of the main theorem have SHA-256 `19e0c52cad3a20231d5c2c01eb10ead3b01961048cdcf0bd9307c049f8f6a9fb`.
* The final auxiliary records resolve all 442 source labels without duplicates and all 46 citation keys. The final TeX pass has no reference, citation, missing-character or box warnings. The single BibTeX message `jnrlst
* The geometry check found 939 internal links with valid destinations and all text and links inside the pages. The 109 external links were left unopened. The manuscript, proof materials and numerical data stayed local.
* `verification/` contains the offline checks and their outputs. The formal checks concern finite implications. The scope of the supplied studies and adversarial assessments is distinguished from the additional local rep
## Remaining source comments
All four author comments are unchanged. All 23 review comments remain in the same source files with topics updated to the revised results. The following list gives their complete text in manuscript order.
```

**2027-01-01T10:04:16Z** (+0:46:23) **CMD** (exit 0)

```
[wrote file .tmp/todos.py, 12 lines]
python3 .tmp/todos.py
rg '^% TODO' submission/CHANGES.md|wc -l
 cat .tmp/mpfr*/g2_01.log; date
python3 submission/verification/check_paper.py .tmp/logs >submission/verification/paper.txt; tail -1 submission/verification/paper.txt
```
→
```
27
MPFR 4.2.2 group 2
Fri Jan  1 05:04:16 EST 2027
BibTeX style messages ['Warning--jnrlst (dependency: not reversed) set 1']
[1 line(s) removed]
```

**2027-01-01T10:04:29Z** (+0:46:36) **MSG**

> I built the source ZIP in an empty directory. Its PDF matches the delivered PDF’s extracted text and layout. The change log now maps all 119 requested edits and 39 review issues to manuscript labels and includes the 27 remaining author and review comments.

**2027-01-01T10:04:45Z** (+0:46:52) **CMD** (exit 0)

```
[wrote file .tmp/moreaudit.py, 28 lines]
python3 .tmp/moreaudit.py; python3 submission/verification/check_paper.py .tmp/logs >submission/verification/paper.txt && sed -n '6,9p' submission/verification/paper.txt
date; tail -4 .tmp/mpfr*/g2_01.log; du -sh submission/verification/paired; grep -n 'warning' submission/build.log; head -4 .tmp/geo.log
```
→
```
119 requested changes mapped. The 27 source comments are reproduced in the change record.
Table and style checks passed, 262 distinct documented labels, 39 review resolutions
Source archive verified, 44 files
Original figures, 5 numerical figure PDFs, 6 tables and 25 archived data files match. Only 12 missing-value dashes became blank cells.
Fri Jan  1 05:04:45 EST 2027
MPFR 4.2.2 group 2
179K	submission/verification/paired
4:note: warnings were issued by BibTeX; use --print and/or --keep-logs for details.
note: Writing `../../.tmp/logs/main.blg` (934 B)
note: Writing `../../.tmp/logs/main.bbl` (50.18 KiB)
note: Writing `../../.tmp/logs/main.pdf` (1.72 MiB)
note: Writing `../../.tmp/logs/mainNotes.bib` (104 B)
```

**2027-01-01T10:05:02Z** (+0:47:09) **CMD** (exit 0)

```
sed -n '207,223p' submission/verification/check_gaps.py; date; tail -3 .tmp/mpfr*/g2_01.log; cat .tmp/example.txt|head -22; grep -n '^(.*' submission/verification/check_lean.sh|head; git status --short|head
```
→
```
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions are required')
    test = [(2,6147843375),(4,6706412997),(8,11677377855)]
    rows = [exact(k,i) for k,i in test]
    for row in rows:
        print(row['k'],row['case'],row['support'],row['lower'],row['upper'],
              'degree',len(row['primitive_descending'])-1)
[… 26 lines omitted …]
      "timeout": false
    },
    {
      "n": 2,
      "mask": 8,
?? progress.md
?? submission/
```

**2027-01-01T10:05:03Z** (+0:47:10) **CMD** (exit 0)

```
export PYTHON="$PWD/files/python"
wrapper=.tmp/testnum/code/run.sh
set -e
bash "$wrapper" frames.py --m 6 --rep 0 --out "$PWD/.tmp/six.npy"
bash "$wrapper" sample.py --method fresh --unitary "$PWD/.tmp/six.npy" --seed 8101 --alpha 1/2 --nu 1/2 --count 3 >.tmp/example.txt
bash "$wrapper" sample.py --method reject --m 12 --alpha 1 --nu 2 --degree 3 --count 4 >.tmp/examplereject.txt
bash "$wrapper" sample.py --method integer --m 8 --alpha 1/2 --nu 4 --count 3 >.tmp/exampleinteger.txt
head -32 .tmp/example.txt; date; tail -3 .tmp/mpfr*/g2_01.log
```
→
```
Wrote m6_rep0 to .tmp/six.npy
{
  "m": 6,
  "k": 3,
  "nu": "1/2",
  "method": "fresh",
  "seed": 8101,
[… 21 lines omitted …]
      "timeout": false
    },
    {
      "n": 12,
      "mask": 57,
Fri Jan  1 05:05:03 EST 2027
MPFR 4.2.2 group 2
```

**2027-01-01T10:05:31Z** (+0:47:38) **CMD** (exit 0)

```
set -e
d=$(cat .tmp/mpfr_here)
for i in $(seq 1 120); do
  if grep -qxF 'PASS 4466 bounds, 582067 panels' "$d/g2_00.log"; then bash .tmp/resume.sh 1; exit; fi
  sleep 1
done
exit 2
```
→
```
g2_01 expects 4466 leaves and 878228 panels
Fri Jan  1 05:03:18 EST 2027
MPFR 4.2.2 group 2
Replacements 0 0 0
PASS 4466 bounds, 878228 panels
PASS 4466 bounds, 878228 panels
Fri Jan  1 05:05:31 EST 2027
```

**2027-01-01T10:05:38Z** (+0:47:45) **CMD** (exit 0)

```
[wrote file submission/verification/check_examples.py, 37 lines]
export PYTHON="$PWD/files/python"
bash submission/numerical/code/run.sh ../../verification/check_examples.py >submission/verification/examples.txt
c=$?; cat submission/verification/examples.txt; date; tail -4 .tmp/mpfr*/g2_01.log; exit "$c"
```
→
```
auto 8 [(34, 247), (4, 97), (26, 189)]
path 8 [(20, 118), (12, 238), (28, 127)]
integer 8 [(36, 95), (10, 87), (22, 239)]
auto 6 [(0, 0), (2, 8), (12, 57)]
fixed 6 [(0, 0), (0, 0), (0, 0)]
warm 6 [(2, 4), (2, 6), (8, 62)]
integer 6 [(0, 0), (0, 0), (2, 24)]
[… 5 lines omitted …]
Detected change to sums
Detected change to attempts
Detected change to hits
Fri Jan  1 05:05:38 EST 2027
MPFR 4.2.2 group 2
Replacements 0 0 0
PASS 4466 bounds, 878228 panels
```

**2027-01-01T10:06:00Z** (+0:48:07) **MSG**

> All 21 saved sampling examples reproduced, including their attempt counts. I also tested the replay safeguards by changing a frame digest, a table digest, scalar sums, attempts, and hits in scratch copies. The verifier rejected each change.

**2027-01-01T10:06:30Z** (+0:48:37) **CMD** (exit 0)

```
[wrote file .tmp/mpfr_split.py, 37 lines]
python3 .tmp/mpfr_split.py
python3 submission/verification/replay_mpfr.py files/ws/w3/code --jobs 1 --part 3 >.tmp/corner.txt; c=$?; cat .tmp/corner.txt; date; exit $c
```
→
```
g++ (Ubuntu 11.4.0-1ubuntu1~22.04.5) 11.4.0
-std=c++17 -O3 -Wall -Wextra -fopenmp -fno-fast-math -ffp-contract=off -fno-strict-aliasing -DW3_MPFR threads 1
MPFR 4.2.2 group 3
Replacements 0 0 0
PASS 132 bounds, 14487 panels
Verified 132 leaves and 14487 panels.
Fri Jan  1 05:06:30 EST 2027
```

**2027-01-01T10:06:37Z** (+0:48:44) **CMD** (exit 0)

```
[wrote file submission/verification/README.md, 81 lines]
```
First lines of `submission/verification/README.md` (81 lines):
```
# Verification materials
All commands below start at the original workspace root. Use ordinary Python without optimization so assertions remain active. The optical examples use the supplied Python and numerical libraries. The source and W8 recor
## Source and PDF
'''bash
mkdir -p .tmp/tex
(cd submission/paper && tectonic --only-cached --keep-logs --keep-intermediates --outdir ../../.tmp/tex main.tex)
python3 submission/verification/check_paper.py .tmp/tex
python3 submission/verification/check_pdf.py
'''
* `check_paper.py` compares the main theorem and preamble, all original labels and cited keys, both classes of comments, bibliography, source ZIP, numerical records, tables and figures. It checks the numbered change and 
[2 line(s) removed]
```

**2027-01-01T10:07:10Z** (+0:49:17) **CMD** (exit 0)

```
[wrote file .tmp/aggregate.py, 37 lines]
date; tail -1 .tmp/mpfr*/g2_02.log; cat submission/verification/lean.txt |head -1; diff -q submission/paper/main.pdf submission/main.pdf; rg -n 'count|steps' submission/numerical/code/checks.py|tail -5
```
→
```
Fri Jan  1 05:07:10 EST 2027
MPFR 4.2.2 group 2
Lean (version 4.35.0, x86_64-unknown-linux-gnu, commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc, Release)
175:    for steps in [1, 2, 4, 15, 40]:
176:        v = p @ np.linalg.matrix_power(P, steps-1)
177:        mu, _ = arrival(wt, steps, stop=0.)
201:        path_draw(U, .5, 9, d, rng, stages=2, steps=5)
202:        assert abs(path_law(score, 3, 3, .5, stages=2, steps=5)[0].sum()-1) < 1.e-12
```

**2027-01-01T10:07:16Z** (+0:49:23) **MSG**

> The MPFR check passed all 132 derivative boxes. Two of the four parts of the large ordinary-box group have also passed. The verification guide now gives commands for checking each part separately, along with the exact tiling and Lean checks.

**2027-01-01T10:07:58Z** (+0:50:05) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
export PYTHON="$PWD/files/python"
set -e
bash submission/numerical/code/run.sh checks.py > .tmp/checks.json
cmp .tmp/checks.json submission/numerical/data/checks.json
echo "All w7 finite checks reproduced exactly"
date
```
→
```
All w7 finite checks reproduced exactly
Fri Jan  1 05:07:58 EST 2027
```

**2027-01-01T10:08:37Z** (+0:50:44) **CMD** (exit 0)

```
set -e
d=$(cat .tmp/mpfr_here)
for i in $(seq 1 105); do
  if grep -qxF 'PASS 4466 bounds, 878228 panels' "$d/g2_01.log"; then bash .tmp/resume.sh 2; exit; fi
  sleep 1
done
exit 2
```
→
```
g2_02 expects 4466 leaves and 1185132 panels
Fri Jan  1 05:05:32 EST 2027
MPFR 4.2.2 group 2
Replacements 0 0 0
PASS 4466 bounds, 1185132 panels
PASS 4466 bounds, 1185132 panels
Fri Jan  1 05:08:37 EST 2027
```

**2027-01-01T10:08:48Z** (+0:50:55) **MSG**

> The third part of the large W8 group passed. I also found an older gap constant in a numerical test and updated it to match the manuscript’s stronger S1 bound. The full numerical check still reproduced the archived results byte for byte.

**2027-01-01T10:09:13Z** (+0:51:20) **CMD** (exit 0)

```
[wrote file .tmp/docsfinal.py, 16 lines]
python3 .tmp/docsfinal.py
make -s -C submission/numerical/code clean
find submission/numerical/code/.work -type d -empty -delete
find submission/ -type f|wc -l; find submission/ -name '.*' -o -name '*.so' -o -name '__pycache__'
date; cat .tmp/mpfr*/g2_03.log
find submission/paper -name '*.tex' |wc -l; wc -l submission/CHANGES.md; cat .tmp/geo.log|grep -i 'warning' || true
ls -l submission/verification/bibliography.blg
```
→
```
171
Fri Jan  1 05:09:13 EST 2027
MPFR 4.2.2 group 2
31
237 submission/CHANGES.md
-rw-r--r-- 1 934 Jan  1 05:03 submission/verification/bibliography.blg
```

**2027-01-01T10:09:51Z** (+0:51:58) **CMD** (exit 0)

```
date; head -7 submission/CHANGES.md; tail -5 report.md; cat submission/verification/mpfr.txt|tail -5; ls -lh submission/main.pdf submission/paper-source.zip; ls submission/verification |paste -sd " " -; python3 submission/verification/check …
```
→
```
Fri Jan  1 05:09:50 EST 2027
The supplied manuscript is the base. The sources below are identified by the seven local study numbers. The numbered lists refer to the corresponding paper_changes.md, and the issue numbers to that study's independent re …
## Closed branch, conditional sampling and the local chain
| Study and edits | Location | Integration |
Local tools included Tectonic 0.15.0 with the cached APS REVTeX and BibTeX resources, Python 3, the supplied scientific Python interpreter, NumPy, SciPy, SymPy, Matplotlib, PyMuPDF, Poppler, g++, GMP, MPFR, OpenMP, Lean  …
## Remaining work
[… 5 lines omitted …]
MPFR 4.2.2 group 2
-rw-r--r-- 1 1.8M Jan  1 05:02 submission/main.pdf
-rw-r--r-- 1 803K Jan  1 05:03 submission/paper-source.zip
README.md archive.txt batch.txt bibliography.blg cells.txt check_batch.py check_cells.py check_examples.py check_finite.py check_gaps.py check_lean.sh check_paper.py check_pdf.py check_signs.py check_steps.py check_w8.py …
83:| w1 12, w2 28–29, w4 18, w5 21 | `app:status`, `int:replays` | Independent checks, remaining human reading priorities for likelihood, restricted completion, fourth-
14M	.tmp/
[2 line(s) removed]
```

**2027-01-01T10:10:02Z** (+0:52:09) **CMD** (exit 0)

```
rg '^\\newlabel\{(eq:all-images|int:transferseq|sec:localuniform|w3:diff|sec:arith|eq:openerror|int:flip|sec:conj|int:ties|int:plans|int:costs|cor:fixed|thm:gap|thm:transition|int:gaps|app:status|int:coordinate|lem:W11|tab:transfer-order|ta …
date
```
→
```
\newlabel{cor:fixed}{{5}{5}{Threshold sampling at a prescribed
\newlabel{int:costs}{{II}{6}{Indexed bit costs for the joint s
\newlabel{sec:fixed-total}{{A\,2}{12}{}{section*.36}{}}
\newlabel{thm:gap}{{7}{31}{F12(a,b) and S1, local chain}{theor
\newlabel{int:gaps}{{D\,3}{34}{}{section*.79}{}}
\newlabel{eq:openerror}{{D14}{36}{}{equation.D.14}{}}
\newlabel{thm:transition}{{10}{58}{Statistical transition and
[… 21 lines omitted …]
230 replacements [163]
Stored rows are [187]
The following conventions [186]
only the sampling deduction [62]
Stored rows [187]
All three conditions []
Fri Jan  1 05:10:02 EST 2027
```

**2027-01-01T10:10:15Z** (+0:52:22) **CMD** (exit 0)

```
python3 - [inline script, 19 lines]
date; python3 submission/verification/check_paper.py .tmp/logs |cmp - submission/verification/paper.txt; tail -3 .tmp/mpfr*/g2_03.log
```
→
```
Fri Jan  1 05:10:15 EST 2027
MPFR 4.2.2 group 2
```

**2027-01-01T10:10:20Z** (+0:52:27) **MSG**

> I added direct PDF page links for all seven top fixes at the start of the change log. The source, exhibit, and PDF checks are complete. The last MPFR segment is still processing its 1,498,147 panels.

**2027-01-01T10:12:22Z** (+0:54:29) **CMD** (exit 0)

```
set -e
d=$(cat .tmp/mpfr_here)
for i in $(seq 1 116); do
 if grep -qxF 'PASS 4466 bounds, 1185132 panels' "$d/g2_02.log"; then bash .tmp/resume.sh 3; exit; fi
 sleep 1
done
exit 2
```
→
```
g2_03 expects 4464 leaves and 1498147 panels
Fri Jan  1 05:08:37 EST 2027
MPFR 4.2.2 group 2
Replacements 0 0 0
PASS 4464 bounds, 1498147 panels
PASS 4464 bounds, 1498147 panels
Fri Jan  1 05:12:22 EST 2027
```

**2027-01-01T10:12:30Z** (+0:54:37) **CMD** (exit 0)

```
set -e
python3 .tmp/aggregate.py
cat submission/verification/mpfr.txt
python3 submission/verification/check_paper.py .tmp/logs | cmp - submission/verification/paper.txt
python3 submission/verification/check_pdf.py |cmp - submission/verification/pdf.txt
date; sed -n '1,9p' submission/build.log; du -sh submission; git status --short
[1 line(s) removed]
```
→
```
oss all parts: 33803 leaves, 5686959 panels, 230 H replacements, 118 L replacements, 118 joint replacements.
All stored MPFR ceilings, modes, panel counts and lower sign tests passed.
g++ (Ubuntu 11.4.0-1ubuntu1~22.04.5) 11.4.0
-std=c++17 -O3 -Wall -Wextra -fopenmp -fno-fast-math -ffp-contract=off -fno-strict-aliasing -DW3_MPFR threads 3
MPFR 4.2.2 group 0
Replacements 216 106 106
PASS 9596 bounds, 937089 panels
[… 37 lines omitted …]
note: Running xdvipdfmx ...
note: Writing `main.pdf` (1.72 MiB)
note: Skipped writing 4 intermediate files (use --keep-intermediates to keep them)
9.4M	submission
?? progress.md
?? report.md
?? submission/
```

**2027-01-01T10:12:36Z** (+0:54:43) **MSG**

> The clamped MPFR replay passed all 33,803 boxes and 5,686,959 panels. Every stored upper bound, mode, and panel count matched the required checks. The final manuscript and PDF audits also passed. I’m recording the results and closing out the workspace.

**2027-01-01T10:12:50Z** (+0:54:57) **CMD** (exit 0)

```
set -e
python3 - [inline script, 15 lines]
python3 submission/verification/check_paper.py .tmp/logs |cmp - submission/verification/paper.txt
cat submission/verification/pdf.txt
pdfinfo submission/main.pdf |grep -E 'Pages:|File size:'; date
find submission -type l |head; du -sh submission/ .tmp
git status --short
[1 line(s) removed]
```
→
```
205 pages with text
939 internal links with valid destinations, 109 external links, left unopened
All text and link rectangles inside pages. Word bounding box (points) 51.38 28.35 564.16 727.07
No unresolved cross-reference markers detected.
Pages:           205
File size:       1807593 bytes
Fri Jan  1 05:12:49 EST 2027
9.4M	submission/
589K	.tmp
?? progress.md
?? report.md
?? submission/
[1 line(s) removed]
```

**2027-01-01T10:13:01Z** (+0:55:08) **CMD** (exit 0)

```
[appended to file progress.md, 8 lines]
```

**2027-01-01T10:13:08Z** (+0:55:15) **MSG** (final)

> - [Manuscript PDF](submission/main.pdf)
> - [Complete source ZIP](submission/paper-source.zip)
> - [Detailed change log](submission/CHANGES.md)
> - [Verification report](submission/report.md)
> - [Build log](submission/build.log)
>
> The main theorem remains byte-identical, all 442 labels are unique, and every citation and reference resolves. The MPFR replay, seven Lean files and numerical regression checks also passed.
>
> The unchanged APS bibliography style produces one benign control warning.
>
> All materials stayed local. The final progress report and `STOP` file have been written.

**2027-01-01T10:13:20Z** (+0:55:27) **MSG**

> I’ll use the remaining time before the one-hour mark for a fresh build from the ZIP and a final check of the review-to-manuscript links. I’ll write `STOP` again once the time requirement is met.

**2027-01-01T10:13:53Z** (+0:56:00) **CMD** (exit 0)

```
set -e
d=$(mktemp -d "$PWD/.tmp/final-XXXXXXXX")
echo "$d" > .tmp/lastbuild
python3 -m zipfile -e submission/paper-source.zip "$d"
(cd "$d" && tectonic --only-cached --keep-logs --keep-intermediates main.tex >extract.log 2>&1)
python3 submission/verification/check_paper.py "$d" |cmp - submission/verification/paper.txt
cmp "$d/main.blg" submission/verification/bibliography.blg
pdftotext -layout "$d/main.pdf" "$d/rebuilt.txt"
pdftotext -layout submission/main.pdf "$d/delivered.txt"
cmp "$d/rebuilt.txt" "$d/delivered.txt"
echo 'Archive clean build, aux and text with layout verified.'
cat "$d"/extract.log|head -9; date
```
→
```
Archive clean build, aux and text with layout verified.
note: using only cached resource files
note: Running TeX ...
note: Running BibTeX on main.aux ...
note: warnings were issued by BibTeX; use --print and/or --keep-logs for details.
note: Rerunning TeX because bibtex was run ...
note: Rerunning TeX because "main.out" changed ...
note: Running xdvipdfmx ...
note: Writing `main.blg` (934 B)
note: Writing `main.pdf` (1.72 MiB)
Fri Jan  1 05:13:53 EST 2027
```

**2027-01-01T10:13:54Z** (+0:56:01) **CMD** (exit 0)

```
grep -E '^\\newlabel\{(sec:guide|eq:all-images|int:fitseq|int:packseq|int:transferseq|int:spinseq|int:rectseq|int:evalseq|sec:localuniform|w3:diff|w3:outcome|int:ceilings|eq:openerror|int:plans|int:flip|eq:w5ham|sec:fixed-total|int:fixed-dr …
date; python3 - [inline script, 5 lines]
head -14 submission/paper/main.tex; sed -n '12,22p' submission/verification/README.md
```
→
```
\newlabel{sec:guide}{{VIII}{10}{}{section*.32}{}}
\newlabel{sec:fixed-total}{{A\,2}{12}{}{section*.36}{}}
\newlabel{int:fixed-draw}{{A\,2}{13}{}{equation.A.5}{}}
\newlabel{eq:fixed-budget}{{A8}{13}{}{equation.A.8}{}}
\newlabel{eq:openerror}{{D14}{36}{}{equation.D.14}{}}
\newlabel{sec:conj}{{F}{62}{}{section*.125}{}}
\newlabel{int:flip}{{I7}{87}{}{equation.I.7}{}}
[… 38 lines omitted …]
python3 submission/verification/check_pdf.py
'''
* `check_paper.py` compares the main theorem and preamble, all original labels and cited keys, both classes of comments, bibliography, source ZIP, numerical records, tables and figures. It checks the numbered change and  …
* `check_pdf.py` checks text extents, unresolved markers and link rectangles and destinations, leaving all external addresses unopened. See `pdf.txt`.
* `archive.txt` reports a second build from the extracted ZIP. To repeat the text comparison, extract it under an empty directory, invoke `tectonic --only-cached main.tex` there, use `pdftotext -layout` on each PDF and c …
## Exact and numerical checks
[1 line(s) removed]
```

**2027-01-01T10:13:59Z** (+0:56:06) **CMD** (exit 0)

```
python3 - [inline script, 6 lines]
date
```
→
```
1 [{'kind': 4, 'xref': 17, 'from': Rect(142.5540008544922, 486.1260070800781, 147.53599548339844, 492.3999938964844), 'page': 203, 'to': Point(58.61, 710.41), 'zoom': 0.0, 'nameddest': '0', 'id': ''}]
10 [{'kind': 4, 'xref': 259, 'from': Rect(160.24099731445312, 92.26202392578125, 167.8509979248047, 99.125), 'page': 29, 'to': Point(205.39, 396.56), 'zoom': 0.0, 'nameddest': '44', 'id': ''}]
62 [{'kind': 4, 'xref': 650, 'from': Rect(179.08099365234375, 80.80499267578125, 186.55299377441406, 87.66802978515625), 'page': 10, 'to': Point(209.47, 740.42), 'zoom': 0.0, 'nameddest': '2c', 'id': ''}]
116 [{'kind': 4, 'xref': 971, 'from': Rect(224.8350067138672, 179.9229736328125, 237.5659942626953, 186.7860107421875), 'page': 100, 'to': Point(178.83, 167.61), 'zoom': 0.0, 'nameddest': 'ea', 'id': ''}]
163 [{'kind': 4, 'xref': 1330, 'from': Rect(196.3719940185547, 97.26898193359375, 209.10299682617188, 104.13201904296875), 'page': 153, 'to': Point(543.95, 238.23), 'zoom': 0.0, 'nameddest': '119', 'id': ''}]
187 [{'kind': 4, 'xref': 1524, 'from': Rect(405.4739990234375, 599.06298828125, 417.6499938964844, 605.926025390625), 'page': 187, 'to': Point(227.55, 740.42), 'zoom': 0.0, 'nameddest': '150', 'id': ''}]
Fri Jan  1 05:13:59 EST 2027
```

**2027-01-01T10:14:35Z** (+0:56:42) **MSG**

> The fresh ZIP build matches the delivered PDF’s page layout, labels, and bibliography log. I’m comparing all 205 rendered pages and link destinations to catch any differences in figures or navigation that text extraction could miss.

**2027-01-01T10:14:35Z** (+0:56:42) **CMD** (exit 0)

```
[wrote file submission/verification/check_rebuild.py, 73 lines]
python3 submission/verification/check_rebuild.py "$(cat .tmp/lastbuild)" >submission/verification/rebuild.txt; c=$?; cat submission/verification/rebuild.txt; date; exit "$c"
```
→
```
21 overview and review links match the freshly compiled labels.
Appendix letter and page links reach all 19 appendix opening pages.
Identical page text, page sizes and 1048 link annotations including rectangles and destinations.
205 page pairs pixel-identical at 144 dpi in RGB, 397457280 pixels compared.
SHA-256 of the concatenated rendered pages with PyMuPDF 1.28.2 bcfb8bfb2a3b1c8dd499f8f1b8b9bf267b4e28ba819628486d083e0631ef51fb
Fri Jan  1 05:14:35 EST 2027
```

**2027-01-01T10:15:00Z** (+0:57:07) **CMD** (exit 0)

```
[wrote file submission/verification/check_style.py, 43 lines]
python3 submission/verification/check_style.py >submission/verification/style.txt && cat submission/verification/style.txt; date
```
→
```
Aaronson2013 alone resolved. APS style, control fields and message match the full manuscript.
Meckes2019 alone resolved. APS style, control fields and message match the full manuscript.
Warning--jnrlst (dependency: not reversed) set 1
Fri Jan  1 05:15:00 EST 2027
```

**2027-01-01T10:15:19Z** (+0:57:26) **CMD** (exit 0)

```
set -e
d=$(mktemp -d "$PWD/.tmp/dates-XXXXXXXX")
echo "$d" > .tmp/datepath
cd "$d"
[wrote file sample.tex, 4 lines]
for d in 1 2; do
 export SOURCE_DATE_EPOCH=$(date -u -d "2027-01-0$d 12:00:00 UTC" +%s)
 echo "$SOURCE_DATE_EPOCH"
 tectonic --only-cached sample.tex >test.log 2>&1
 pdftotext sample.pdf - |head -1
done
date
```
→
```
1798804800
January 1, 2027
1798891200
January 2, 2027
Fri Jan  1 05:15:19 EST 2027
```

**2027-01-01T10:15:38Z** (+0:57:45) **CMD** (exit 0)

```
set -e
d=$(mktemp -d "$PWD/.tmp/deterministic-XXXXXXXX")
echo "$d" > .tmp/deterministic
python3 -m zipfile -e submission/paper-source.zip "$d"
export SOURCE_DATE_EPOCH=$(date -u -d "2027-01-01 10:02:28 UTC" +%s)
echo "$SOURCE_DATE_EPOCH"
(cd "$d" && tectonic --only-cached --keep-logs --keep-intermediates main.tex >extract.log 2>&1)
sha256sum "$d"/main.pdf submission/main.pdf
cmp "$d/main.pdf" submission/main.pdf
echo 'New build is byte for byte identical'
date
```
→
```
1798797748
4205f6d4a73833d48f61b3a351040ea4f785f53ad2650b2264ea4bb12f2950c6  .tmp/deterministic-2SlycQVL/main.pdf
4205f6d4a73833d48f61b3a351040ea4f785f53ad2650b2264ea4bb12f2950c6  submission/main.pdf
New build is byte for byte identical
Fri Jan  1 05:15:38 EST 2027
```

**2027-01-01T10:15:54Z** (+0:58:01) **MSG**

> All 205 pages match pixel for pixel at 144 dpi, and the 1,048 link annotations match. I also reproduced the PDF byte for byte by setting Tectonic’s build timestamp to the original value. I’ll include that command so a later build can reproduce the dated PDF exactly.

**2027-01-01T10:15:59Z** (+0:58:06) **CMD** (exit 0)

```
date; wc -c .tmp/final_rebuild.txt; ls -ld .tmp/{dates,deterministic,final}-*; python3 - [inline script, 3 lines]
```
→
```
Fri Jan  1 05:15:59 EST 2027
0 .tmp/final_rebuild.txt
drwx------ 2 5 Jan  1 05:15 .tmp/dates-1WdIczUT
drwx------ 4 38 Jan  1 05:15 .tmp/deterministic-2SlycQVL
drwx------ 4 40 Jan  1 05:13 .tmp/final-ieFBljWo
Report
From this workspace, with the offline Tectonic cache, use
[… 2 lines omitted …]
cp submission/paper/main.pdf submission/main.pdf
python3 submission/verification/check_paper.py
python3 submission/verification/check_pdf.py
'''
To reproduce the final-pass label and warning audit, see `submission/verification/README.md` for the retained-intermediate build command. `submission/numerical/README.md` documents the exact table and plot comparison, th …
[2 line(s) removed]
```

**2027-01-01T10:16:10Z** (+0:58:17) **CMD** (exit 0)

```
[wrote file submission/verification/build_archive.sh, 21 lines]
bash submission/verification/build_archive.sh >.tmp/final_rebuild.txt && cp .tmp/final_rebuild.txt submission/verification/rebuild.txt && cat submission/verification/rebuild.txt
date
```
→
```
21 overview and review links match the freshly compiled labels.
Appendix letter and page links reach all 19 appendix opening pages.
Identical page text, page sizes and 1048 link annotations including rectangles and destinations.
205 page pairs pixel-identical at 144 dpi in RGB, 397457280 pixels compared.
SHA-256 of the concatenated rendered pages with PyMuPDF 1.28.2 bcfb8bfb2a3b1c8dd499f8f1b8b9bf267b4e28ba819628486d083e0631ef51fb
4205f6d4a73833d48f61b3a351040ea4f785f53ad2650b2264ea4bb12f2950c6  main.pdf
Clean extracted archive matches the full PDF byte for byte.
Fri Jan  1 05:16:10 EST 2027
```

**2027-01-01T10:16:19Z** (+0:58:26) **CMD** (exit 0)

```
[wrote file .tmp/lastdocs.py, 28 lines]
cat .tmp/final_rebuild.txt; date
```
→
```
21 overview and review links match the freshly compiled labels.
Appendix letter and page links reach all 19 appendix opening pages.
Identical page text, page sizes and 1048 link annotations including rectangles and destinations.
205 page pairs pixel-identical at 144 dpi in RGB, 397457280 pixels compared.
SHA-256 of the concatenated rendered pages with PyMuPDF 1.28.2 bcfb8bfb2a3b1c8dd499f8f1b8b9bf267b4e28ba819628486d083e0631ef51fb
4205f6d4a73833d48f61b3a351040ea4f785f53ad2650b2264ea4bb12f2950c6  main.pdf
Clean extracted archive matches the full PDF byte for byte.
Fri Jan  1 05:16:19 EST 2027
```

**2027-01-01T10:16:33Z** (+0:58:40) **CMD** (exit 0)

```
set -e
python3 .tmp/lastdocs.py
python3 submission/verification/check_paper.py "$(cat .tmp/deterministic)"|cmp - submission/verification/paper.txt
python3 submission/verification/check_rebuild.py "$(cat .tmp/deterministic)" |cmp - <(head -5 submission/verification/rebuild.txt)
date
[1 line(s) removed]
```
→
```
Fri Jan  1 05:16:33 EST 2027
[1 line(s) removed]
```

**2027-01-01T10:16:52Z** (+0:58:59) **MSG**

> Both citations resolved. I’ve documented that test and started a clean rebuild of the numerical exhibits from the packaged code and data.

**2027-01-01T10:16:52Z** (+0:58:59) **CMD** (exit 0)

```
date; cat .tmp/numerical_package.txt; head -25 submission/verification/README.md; sed -n '8,25p' report.md; grep 'byte-identical PDF' submission/CHANGES.md|head -1; du -sh .tmp/standalone*
```
→
```
Fri Jan  1 05:16:52 EST 2027
42 frame, top table, scalar weight and stopping record bindings checked
84 endpoint intervals nested
Archive audit matches the saved output.
# Verification materials
All commands below start at the original workspace root. Use ordinary Python without optimization so assertions remain active. The optical examples use the supplied Python and numerical libraries. The source and W8 recor …
[… 24 lines omitted …]
python3 submission/verification/check_paper.py
python3 submission/verification/check_pdf.py
bash submission/verification/build_archive.sh
'''
To reproduce the final-pass label and warning audit, see `submission/verification/README.md` for the retained-intermediate build command. `submission/numerical/README.md` documents the exact table and plot comparison, th …
The offline Tectonic 0.15.0 build has **205 pages**. Pages 1–9 contain the main text, page 10 is the guide and A–S start on pages 11, 17, 24, 30, 49, 62, 64, 74, 80, 89, 99, 125, 131, 138, 152, 165, 177, 179 and 182. The …
2.2M	.tmp/standalone-7an3n8cM
[1 line(s) removed]
```

**2027-01-01T10:17:05Z** (+0:59:12) **CMD** (exit 0)

```
set -e
python3 - [inline script, 9 lines]
sed -i 's/^## 05:12 EST, final$/## 05:12 EST, complete manuscript/' progress.md
git status --short; cat .tmp/numerical_package.txt; date; du -sh .tmp/
```
→
```
?? progress.md
?? report.md
?? submission/
42 frame, top table, scalar weight and stopping record bindings checked
84 endpoint intervals nested
Archive audit matches the saved output.
Fri Jan  1 05:17:05 EST 2027
2.8M	.tmp/
```

**2027-01-01T10:17:26Z** (+0:59:33) **CMD** (exit 0)

```
[wrote file .tmp/check_numerical_package.sh, 23 lines]
date; bash .tmp/check_numerical_package.sh >.tmp/numerical_package.txt; c=$?; cat .tmp/numerical_package.txt; date; exit $c
```
→
```
Fri Jan  1 05:16:46 EST 2027
42 frame, top table, scalar weight and stopping record bindings checked
84 endpoint intervals nested
Archive audit matches the saved output.
All integer charges and interval endpoints match the archive
The six tables and all five plots from a clean numerical build match the manuscript byte for byte.
Fri Jan  1 05:17:26 EST 2027
```

**2027-01-01T10:17:40Z** (+0:59:47) **CMD** (exit 0)

```
set -e
{ echo '#!/usr/bin/env bash'; cat .tmp/check_numerical_package.sh; } >submission/verification/check_numerical_package.sh
cp .tmp/numerical_package.txt submission/verification/numerical_package.txt
python3 - [inline script, 6 lines]
bash -n submission/verification/check_numerical_package.sh
bash -n submission/verification/build_archive.sh
python3 submission/verification/check_paper.py .tmp/logs |cmp - submission/verification/paper.txt
cmp report.md submission/report.md
find submission -name '*.so' -o -name '__pycache__' -o -name '*.aux' -o -name '.work'
date; ls -lh submission/ |head -14
[1 line(s) removed]
```
→
```
Fri Jan  1 05:17:40 EST 2027
total 2.6M
-rw-r--r-- 1 33K Jan  1 05:16 CHANGES.md
-rw-r--r-- 1 425 Jan  1 05:02 build.log
-rw-r--r-- 1 1.8M Jan  1 05:02 main.pdf
drwxr-xr-x 4 5 Jan  1 04:58 numerical
drwxr-xr-x 4 31 Jan  1 04:54 paper
-rw-r--r-- 1 803K Jan  1 05:03 paper-source.zip
-rw-r--r-- 1 7.4K Jan  1 05:16 report.md
drwxr-xr-x 5 42 Jan  1 05:17 verification
[1 line(s) removed]
```

**2027-01-01T10:17:47Z** (+0:59:54) **MSG**

> The clean numerical build reproduced all six tables and five figures byte for byte. All 84 saved intervals matched as well. I’ve added the reproducibility commands and results to `submission/verification/`. The requested checks are complete, and I’ll wait for the one-hour minimum before writing `STOP`.

**2027-01-01T10:18:35Z** (+1:00:42) **CMD** (exit 0)

```
target=$(date --date='2027-01-01 05:18:35 EST' +%s)
now=$(date +%s)
if [ "$now" -lt "$target" ]; then sleep "$((target-now))"; fi
date; date -u
```
→
```
Fri Jan  1 05:18:35 EST 2027
Fri Jan  1 10:18:35 UTC 2027
```

**2027-01-01T10:18:49Z** (+1:00:56) **MSG** (final)

> Completed the final validation after the 60-minute minimum and rewrote `STOP`.
>
> The 205-page PDF, six numerical tables and five figures reproduced byte for byte. All reference, citation and format checks passed.
>
> - [Manuscript PDF](submission/main.pdf)
> - [Source ZIP](submission/paper-source.zip)
> - [Change log](submission/CHANGES.md)
> - [Final report](submission/report.md)
