# Research process excerpt

- Agent: Codex CLI (0.177.3), model gpt-6.3-astra, reasoning effort "max"
- Run start 2026-12-28 04:41:04Z, end 2026-12-28 12:40:44Z (UTC; 7.99 h wall clock)
- Each entry: UTC timestamp, elapsed time since run start, then the item.
- Legend: **MSG** agent progress message · **CMD** command run (exit code, duration) with `→` output excerpt · **WEB** literature search/page open · **PATCH** file edit · **IMG** image viewed

**2026-12-28T04:41:12Z** (+0:00:08) **MSG**

> I’ll check the exact sampling target, read claim #10746 and its proof, and record the first approach in `submission/NOTES.md`. I’ll keep the full range of filling and squeezing in view as I test it.

**2026-12-28T04:41:47Z** (+0:00:43) **WEB** search: classical simulation lossless dense gaussian boson sampling threshold detectors arbitrary squeezing collision-rich conjecture before:2026-12-26 | site:arxiv.org Lim 2611.01434 Boson sampling threshold photon loss polynomial arbitrary filling | site:arxiv.org lossless boson sampling 2611.08444 Angrisani Mhiri threshold Dou tomography classical simulation Haar K modes

**2026-12-28T04:41:53Z** (+0:00:49) **CMD** (exit 0)

```
echo "$TMPDIR"; which pdftotext; cd .tmp; for x in 2611.01434 2611.08444 2609.38882 2612.03989 2608.24008 2206.04079 1807.01639; do (curl -fsSL --max-time 40 https://arxiv.org/pdf/$x -o $x.pdf && pdftotext -layout $x.pdf $x.txt && head -4 $ …
```
→
```
.tmp
<path>
Syntax Warning: Mismatch between font type and embedded font file
Syntax Warning: Mismatch between font type and embedded font file
Syntax Warning: Mismatch between font type and embedded font file
Syntax Warning: Mismatch between font type and embedded font file
Syntax Warning: Mismatch between font type and embedded font file
[… 31 lines omitted …]
-rw-r--r-- 1 188K Dec 27 23:41 2609.38882.txt
-rw-r--r-- 1 552K Dec 27 23:41 2611.01434.pdf
-rw-r--r-- 1 157K Dec 27 23:41 2611.01434.txt
-rw-r--r-- 1 1.1M Dec 27 23:41 2611.08444.pdf
-rw-r--r-- 1 457K Dec 27 23:41 2611.08444.txt
-rw-r--r-- 1 1.7M Dec 27 23:41 2612.03989.pdf
-rw-r--r-- 1 366K Dec 27 23:41 2612.03989.txt
```

**2026-12-28T04:41:59Z** (+0:00:55) **CMD** (exit 0)

```
cd .tmp; grep -nEi 'parti(al|ally)|vacuum inputs|Theorem 2|Corollary 1|arxiv:|\(E\.7\)|odd' 2611.01434.txt; grep -nEi 'Theorem III.1|arxiv:2611.08444|squeezed|filling' 2611.08444.txt | head -50; grep -in 'threshold detector' 2206.04079.txt  …
```
→
```
17:arXiv:2611.01434v1 [quant-ph] 1 Nov 2026
20:                                                    single-photon states in distinct input modes and arbitrary additional vacuum inputs, and
176:with any number of vacuum inputs and generates the full distribution of detected photon numbers.
181:Theorem 2 (Efficient classical algorithm for lossy Gaussian boson sampling). Fix a transmission η
510:   For Gaussian inputs, Theorem 2 assumes that every input mode is squeezed, s = M , with the
657:the partial trace, leaving Uk on the remaining particles. Thus σN,k is a reduced state of the original
917:   We now prove the bounds for Theorem 2, in which every input mode is squeezed, s = M , for
[… 74 lines omitted …]
648:detectors are near-optimal, whereas PNR or fan-out de-            Within each sector L∆  ⃗ , Theorem 1(3) provides the ex-
663:   Even though Theorem 1 bypasses degree-4n Wein-                     ⃗ + + ⃗s,
815:Eq. (11) and Theorem 1(1), Πk (L∆      ⃗ ) = 0 for all k < r∆ ,                 n
928:                                     n          .        (39)                       accidental (3, 4) threshold collapse). In particular,
979:click-threshold detection breaks this linear factorization
1032:and n = 2, 3 (direct collision-free click-threshold, THR) from Eqs. (14)–(15). Unnormalized Qr weights are γrK = nr γ̃rK and
1342:n = 2, 3, 4 (PNR) and n = 2, 3 (direct collision-free click-threshold, THR). Unnormalized Qr weights follow from ηrK = nr η̃rK .
```

**2026-12-28T04:42:16Z** (+0:01:12) **MSG**

> I checked Qian’s pinned proof, including the corrected radial normalization. Its trace bound gives exponential damping, but the input weights can grow exponentially at partial filling. I’ll work out the sharp rates and test whether conditioning on the occupied input subspace can avoid that growth.

**2026-12-28T04:42:30Z** (+0:01:26) **WEB** search: Gaussian boson sampling anticoncentration hiding transition few squeezers exponential moments 2026 hardness partial filling | Gaussian boson sampling phase retrieval threshold inference squeezed input random q poisson amplitude Haar high correlations before:2026-12-26 | December 2026 fresh new preprint complexity Gaussian Boson threshold ideal simulation lim loss 2026 partial filling before:2026-12-26

**2026-12-28T04:43:35Z** (+0:02:31) **CMD** (exit 0)

```
[wrote file .tmp/exp1.py, 24 lines]
OPENBLAS_NUM_THREADS=1 python3 .tmp/exp1.py
```
→
```
rho 0.01 alpha 0.6644518272425249
  0.00010   0.00995  -0.00995  -0.00000  -0.00000   0.99505   0.00990
  0.01000   0.00985  -0.00990  -0.00010  -0.00005   0.99510   0.00980
  0.05000   0.00944  -0.00969  -0.00050  -0.00024   0.99530   0.00945
  0.10000   0.00894  -0.00941  -0.00100  -0.00048   0.99555   0.00908
  0.20000   0.00793  -0.00885  -0.00200  -0.00092   0.99605   0.00850
  0.30000   0.00692  -0.00827  -0.00300  -0.00135   0.99654   0.00808
[… 112 lines omitted …]
  0.40000   0.02227   0.82421  -0.10020  -0.07794   0.98146   0.97653
  0.50000   0.01349   0.74499  -0.08458  -0.07109   0.99015   0.98059
  0.60000   0.00829   0.64723  -0.07349  -0.06520   0.99454   0.98362
  0.70000   0.00497   0.53213  -0.06518  -0.06021   0.99700   0.98589
  0.80000   0.00272   0.39578  -0.05869  -0.05597   0.99847   0.98763
  0.90000   0.00114   0.22529  -0.05347  -0.05233   0.99939   0.98900
  1.00000   0.00000  -0.05509  -0.04917  -0.05509   1.00000   0.99010
```

**2026-12-28T04:43:49Z** (+0:02:45) **CMD** (exit 0)

```
sed -i 's/min(t,.5,j)/min(t,1-t,.5,j)/' .tmp/exp1.py; cd .tmp; OPENBLAS_NUM_THREADS=1 python3 - [inline script, 5 lines]
```
→
```
rho 2
  0.00167   1.09150  -1.09252  -0.00333  -0.00103   0.66610   0.66556
  0.01667   1.03104  -1.03979  -0.03334  -0.00875   0.66211   0.65625
  0.08333   0.81826  -0.84243  -0.16745  -0.02417   0.66064   0.62492
  0.16667   0.62741  -0.65704  -0.33980  -0.02963   0.68130   0.59964
  0.25000   0.48329  -0.51750  -0.63651  -0.15323   0.71761   0.58301
  0.33333   0.36980  -0.41067  -0.72776  -0.35795   0.76384   0.57218
[… 65 lines omitted …]
  0.00000   6.69223  -6.69211  -0.00050   0.00012   0.45003   0.99900
  0.00000   6.52235  -6.52196  -0.00100   0.00038   0.41480   0.99900
  0.00000   6.38157  -6.38086  -2.23187   0.00072   0.38807   0.99900
  0.00000   6.26093  -6.25984  -3.26248   0.00109   0.36674   0.99900
  0.00000   6.06078  -6.05887  -4.17555   0.00191   0.33416   0.99900
  0.00000   5.75985  -5.75617  -4.72016   0.00368   0.29095   0.99900
  0.00001   5.27453  -5.26616  -4.82032   0.00836   0.23316   0.99899
```

**2026-12-28T04:44:37Z** (+0:03:33) **MSG**

> The fixed-degree calculation points to a candidate boundary at \(\alpha(3+\alpha\sinh^2 r)=2\). I’m testing it against degrees that grow with the network. A two-copy Haar average may give a sharper bound there and reveal whether the boundary reflects a change in the click statistics.

**2026-12-28T04:44:39Z** (+0:03:35) **CMD** (exit 0)

```
[wrote file .tmp/spin.py, 24 lines]
OPENBLAS_NUM_THREADS=1 python3 .tmp/spin.py
```
→
```
rho 0.001
 0.0500     0.0250084     0.0009981     0.0009990 -1.559759e-08 -0.0001247807
 0.2500     0.1276439     0.0009754     0.0009990  -1.89154e-06 -0.0001210586
 0.5000     0.2745281     0.0009021     0.0009990 -1.371497e-05 -0.0001097198
 0.7500     0.4862901     0.0007624     0.0009990 -3.835958e-05  -9.09264e-05
 0.9000     0.7358849     0.0006072     0.0009990 -5.267612e-05 -7.225806e-05
 0.9900     1.3230788     0.0003476     0.0009990  -3.45132e-05 -3.556965e-05
[… 76 lines omitted …]
 0.2500     0.0002661     0.9989346     0.9990010 -9.404366e-10 -6.018794e-08
 0.5000     0.0006651     0.9986690     0.9990010 -2.490397e-08 -1.992317e-07
 0.7500     0.0017087     0.9977222     0.9990010 -1.523177e-07 -3.610494e-07
 0.9000     0.0047074     0.9947797     0.9990010   -3.2805e-07      -4.5e-07
 0.9900     0.0473543     0.9532699     0.9990010 -5.222835e-07 -5.382707e-07
 0.9990     0.3458258     0.7072817     0.9990010 -7.438209e-07 -7.460568e-07
 1.0000     2.2618548     0.1041050     0.9990010 -9.459241e-07 -9.459525e-07
```

**2026-12-28T04:45:44Z** (+0:04:40) **CMD** (exit 0)

```
[wrote file .tmp/algebra2.py, 20 lines]
OPENBLAS_NUM_THREADS=1 python3 .tmp/algebra2.py; date
```
→
```
8*b**5 + 8*b**4*y + 16*b**4 + 2*b**3*y**2 + 16*b**3*y + 10*b**3 + 5*b**2*y**2 + 10*b**2*y + 2*b**2 + 4*b*y**2 + 2*b*y + y**2 8*b**6 + 12*b**5*y + 28*b**5 + 6*b**4*y**2 + 40*b**4*y + 30*b**4 + b**3*y**3 + 19*b**3*y**2 + 3 …
positive? 4 637 47
[]
Sun Dec 27 23:45:44 EST 2026
```

**2026-12-28T04:46:12Z** (+0:05:08) **MSG**

> I found an algebraic certificate for the large-deviation inequality at the candidate boundary. After a change of variables, the difference becomes a polynomial with 637 positive coefficients. I’ll verify that independently and check the smaller fluctuations, where an exponential-rate bound alone can lose factors that grow with the network.

**2026-12-28T04:46:16Z** (+0:05:12) **CMD** (exit 0)

```
[wrote file .tmp/spinalgebra.py, 31 lines]
OPENBLAS_NUM_THREADS=1 python3 .tmp/spinalgebra.py > .tmp/algebra.out; head -c 3000 .tmp/algebra.out
```
→
```
Terminated
```

**2026-12-28T04:47:03Z** (+0:05:59) **CMD** (exit 0)

```
[appended to file submission/NOTES.md, 4 lines]
date
```
First lines of `submission/NOTES.md` (4 lines):
```
## First update to the mechanism
**Working hypothesis.** Write s=sinh²r, ρ=αs. There is a sharp change at α(3+ρ)=2. A trace estimate alone loses too much information. I am using two copies and the spin decomposition of their Haar average to bound the li
```
→
```
Sun Dec 27 23:47:03 EST 2026
```

**2026-12-28T04:47:12Z** (+0:06:08) **WEB** search: "spin" average anticoncentration gaussian boson sampling exact moments Haar dense 2026 threshold before:2026-12-26 | site:arxiv.org "Gaussian boson sampling" "lognormal" Haar click cycles covariance statistical detection Gaussian high-order classical sampling before:2026-12-26 | site:arxiv.org "anticoncentration" boson sampling Gaussian phase transition number of squeezed modes Haar few input modes before:2026-12-26 | site:arxiv.org small subgraph conditioning likelihood asymptotic lognormal cycles spiked Wigner testing prior low-degree before:2026-12-26

**2026-12-28T04:47:16Z** (+0:06:12) **WEB** search: "small subgraph conditioning" dense graphs spiked "cycle" Banerjee Ma likelihood ratios contiguity gaussian prior spiked Wigner | "signed cycles" spiked Wigner asymptotic testing likelihood Gaussian mean shifts lognormal before:2026-12-26

**2026-12-28T04:47:22Z** (+0:06:18) **CMD** (exit 0)

```
cd .tmp; for x in 1804.00567 2604.15258 2609.01241 2312.08433 2608.19314; do (curl -fsSL --max-time 40 https://arxiv.org/pdf/$x -o $x.pdf && pdftotext -layout $x.pdf $x.txt && head -7 $x.txt)& done; wait; grep -niE 'cycle|conditioning' 1804 …
```
→
```
Syntax Warning: Mismatch between font type and embedded font file
Syntax Warning: Mismatch between font type and embedded font file
Syntax Warning: Mismatch between font type and embedded font file
                                                 ANTICONCENTRATION AND ENTANGLEMENT IN GAUSSIAN BOSON
                                                                       SAMPLING
                                                     LAURA SHOU1,2 , ADAM EHRENBERG1,2 , YU-XIN WANG (王语馨)2 , JOSEPH T. IOSUE1,2,3 ,
                                                                             AND ALEXEY V. GORSHKOV1,2
[… 56 lines omitted …]
467:Gaussian Boson Sampling [5], Superposition Boson Sam-           Θ(n), this lower bound remains bounded away from
487:and Gaussian Boson Sampling in the saturated regime,          tal variation error β = 1/poly(n) would yield an algo-
493:computed exactly include Boson Sampling (including the        is #P-hard on a non-negligible fraction of instances, then
495:Gaussian Boson Sampling; these are presented in Sec-          dard arguments based on Toda’s theorem, a collapse of
523:for experimentally relevant Gaussian Boson Sampling                     and define XU := |per(U )|2 . Then
593:do not cover Bipartite Gaussian Boson Sampling [74],          subsequently checked and validated by the authors, who
Sun Dec 27 23:47:22 EST 2026
```

**2026-12-28T04:47:27Z** (+0:06:23) **CMD** (exit 0)

```
cd .tmp; sed -n '178,233p' 1804.00567.txt; grep -niE 'Schur|SU\(2\)|Legendre|Wigner|spin|dualit|tensor square' 2604.15258.txt | head -45; sed -n '10,28p' 2609.01241.txt; sed -n '10,24p' 2608.19314.txt
```
→
```
Contiguity For two sequences of probability measures Pn and Qn defined on σ-fields
(Ωn , Fn ), we say that Qn is contiguous with respect to Pn , denoted by Qn ⊳Pn , if for any event
sequence An , Pn (An ) → 0 implies Qn (An ) → 0. We say that they are (asymptotically) mu-
tually contiguous, denoted by Pn ⊳ ⊲Qn , if both Qn ⊳ Pn and Pn ⊳ Qn hold. We refer interested
readers to Le Cam [13] and Le Cam and Yang [14] for general discussions on contiguity.
    To establish our main results, we rely on the following proposition for establishing conti-
guity and asymptotic normality of log-likelihood ratios. For any two probability measure P
[… 68 lines omitted …]
                                                     product M K −1/2 UN K UN    T , for U
                                                                                   K        N K the top left N × K submatrix of an M × M Haar random
                                                     unitary U , is close in total variation distance to both an N × N symmetric
                                                                                                                        √        complex Gaussian matrix
                                                     G with independent entries, and the symmetric product GGT / K for G an N × K matrix of iid
                                                     standard complex Gaussians. We show however that the density-based instance generating method
                                                     of [AA13, Lemma 5.8] used to efficiently implement a hiding procedure fails for Gaussian boson
```

**2026-12-28T04:48:00Z** (+0:06:56) **CMD** (exit 0)

```
[wrote file submission/certificate.py, 97 lines]
wc -c submission/certificate.py; date
```
→
```
2805 submission/certificate.py
Sun Dec 27 23:48:00 EST 2026
```

**2026-12-28T04:48:00Z** (+0:06:56) **CMD** (exit 0)

```
cd submission; sed -i '/^from math import comb$/d' certificate.py; python3 certificate.py | tee certificate.txt
```
→
```
Derivative identities OK
Strict rate inequality OK
Monomials 637
Total degree 47
Smallest nonzero coefficient 4
Value at (1,1) 2265159627984863232
```

**2026-12-28T04:48:58Z** (+0:07:54) **CMD** (exit 0)

```
[wrote file submission/twocopy.md, 94 lines]
wc -c submission/twocopy.md; date
```
→
```
7862 submission/twocopy.md
Sun Dec 27 23:48:58 EST 2026
```

**2026-12-28T04:49:49Z** (+0:08:45) **MSG**

> The sign check now passes with a standalone Python script using integer arithmetic. I also have a way to test the other side of the boundary directly in TV, using cycle statistics computed from the network and the observed bits. That could distinguish a failure of the approximation from a loose bound on its error.

**2026-12-28T04:49:49Z** (+0:08:45) **CMD** (exit 0)

```
[appended to file submission/twocopy.md, 73 lines]
wc -c submission/twocopy.md; date
```
→
```
13187 submission/twocopy.md
Sun Dec 27 23:49:49 EST 2026
```

**2026-12-28T04:50:29Z** (+0:09:25) **CMD** (exit 0)

```
[appended to file submission/twocopy.md, 70 lines]
wc -c submission/twocopy.md; date
```
→
```
17559 submission/twocopy.md
Sun Dec 27 23:50:29 EST 2026
```

**2026-12-28T04:50:37Z** (+0:09:33) **MSG**

> The two-copy calculation now covers small, intermediate, and large fluctuations. It gives a finite limiting second moment when \(\alpha(3+\alpha\sinh^2 r)>2\). I’m checking that the cycle statistics account for that entire limit, which would turn the calculation into a sampler for this region.

**2026-12-28T04:51:58Z** (+0:10:54) **CMD** (exit 0)

```
[wrote file submission/cycles.md, 77 lines]
wc -c submission/cycles.md; date
```
→
```
10455 submission/cycles.md
Sun Dec 27 23:51:58 EST 2026
```

**2026-12-28T04:52:15Z** (+0:11:11) **MSG**

> The cycle calculation matches the second moment. It also gives a sharper obstruction on the other side, including equality at the boundary. There, the true click law separates in TV from every approximation whose likelihood has bounded mean square against the Haar-average law. This leaves room for samplers that use a different reference distribution.

**2026-12-28T04:53:30Z** (+0:12:26) **CMD** (exit 0)

```
[wrote file submission/sampler.md, 88 lines]
wc -c submission/sampler.md; date
```
→
```
9837 submission/sampler.md
Sun Dec 27 23:53:30 EST 2026
```

**2026-12-28T04:54:03Z** (+0:12:59) **MSG**

> I’m making the sampler work for every mode count, including small ones. The plan is to certify the error bound at each size using finite calculations, then use direct enumeration only at the finitely many sizes where that bound is too large.

**2026-12-28T04:54:03Z** (+0:12:59) **CMD** (exit 0)

```
[appended to file submission/sampler.md, 23 lines]
wc -c submission/sampler.md; date
```
→
```
15439 submission/sampler.md
Sun Dec 27 23:54:03 EST 2026
```

**2026-12-28T04:54:06Z** (+0:13:02) **CMD** (exit 0)

```
date; ls -l submission/; head -24 .tmp/2611.08444.txt
```
→
```
Sun Dec 27 23:54:06 EST 2026
total 63
-rw-r--r-- 1 1977 Dec 27 23:47 NOTES.md
-rw-r--r-- 1 2783 Dec 27 23:48 certificate.py
-rw-r--r-- 1 147 Dec 27 23:48 certificate.txt
-rw-r--r-- 1 10455 Dec 27 23:51 cycles.md
-rw-r--r-- 1 15439 Dec 27 23:54 sampler.md
[… 13 lines omitted …]
                                                        yet their robustness to experimental noise is not completely understood. We develop a common
                                                        framework for classical simulation of boson and fermion sampling under thermal loss, including pure
                                                        loss. For Fock-state boson sampling, Gaussian boson sampling with fixed uniform squeezing, and
                                                        fermion sampling with magic inputs, we obtain polynomial-time sampling at inverse-polynomial
                                                        total variation error, for any fixed nonzero overall loss rate, and with high probability over Haar-
arXiv:2611.08444v1 [quant-ph] 5 Nov 2026
                                                        random interferometers. A milder flatness assumption on the ideal output distribution suffices for
```

**2026-12-28T04:55:16Z** (+0:14:12) **MSG**

> I’ve now proved that Qian’s fixed-degree projection, clipping, and normalization give TV error tending to one at and below the boundary. Above it, the new sampler covers all \(\alpha\ge 2/3\) at every fixed positive squeezing, plus smaller fillings at sufficiently high squeezing. I’ll keep working on the remaining region.

**2026-12-28T04:55:47Z** (+0:14:43) **CMD** (exit 0)

```
[wrote file submission/result.json, 5 lines]
wc -c submission/result.json; date
```
First lines of `submission/result.json` (5 lines):
```
{
  "verdict": "partial",
  "statement": "For s = sinh² r and ρ = αs we prove a polynomial classical sampler for the full lossless Haar threshold Gaussian boson sampling law at all fixed parameters with α(3+ρ)>2. We establish a sharp statistical 
  "weakest_step": "The obstruction does not cover samplers using a sufficiently concentrated circuit-dependent reference, so the general sampler at α(3+ρ)≤2 remains open. The positive proof depends on uniform spin-tail c
}
```
→
```
809 submission/result.json
Sun Dec 27 23:55:47 EST 2026
```

**2026-12-28T04:55:47Z** (+0:14:43) **CMD** (exit 0)

```
 date
```
→
```
Sun Dec 27 23:55:47 EST 2026
[1 line(s) removed]
```

**2026-12-28T04:55:55Z** (+0:14:51) **CMD** (exit 0)

```
[wrote file progress.md, 10 lines]
wc -c progress.md; date
```
→
```
1147 progress.md
Sun Dec 27 23:55:55 EST 2026
```

**2026-12-28T04:57:45Z** (+0:16:41) **CMD** (exit 0)

```
[wrote file submission/spin_checks.py, 169 lines]
wc -c submission/spin_checks.py; date
```
→
```
5436 submission/spin_checks.py
Sun Dec 27 23:57:45 EST 2026
```

**2026-12-28T04:57:45Z** (+0:16:41) **CMD** (exit 0)

```
time python3 submission/spin_checks.py | tee submission/spin_checks.txt; date
```
→
```
Traceback (most recent call last):
  File "submission/spin_checks.py", line 169, in <module>
    main()
  File "submission/spin_checks.py", line 143, in main
    p = input_spin(k,n)
  File "submission/spin_checks.py", line 64, in input_spin
    return spin_from_d2([rise(b, l)/factorial(l)/norm *
[… 2 lines omitted …]
  File "submission/spin_checks.py", line 35, in solve_triangular
    ans[j] = Q(z[j], columns[j][j])
  File "<path>", line 152, in __new__
    raise TypeError("both arguments should be "
TypeError: both arguments should be Rational instances
real	0m0.111s
Sun Dec 27 23:57:45 EST 2026
```

**2026-12-28T04:57:49Z** (+0:16:45) **CMD** (exit 0)

```
sed -i 's/return prod(x+i for i in range(j))/return prod((x+i for i in range(j)), start=Q(1))/' submission/spin_checks.py; time python3 submission/spin_checks.py | tee submission/spin_checks.txt; date
```
→
```
Exact sector tests passed
Input spin distributions 24
Mask spin distributions 18
Flat spin distributions 20
One-click normalized second moments 80
real	0m0.437s
Sun Dec 27 23:57:49 EST 2026
```

**2026-12-28T04:59:04Z** (+0:18:00) **MSG**

> The independent rational tests passed for 62 spin distributions and 80 one-click second moments. I’m exploring how much stronger the obstruction can be made, especially whether it rules out polynomial-cost rejection sampling from the Haar-average law. I’m also testing ways to generate the extra correlations directly.

**2026-12-28T04:59:43Z** (+0:18:39) **WEB** search: Meckes Haar measure U(n) log Sobolev 6/n Hilbert Schmidt metric random unitary concentration theorem arxiv Meckes Meckes appendix before:2026-12-25 | Higher order concentration log Sobolev Lp norm bound Hessian Adamczak Wolff matrix unitary Haar Lipschitz gradient moments Aida Stroock before:2026-12-25

**2026-12-28T04:59:48Z** (+0:18:44) **WEB** find in page https://case.edu/artsci/math/mwmeckes/elizabeth/Haar_book.pdf: Theorem 5.16

**2026-12-28T05:00:55Z** (+0:19:51) **MSG**

> I’ve found a route to a stronger lower bound when \(\alpha(3+\rho)<2\). It uses cycles whose length grows logarithmically with \(m\), plus concentration over the interferometer. I’m checking the counting argument that controls errors as the cycle length grows.

**2026-12-28T05:02:03Z** (+0:20:59) **CMD** (exit 0)

```
[wrote file submission/separation.md, 71 lines]
wc -c submission/separation.md; date
```
→
```
11086 submission/separation.md
Mon Dec 28 00:02:03 EST 2026
```

**2026-12-28T05:02:42Z** (+0:21:38) **MSG**

> The counting argument works by tracking which edges can pair. Away from a small set of exceptional vertices, overlapping cycles must follow the same two neighbors. This controls the error at logarithmic cycle lengths, which is the step I needed before applying concentration.

**2026-12-28T05:02:42Z** (+0:21:38) **CMD** (exit 0)

```
[appended to file submission/separation.md, 36 lines]
wc -c submission/separation.md; date
```
→
```
17313 submission/separation.md
Mon Dec 28 00:02:42 EST 2026
```

**2026-12-28T05:03:39Z** (+0:22:35) **WEB** search: "inverse determinant" point process sampling log supermodular gaussian matrix subsets inverse determinants click torontonian before:2026-12-26 | "Torontonian" classical sampling gaussian boson fast approximation positive semidefinite matrices log concavity determinant point process 2026 before:2026-12-26 | dense threshold GBS sampling simulation phase space positivity new polynomial gaussian detector correlated threshold lossless before:2026-12-26

**2026-12-28T05:05:08Z** (+0:24:04) **MSG**

> The quantitative bound now rules out a larger class of samplers below the boundary. Even a list of \(\exp(o(m^\gamma))\) candidate masks generated independently of \(U\) misses the typical event, for some \(\gamma>0\). I’m checking a more flexible approach where the candidates themselves depend on \(U\) through a random input field.

**2026-12-28T05:05:58Z** (+0:24:54) **WEB** search: probability total variation distance far classical states "squashed" Gaussian boson sampling Haar click squeezed advantage distinguishability before:2026-12-26 | GBS classical models distinguish ideal from all classical states Gaussian boson sampling certification squashed thermal spoof before:2026-12-26

**2026-12-28T05:07:04Z** (+0:26:00) **CMD** (exit 0)

```
[wrote file submission/sources.md, 73 lines]
wc -c submission/sources.md; date
```
→
```
10865 submission/sources.md
Mon Dec 28 00:07:04 EST 2026
```

**2026-12-28T05:07:39Z** (+0:26:35) **MSG**

> The random-field approach gives another obstruction. At and below the boundary, even an arbitrary mixture of coherent inputs sent through the supplied interferometer is asymptotically distinguishable from the target. The key restriction is that the input mixture is chosen independently of \(U\). I’ll make that scope explicit.

**2026-12-28T05:07:39Z** (+0:26:35) **CMD** (exit 0)

```
[appended to file submission/sources.md, 37 lines]
wc -c submission/sources.md; date
```
→
```
16216 submission/sources.md
Mon Dec 28 00:07:39 EST 2026
```

**2026-12-28T05:07:59Z** (+0:26:55) **CMD** (exit 0)

```
cd .tmp; curl -fsSL https://arxiv.org/pdf/2604.12330 -o 2604.12330.pdf && pdftotext -layout 2604.12330.pdf 2604.12330.txt && grep -niE 'positive.P|threshold|negative probabil|S8|clipping' 2604.12330.txt |head -50
```
→
```
Syntax Warning: Mismatch between font type and embedded font file
10:                                                        positive-P representation. On the statistical tests used, its samples are closer to ideal predictions
23:                                           exponentially long time [1–5], but can be performed              imate algorithm for GBS counts using the positive-P
40:                                           iments [2–4], whose threshold detectors output binary
49:                                           rial [19], Tables S3–S8). Linear loss, the dominant source       ciently. A Gaussian state has a classical P representation
57:                                           about 10449 years to generate on the Fugaku supercom-            for quantum states we can use the M -mode positive-P
107:over the positive-P samples, written ⟨·⟩P , equal normally        the physical range [0, 1] for πj or πj,c , or [0, ∞) for nj ,
[… 37 lines omitted …]
657:(Table S8), so the choice does not change any conclusion.      which we compute directly, as a Torontonian [4] for
658:                                                               threshold detectors or a loop-free repeated hafnian [5]
669:if any of them clicks. “Click” marks threshold detectors and “PNR” photon-number-resolving detectors. The mean output
693:Table S2. Simulation parameters. B is the number of phase-space samples whitened together by the positive-P sampler and
694:L the number of whitening–coloring iterations. Each phase-space ground truth uses as many positive-P trajectories as the
712:modes. For threshold detectors,                                        the number of modes that gives the most experimental
715:                   h   n    X         oi                               threshold rule because a photon count can jump past 15
```

**2026-12-28T05:09:20Z** (+0:28:16) **CMD** (exit 0)

```
python3 - [inline script, 10 lines]
 date
```
→
```
Mon Dec 28 00:09:20 EST 2026
[1 line(s) removed]
```

**2026-12-28T05:09:29Z** (+0:28:25) **MSG**

> The source test is written up. It also explains why accurate low-order observables can coexist with near-maximal TV error. I’m now exploring constructions that use \(U\) to choose the field or update it after partial measurements, which the source test allows.

**2026-12-28T05:10:43Z** (+0:29:39) **MSG**

> I’m checking the size of the likelihood fluctuations where the sampler fails. An exact growth rate would help distinguish the boundary case, where a polynomial rejection budget might still suffice, from the strict failure region.

**2026-12-28T05:11:11Z** (+0:30:07) **CMD** (exit 0)

```
[wrote file .tmp/hwnorm.py, 12 lines]
time python3 .tmp/hwnorm.py; date
```
→
```
2*h*(2*J + 2*h + 1)*(2*h + k - 3)*(2*J + 2*h + k - 2)
real	0m3.316s
Mon Dec 28 00:11:11 EST 2026
```

**2026-12-28T05:11:43Z** (+0:30:39) **CMD** (exit 0)

```
cd submission; PYTHONDONTWRITEBYTECODE=1 python3 - [inline script, 2 lines]
date
```
→
```
Derivative identities OK
[((3, 16), 4), ((3, 17), 32), ((3, 18), 96), ((3, 19), 144), ((3, 20), 116), ((3, 21), 48), ((3, 22), 8)]
Mon Dec 28 00:11:43 EST 2026
```

**2026-12-28T05:11:51Z** (+0:30:47) **CMD** (exit 0)

```
python3 - [inline script, 3 lines]
date
```
→
```
(y + 1)**4*(2*y**2 + 4*y + 1)
Mon Dec 28 00:11:51 EST 2026
```

**2026-12-28T05:12:12Z** (+0:31:08) **MSG**

> I found a closed form for the input spin weights. Together with the mask calculation, it predicts a fourth-root growth law for the second moment at the boundary. I’ll check the formula against the exact reductions and derive the limiting constant.

**2026-12-28T05:12:12Z** (+0:31:08) **PATCH** apply_patch: submission/spin_checks.py (update, +22/-0 lines)

**2026-12-28T05:12:12Z** (+0:31:08) **PATCH** apply_patch: submission/certificate.py (update, +3/-0 lines)

**2026-12-28T05:12:14Z** (+0:31:10) **CMD** (exit 0)

```
cd submission; python3 certificate.py | tee certificate.txt; time python3 spin_checks.py | tee spin_checks.txt; date
```
→
```
Derivative identities OK
Strict rate inequality OK
Monomials 637
Total degree 47
Smallest nonzero coefficient 4
Value at (1,1) 2265159627984863232
Cubic term at zero verified
Exact sector tests passed
Input spin distributions 24
Mask spin distributions 18
Flat spin distributions 20
One-click normalized second moments 80
Additional closed input weight checks 80
real	0m2.600s
Mon Dec 28 00:12:14 EST 2026
```

**2026-12-28T05:13:20Z** (+0:32:16) **CMD** (exit 0)

```
[wrote file submission/rates.md, 111 lines]
wc -c submission/rates.md; date
```
→
```
8756 submission/rates.md
Mon Dec 28 00:13:20 EST 2026
```

**2026-12-28T05:13:38Z** (+0:32:34) **CMD** (exit 0)

```
[appended to file submission/rates.md, 30 lines]
wc -c submission/rates.md; date
```
→
```
10877 submission/rates.md
Mon Dec 28 00:13:38 EST 2026
```

**2026-12-28T05:13:47Z** (+0:32:43) **MSG**

> The closed form passed 80 additional exact checks. I’ve derived the critical-window law: at the boundary, the second moment for a typical photon and click count grows as \(m^{1/4}\), with an explicit integral for the constant. Below the boundary it grows exponentially. These estimates alone don’t supply an efficient way to evaluate the likelihood.

**2026-12-28T05:14:14Z** (+0:33:10) **CMD** (exit 0)

```
cd .tmp; grep -ni 'color\|collision' 2611.01434.txt|tail -40; date
```
→
```
147:bound already imposes M = Ω(n3 ). The second bound makes the total collision probability small.
150:It includes all output collisions, even when they occur with substantial probability. Our Gaussian
246:advantage, despite large photon counts, output collisions and multiphoton interference. Other
632:on photon count probabilities, including collisions [24]. The adjoint loss channel maps each photon
1207:in the calculation. The final output x ranges over all k-photon configurations, including collisions.
2081:configurations with collisions. For small s, the event N > cs can carry appreciable probability.
2311:[27] N. Alon, R. Yuster, and U. Zwick, Color-coding, J. ACM 42, 844 (1995).
Mon Dec 28 00:14:14 EST 2026
```

**2026-12-28T05:15:44Z** (+0:34:40) **CMD** (exit 0)

```
python3 - [inline script, 5 lines]
date
```
→
```
(2*r**3 + 6*r**2 + 4*r + 1)/(2*r**3*(r + 1)**3*(r + 2)**3)
Mon Dec 28 00:15:44 EST 2026
```

**2026-12-28T05:16:39Z** (+0:35:35) **WEB** search: random matrix eigenvalue rigidity Haar unitary product transpose truncation U D U^T P local law CUE compression self transpose before:2026-12-26 | singular values symmetric product top left truncation R R^T Haar random unitary free multiplicative convolution transpose local laws GBS entanglement Page curve | local law eigenvalue rigidity product Haar independent deterministic singular values multiplicative free convolution product of two Jacobi matrices orthogonal unitary edge before:2026-12-26

**2026-12-28T05:17:29Z** (+0:36:25) **MSG**

> I found a promising way to sample at equality. For a proposed click set, the probability that every photon lands somewhere in it is computable by a determinant. I’m working to prove that, after normalization, this simpler probability approximates the exact-support likelihood in TV at the boundary.

**2026-12-28T05:18:38Z** (+0:37:34) **CMD** (exit 0)

```
[wrote file submission/containment.md, 53 lines]
wc -c submission/containment.md; date
```
→
```
4805 submission/containment.md
Mon Dec 28 00:18:38 EST 2026
```

**2026-12-28T05:19:23Z** (+0:38:19) **MSG**

> The containment argument now reaches equality. The key was to pair neighboring singular values and bound the generating coefficients by a log-concave sequence. This controls the rare subspaces that made the direct second-moment comparison too costly. I’ll finish the finite-size error test and check the proof.

**2026-12-28T05:19:23Z** (+0:38:19) **CMD** (exit 0)

```
[appended to file submission/containment.md, 80 lines]
wc -c submission/containment.md; date
```
→
```
10589 submission/containment.md
Mon Dec 28 00:19:23 EST 2026
```

**2026-12-28T05:19:56Z** (+0:38:52) **CMD** (exit 0)

```
[appended to file submission/containment.md, 31 lines]
wc -c submission/containment.md; date
```
→
```
16021 submission/containment.md
Mon Dec 28 00:19:56 EST 2026
```

**2026-12-28T05:20:20Z** (+0:39:16) **CMD** (exit 0)

```
python3 - [inline script, 20 lines]
 date
```
→
```
Mon Dec 28 00:20:20 EST 2026
[1 line(s) removed]
```

**2026-12-28T05:20:30Z** (+0:39:26) **MSG**

> I’ve written the sampler and its finite-size error test for the closed region \(\alpha(3+\alpha\sinh^2 r)\ge 2\). It uses the same determinant calculation on both the boundary and the interior. The remaining task is strict inequality in the other direction, where selecting from circuit-independent proposals fails.

**2026-12-28T05:21:09Z** (+0:40:05) **WEB** search: posterior sampling phase retrieval amp polynomial time Langevin logconcave spiked Wigner posterior TV rigorous 2026 before:2026-12-26 | GAMP phase retrieval rigorous entropy state evolution planted Gaussian Bernoulli GLM sampling optimal classical before:2026-12-26 | boson sampling Gaussian free energy sparse matrix spherical integrals AMP inference 2026 before:2026-12-26

**2026-12-28T05:22:16Z** (+0:41:12) **MSG**

> For the remaining region, I’m examining what information a sampler can extract by applying \(U\) to a few random input directions and then choosing the mask. This allows more freedom than propagating a classical optical state, since the rule for choosing clicks can use all the resulting amplitudes together.

**2026-12-28T05:23:34Z** (+0:42:30) **CMD** (exit 0)

```
python3 - [inline script, 6 lines]
date
```
→
```
0.01 0.6644518272425249 target/upper 4.5765646301926575 sup norm 0.8131189714679681 0.461512051684126 0.09950330853168092
0.01 0.03322259136212625 target/upper 0.8671020909952651 sup norm 0.2058420160157349 0.461512051684126 0.09950330853168092
0.1 0.6451612903225806 target/upper 1.5319596903144415 sup norm 0.7847520481821628 0.7582810652593649 0.30139725238184817
0.1 0.03225806451612903 target/upper 0.4791145145299754 sup norm 0.33061183516401804 0.7582810652593649 0.30139725238184817
0.5 0.5714285714285714 target/upper 0.9382301945240088 sup norm 0.6900655593423543 0.7768361992120933 0.5734142549556392
0.5 0.028571428571428574 target/upper 0.6269558262674305 sup norm 0.4846861199999799 0.7768361992120933 0.5734142549556392
1 0.5 target/upper 0.8834666761554184 sup norm 0.6123724356957945 0.6931471805599453 0.6931471805599453
1 0.025 target/upper 0.7303087027981296 sup norm 0.5062114182829146 0.6931471805599453 0.6931471805599453
2 0.4 target/upper 0.8902932196190652 sup norm 0.5163977794943223 0.5734142549556392 0.7768361992120932
2 0.02 target/upper 0.8256645859696747 sup norm 0.47375568011839647 0.5734142549556392 0.7768361992120932
10 0.15384615384615385 target/upper 0.9589306563568781 sup norm 0.28968272975116055 0.30139725238184817 0.7582810652593649
10 0.007692307692307693 target/upper 0.9540798031072243 sup norm 0.2875903351818678 0.30139725238184817 0.7582810652593649
100 0.019417475728155338 target/upper 0.9951000095041637 sup norm 0.0990195131352593 0.09950330853168092 0.46151205168412596
100 0.0009708737864077671 target/upper 0.9950442309746843 sup norm 0.09901038161951976 0.09950330853168092 0.46151205168412596
Mon Dec 28 00:23:34 EST 2026
```

**2026-12-28T05:24:54Z** (+0:43:50) **MSG**

> I found a further limit on random-field methods at weak squeezing. Even if the sampler chooses each input direction after seeing earlier responses, a small number of exact forward multiplications by \(U\) leaves a Haar-random complement. I’m checking whether that yields a rigorous query lower bound.

**2026-12-28T05:25:58Z** (+0:44:54) **CMD** (exit 0)

```
[wrote file submission/queries.md, 60 lines]
wc -c submission/queries.md; date
```
→
```
7097 submission/queries.md
Mon Dec 28 00:25:58 EST 2026
```

**2026-12-28T05:26:04Z** (+0:45:00) **CMD** (exit 0)

```
python3 - [inline script, 4 lines]
date
```
→
```
Mon Dec 28 00:26:04 EST 2026
```

**2026-12-28T05:26:15Z** (+0:45:11) **MSG**

> The adaptive-query argument works for sufficiently weak fixed squeezing at every filling below \(2/3\). It rules out algorithms that see the network only through a small power of \(m\) forward products. An algorithm given the full matrix can read all \(m\) columns, so the result leaves the requested polynomial-time model open.

**2026-12-28T05:27:08Z** (+0:46:04) **MSG**

> I found a simpler, stronger obstruction below the boundary. The determinant coefficients are nearly log-concave for each network, while their Haar means become strictly log-convex. This mismatch appears to make the masks favored by the true law exponentially rare, improving the earlier stretched-exponential bound. I’m verifying the concentration step.

**2026-12-28T05:27:08Z** (+0:46:04) **CMD** (exit 0)

```
cp submission/separation.md .tmp/separation-diagrams.md; date; wc -c submission/NOTES.md
```
→
```
Mon Dec 28 00:27:08 EST 2026
7517 submission/NOTES.md
```

**2026-12-28T05:28:09Z** (+0:47:05) **CMD** (exit 0)

```
[wrote file submission/separation.md, 93 lines]
wc -c submission/separation.md; date
```
→
```
9574 submission/separation.md
Mon Dec 28 00:28:09 EST 2026
```

**2026-12-28T05:28:38Z** (+0:47:34) **CMD** (exit 0)

```
python3 - [inline script, 12 lines]
date
```
→
```
Mon Dec 28 00:28:38 EST 2026
```

**2026-12-28T05:28:50Z** (+0:47:46) **CMD** (exit 0)

```
[appended to file submission/separation.md, 10 lines]
wc -c submission/separation.md; date
```
→
```
11228 submission/separation.md
Mon Dec 28 00:28:50 EST 2026
```

**2026-12-28T05:29:04Z** (+0:48:00) **MSG**

> The exponential bound checks out. Below the boundary, the clicks carry \(\Theta(m)\) bits of mutual information about the network. Any subexponential list of circuit-independent proposals fails, as does every sublinear angular cutoff. In the weak-squeezing query model, the lower bound now applies to all \(o(m)\) forward products.

**2026-12-28T05:29:04Z** (+0:48:00) **CMD** (exit 0)

```
python3 - [inline script, 12 lines]
 date
```
→
```
Mon Dec 28 00:29:04 EST 2026
[1 line(s) removed]
```

**2026-12-28T05:32:32Z** (+0:51:28) **MSG**

> The curvature calculation also predicts an observable signal in the clicked modes. Below the boundary, the compressed pair matrix should have a leading singular value separated from the rest. I’m deriving its location and checking whether the associated direction can explain what a better proposal needs to reproduce.

**2026-12-28T05:32:54Z** (+0:51:50) **CMD** (exit 0)

```
[appended to file submission/spectrum.md, 25 lines]
wc -c submission/spectrum.md; date
```
→
```
15187 submission/spectrum.md
Mon Dec 28 00:32:54 EST 2026
```

**2026-12-28T05:33:34Z** (+0:52:30) **MSG**

> I’ve derived the separated singular value and its fluctuations. There’s also a way to check whether that value alone is enough for sampling. I’m calculating how the leading direction spreads across clicked modes under exact support and under the simpler containment rule.

**2026-12-28T05:33:35Z** (+0:52:31) **CMD** (exit 0)

```
[appended to file submission/spectrum.md, 28 lines]
wc -c submission/spectrum.md; date
```
→
```
19078 submission/spectrum.md
Mon Dec 28 00:33:35 EST 2026
```

**2026-12-28T05:35:43Z** (+0:54:39) **MSG**

> The leading direction gives a second test. Below the boundary, its fourth moment differs between exact clicks and containment, even when both give the same distribution of the row subspace. I’ll add the proof and use it to test proposals that also depend on the basis within that subspace.

**2026-12-28T05:36:01Z** (+0:54:57) **CMD** (exit 0)

```
[appended to file submission/spectrum.md, 7 lines]
wc -c submission/spectrum.md; date
```
→
```
19985 submission/spectrum.md
Mon Dec 28 00:36:01 EST 2026
```

**2026-12-28T05:36:01Z** (+0:54:57) **PATCH** apply_patch: submission/NOTES.md (update, +5/-0 lines)

**2026-12-28T05:37:42Z** (+0:56:38) **CMD** (exit 0)

```
date; ls -lh .tmp|tail -20
```
→
```
Mon Dec 28 00:37:42 EST 2026
-rw-r--r-- 1 1.6M Dec 27 23:41 2608.24008.pdf
-rw-r--r-- 1 330K Dec 27 23:41 2608.24008.txt
-rw-r--r-- 1 449K Dec 27 23:47 2609.01241.pdf
-rw-r--r-- 1 81K Dec 27 23:47 2609.01241.txt
-rw-r--r-- 1 420K Dec 27 23:41 2609.38882.pdf
[… 8 lines omitted …]
-rw-r--r-- 1 0 Dec 27 23:44 algebra.out
-rw-r--r-- 1 679 Dec 27 23:45 algebra2.py
-rw-r--r-- 1 1.1K Dec 27 23:43 exp1.py
-rw-r--r-- 1 403 Dec 28 00:11 hwnorm.py
-rw-r--r-- 1 17K Dec 28 00:27 separation-diagrams.md
-rw-r--r-- 1 905 Dec 27 23:44 spin.py
-rw-r--r-- 1 1.2K Dec 27 23:44 spinalgebra.py
[1 line(s) removed]
```

**2026-12-28T05:38:31Z** (+0:57:27) **MSG**

> I’m looking at samplers that can multiply by both the network and its adjoint. The forward-query proof relies on random output directions. An adjoint query lets the sampler choose an output direction first, so that proof doesn’t extend directly.

**2026-12-28T05:38:31Z** (+0:57:27) **CMD** (exit 0)

```
date; cat submission/result.json; ls -a
```
→
```
Mon Dec 28 00:38:31 EST 2026
{
  "verdict": "partial",
  "statement": "For s = sinh² r and ρ = αs we prove a polynomial classical sampler for the full lossless threshold Gaussian boson sampling law at α(3+ρ) ≥ 2. Normalized containment probabilities approximate exact-support …
  "weakest_step": "The general sampler for α(3+ρ)<2 remains open. The critical sampler depends on an intermediate-spin estimate under first-moment weighting, the quartic large-deviation bound and its polynomial certifica …
}
.
[… 2 lines omitted …]
.tmp
files
progress.md
submission
[3 line(s) removed]
```

**2026-12-28T05:40:10Z** (+0:59:06) **MSG**

> The list and polynomial obstructions leave room for a sequential sampler whose full likelihood has high degree even when each step is simple. I’m checking whether the information bound also rules out that strategy when each conditional probability has low degree.

**2026-12-28T05:40:18Z** (+0:59:14) **CMD** (exit 0)

```
date; cat submission/certificate.txt
```
→
```
Mon Dec 28 00:40:18 EST 2026
Derivative identities OK
Strict rate inequality OK
Monomials 637
Total degree 47
Smallest nonzero coefficient 4
Value at (1,1) 2265159627984863232
Cubic term at zero verified
[1 line(s) removed]
```

**2026-12-28T05:40:50Z** (+0:59:46) **CMD** (exit 0)

```
[appended to file progress.md, 8 lines]
wc -c progress.md; date
```
→
```
2683 progress.md
Mon Dec 28 00:40:50 EST 2026
```

**2026-12-28T05:41:22Z** (+1:00:18) **MSG**

> There’s a promising way to handle queries in both directions. Under a fixed mask, revealing one more input or output direction gives an exact overlap formula. I’m checking how far the error can accumulate when the sampler chooses each direction from earlier answers.

**2026-12-28T05:43:19Z** (+1:02:15) **MSG**

> I found a way to bound the accumulated error using the same two-copy spin calculation as the sampler. It gives a logarithmic lower bound on queries for distinguishing true masks from independent ones. The separated singular value gives a matching upper bound by power iteration. I’ll write out the estimates and the consequence for sequential sampling.

**2026-12-28T05:45:02Z** (+1:03:58) **CMD** (exit 0)

```
[wrote file submission/adaptive.md, 83 lines]
wc -c submission/adaptive.md; date
```
→
```
7675 submission/adaptive.md
Mon Dec 28 00:45:02 EST 2026
```

**2026-12-28T05:45:39Z** (+1:04:35) **MSG**

> The first part of the query proof is written. It controls the state left after earlier answers, even when those answers favor a rare photon count. The next step is to bound how much information a fresh random direction can reveal about that state.

**2026-12-28T05:45:39Z** (+1:04:35) **CMD** (exit 0)

```
[appended to file submission/adaptive.md, 68 lines]
wc -c submission/adaptive.md; date
```
→
```
12659 submission/adaptive.md
Mon Dec 28 00:45:39 EST 2026
```

**2026-12-28T05:46:15Z** (+1:05:11) **CMD** (exit 0)

```
[appended to file submission/adaptive.md, 49 lines]
wc -c submission/adaptive.md; date
```
→
```
18082 submission/adaptive.md
Mon Dec 28 00:46:15 EST 2026
```

**2026-12-28T05:46:45Z** (+1:05:41) **MSG**

> The query lower bound now covers adaptive use of both directions. The proof averages a new direction over a small random rotation to control high-degree terms, then bounds how much that averaging changes the likelihood. I’m finishing the matching test and the sequential corollary.

**2026-12-28T05:46:45Z** (+1:05:41) **CMD** (exit 0)

```
[appended to file submission/adaptive.md, 22 lines]
wc -c submission/adaptive.md; date
```
→
```
21927 submission/adaptive.md
Mon Dec 28 00:46:45 EST 2026
```

**2026-12-28T05:46:45Z** (+1:05:41) **CMD** (exit 0)

```
date
```
→
```
Mon Dec 28 00:46:45 EST 2026
[1 line(s) removed]
```

**2026-12-28T05:46:57Z** (+1:05:53) **PATCH** apply_patch: submission/NOTES.md (update, +3/-0 lines)

**2026-12-28T05:48:24Z** (+1:07:20) **CMD** (exit 0)

```
[wrote file .tmp/convex.py, 18 lines]
wc -c .tmp/convex.py; date
```
→
```
583 .tmp/convex.py
Mon Dec 28 00:48:24 EST 2026
```

**2026-12-28T05:48:30Z** (+1:07:26) **CMD** (exit 0)

```
date; head -c 1800 .tmp/convex.log
```
→
```
Mon Dec 28 00:48:30 EST 2026
gu 2*(-f**2*r**2*u**4 - 3*f**2*r**2*u**2 + f**2*r*u**4 - 3*f**2*r*u**2 + f*r**4*u**4 - f*r**4 - 4*f*r**3 - 3*f*r**2*u**4 - f*r**2*u**2 - 6*f*r**2 - 2*f*r*u**4 - 2*f*r*u**2 - 4*f*r - f*u**2 - f + r**5*u**4 - r**5 + 4*r**4 …
```

**2026-12-28T05:48:35Z** (+1:07:31) **CMD** (exit 0)

```
python3 -u .tmp/convex.py > .tmp/convex.log; tail -c 1800 .tmp/convex.log
```
→
```
3*f*r**6*u**2 + 3276*f*r**6*u + 546*f*r**6 + 80*f*r**5*u**6 + 1664*f*r**5*u**5 + 6772*f*r**5*u**4 + 11988*f*r**5*u**3 + 10557*f*r**5*u**2 + 4536*f*r**5*u + 756*f*r**5 + 164*f*r**4*u**6 + 2104*f*r**4*u**5 + 7364*f*r**4*u* …
272 -1023552 -16
D -(2*u + 1)**2*(r + u + 1)**2*(2*r*u + r + u + 1)**2*(f*r**2 + 3*f*r + 2*f*u + 2*f + r**2 + 2*r + 1)**3*(2*f*r**2*u + f*r**2 + 6*f*r*u + 3*f*r + 2*f*u + 2*f + 2*r**2*u + r**2 + 4*r*u + 2*r + 2*u + 1)**3/((f + 1)**6*(u + …
1228 -1222145640 -1
```

**2026-12-28T05:48:36Z** (+1:07:32) **MSG**

> I’m testing how much of a mask a sampler can generate before the obstruction appears. This matters for a sequential approach because the first part of a mask may be easy to sample even when the complete mask carries extensive information about the network.

**2026-12-28T05:49:39Z** (+1:08:35) **CMD** (exit 0)

```
[wrote file submission/fraction_certificate.py, 84 lines]
wc -c submission/fraction_certificate.py; date
```
→
```
2209 submission/fraction_certificate.py
Mon Dec 28 00:49:39 EST 2026
```

**2026-12-28T05:49:39Z** (+1:08:35) **CMD** (exit 0)

```
python3 submission/fraction_certificate.py | tee submission/fraction_certificate.txt; date
```
→
```
Cleared powers 13 3
Inverse concavity certified
Monomials 522
Minimum coefficient 16
Sum of coefficients 1428295680
Mon Dec 28 00:49:39 EST 2026
```

**2026-12-28T05:50:34Z** (+1:09:30) **MSG**

> The calculation gives a candidate threshold at \(f\beta=1\), where \(f\) is the fraction of detectors read. A second exact polynomial check passed. I’m now verifying whether the sampler reaches equality for partial readout and whether the exponential separation starts immediately beyond it.

**2026-12-28T05:51:18Z** (+1:10:14) **MSG**

> The partial-readout analysis has led to a prediction result. Past the threshold, the matrix built from the observed clicks should help predict the next bit in an unread mode. I’m proving that the relevant singular directions have enough weight in those unread modes, which is needed for the prediction to work.

**2026-12-28T05:52:09Z** (+1:11:05) **CMD** (exit 0)

```
[wrote file submission/fraction.md, 71 lines]
wc -c submission/fraction.md; date
```
→
```
8362 submission/fraction.md
Mon Dec 28 00:52:09 EST 2026
```

**2026-12-28T05:52:46Z** (+1:11:42) **CMD** (exit 0)

```
[appended to file submission/fraction.md, 61 lines]
wc -c submission/fraction.md; date
```
→
```
13509 submission/fraction.md
Mon Dec 28 00:52:46 EST 2026
```

**2026-12-28T05:53:28Z** (+1:12:24) **CMD** (exit 0)

```
[appended to file submission/fraction.md, 44 lines]
wc -c submission/fraction.md; date
```
→
```
19409 submission/fraction.md
Mon Dec 28 00:53:28 EST 2026
```

**2026-12-28T05:53:44Z** (+1:12:40) **MSG**

> The prefix sampler now reaches \(f\beta=1\). It tracks the hidden photon split between read and unread modes and evaluates a weighted determinant. The proof still leaves the continuation open, since the next-bit prediction advantage alone doesn’t give the accuracy needed for full sampling.

**2026-12-28T05:54:40Z** (+1:13:36) **CMD** (exit 0)

```
[wrote file submission/forecast.md, 73 lines]
wc -c submission/forecast.md; date
```
→
```
8527 submission/forecast.md
Mon Dec 28 00:54:40 EST 2026
```

**2026-12-28T05:55:24Z** (+1:14:20) **MSG**

> I’ve established the no-advantage half of the prediction result. Through the critical fraction, even a predictor given the entire network has vanishing improvement over the mean click rate. I’m now checking the constructive predictor beyond that fraction.

**2026-12-28T05:55:25Z** (+1:14:21) **CMD** (exit 0)

```
[appended to file submission/forecast.md, 51 lines]
wc -c submission/forecast.md; date
```
→
```
15794 submission/forecast.md
Mon Dec 28 00:55:25 EST 2026
```

**2026-12-28T05:56:11Z** (+1:15:07) **CMD** (exit 0)

```
[appended to file submission/forecast.md, 49 lines]
wc -c submission/forecast.md; date
```
→
```
23060 submission/forecast.md
Mon Dec 28 00:56:11 EST 2026
```

**2026-12-28T05:56:31Z** (+1:15:27) **MSG**

> The prediction proof is complete in draft. Beyond \(f\beta=1\), four random starting vectors and \(O(\log m)\) network products give a fixed improvement in mean squared prediction error. I’ll now investigate whether refining that predictor can recover the actual conditional probabilities.

**2026-12-28T05:56:31Z** (+1:15:27) **PATCH** apply_patch: submission/NOTES.md (update, +6/-1 lines)

**2026-12-28T05:56:31Z** (+1:15:27) **CMD** (exit 0)

```
date; wc -w submission/*md
```
→
```
Mon Dec 28 00:56:31 EST 2026
  1467 submission/NOTES.md
  3151 submission/adaptive.md
  2274 submission/containment.md
  1477 submission/cycles.md
  3349 submission/forecast.md
  2782 submission/fraction.md
[… 3 lines omitted …]
  2228 submission/sampler.md
  1529 submission/separation.md
  2289 submission/sources.md
  2897 submission/spectrum.md
  2234 submission/twocopy.md
 29122 total
[1 line(s) removed]
```

**2026-12-28T05:58:49Z** (+1:17:45) **MSG**

> I found another source of information after the leading singular direction is known. A cubic function of that direction still correlates with the remaining pair matrix. I’ll derive the limiting correlation, since a proposal that samples the leading direction and randomizes everything orthogonal to it would miss this effect.

**2026-12-28T06:01:29Z** (+1:20:25) **MSG**

> I’ve found a way to address the normalization caveat in the containment comparison. Randomly rotating pairs of clicked rows preserves the containment score, and the network should still look Haar after averaging over masks. If that check holds, normalizing the scores separately for each network still won’t fix the sampler below the boundary.

**2026-12-28T06:03:14Z** (+1:22:10) **MSG**

> The normalization issue has a shorter proof. On a small predetermined block, the observed clicks and the network are nearly independent. Within the clicked rows of that block, the leading direction still differs from a uniform one. This rules out normalized containment scores even when the algorithm chooses among many of them using the network.

**2026-12-28T06:03:14Z** (+1:22:10) **CMD** (exit 0)

```
[wrote file submission/normalized.md, 70 lines]
wc -c submission/normalized.md; date
```
→
```
9175 submission/normalized.md
Mon Dec 28 01:03:14 EST 2026
```

**2026-12-28T06:03:25Z** (+1:22:21) **MSG**

> The normalized obstruction is written. It applies to any score unchanged by mixing the clicked rows in a fixed positive fraction of detectors. The proof also covers circuit-dependent selection among subexponentially many such normalized proposals.

**2026-12-28T06:04:26Z** (+1:23:22) **CMD** (exit 0)

```
[wrote file submission/feedback.md, 78 lines]
wc -c submission/feedback.md; date
```
→
```
10046 submission/feedback.md
Mon Dec 28 01:04:26 EST 2026
```

**2026-12-28T06:04:32Z** (+1:23:28) **CMD** (exit 0)

```
date; ls -l submission/|tail -16
```
→
```
Mon Dec 28 01:04:32 EST 2026
-rw-r--r-- 1 23060 Dec 28 00:56 forecast.md
-rw-r--r-- 1 19409 Dec 28 00:53 fraction.md
-rw-r--r-- 1 2209 Dec 28 00:49 fraction_certificate.py
-rw-r--r-- 1 116 Dec 28 00:49 fraction_certificate.txt
-rw-r--r-- 1 9175 Dec 28 01:03 normalized.md
-rw-r--r-- 1 7750 Dec 27 23:55 prior.md
[… 4 lines omitted …]
-rw-r--r-- 1 11228 Dec 28 00:28 separation.md
-rw-r--r-- 1 16216 Dec 28 00:07 sources.md
-rw-r--r-- 1 19985 Dec 28 00:36 spectrum.md
-rw-r--r-- 1 6219 Dec 28 00:12 spin_checks.py
-rw-r--r-- 1 188 Dec 28 00:12 spin_checks.txt
-rw-r--r-- 1 17559 Dec 27 23:50 twocopy.md
[1 line(s) removed]
```

**2026-12-28T06:04:49Z** (+1:23:45) **MSG**

> The cubic correlation has an explicit positive limit. A random completion of the leading direction gives zero. I’m using that calculation to work out what a second update would need to recover from the remaining frame.

**2026-12-28T06:05:19Z** (+1:24:15) **CMD** (exit 0)

```
date; python3 - [inline script, 2 lines]
```
→
```
Mon Dec 28 01:05:19 EST 2026
2.2.6 1.15.3
```

**2026-12-28T06:05:34Z** (+1:24:30) **CMD** (exit 0)

```
[wrote file .tmp/ampstate.py, 42 lines]
wc -c .tmp/ampstate.py; date
```
→
```
1247 .tmp/ampstate.py
Mon Dec 28 01:05:34 EST 2026
```

**2026-12-28T06:05:36Z** (+1:24:32) **CMD** (exit 0)

```
python3 .tmp/ampstate.py
```
→
```
alpha 0.4 rho 0.2 beta 1.25 q 0.17928630205203355 qmax 0.5454545454545454 maxdiff 0.13148512986452898
fixed 34 0.02275530529177019 0.022755305299139605 0.22722087179724704 0.7594247764198624 0.7594247764156121
alpha 0.5 rho 0.02 beta 1.0188389081122646 q 0.018192626221450015 qmax 0.504950495049505 maxdiff 0.13516769517638666
fixed 7 1.2905167334452272e-05 1.2905167990342265e-05 0.018841855859976775 0.9811457208630632 0.9811457208624325
alpha 0.1 rho 0.01 beta 1.1665522987942358 q 0.120034358953099 qmax 0.5024875621890548 maxdiff 0.12015518032768846
fixed 25 0.007131462804719784 0.007131462814475087 0.14529357455996528 0.84952828963985 0.8495282896328105
alpha 0.01 rho 0.01 beta 2.9310851877266937 q 0.3813126214407666 qmax 0.5024875621890548 maxdiff 0.03955200691513276
[… 10 lines omitted …]
fixed 6 2.5889783486584257 2.588978348661407 0.6664843677453542 0.17897608854858124 0.17897608854848573
alpha 0.01 rho 10 beta 16.454545454545453 q 0.9115384486168605 qmax 0.9166666666666666 maxdiff 0.06908322434951986
fixed 10 0.6716128040381448 0.6716128040401322 0.9136391898031411 0.08162639551675038 0.08162639551673714
alpha 0.0001 rho 5 beta 2777.6666666666665 q 0.8570953683679994 qmax 0.8571428571428571 maxdiff 0.11507779566524891
fixed 4 1.0342024521796733 1.0342024521834368 0.8571180436371955 0.1244866977506464 0.12448669775058804
alpha 0.2 rho 1 beta 2.5 q 0.5289918749524876 qmax 0.6666666666666667 maxdiff 0.17596638392166933
fixed 28 0.5615160674446553 0.5615160674486976 0.594003080333757 0.330623439800341 0.33062343979989917
```

**2026-12-28T06:07:25Z** (+1:26:21) **PATCH** apply_patch: submission/NOTES.md (update, +3/-0 lines)

**2026-12-28T06:07:25Z** (+1:26:21) **CMD** (exit 0)

```
date
```
→
```
Mon Dec 28 01:07:25 EST 2026
[1 line(s) removed]
```

**2026-12-28T06:07:33Z** (+1:26:29) **MSG**

> I’m checking the proof against exact small-sector calculations, especially the photon split and the spin weights used in the finite sampler. These checks can catch normalization or indexing errors. The large-size claims still depend on the analytic bounds.

**2026-12-28T06:08:14Z** (+1:27:10) **CMD** (exit 0)

```
[wrote file submission/split_checks.py, 171 lines]
wc -c submission/split_checks.py; date
```
→
```
5290 submission/split_checks.py
Mon Dec 28 01:08:14 EST 2026
```

**2026-12-28T06:08:15Z** (+1:27:11) **CMD** (exit 0)

```
python3 -B submission/split_checks.py | tee submission/split_checks.txt; date
```
→
```
Exact split tests passed
Unprojected pair norms 60
Weighted determinant polynomials 180
Polynomial evaluations 1080
Split spin distributions 74
Mon Dec 28 01:08:15 EST 2026
```

**2026-12-28T06:08:30Z** (+1:27:26) **CMD** (exit 0)

```
date; python3 -B submission/spin_checks.py | diff - submission/spin_checks.txt; python3 submission/certificate.py | diff - submission/certificate.txt; python3 submission/fraction_certificate.py | diff - submission/fraction_certificate.txt
```
→
```
Mon Dec 28 01:08:27 EST 2026
[1 line(s) removed]
```

**2026-12-28T06:08:40Z** (+1:27:36) **MSG**

> The new exact checks passed on 180 determinant polynomials, 1,080 evaluations and 74 split spin distributions. I also reran both sign certificates and the earlier spin checks. Their outputs match the saved files.

**2026-12-28T06:08:40Z** (+1:27:36) **PATCH** apply_patch: submission/NOTES.md (update, +1/-1 lines)

**2026-12-28T06:08:45Z** (+1:27:41) **CMD** (exit 0)

```
date; cat submission/result.json; wc -c submission/*md
```
→
```
Mon Dec 28 01:08:45 EST 2026
{
  "verdict": "partial",
  "statement": "For s = sinh² r and ρ = αs we prove a polynomial classical sampler for the full lossless threshold Gaussian boson sampling law at α(3+ρ) ≥ 2. Normalized containment probabilities approximate exact-support …
  "weakest_step": "The general sampler for α(3+ρ)<2 remains open. The critical sampler depends on an intermediate-spin estimate under first-moment weighting, the quartic large-deviation bound and its polynomial certifica …
}
 11867 submission/NOTES.md
[… 9 lines omitted …]
 10877 submission/rates.md
 15439 submission/sampler.md
 11228 submission/separation.md
 16216 submission/sources.md
 19985 submission/spectrum.md
 17559 submission/twocopy.md
227817 total
```

**2026-12-28T06:11:33Z** (+1:30:29) **MSG**

> I’m testing whether the forward-query obstruction extends beyond weak squeezing. One possible route is to vary the relative weights of the two optical correlations and track how the separated signal responds. This needs a uniform argument because the sampler can choose its mask after seeing all the queried columns.

**2026-12-28T06:12:55Z** (+1:31:51) **CMD** (exit 0)

```
python3 - [inline script, 9 lines]
date
```
→
```
0.4 0.2 0.07407407407407408 0.20821517483555074 No -0.13428292567985256
0.5 0.02 0.009900990099009901 0.0461512051684126 No -0.0853622290601587
0.6 0.5 0.23076923076923075 0.43990112063802816 No -0.07242611304230923
0.1 1 0.09090909090909091 0.23978952727983707 No -0.22767734760479483
0.1 10 0.5 0.6931471805599453 No -0.050897060290812424
0.1 120 0.9230769230769231 0.9605124920824363 No -0.0009461733896061197
0.01 1000 0.9090909090909091 0.9531017980432493 No -0.0014322985441144187
0.01 100 0.5 0.6931471805599453 No -0.05623092504450444
Mon Dec 28 01:12:55 EST 2026
```

**2026-12-28T06:13:48Z** (+1:32:44) **CMD** (exit 0)

```
[wrote file .tmp/ob.py, 19 lines]
python3 .tmp/ob.py; date
```
→
```
a 0.6659778007399753 r 0.0001 min (np.float64(1080.6595918886242), np.float64(0.10302131860695701))
a 0.19999333355554813 r 0.0001 min (np.float64(1083.7667611567967), np.float64(0.3956803575947552))
a 0.006666444451851604 r 0.0001 min (np.float64(1080.325413833194), np.float64(0.6537515759763569))
a 6.666444451851604e-05 r 0.0001 min (np.float64(885.0206686014648), np.float64(0.619968857137693))
a 0.6637873754152824 r 0.01 min (np.float64(18.889522033125886), np.float64(0.19282330385838892))
a 0.19933554817275748 r 0.01 min (np.float64(20.014592518065953), np.float64(0.5084333330173567))
a 0.006644518272425249 r 0.01 min (np.float64(16.64460155504499), np.float64(0.6156531198233142))
[… 19 lines omitted …]
a 0.0003773584905660377 r 50 min (np.float64(0.9999929689781362), np.float64(1.029190007799956))
a 3.7735849056603773e-06 r 50 min (np.float64(0.9999999296989076), np.float64(1.0291899526821056))
a 0.003972166998011928 r 500 min (np.float64(0.9999879373955373), np.float64(1.0052137757442297))
a 0.0011928429423459243 r 500 min (np.float64(0.9999963817844735), np.float64(1.0052137705294737))
a 3.9761431411530815e-05 r 500 min (np.float64(0.9999998794504145), np.float64(1.0052137794561697))
a 3.9761431411530813e-07 r 500 min (np.float64(0.9999999987945226), np.float64(1.0052137849580105))
Mon Dec 28 01:13:48 EST 2026
```

**2026-12-28T06:14:13Z** (+1:33:09) **CMD** (exit 0)

```
python3 - [inline script, 10 lines]
date
```
→
```
rho*(-R*rho**2 + 2*R*rho*s + 2*R*s + R + rho**2 - 2*rho*s - s)/((rho + 1)*(R**2*rho**2 + 2*R**2*rho + R**2 - 3*R*rho**2 + 2*R*rho*s - 3*R*rho + 2*R*s + 2*rho**2 - 2*rho*s + rho - s))
rho*(R - 1)*(-R*rho**3 - 4*R*rho**2 + 2*R*rho*s - 3*R*rho + 2*R*s + rho**3 + 3*rho**2 - 2*rho*s + rho - s)/((R + rho)*(rho + 1)*(R**2*rho**2 + 2*R**2*rho + R**2 - 3*R*rho**2 + 2*R*rho*s - 3*R*rho + 2*R*s + 2*rho**2 - 2*r …
rho*(R - 1)*(-R**3*rho**5 - 6*R**3*rho**4 + 2*R**3*rho**3*s - 12*R**3*rho**3 + 6*R**3*rho**2*s - 10*R**3*rho**2 + 6*R**3*rho*s - 3*R**3*rho + 2*R**3*s + 3*R**2*rho**5 + 18*R**2*rho**4 - 12*R**2*rho**3*s + 29*R**2*rho**3  …
Mon Dec 28 01:14:13 EST 2026
```

**2026-12-28T06:14:22Z** (+1:33:18) **CMD** (exit 0)

```
python3 - [inline script, 10 lines]
date
```
→
```
r*(2*h*r**3 + 6*h*r**2 + 4*h*r*v + 6*h*r + 4*h*v + 2*h + r**2 + 3*r + 2*v + 2)/((r + 1)*(2*h**2*r**2 + 4*h**2*r + 2*h**2 + 2*h*r**3 + 6*h*r**2 + 4*h*r*v + 8*h*r + 4*h*v + 4*h + r**2 + 3*r + 2*v + 2))
h*r*(8*h**3*r**3*v + 24*h**3*r**2*v + 24*h**3*r*v + 8*h**3*v + 4*h**2*r**6 + 20*h**2*r**5 + 16*h**2*r**4*v + 38*h**2*r**4 + 56*h**2*r**3*v + 34*h**2*r**3 + 16*h**2*r**2*v**2 + 84*h**2*r**2*v + 14*h**2*r**2 + 32*h**2*r*v* …
Mon Dec 28 01:14:22 EST 2026
```

**2026-12-28T06:14:34Z** (+1:33:30) **CMD** (exit 0)

```
date; cat .tmp/ob.py |head
```
→
```
Mon Dec 28 01:14:34 EST 2026
import math, numpy as np
from scipy.optimize import minimize_scalar
def opt(a,r):
 s=r/a;t=math.sqrt(s*(1+s));p=r/(1+r)
 R=r*math.log(1+1/r);L=math.log(1+r)
 d=np.array([(s-r+t)/(1+r),(s-r-t)/(1+r),-p])
 b=np.array([a/2,a/2,1-a])
 Rmin=-d[1]
 def fun(z):
  x=Rmin+math.exp(z)
```

**2026-12-28T06:17:38Z** (+1:36:34) **MSG**

> I have a route to remove the weak-squeezing restriction from the forward-query result. It uses several observable vectors from the same mask. Their joint distribution appears incompatible with what a sublinear set of queried columns can produce. I’m checking the random-matrix estimates and the entropy inequality separately.

**2026-12-28T06:17:49Z** (+1:36:45) **CMD** (exit 0)

```
python3 - [inline script, 10 lines]
date
```
→
```
0.1342616892475879 [1.4732195095325247, 0.4893702464008049, 0.734692303577779] 0.8333333333333334 1.0000000000000004 0.8058354608277816 0.8333333333333333
0.08991795897232878 [1.4707395506040242, 0.27175819804671153, 0.45875012507495916] 0.5 1.0000000000009654 0.3012528767264877 0.5
0.40405550939369284 [1.3989179633989712, 0.1929684258957399, 0.3391535968518135] 0.4761904761904761 1.0000000000000016 0.37964885583721647 0.47619047619047616
Mon Dec 28 01:17:49 EST 2026
```

**2026-12-28T06:17:55Z** (+1:36:51) **WEB** search: Mingo Popa freeness transpose unitarily invariant ensembles asymptotically free random matrices transpose Haar arxiv

**2026-12-28T06:18:01Z** (+1:36:57) **CMD** (exit 0)

```
curl --fail --silent --show-error -L 'https://arxiv.org/pdf/1411.6173' -o .tmp/1411.6173.pdf && pdftotext .tmp/1411.6173.pdf .tmp/1411.6173.txt; grep -nE 'Theorem|Corollary|[Aa]symptotically free|Proposition' .tmp/1411.6173.txt|tail -38; da …
```
→
```
Syntax Error: Embedded font file may be invalid
Syntax Error: Embedded font file may be invalid
2052:Taking A2 to consist only in scalar matrices, Theorem 27 has the
2054:Corollary 28. Let A be a unitarily invariant ensemble of random matrices. If A has the bounded cumulants property, then it has the tbounded cumulants property.
2055:Another relevant consequence of Theorem 27 is the result below.
2056:Corollary 29. If A is a ensemble of unitarily invariant random matrices with a limit distribution and the bounded cumulants property, then
2057:A and At = {At : A ∈ A} are asymptotically free. In particular, the
[… 27 lines omitted …]
2303:From Theorem 10, the right-hand side summand cancels unless
2305:Remark 6 and Theorem 10, the right-hand side of the above equation
2334:Proposition 38. Suppose that A is a unitarily-invariant ensemble of
2340:is shown in Corollary 29.
2346:from Theorem 24 (i.e. from the asymptotic real second order freeness
2356:Theorem 24 we obtain
Mon Dec 28 01:18:01 EST 2026
```

**2026-12-28T06:19:39Z** (+1:38:35) **MSG**

> The forward-query argument now covers the whole strict region on paper. The key step is an entropy bound for two observed Gaussian coordinates, which rules out the required correlations. I’ll write the proof in full and check its use of Haar projections and their transposes.

**2026-12-28T06:19:39Z** (+1:38:35) **CMD** (exit 0)

```
[wrote file submission/forward.md, 88 lines]
wc -c submission/forward.md; date
```
→
```
10502 submission/forward.md
Mon Dec 28 01:19:39 EST 2026
```

**2026-12-28T06:20:36Z** (+1:39:32) **MSG**

> I checked the freeness result for a complex Haar projection and its transpose against the original paper. The proof also needs estimates on the smaller space of queried columns. I’m deriving those from fixed matrix products and concentration, without assuming an infinite matrix series converges in operator norm.

**2026-12-28T06:20:36Z** (+1:39:32) **CMD** (exit 0)

```
[appended to file submission/forward.md, 56 lines]
wc -c submission/forward.md; date
```
→
```
18340 submission/forward.md
Mon Dec 28 01:20:36 EST 2026
```

**2026-12-28T06:21:18Z** (+1:40:14) **CMD** (exit 0)

```
[appended to file submission/forward.md, 49 lines]
wc -c submission/forward.md; date
```
→
```
25779 submission/forward.md
Mon Dec 28 01:21:18 EST 2026
```

**2026-12-28T06:22:28Z** (+1:41:24) **CMD** (exit 0)

```
[appended to file submission/forward.md, 96 lines]
wc -c submission/forward.md; date
```
→
```
34847 submission/forward.md
Mon Dec 28 01:22:28 EST 2026
```

**2026-12-28T06:22:29Z** (+1:41:25) **CMD** (exit 0)

```
date; wc -w submission/forward.md
```
→
```
Mon Dec 28 01:22:29 EST 2026
4976 submission/forward.md
[1 line(s) removed]
```

**2026-12-28T06:22:41Z** (+1:41:37) **MSG**

> The proof now gives a linear lower bound for forward products throughout the remaining region. This is an access-model result. A sampler given the full matrix can read all columns in polynomial time, and the proof still leaves open algorithms using both directions.

**2026-12-28T06:22:50Z** (+1:41:46) **CMD** (exit 0)

```
python3 - [inline script, 10 lines]
date
```
→
```
Mon Dec 28 01:22:50 EST 2026
[1 line(s) removed]
```

**2026-12-28T06:25:26Z** (+1:44:22) **MSG**

> I can extend the linear lower bound to a larger class of samplers. They may first make adaptive adjoint queries and then adaptive forward queries. The proof uses the independence of the fresh forward answers from the earlier chosen directions. Arbitrary interleaving is still open.

**2026-12-28T06:26:48Z** (+1:45:44) **MSG**

> I found a gap in the extension I just described. Chosen adjoint directions can retain information that the Gaussian argument doesn’t control. The forward-only proof is unaffected. I’ll separate the cases where the adjoint argument works from the general mixed case.

**2026-12-28T06:27:31Z** (+1:46:27) **CMD** (exit 0)

```
[appended to file submission/queries.md, 11 lines]
wc -c submission/queries.md; date
```
→
```
7995 submission/queries.md
Mon Dec 28 01:27:31 EST 2026
```

**2026-12-28T06:27:31Z** (+1:46:27) **PATCH** apply_patch: submission/forward.md (update, +1/-1 lines)

**2026-12-28T06:27:47Z** (+1:46:43) **CMD** (exit 0)

```
date
```
→
```
Mon Dec 28 01:27:47 EST 2026
[1 line(s) removed]
```

**2026-12-28T06:28:35Z** (+1:47:31) **MSG**

> The mixed case does work for an important restriction. The sampler can interleave forward products with adaptively chosen row reads, as long as the total number is sublinear. I’m writing this version, which also covers prescribed families of adjoint-query subspaces.

**2026-12-28T06:28:35Z** (+1:47:31) **CMD** (exit 0)

```
[appended to file submission/forward.md, 18 lines]
wc -c submission/forward.md; date
```
→
```
41610 submission/forward.md
Mon Dec 28 01:28:35 EST 2026
```

**2026-12-28T06:29:20Z** (+1:48:16) **MSG**

> The mixed-query proof now handles arbitrary forward products plus sublinearly many adaptively chosen rows. I also have a separate proof for unrestricted adjoint queries used alone. I’m keeping these statements distinct because the general case with both kinds of products remains open.

**2026-12-28T06:30:13Z** (+1:49:09) **CMD** (exit 0)

```
date; ls -l .tmp/*py|tail
```
→
```
Mon Dec 28 01:30:13 EST 2026
-rw-r--r-- 1 679 Dec 27 23:45 .tmp/algebra2.py
-rw-r--r-- 1 1247 Dec 28 01:05 .tmp/ampstate.py
-rw-r--r-- 1 583 Dec 28 00:48 .tmp/convex.py
-rw-r--r-- 1 1100 Dec 27 23:43 .tmp/exp1.py
-rw-r--r-- 1 403 Dec 28 00:11 .tmp/hwnorm.py
-rw-r--r-- 1 686 Dec 28 01:13 .tmp/ob.py
-rw-r--r-- 1 905 Dec 27 23:44 .tmp/spin.py
-rw-r--r-- 1 1192 Dec 27 23:44 .tmp/spinalgebra.py
```

**2026-12-28T06:31:48Z** (+1:50:44) **MSG**

> I’m now checking a stronger obstruction in the usual matrix-entry model. The idea is to change the unobserved part of a Haar matrix while keeping every adaptively read entry fixed. If the change makes a true-mask spectral event exponentially less likely, it can give a lower bound on how many entries a sampler must read.

**2026-12-28T06:33:33Z** (+1:52:29) **MSG**

> The entry-query argument has two parts. The spectral gap gives a direction in which Haar volume increases. A separate calculation projects that direction onto changes that preserve the entries the sampler read. I’m checking that the projection costs little enough, including when the entries were chosen adaptively.

**2026-12-28T06:33:33Z** (+1:52:29) **CMD** (exit 0)

```
[wrote file submission/entries.md, 68 lines]
wc -c submission/entries.md; date
```
→
```
8278 submission/entries.md
Mon Dec 28 01:33:33 EST 2026
```

**2026-12-28T06:34:18Z** (+1:53:14) **CMD** (exit 0)

```
[appended to file submission/entries.md, 55 lines]
wc -c submission/entries.md; date
```
→
```
15492 submission/entries.md
Mon Dec 28 01:34:18 EST 2026
```

**2026-12-28T06:35:05Z** (+1:54:01) **CMD** (exit 0)

```
[appended to file submission/entries.md, 76 lines]
wc -c submission/entries.md; date
```
→
```
22419 submission/entries.md
Mon Dec 28 01:35:05 EST 2026
```

**2026-12-28T06:35:33Z** (+1:54:29) **MSG**

> I’ve resolved the adaptivity issue in the volume argument. The change of variables shifts every queried entry by a prescribed amount. Subtracting those shifts recovers the original transcript, so different query paths can’t claim the same volume. I’m checking the final bound for heavily queried rows and columns.

**2026-12-28T06:35:34Z** (+1:54:30) **CMD** (exit 0)

```
[appended to file submission/entries.md, 33 lines]
wc -c submission/entries.md; date
```
→
```
27155 submission/entries.md
Mon Dec 28 01:35:34 EST 2026
```

**2026-12-28T06:35:34Z** (+1:54:30) **CMD** (exit 0)

```
date; wc -w submission/entries.md; du -sh .
```
→
```
Mon Dec 28 01:35:34 EST 2026
4089 submission/entries.md
59M	.
[1 line(s) removed]
```

**2026-12-28T06:35:43Z** (+1:54:39) **CMD** (exit 0)

```
date; cat submission/result.json
```
→
```
Mon Dec 28 01:35:43 EST 2026
{
  "verdict": "partial",
  "statement": "For s = sinh² r and ρ = αs we prove a polynomial classical sampler for the full lossless threshold Gaussian boson sampling law at α(3+ρ) ≥ 2. Normalized containment probabilities approximate exact-support …
  "weakest_step": "The general sampler for α(3+ρ)<2 remains open. The critical sampler depends on an intermediate-spin estimate under first-moment weighting, the quartic large-deviation bound and its polynomial certifica …
}
```

**2026-12-28T06:35:53Z** (+1:54:49) **CMD** (exit 0)

```
python3 - [inline script, 6 lines]
date; grep -n '^\*\|^1[01]\.' submission/NOTES.md |head -20
```
→
```
Mon Dec 28 01:35:53 EST 2026
10:* **Proved with one integer polynomial certificate.** If $\alpha(3+\rho)\ge 2$, the full joint lossless click law has a randomized classical sampler in worst-case polynomial time in $m$, for each fixed $r,\alpha,\epsi …
11:* **Proved analytically.** At $\alpha(3+\rho)\le 2$ the TV distance from the Haar-average mask law tends to one in Haar probability. The same holds against any candidate with bounded mean squared likelihood relative t …
12:* **Proved analytically at strict inequality** $\alpha(3+\rho)<2$. A polynomial-time test based on containment has true probability $1-e^{-\Omega(m)}$ but Haar probability $e^{-\Omega(m)}$ or less for **every fixed ma …
14:* **Nearly quadratic entry lower bound, proved analytically.** In the same strict region $\alpha(3+\rho)<2$, a classical sampler reading at most $m^2/(\log m)^{54}$ entries has TV error tending to one, even with adapt …
15:* **Limiting law, proved with the same certificate.** For $\alpha(3+\rho)>2$, under independent Haar $U$ and $S\sim\overline P$, the likelihood $P_U(S)/\overline P(S)$ converges in law to a mean-one lognormal with log …
[… 4 lines omitted …]
32:**Sequential prediction transition, proved with one additional integer certificate.** After reading a fixed fraction $0<f<1$ of the detectors the best possible mean squared prediction improvement on the next click ove …
38:**Update.** To reach equality I factored out a Haar-random rotation within the proposed set. Pairing successive singular values of the compressed pair matrix gives log-concave bounds on its norm coefficients. These co …
40:**Update for the remaining region.** The first moment of the same coefficients determines the spectrum seen by a true mask. I am testing whether the joint distribution of the leading direction and the remaining rotate …
42:**Update on sequential sampling.** Tracking the photon split between a prefix and the unread block makes the onset of useful prediction computable. The prefix sampler reaches this onset. I am investigating whether the …
57:10. [forward.md](forward.md) proves the linear forward-query lower bound on the whole strict region. It combines the separated singular value with alternating matrix products, Gaussian projection limits and a two-coor …
58:11. [entries.md](entries.md) proves the entry lower bound independently of the product-oracle theorem. It constructs a change of variables on Haar space preserving all adaptively read entries and expanding volume near …
60:**Extra diagnostics.** Run `python3 submission/spin_checks.py` for [independent finite-sector comparisons](spin_checks.txt) using exact reduced purities. These exercise both generating functions, dimensions and one-cl …
[1 line(s) removed]
```

**2026-12-28T06:36:00Z** (+1:54:56) **CMD** (exit 0)

```
date; wc -l submission/*.md|tail; cat progress.md|tail -13
```
→
```
Mon Dec 28 01:36:00 EST 2026
    70 submission/normalized.md
    42 submission/prior.md
    71 submission/queries.md
   141 submission/rates.md
   111 submission/sampler.md
   103 submission/separation.md
[… 4 lines omitted …]
Current result is a sampling theorem for α(3+α sinh²r)>2, a lognormal likelihood law, and TV separation on the complementary region from all bounded-mean-square candidates relative to the Haar mean. The large-deviation r …
Next I will independently test the finite spin formulas, audit the proof and try to construct an informative reference for the remaining parameters. The full all-fillings endpoint is still open.
## 2026-12-28 00:41 EST
Extended the sampling theorem to α(3+ρ)=2. I used an extra Haar rotation inside a proposed set, an upper bound from pairing consecutive squared singular values, and a first-moment tilt to remove rare subspaces. A raw sec …
I proved an exponential separation on the strict remaining region using the curvature of the containment coefficients, plus linear mutual information, obstructions for candidate lists, low-degree point probabilities and  …
[2 line(s) removed]
```

**2026-12-28T06:36:11Z** (+1:55:07) **CMD** (exit 0)

```
[appended to file progress.md, 8 lines]
wc -c progress.md; date
```
→
```
4569 progress.md
Mon Dec 28 01:36:11 EST 2026
```

**2026-12-28T06:36:18Z** (+1:55:14) **MSG**

> The entry proof gives a lower bound of \(m^2/(\log m)^{54}\) reads in the strict region. It allows adaptive choices and exact answers. This pins down the exponent for entry access, while still allowing a polynomial-time algorithm that reads the full matrix. I’ll audit the proof and document how it fits with the sampler.

**2026-12-28T06:37:44Z** (+1:56:40) **MSG**

> I’m adding an executable reference implementation for the proved sampling region. It will include the finite-size test, a cap on proposal trials and the direct fallback. The costs are large, so I’ll distinguish the asymptotic guarantee from what the implementation can run on small examples.

**2026-12-28T06:38:37Z** (+1:57:33) **CMD** (exit 0)

```
[wrote file submission/classical_sampler.py, 255 lines]
wc -c submission/classical_sampler.py; date
```
→
```
7934 submission/classical_sampler.py
Mon Dec 28 01:38:37 EST 2026
```

**2026-12-28T06:38:47Z** (+1:57:43) **CMD** (exit 0)

```
echo '{"k":2,"s":"1/16","epsilon":"1/2","delta":"1/2","U":[[[3,0],[0,4]],[[0,4],[3,0]]]}' | sed 's/3/"3\/5"/g;s/4/"4\/5"/g' | python3 -B submission/classical_sampler.py; echo '{"k":2,"s":"1/10000","epsilon":"1/2","delta":"1/2","U":[[[1,0],[ …
```
→
```
{"mask": [0, 0], "routine": "fallback"}
{"mask": [0, 0], "routine": "main"}
Mon Dec 28 01:38:47 EST 2026
```

**2026-12-28T06:39:15Z** (+1:58:11) **MSG**

> Both branches of the reference sampler run on small rational networks. I’ll now compute their output probabilities directly from the random-bit thresholds and compare them with the exact two-mode click law, including timeout and rounding.

**2026-12-28T06:39:16Z** (+1:58:12) **CMD** (exit 0)

```
[wrote file submission/sampler_checks.py, 86 lines]
wc -c submission/sampler_checks.py; date
```
→
```
3083 submission/sampler_checks.py
Mon Dec 28 01:39:16 EST 2026
```

**2026-12-28T06:39:16Z** (+1:58:12) **CMD** (exit 0)

```
python3 -B submission/sampler_checks.py | tee submission/sampler_checks.txt; date; head -10 submission/classical_sampler.py
```
→
```
s = 1/16 main = False TV upper bound 6403 / 10^12
s = 1/10000 main = True TV upper bound 58856495 / 10^12
Two-mode exact arithmetic checks passed
Mon Dec 28 01:39:16 EST 2026
"""Reference implementation of the full-mask sampler in containment.md.
Python 3.9+. Extremely expensive finite bounds. See implementation.md.
Input is one JSON object on stdin. All physical parameters and all real and
imaginary parts are rational strings or integers. Assumes the stated operator
norm accuracy relative to the intended Haar matrix. Random-bit cost is bounded
in the fair-bit model. Run with -B to suppress bytecode cache files.
"""
import json
import sys
```

**2026-12-28T06:41:04Z** (+2:00:00) **CMD** (exit 0)

```
date; ls -l submission; cat submission/sampler_checks.txt; python3 -B submission/sampler_checks.py; cat submission/NOTES.md
```
→
```
Mon Dec 28 01:41:04 EST 2026
total 370
-rw-r--r-- 1 12838 Dec 28 01:35 NOTES.md
-rw-r--r-- 1 21927 Dec 28 00:46 adaptive.md
-rw-r--r-- 1 2949 Dec 28 00:12 certificate.py
-rw-r--r-- 1 175 Dec 28 00:12 certificate.txt
-rw-r--r-- 1 7934 Dec 28 01:38 classical_sampler.py
[… 67 lines omitted …]
8. [fraction.md](fraction.md) extends sampling to a fraction of the modes in the remaining region. Run `python3 submission/fraction_certificate.py` for its [concavity check](fraction_certificate.txt). [forecast.md](forec …
9. [normalized.md](normalized.md) uses the rank of the normalization on rotations of a small clicked block. [feedback.md](feedback.md) computes the residual correlation under the exact posterior given the measured mask.
10. [forward.md](forward.md) proves the linear forward-query lower bound on the whole strict region. It combines the separated singular value with alternating matrix products, Gaussian projection limits and a two-coordin …
11. [entries.md](entries.md) proves the entry lower bound independently of the product-oracle theorem. It constructs a change of variables on Haar space preserving all adaptively read entries and expanding volume near th …
**Extra diagnostics.** Run `python3 submission/spin_checks.py` for [independent finite-sector comparisons](spin_checks.txt) using exact reduced purities. These exercise both generating functions, dimensions and one-click …
## What is missing
A sampler or a general obstruction to sampling for $\alpha(3+\rho)<2$ is still open here. An informative reference based on propagating a hidden classical input independently of $U$ fails by the new source test. The next …
```

**2026-12-28T06:41:15Z** (+2:00:11) **CMD** (exit 0)

```
cat submission/spin_checks.py submission/split_checks.py; cat submission/result.json; cat progress.md; date
```
→
```
"""Independent small-sector rational tests for twocopy.md, Python 3.9+.
This is a diagnostic, not the large-m proof. Compute spin laws twice,
from the generating functions and by tracing distinguishable particles.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
[… 301 lines omitted …]
I proved an exponential separation on the strict remaining region using the curvature of the containment coefficients, plus linear mutual information, obstructions for candidate lists, low-degree point probabilities and  …
## 2026-12-28 01:36 EST
Developed a sharp sequential prediction result. If f is the fraction read, the sampler reaches fβ=1 by using a hidden split and a weighted determinant. Below or at that readout fraction the next bit cannot be predicted w …
The single outlying direction does not exhaust the information. A cubic response remains correlated after fixing it, and even normalizing scores separately for each circuit does not rescue the containment sampler. I obta …
A proposed extension from forward products to arbitrary reverse queries followed by forward ones lost a needed projection estimate. The mixed result I retained allows adaptive row reads from a prescribed family with the  …
Mon Dec 28 01:41:15 EST 2026
[1 line(s) removed]
```

**2026-12-28T06:41:54Z** (+2:00:50) **MSG**

> The two-mode checks passed. They bound TV error below \(6.5\times10^{-9}\) for the fallback example and \(5.9\times10^{-5}\) for the main example, including rounding and timeout. I’ll document the input precision and how the finite test chooses the branch.

**2026-12-28T06:41:54Z** (+2:00:50) **CMD** (exit 0)

```
[wrote file submission/implementation.md, 45 lines]
wc -c submission/implementation.md; date
```
→
```
6380 submission/implementation.md
Mon Dec 28 01:41:54 EST 2026
```

**2026-12-28T06:43:08Z** (+2:02:04) **MSG**

> I’ve checked the main sampling argument from the two-copy formula through the finite error test. The unresolved region still has a different behavior. Given enough earlier clicks, the circuit improves prediction of the next bit. I’ll examine whether that prediction can be made accurate enough for the full joint law.

**2026-12-28T06:43:26Z** (+2:02:22) **CMD** (exit 0)

```
date; cat .tmp/ampstate.py; OPENBLAS_NUM_THREADS=1 python3 -B .tmp/ampstate.py
```
→
```
Mon Dec 28 01:43:25 EST 2026
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
def jb(p,t):
 a=1-(1-p)*t
 b=1-t
[… 50 lines omitted …]
fixed 6 2.5889783486584257 2.588978348661407 0.6664843677453542 0.17897608854858124 0.17897608854848573
alpha 0.01 rho 10 beta 16.454545454545453 q 0.9115384486168605 qmax 0.9166666666666666 maxdiff 0.06908322434951986
fixed 10 0.6716128040381448 0.6716128040401322 0.9136391898031411 0.08162639551675038 0.08162639551673714
alpha 0.0001 rho 5 beta 2777.6666666666665 q 0.8570953683679994 qmax 0.8571428571428571 maxdiff 0.11507779566524891
fixed 4 1.0342024521796733 1.0342024521834368 0.8571180436371955 0.1244866977506464 0.12448669775058804
alpha 0.2 rho 1 beta 2.5 q 0.5289918749524876 qmax 0.6666666666666667 maxdiff 0.17596638392166933
fixed 28 0.5615160674446553 0.5615160674486976 0.594003080333757 0.330623439800341 0.33062343979989917
```

**2026-12-28T06:46:41Z** (+2:05:37) **CMD** (exit 0)

```
date; cat .tmp/ampstate.py
```
→
```
Mon Dec 28 01:46:41 EST 2026
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
def jb(p,t):
 a=1-(1-p)*t
 b=1-t
[… 26 lines omitted …]
    t,vA,vB,z=step(y)
    if z<0:break
    if abs(z-y)<1e-11:break
    y=z
 print('fixed',j,y,z,t,vA,vB)
for a,r in [(.4,.2),(.5,.02),(.1,.01),(.01,.01),(.01,.1),(.001,.01),(.001,.1),(.05,1),(.001,1),(.01,10),(.0001,5),(.2,1)]:
 curve(a,r)
```

**2026-12-28T06:46:57Z** (+2:05:53) **CMD** (exit 0)

```
[wrote file .tmp/score.py, 22 lines]
OPENBLAS_NUM_THREADS=1 python3 -B .tmp/score.py; date
```
→
```
p= 0.05 beta 1.01
 0.0100 106.191089 106.224659 102.535546  -0.000017   0.001845
 0.1000  11.314437  10.542689  10.209870   0.003859   0.001664
 0.2000   5.937293   5.229463   5.083053   0.007078   0.001464
 0.3000   4.090779   3.460175   3.375797   0.009459   0.001266
 0.4000   3.133759   2.576929   2.523439   0.011137   0.001070
 0.5000   2.534643   2.048144   2.013044   0.012162   0.000877
[… 62 lines omitted …]
 0.8000   4.107047  25.950600   1.400408 -15.727358  17.676139
 0.9000   2.732202  12.061836   1.150558  -7.557003   8.838135
 0.9800   1.805306   2.992540   1.022144  -1.047141   1.737889
 0.9900   1.685970   1.963067   1.010543  -0.246893   0.848700
 0.9990   1.558966   1.071149   1.001005   0.438597   0.063066
 1.0000   1.536992   1.000000   1.000000   0.483292   0.000000
Mon Dec 28 01:46:57 EST 2026
```

**2026-12-28T06:48:37Z** (+2:07:33) **MSG**

> The leading singular direction gives a useful forecast, but the remaining matrix still carries a measurable signal. I’m testing how much of that signal a sampler can recover by alternating products with the circuit and its adjoint. The current lower bounds allow only restricted combinations of those operations.

**2026-12-28T06:50:26Z** (+2:09:22) **MSG**

> A more precise prediction result looks within reach. If we keep the span of the clicked rows and average over their internal orientation, the weighted pair matrix should give an explicit next-click probability. I’ll check the spectral gap and the effect of conditioning on photon counts before claiming that formula.

**2026-12-28T06:51:06Z** (+2:10:02) **CMD** (exit 0)

```
[appended to file submission/normalized.md, 19 lines]
wc -c submission/normalized.md; date
```
→
```
12121 submission/normalized.md
Mon Dec 28 01:51:06 EST 2026
```

**2026-12-28T06:52:26Z** (+2:11:22) **CMD** (exit 0)

```
[wrote file submission/prediction.md, 82 lines]
wc -c submission/prediction.md; date
```
→
```
9297 submission/prediction.md
Mon Dec 28 01:52:26 EST 2026
```

**2026-12-28T06:53:31Z** (+2:12:27) **MSG**

> The weighted matrix has a single separated singular value in the prediction regime. I proved this by conditioning on one matched input and output direction, then bounding the remaining quadratic form. Next I’ll use the gap to separate the photon density along that direction from the density spread over the unread modes.

**2026-12-28T06:53:32Z** (+2:12:28) **CMD** (exit 0)

```
[appended to file submission/prediction.md, 67 lines]
wc -c submission/prediction.md; date
```
→
```
20939 submission/prediction.md
Mon Dec 28 01:53:32 EST 2026
```

**2026-12-28T06:53:36Z** (+2:12:32) **CMD** (exit 0)

```
date; wc -c submission/* | tail; cat submission/result.json
```
→
```
Mon Dec 28 01:53:36 EST 2026
   146 submission/sampler_checks.txt
 11228 submission/separation.md
 16216 submission/sources.md
 19985 submission/spectrum.md
  6219 submission/spin_checks.py
   188 submission/spin_checks.txt
[… 2 lines omitted …]
 17559 submission/twocopy.md
358492 total
{
  "verdict": "partial",
  "statement": "For s = sinh² r and ρ = αs we prove a polynomial classical sampler for the full lossless threshold Gaussian boson sampling law at α(3+ρ) ≥ 2. Normalized containment probabilities approximate exact-support …
  "weakest_step": "The general sampler for α(3+ρ)<2 remains open. The critical sampler depends on an intermediate-spin estimate under first-moment weighting, the quartic large-deviation bound and its polynomial certifica …
}
```

**2026-12-28T06:54:06Z** (+2:13:02) **MSG**

> The calculation now gives an explicit next-click probability when the clicked rows are known only through their span. It also gives the limiting squared prediction improvement. I’ll test whether the actual row coordinates can strictly improve on that formula.

**2026-12-28T06:54:54Z** (+2:13:50) **CMD** (exit 0)

```
[wrote file submission/refinement.md, 75 lines]
wc -c submission/refinement.md; date
```
→
```
7949 submission/refinement.md
Mon Dec 28 01:54:54 EST 2026
```

**2026-12-28T06:55:34Z** (+2:14:30) **MSG**

> The clicked coordinates do improve the forecast. A cubic function of the leading direction picks out a second direction on the unread rows with nonvanishing signal. I’ll finish the proof that this lowers prediction error and check how far that gets us toward sampling.

**2026-12-28T06:55:34Z** (+2:14:30) **CMD** (exit 0)

```
[appended to file submission/refinement.md, 48 lines]
wc -c submission/refinement.md; date
```
→
```
14436 submission/refinement.md
Mon Dec 28 01:55:34 EST 2026
```

**2026-12-28T06:59:22Z** (+2:18:18) **CMD** (exit 0)

```
date; cat submission/certificate.txt; cat submission/fraction_certificate.txt
```
→
```
Mon Dec 28 01:59:22 EST 2026
Derivative identities OK
Strict rate inequality OK
Monomials 637
Total degree 47
Smallest nonzero coefficient 4
Value at (1,1) 2265159627984863232
Cubic term at zero verified
Cleared powers 13 3
Inverse concavity certified
Monomials 522
Minimum coefficient 16
Sum of coefficients 1428295680
```

**2026-12-28T06:59:55Z** (+2:18:51) **MSG**

> I’ve added the prediction formula and the proof of a strict gain from the clicked coordinates. There’s also a joint-law consequence. A sequential sampler that forgets the orientation of an early clicked block fails even if it keeps a sublinear number of extra bits about that orientation. I’ll now check how the sampling argument behaves as the parameters approach the transition.

**2026-12-28T07:02:00Z** (+2:20:56) **MSG**

> I found a way to measure how quickly the true masks become rare near the transition. Coupling tilted subspaces at two photon totals gives a candidate cubic law for the information in the mask. It also suggests a sharp scale, \((\log m/m)^{1/3}\), for how far the polynomial sampler can cross the fixed-parameter boundary. I’ll verify both bounds.

**2026-12-28T07:03:10Z** (+2:22:06) **CMD** (exit 0)

```
OPENBLAS_NUM_THREADS=1 python3 -B - [inline script, 10 lines]
date
```
→
```
-(a*r + 3*a - 2)/(2*(a + r)*(r + 1)*(r + 2))
(2*r + 1)/(r**2*(r + 1)**2*(r + 2)**2)
a*(r + 1)/(2*r*(a + r)*(r + 2))
1/(r*(r + 2)**2)
2*r*(r + 1)**4/(3*(r + 2)**2*(2*r + 1)**2)
Mon Dec 28 02:03:10 EST 2026
```

**2026-12-28T07:03:21Z** (+2:22:17) **MSG**

> The cubic coefficient checks out algebraically. The argument also separates two scales. The information about the clicked subspace grows at third order in the distance past the transition, while the information in its internal orientation is bounded at fourth order. I’ll write the uniform estimates and check whether the fourth-order bound is sharp.

**2026-12-28T07:03:21Z** (+2:22:17) **CMD** (exit 0)

```
python3 - [inline script, 4 lines]
date
```
→
```
Mon Dec 28 02:03:21 EST 2026
```

**2026-12-28T07:04:39Z** (+2:23:35) **CMD** (exit 0)

```
[wrote file submission/window.md, 150 lines]
wc -c submission/window.md; date
```
→
```
11749 submission/window.md
Mon Dec 28 02:04:39 EST 2026
```

**2026-12-28T07:05:52Z** (+2:24:48) **MSG**

> The subspace calculation gives an exact positive information rate at fixed parameters beyond the boundary. Near the boundary, that rate is proportional to \((\beta-1)^3\). I’ll now bound the remaining information from the row orientation and verify that integrating out the hidden photon total preserves the coefficient.

**2026-12-28T07:05:53Z** (+2:24:49) **CMD** (exit 0)

```
[appended to file submission/window.md, 106 lines]
wc -c submission/window.md; date
```
→
```
22624 submission/window.md
Mon Dec 28 02:05:53 EST 2026
```

**2026-12-28T07:05:59Z** (+2:24:55) **CMD** (exit 0)

```
date
```
→
```
Mon Dec 28 02:05:59 EST 2026
[1 line(s) removed]
```

**2026-12-28T07:06:21Z** (+2:25:17) **MSG**

> The cubic law holds for the reported mask after the photon total is hidden. The same proof gives a finite test for polynomial rejection inside the new window. I’ll now use the first two singular directions together to check when the clicked orientation becomes detectable, including when those directions nearly coincide.

**2026-12-28T07:07:31Z** (+2:26:27) **CMD** (exit 0)

```
[wrote file submission/orientation.md, 79 lines]
wc -c submission/orientation.md; date
```
→
```
11253 submission/orientation.md
Mon Dec 28 02:07:31 EST 2026
```

**2026-12-28T07:08:42Z** (+2:27:38) **CMD** (exit 0)

```
[wrote file .tmp/mu_or.py, 21 lines]
OPENBLAS_NUM_THREADS=1 python3 -B .tmp/mu_or.py; date
```
→
```
True (r + 1)*(r + 2)/4 -(r + 1)*(r + 2)*(3*r**2 + 9*r + 7)/96
False (r + 1)*(r + 2)/4 -(r + 1)*(3*r**3 + 15*r**2 + 19*r + 8)/96
1/((r + 1)**2*(r + 2)**4) 1/((r + 1)**2*(r + 2)**4)
Mon Dec 28 02:08:42 EST 2026
```

**2026-12-28T07:09:21Z** (+2:28:17) **MSG**

> The fourth-order scale is sharp. At a distance of order \(m^{-1/4}\) past the boundary, ignoring the clicked basis causes a nonvanishing error. I also found a match between the orientation second moment and the shift in a fourth-moment statistic. I’ll check whether that match gives the full limiting error at this scale.

**2026-12-28T07:10:30Z** (+2:29:26) **CMD** (exit 0)

```
[wrote file submission/crossover.md, 101 lines]
wc -c submission/crossover.md; date
```
→
```
11107 submission/crossover.md
Mon Dec 28 02:10:30 EST 2026
```

**2026-12-28T07:11:53Z** (+2:30:49) **MSG**

> The first singular direction carries the leading photon occupation at this scale. I’ve checked the closing spectral gap and the contribution from all other modes. Those estimates let me compare the full orientation likelihood with a correction computed from one vector.

**2026-12-28T07:11:54Z** (+2:30:50) **CMD** (exit 0)

```
[appended to file submission/crossover.md, 89 lines]
wc -c submission/crossover.md; date
```
→
```
24198 submission/crossover.md
Mon Dec 28 02:11:54 EST 2026
```

**2026-12-28T07:12:01Z** (+2:30:57) **MSG**

> The match gives a second lognormal likelihood law and an explicit correction to the sampler at the \(m^{-1/4}\) scale. There the corrected sampler meets the leading lower bound on the number of circuit-independent proposals. Its cost is subexponential at that scale, so the polynomial-time question for fixed \(\beta>1\) remains open.

**2026-12-28T07:15:24Z** (+2:34:20) **MSG**

> I found a new route for the unresolved fixed-parameter region. It uses auxiliary heterodyne measurements to track how much information each additional click reveals. If the conditional concentration estimates hold, this should give the exact information rate for the full mask, beyond the subspace bound. It would still leave the algorithm for drawing those masks to establish.

**2026-12-28T07:16:58Z** (+2:35:54) **MSG**

> The entropy argument now closes. It gives a scalar variational formula for the information per mode at every fixed squeezing and filling. The main step is to show that, with a positive fraction of auxiliary heterodyne observations, the next unread amplitude has an asymptotically Gaussian conditional law. I’ll write the concentration proof and check the boundary where those auxiliary observations are removed.

**2026-12-28T07:16:58Z** (+2:35:54) **CMD** (exit 0)

```
python3 - [inline script, 4 lines]
date
```
→
```
Mon Dec 28 02:16:58 EST 2026
```

**2026-12-28T07:18:10Z** (+2:37:06) **CMD** (exit 0)

```
[wrote file submission/entropy.md, 92 lines]
wc -c submission/entropy.md; date
```
→
```
12809 submission/entropy.md
Mon Dec 28 02:18:10 EST 2026
```

**2026-12-28T07:18:56Z** (+2:37:52) **MSG**

> I’ve proved concentration of the log probability despite the dependence between detector outcomes. The argument uses the energy gap above the Gaussian vacuum to bound fluctuations in a measurement, then Haar concentration to control fluctuations across circuits. Next I’ll connect those bounds to the scalar entropy formula.

**2026-12-28T07:18:57Z** (+2:37:53) **CMD** (exit 0)

```
[appended to file submission/entropy.md, 55 lines]
wc -c submission/entropy.md; date
```
→
```
21114 submission/entropy.md
Mon Dec 28 02:18:57 EST 2026
```

**2026-12-28T07:19:56Z** (+2:38:52) **CMD** (exit 0)

```
[appended to file submission/entropy.md, 58 lines]
wc -c submission/entropy.md; date
```
→
```
28877 submission/entropy.md
Mon Dec 28 02:19:56 EST 2026
```

**2026-12-28T07:20:15Z** (+2:39:11) **CMD** (exit 0)

```
[wrote file .tmp/phi.py, 19 lines]
OPENBLAS_NUM_THREADS=1 python3 -B .tmp/phi.py >.tmp/phid; cat .tmp/phid; date
```
→
```
Mon Dec 28 02:20:08 EST 2026
0.001 1 0.999 l 1.001 r 1.0005 mn 1.0005 mx 1.243907 nunique? False
0.001 0.6664 1 l 1 r 1.0005 mn 1.0005 mx 1.243538 nunique? False
0.001 0.3332 1.003 l 0.997014 r 1.0005 mn 0.9980134 mx 1.242438 nunique? False
0.001 0.03332 1.057 l 0.946159 r 1.0005 mn 0.947178 mx 1.224098 nunique? False
0.001 0.0003332 6.987 l 0.143123 r 1.0005 mn 0.1433969 mx 1.004526 nunique? False
0.001 0.0001 20.96 l 0.0477166 r 1.0005 mn 0.04781079 mx 1.0005 nunique? False
[… 48 lines omitted …]
200 1 0.004975 l 201 r 122.474 mn 105.721 mx 199.9477 nunique? False
200 0.009852 1 l 1 r 122.474 mn 1.000026 mx 122.4744 nunique? False
200 0.004926 2.005 l 0.498772 r 122.474 mn 0.4987914 mx 122.4744 nunique? False
200 0.0004926 20.09 l 0.0497671 r 122.474 mn 0.04976968 mx 122.4744 nunique? False
200 4.926e-06 2010 l 0.00049755 r 122.474 mn 0.0004975759 mx 122.4744 nunique? False
200 0.0001 99 l 0.0101008 r 122.474 mn 0.01010128 mx 122.4744 nunique? False
Mon Dec 28 02:20:15 EST 2026
```

**2026-12-28T07:20:25Z** (+2:39:21) **CMD** (exit 0)

```
OPENBLAS_NUM_THREADS=1 python3 -B - [inline script, 10 lines]
date
```
→
```
r*z*(r - t)*(t + 1)*(2*r*z - 2*r - t*z + z - 2)/(r**3*t*z - r**3*t + r**3*z**2 - r**3*z - 3*r**2*t*z**2 + 6*r**2*t*z - 3*r**2*t + 3*r*t**2*z**2 - 2*r*t**2*z + 5*r*t*z - 3*r*t + r*z - t**3*z**2 - 2*t**2*z - t)
-(2*r**2*t*z**2 - 4*r**2*t*z + 2*r**2*t - 3*r*t**2*z**2 + 2*r*t**2*z - 6*r*t*z + 4*r*t - r*z**2 + t**3*z**2 + 2*t**2*z + t*z**2 - 2*t*z + 2*t)/(z*(r + 1)*(r - t)*(t + 1)*(2*r*z - 2*r - t*z + z - 2))
t/(z*(r - t)*(t + 1)) - (2*r*t - t**2 - 1)/(2*r**2*t + 2*r**2 - r*t**2 + 2*r*t + 3*r - t**2 + 1) + (2*r - t)*(t + 1)/((r - t)*(2*r - t + 1)*(2*r*z - 2*r - t*z + z - 2))
at a0 -oo*z*sign(2*r**2*t/(-2*r**3*t - 2*r**3 + 2*r**2*t**2 - 2*r**2*t - 4*r**2 + 4*r*t**2 + 2*r*t - 2*r + 2*t**2 + 2*t) + 4*r*t/(-2*r**3*t - 2*r**3 + 2*r**2*t**2 - 2*r**2*t - 4*r**2 + 4*r*t**2 + 2*r*t - 2*r + 2*t**2 + 2 …
Mon Dec 28 02:20:25 EST 2026
```

**2026-12-28T07:20:48Z** (+2:39:44) **CMD** (exit 0)

```
[wrote file .tmp/monoph.py, 23 lines]
OPENBLAS_NUM_THREADS=1 python3 -B .tmp/monoph.py > .tmp/mpl; cat .tmp/mpl | head -40; date
```
→
```
rho= 0.001
q0.0001 J9.999e-05 H1.351e-07 H/x1.351 (max0,1?)-9.981e-05 1.351e-07 L0.0001001 L/H740.9
q0.01 J0.009903 H-0.0001314 H/x-13.14 (max0,1?)-0.01008 -0.0001314 L0.009913 L/H-75.42
q0.1 J0.09224 H-0.01227 H/x-122.7 (max0,1?)-0.1109 -0.01227 L0.09233 L/H-7.524
q0.5 J0.4035 H-0.2533 H/x-506.6 (max0,1?)-0.999 -0.2533 L0.4039 L/H-1.594
q0.7 J0.5677 H-0.5566 H/x-795.2 (max0,1?)-2.332 -0.5566 L0.5681 L/H-1.021
q0.9 J0.7851 H-1.341 H/x-1490 (max0,1?)-8.998 -1.341 L0.7855 L/H-0.5856
[… 27 lines omitted …]
q0.99 J0.7617 H-26.37 H/x-53.27 (max0,1?)-98.34 -26.37 L0.7725 L/H-0.02929
q0.999 J0.7856 H-247.4 H/x-495.4 (max0,1?)-998.3 -247.4 L0.7868 L/H-0.00318
rho= 1
q0.0001 J9.998e-05 H0.0001874 H/x1.874 (max0,1?)9.997e-05 0.0001874 L0.0002 L/H1.067
q0.01 J0.009808 H0.01826 H/x1.826 (max0,1?)0.009701 0.01826 L0.01961 L/H1.074
q0.1 J0.08533 H0.1446 H/x1.446 (max0,1?)0.07071 0.1446 L0.168 L/H1.162
Mon Dec 28 02:20:48 EST 2026
```

**2026-12-28T07:20:52Z** (+2:39:48) **CMD** (exit 0)

```
tail -34 .tmp/mpl; date
```
→
```
q0.01 J0.009714 H0.03762 H/x1.881 (max0,1?)0.02911 0.03762 L0.02913 L/H0.7741
q0.1 J0.07923 H0.2854 H/x1.427 (max0,1?)0.2222 0.2854 L0.2274 L/H0.797
q0.5 J0.2499 H0.2729 H/x0.2729 (max0,1?)2.083e-07 0.2729 L0.4498 L/H1.648
q0.7 J0.3147 H-0.5427 H/x-0.3876 (max0,1?)-1.167 -0.5427 L0.4444 L/H-0.819
q0.9 J0.393 H-4.984 H/x-2.769 (max0,1?)-7.714 -4.984 L0.4414 L/H-0.08857
q0.99 J0.4533 H-62.95 H/x-31.79 (max0,1?)-97.67 -62.95 L0.4589 L/H-0.007291
q0.999 J0.4652 H-636.1 H/x-318.3 (max0,1?)-997.7 -636.1 L0.4658 L/H-0.0007324
[… 21 lines omitted …]
q0.1 J0.009284 H1.708 H/x0.1708 (max0,1?)1.707 1.708 L0.09232 L/H0.05404
q0.5 J0.01136 H0.9667 H/x0.01933 (max0,1?)0.9608 0.9667 L0.02275 L/H0.02354
q0.7 J0.01246 H-0.3467 H/x-0.004952 (max0,1?)-0.3615 -0.3467 L0.01783 L/H-0.05142
q0.9 J0.01421 H-6.957 H/x-0.0773 (max0,1?)-7.022 -6.957 L0.0158 L/H-0.002271
q0.99 J0.01581 H-96.22 H/x-0.972 (max0,1?)-97.02 -96.22 L0.01597 L/H-0.000166
q0.999 J0.01615 H-988.8 H/x-9.898 (max0,1?)-997 -988.8 L0.01617 L/H-1.635e-05
Mon Dec 28 02:20:52 EST 2026
```

**2026-12-28T07:21:12Z** (+2:40:08) **CMD** (exit 0)

```
[wrote file .tmp/hreq.py, 19 lines]
OPENBLAS_NUM_THREADS=1 python3 -B .tmp/hreq.py; date
```
→
```
(4*r**3*t**2*z**2 - 8*r**3*t**2*z + 4*r**3*t**2 + 2*r**3*t*z**3 - 4*r**3*t*z**2 + 2*r**3*t*z - 9*r**2*t**3*z**2 + 17*r**2*t**3*z - 6*r**2*t**3 - 6*r**2*t**2*z**3 + 15*r**2*t**2*z**2 - 10*r**2*t**2*z + 6*r**2*t**2 + r**2* …
76 sign 1 neg 6 [((5, 3, 3), -4), ((4, 4, 3), -6), ((4, 4, 2), -7), ((3, 5, 3), -2), ((3, 5, 2), -4), ((3, 5, 1), -2)]
51 sign 1 neg 0 []
141 sign 1 neg 9 [((7, 4, 3), -10), ((6, 5, 3), -18), ((5, 6, 3), -10), ((5, 6, 2), -3), ((4, 7, 3), -2), ((4, 7, 2), -2), ((3, 7, 2), -2), ((3, 7, 1), -4), ((3, 7, 0), -2)]
66 sign 1 neg 0 []
Mon Dec 28 02:21:12 EST 2026
```

**2026-12-28T07:21:37Z** (+2:40:33) **CMD** (exit 0)

```
[wrote file .tmp/hiso.py, 12 lines]
OPENBLAS_NUM_THREADS=1 python3 -B .tmp/hiso.py
```
→
```
z*(2*r**3*t*z**2 - 4*r**3*t*z + 2*r**3*t - r**2*t**3*z + r**2*t**3 - 6*r**2*t**2*z**2 + 9*r**2*t**2*z - 2*r**2*t**2 - r**2*t*z + 3*r**2*t + r**2*z + r*t**4*z + 6*r*t**3*z**2 - 7*r*t**3*z + 3*r*t**3 + 3*r*t**2*z - 2*r*t** …
t*(2*r - 3*t - 1)/((r - t)*(t + 1))
167 sign 1 neg 24 [((11, 0, 1), -2), ((11, 0, 0), -2), ((10, 1, 1), -2), ((10, 1, 0), -6), ((10, 0, 1), -10), ((10, 0, 0), -10), ((9, 2, 0), -6), ((9, 1, 0), -28), ((9, 0, 1), -19), ((9, 0, 0), -20), ((8, 2, 0), -22), (( …
108 sign 1 neg 0 []
234 sign 1 neg 17 [((12, 1, 0), -1), ((11, 2, 0), -6), ((11, 1, 0), -5), ((10, 3, 0), -12), ((10, 2, 0), -28), ((10, 1, 0), -10), ((9, 4, 0), -10), ((9, 3, 0), -48), ((9, 2, 0), -51), ((9, 1, 0), -10), ((8, 4, 0), -23),  …
162 sign 1 neg 0 []
```

**2026-12-28T07:22:03Z** (+2:40:59) **MSG**

> The interpolation gives an exact formula for the full click entropy and the exponential number of circuit-independent proposals needed at fixed parameters. I’m checking whether the scalar optimization has a unique solution throughout the parameter range. That would give a prediction formula at every prefix fraction, including at the transition.

**2026-12-28T07:22:27Z** (+2:41:23) **CMD** (exit 0)

```
[wrote file .tmp/hi3.py, 17 lines]
OPENBLAS_NUM_THREADS=1 python3 -u -B .tmp/hi3.py >.tmp/his3; cat .tmp/his3; date
```
→
```
84 5 [((8, 0, 0), -8), ((7, 0, 0), -24), ((6, 0, 0), -24), ((5, 0, 0), -8), ((4, 1, 0), -5)]
51 0 []
144 6 [((8, 0, 0), -64), ((7, 0, 0), -96), ((6, 0, 0), -48), ((5, 1, 0), -8), ((5, 0, 0), -8), ((4, 1, 0), -5)]
81 0 []
156 9 [((8, 0, 0), -8), ((7, 0, 0), -88), ((6, 0, 0), -416), ((5, 0, 0), -1104), ((4, 0, 0), -1800), ((3, 0, 0), -1848), ((2, 0, 0), -1168), ((1, 0, 0), -416), ((0, 0, 0), -64)]
75 0 []
83 11 [((8, 0, 1), -1), ((8, 0, 0), -1), ((7, 0, 1), -3), ((7, 0, 0), -3), ((6, 1, 0), -2), ((6, 0, 1), -3), ((6, 0, 0), -3), ((5, 1, 0), -4), ((5, 0, 1), -1), ((5, 0, 0), -1)]
[… 5 lines omitted …]
92 8 [((5, 4, 3), -10), ((5, 4, 2), -5), ((4, 5, 3), -8), ((4, 5, 2), -11), ((4, 5, 1), -2), ((3, 6, 3), -2), ((3, 6, 2), -4), ((3, 6, 1), -2)]
63 0 []
179 0 []
108 0 []
178 16 [((5, 4, 3), -10), ((5, 4, 2), -5), ((4, 5, 3), -8), ((4, 5, 2), -11), ((4, 5, 1), -2), ((4, 4, 3), -32), ((3, 6, 3), -2), ((3, 6, 2), -4), ((3, 6, 1), -2), ((3, 5, 3), -24)]
99 0 []
Mon Dec 28 02:22:27 EST 2026
```

**2026-12-28T07:22:50Z** (+2:41:46) **CMD** (exit 0)

```
[wrote file .tmp/hi4.py, 9 lines]
OPENBLAS_NUM_THREADS=1 python3 -u -B .tmp/hi4.py; date
```
→
```
92 8 [((5, 4, 3), -10), ((5, 4, 2), -5), ((4, 5, 3), -8), ((4, 5, 2), -11), ((4, 5, 1), -2), ((3, 6, 3), -2), ((3, 6, 2), -4), ((3, 6, 1), -2)]
63 0 []
179 0 []
108 0 []
178 16 [((5, 4, 3), -10), ((5, 4, 2), -5), ((4, 5, 3), -8), ((4, 5, 2), -11), ((4, 5, 1), -2), ((4, 4, 3), -32), ((3, 6, 3), -2), ((3, 6, 2), -4), ((3, 6, 1), -2), ((3, 5, 3), -24)]
99 0 []
Mon Dec 28 02:22:46 EST 2026
[… 2 lines omitted …]
3 [((8, 0, 0), -4/27), ((7, 0, 0), -44/27), ((6, 0, 0), -208/27)]
4 [((8, 0, 0), -115/32), ((7, 0, 0), -1265/32), ((6, 0, 0), -1495/8)]
5 [((8, 0, 0), -642/125), ((7, 0, 0), -7062/125), ((6, 0, 0), -33384/125)]
6 [((8, 0, 0), -161/27), ((7, 0, 0), -1771/27), ((6, 0, 0), -8372/27)]
8 [((8, 0, 0), -1737/256), ((7, 0, 0), -19107/256), ((6, 0, 0), -22581/64)]
10 [((8, 0, 0), -1793/250), ((7, 0, 0), -19723/250), ((6, 0, 0), -46618/125)]
Mon Dec 28 02:22:50 EST 2026
```

**2026-12-28T07:24:46Z** (+2:43:42) **CMD** (exit 0)

```
date; ls -l submission; cat .tmp/hi4.py .tmp/hi3.py .tmp/monoph.py .tmp/hreq.py; OPENBLAS_NUM_THREADS=1 python3 -u -B .tmp/hi4.py
```
→
```
Mon Dec 28 02:24:42 EST 2026
total 500
-rw-r--r-- 1 13967 Dec 28 02:16 NOTES.md
-rw-r--r-- 1 21927 Dec 28 00:46 adaptive.md
-rw-r--r-- 1 2949 Dec 28 00:12 certificate.py
-rw-r--r-- 1 175 Dec 28 00:12 certificate.txt
-rw-r--r-- 1 7934 Dec 28 01:38 classical_sampler.py
[… 101 lines omitted …]
2 []
3 [((8, 0, 0), -4/27), ((7, 0, 0), -44/27), ((6, 0, 0), -208/27)]
4 [((8, 0, 0), -115/32), ((7, 0, 0), -1265/32), ((6, 0, 0), -1495/8)]
5 [((8, 0, 0), -642/125), ((7, 0, 0), -7062/125), ((6, 0, 0), -33384/125)]
6 [((8, 0, 0), -161/27), ((7, 0, 0), -1771/27), ((6, 0, 0), -8372/27)]
8 [((8, 0, 0), -1737/256), ((7, 0, 0), -19107/256), ((6, 0, 0), -22581/64)]
10 [((8, 0, 0), -1793/250), ((7, 0, 0), -19723/250), ((6, 0, 0), -46618/125)]
```

**2026-12-28T07:25:10Z** (+2:44:06) **MSG**

> I found a missing term in my derivative calculation for the prediction formula. The entropy proof uses the variational maximum directly and is unaffected. I’ll rework the uniqueness argument before claiming a single prediction curve.

**2026-12-28T07:25:22Z** (+2:44:18) **CMD** (exit 0)

```
cd .tmp; OPENBLAS_NUM_THREADS=1 python3 -B - [inline script, 4 lines]
```
→
```
(4*r**3*t**2*z**2 - 8*r**3*t**2*z + 4*r**3*t**2 + 2*r**3*t*z**3 - 4*r**3*t*z**2 + 2*r**3*t*z - 7*r**2*t**3*z**2 + 13*r**2*t**3*z - 4*r**2*t**3 - 6*r**2*t**2*z**3 + 17*r**2*t**2*z**2 - 14*r**2*t**2*z + 8*r**2*t**2 + r**2* …
z*(2*Y**3*t*z**2 - 4*Y**3*t*z + 2*Y**3*t - Y**2*t**3*z + Y**2*t**3 - 3*Y**2*t**2*z + 4*Y**2*t**2 - Y**2*t*z + 3*Y**2*t + Y**2*z - Y*t**4*z + 2*Y*t**4 - Y*t**3*z + 5*Y*t**3 + Y*t**2*z + 4*Y*t**2 + Y*t*z + Y*t + t**5 + 3*t …
(4*Y**3*t**2*z**2 - 8*Y**3*t**2*z + 4*Y**3*t**2 + 2*Y**3*t*z**3 - 4*Y**3*t*z**2 + 2*Y**3*t*z + 5*Y**2*t**3*z**2 - 11*Y**2*t**3*z + 8*Y**2*t**3 + 5*Y**2*t**2*z**2 - 8*Y**2*t**2*z + 8*Y**2*t**2 + Y**2*t*z**2 + 3*Y**2*t*z + …
```

**2026-12-28T07:25:46Z** (+2:44:42) **CMD** (exit 0)

```
[wrote file .tmp/hnew.py, 9 lines]
OPENBLAS_NUM_THREADS=1 python3 -B .tmp/hnew.py
```
→
```
-z*(-b**3 + 2*b**2*q*z - b**2*q - b**2*z - b**2 - 2*b*q**2*z + 2*b*q**2 + 4*b*q*z - 3*b*q - b*z + 2*q**3*z**2 - 4*q**3*z + 2*q**3 - 2*q**2*z**2 + 4*q**2*z - 2*q**2)/(b**2*z**2 - 2*b**2*z + 2*b**2 + 2*b*q*z**2 - 6*b*q*z + …
-(-b**2 - b + 2*q**2 - 2*q)/(2*(b + q))
-b*(-b**5 + b**4*q - 4*b**4 + b**3*q - 5*b**3 + 2*b**2*q**2 - 3*b**2*q - 2*b**2 + 2*b*q**2 - 3*b*q + 2*q**3 - 2*q**2)/((b + 1)*(b**4 + 3*b**3 + 2*b**2*q + 2*b**2 + 4*b*q + 2*q**2))
z*(b + 1)*(b + z)/(b*z**2 - 2*b*z + 2*b + z**2)
-b*z*(-b + z - 1)/(b*z**2 - 2*b*z + 2*b + 2*z**2 - 4*z + 2)
```

**2026-12-28T07:25:58Z** (+2:44:54) **CMD** (exit 0)

```
cat .tmp/hi2; date
```
→
```
Mon Dec 28 02:25:58 EST 2026
```

**2026-12-28T07:26:12Z** (+2:45:08) **CMD** (exit 0)

```
[wrote file .tmp/hco.py, 11 lines]
OPENBLAS_NUM_THREADS=1 python3 -B .tmp/hco.py; date
```
→
```
0.0001 9.995001499726025e-05 1 0.02330724066829904 -4.466363350191793e-06 8118
0.001 0.0009950149720448275 1 0.001267636457461694 -4.441436620869488e-05 813
0.01 0.00506133551214406 99999 0.00506133551214406 -0.00041913042606372963 82
0.1 0.05591070580551469 1278 0.056256581816512226 -0.0016662781535327076 10
0.2 0.08629629629629626 1 0.12692633234535408 -0.00034275559013974277 25
0.3 0.10365498406918525 1 0.21509073584720542 1.2281040073780503e-10 99999
0.5 0.17592592592592599 1 0.45797403452919266 1.4193918262961347e-10 99999
0.8 0.44795610425240073 1 1.0486448322273616 1.7515189298933365e-10 99999
0.99 0.7326188123390113 1 1.6105216198240062 1.987128239733238e-10 99999
Mon Dec 28 02:26:12 EST 2026
```

**2026-12-28T07:26:27Z** (+2:45:23) **CMD** (exit 0)

```
[wrote file .tmp/hco2.py, 7 lines]
OPENBLAS_NUM_THREADS=1 python3 -B .tmp/hco2.py; date
```
→
```
0.0001 -8.33388847986332e-10 59979.107625551005 9.166444424512747e-09 59979.107625551005
0.001 -8.338881747559069e-08 5996.52985155335 9.164441429832016e-07 5984.115950603199
0.01 -8.388631353960447e-06 591.5616341754743 9.144131182508635e-05 586.1381645140285
0.1 -0.0008851593833032051 52.75941847269954 0.008909148301203448 46.676684497940215
0.2 -0.0036939200742901884 23.752044924262186 0.034230621537569596 17.25966360338843
0.3 -0.008459564389521064 14.851323311990955 0.07247864555123139 7.738774914344894
0.5 -0.02259433196878686 9.05014612553546 0.11342592592592592 0.5
0.8 -0.04936648034947743 7.0884258879375075 0.19195610425240062 0.8
0.99 -0.06745211329433592 6.792712162547087 0.24746931233901123 0.99
Mon Dec 28 02:26:27 EST 2026
```

**2026-12-28T07:26:57Z** (+2:45:53) **CMD** (exit 0)

```
[wrote file .tmp/hco4.py, 20 lines]
OPENBLAS_NUM_THREADS=1 python3 -u -B .tmp/hco4.py; date
```
→
```
39 neg [((1, 5, 0), -1)]
b**3*z**2 - 2*b**3*z + b**3 + 2*b**2*q*z**2 - 4*b**2*q*z + 3*b**2*q + 2*b**2*z**2 - 3*b**2*z + b**2 + 2*b*q**2*z**2 - 6*b*q**2*z + 4*b*q**2 + 2*b*q*z**2 - 2*b*q*z + b*q + b*z**2 - b*z + 2*q**3*z**2 - 4*q**3*z + 2*q**3
49 neg []
36 neg []
Mon Dec 28 02:26:57 EST 2026
```

**2026-12-28T07:27:08Z** (+2:46:04) **MSG**

> The revised derivative argument now uses a geometric series. I’ve reduced the sign question to a polynomial with one negative coefficient and will check whether its neighbors dominate it for every parameter value.

**2026-12-28T07:27:09Z** (+2:46:05) **CMD** (exit 0)

```
sed '/from hnew/,$d' .tmp/hco4.py | sed 's/print(len(v.terms()).*/print(s.collect(s.expand(expr),Y))/' > .tmp/hco5.py; python3 -B .tmp/hco5.py; date; cat .tmp/hi2 | tail -10
```
→
```
32*X**5 + 112*X**4 + 112*X**3 + 72*X**2 + 48*X + Y**6*(X**5 + 3*X**4 + 3*X**3 + X**2) + Y**5*(11*X**5 + 30*X**4 + 26*X**3 + 6*X**2 - X) + Y**4*(50*X**5 + 127*X**4 + 105*X**3 + 31*X**2 + 6*X + 3) + Y**3*(120*X**5 + 296*X* …
Mon Dec 28 02:27:09 EST 2026
```

**2026-12-28T07:27:30Z** (+2:46:26) **CMD** (exit 0)

```
[wrote file .tmp/hco6.py, 10 lines]
OPENBLAS_NUM_THREADS=1 python3 -u -B .tmp/hco6.py
```
→
```
-z*(b**3*z - 2*b**3 + 3*b**2*q*z - 2*b**2*q + b**2*z - 2*b**2 - 2*b*q**2*z + 2*b*q**2 + 5*b*q*z - 4*b*q + 2*q**3*z**2 - 4*q**3*z + 2*q**3 - 2*q**2*z**2 + 4*q**2*z - 2*q**2)/(b**2*z**2 - 2*b**2*z + 2*b**2 + 2*b*q*z**2 - 6 …
114 neg [((5, 4, 4), -4), ((5, 3, 4), -8), ((5, 3, 3), -16), ((5, 2, 4), -4), ((5, 2, 3), -16), ((5, 2, 2), -4), ((5, 1, 3), -4), ((5, 1, 2), -4), ((4, 4, 4), -18), ((4, 3, 4), -34), ((4, 3, 3), -64), ((4, 2, 4), -16), ( …
75 neg []
```

**2026-12-28T07:27:46Z** (+2:46:42) **CMD** (exit 0)

```
[wrote file .tmp/hco7.py, 8 lines]
OPENBLAS_NUM_THREADS=1 python3 -u -B .tmp/hco7.py
```
→
```
-w*(-2*b**3 - 2*b**2*q - 2*b**2 + 2*b*q**2 - 4*b*q + 2*q**3 - 2*q**2 + w**2*(-b**3 + b**2*q - b**2 + b*q) + w*(-3*b**3 - b**2*q - 3*b**2 + 2*b*q**2 - 3*b*q))
(w + 1)*(2*b**2 + 4*b*q + 2*q**2 + w**2*(b**2 + b) + w*(2*b**2 + 2*b*q))
-2*b**2*(b + 1)*(b*q + b + 2*q) -2*b**2*(b + 1)*(2*X*b + 2*X + b)/(X + 1)
-4*b*(b + 1)*(b + q)*(-b**2 + b*q + b + q) 4*b*(b + 1)*(X*b + X + b)*(X*b**2 - 2*X*b - X + b**2 - b)/(X + 1)**2
-2*b*(b + q)**2*(-6*b**2 + 3*b*q - 5*b + q + 1) 2*b*(X*b + X + b)**2*(6*X*b**2 + 2*X*b - 2*X + 6*b**2 + 5*b - 1)/(X + 1)**3
-4*b*(b + q)**3*(-3*b + 2*q - 3) 4*b*(X*b + X + b)**3*(3*X*b + X + 3*b + 3)/(X + 1)**4
-4*(b + q)**4*(-b + q - 1) 4*(X*b + X + b)**4*(X*b + b + 1)/(X + 1)**5
```

**2026-12-28T07:28:00Z** (+2:46:56) **CMD** (exit 0)

```
[appended to file .tmp/hco8.py, 6 lines]
OPENBLAS_NUM_THREADS=1 python3 -u -B .tmp/hco8.py
```
→
```
-(b + q)*(-b + q - 1)/(b + q + 1)
q*(b**2 + b*q - q + 1)/(b + q + 1)
-q*(b + q - 1)/(b + q + 1)
-(2*b*q + b + 2*q**2 + q + 1)/(b + q + 1)
(-b + q - 1)*(4*b**2*q + 8*b*q**2 + 4*b*q - b + 4*q**3 + 4*q**2 + q - 1)/(b + q + 1)**2
-2*(b + 1)**3*(b + 2)*(b + q)**4*(q - 1)
-4*(b + 1)*(b + 2)**2*(b + q)**4*(-b + q - 1)
-2*(b + q)**4*(3*b + 4)*(-2*b**2 + b*q - 5*b + 3*q - 3)
-4*(b + q)**4*(-3*b**2 + 2*b*q - 7*b + 4*q - 4)
-4*(b + q)**4*(-b + q - 1)
```

**2026-12-28T07:28:09Z** (+2:47:05) **CMD** (exit 0)

```
OPENBLAS_NUM_THREADS=1 python3 -B - [inline script, 8 lines]
date
```
→
```
(b**3*w + b**3 + b**2*q*w**2 + 4*b**2*q*w + 3*b**2*q - b**2*w**2 - b**2*w + 3*b*q**2*w + 3*b*q**2 + q**3 + q**2*w)/(q*w*(b + 1)*(b*w + 2*b + 2*q)) (b + q)*(b + q - w)*(b*w + b + q)/(q*w*(b + 1)*(b*w + 2*b + 2*q))
-w*(-b**3*w**2 - 3*b**3*w - 2*b**3 + b**2*q*w**2 - b**2*q*w - 2*b**2*q - b**2*w**2 - 3*b**2*w - 2*b**2 + 2*b*q**2*w + 2*b*q**2 + b*q*w**2 - 3*b*q*w - 4*b*q + 2*q**3 - 2*q**2)/(b**2*w**2 + 2*b**2*w + 2*b**2 + 2*b*q*w + 4* …
-w*(-b**3*w**2 - 3*b**3*w - 2*b**3 + b**2*q*w**2 - b**2*q*w - 2*b**2*q - b**2*w**2 - 3*b**2*w - 2*b**2 + 2*b*q**2*w + 2*b*q**2 + b*q*w**2 - 3*b*q*w - 4*b*q + 2*q**3 - 2*q**2)/((w + 1)*(b**2*w**2 + 2*b**2*w + 2*b**2 + 2*b …
Mon Dec 28 02:28:09 EST 2026
```

**2026-12-28T07:28:18Z** (+2:47:14) **CMD** (exit 0)

```
OPENBLAS_NUM_THREADS=1 python3 -B - [inline script, 9 lines]
date
```
→
```
-(b + q)**2*(b**2*w**2 + 2*b**2*w + 2*b**2 + 2*b*q*w + 4*b*q + b*w**2 + 2*q**2)/(q*w**2*(b + 1)*(b*w + 2*b + 2*q)**2)
w*(b**3 + b**2*q*w**2 + 2*b**2*q*w + 3*b**2*q - b**2*w + b**2 + 2*b*q**2*w + 4*b*q**2 + b*q*w**2 + b*q - b*w + 2*q**3)
b**3*w - b**2*w**2 + b**2*w - b*w**2 + 2*q**3*w + q**2*(2*b*w**2 + 4*b*w) + q*(b**2*w**3 + 2*b**2*w**2 + 3*b**2*w + b*w**3 + b*w)
Mon Dec 28 02:28:18 EST 2026
```

**2026-12-28T07:28:39Z** (+2:47:35) **CMD** (exit 0)

```
[wrote file .tmp/hco3.py, 14 lines]
OPENBLAS_NUM_THREADS=1 python3 -B .tmp/hco3.py
```
→
```
39 neg [((1, 5, 0), -1)]
48 neg []
49 neg []
51 neg []
```

**2026-12-28T07:29:13Z** (+2:48:09) **CMD** (exit 0)

```
[wrote file submission/optimal.md, 113 lines]
wc -c submission/optimal.md; date
```
→
```
7155 submission/optimal.md
Mon Dec 28 02:29:13 EST 2026
```

**2026-12-28T07:29:18Z** (+2:48:14) **MSG**

> The revised proof works across the full parameter range. The scalar maximum is unique, including at the transition, and the coefficient check fits in a small table. I’ll now connect that maximum to the exact next-click risk.

**2026-12-28T07:30:14Z** (+2:49:10) **CMD** (exit 0)

```
[appended to file submission/optimal.md, 69 lines]
wc -c submission/optimal.md; date
```
→
```
16614 submission/optimal.md
Mon Dec 28 02:30:14 EST 2026
```

**2026-12-28T07:30:25Z** (+2:49:21) **CMD** (exit 0)

```
[wrote file .tmp/hiso2.py, 9 lines]
OPENBLAS_NUM_THREADS=1 python3 -B .tmp/hiso2.py >.tmp/hi2; cat .tmp/hi2; date
```
→
```
Terminated
Mon Dec 28 02:30:25 EST 2026
```

**2026-12-28T07:30:34Z** (+2:49:30) **CMD** (exit 0)

```
head -34 submission/crossover.md; head -26 submission/orientation.md; tail -22 submission/entropy.md; date
```
→
```
# The likelihood at the orientation crossover
**Proved with the first integer certificate, through [window.md](window.md).** There is a second lognormal law, now with the containment tilt as reference. It gives an explicit correction to the determinant sampler. This …
\[
                  m^{1/4}\Delta_m\to a_0\in(0,\infty).
\]
Use the notation of window.md, $p=\rho/(1+\rho)$, and set
\[
[… 52 lines omitted …]
for almost every $f$. Its derivative is $-E(f,1-f)^2+\int_0^{1-f} B\partial_g(E^2)\,dg\le0$ by integration by parts against the nonnegative measure $d_g B$ and the endpoint bounds on $B$. This integral starts at zero, so …
## 6. Removing the auxiliary measurements
Set $g=0$ by continuity in (13). This gives (3) at every $0\le f\le1$, including the corner $f=1$. To replace the product Bernoulli reference by the Haar-mean prefix law, its relative entropy to the product is $o(m)$. In …
For every $f$ with $\mathcal I(f)>0$ and fixed $0<\epsilon<\mathcal I(f)$, a choice among at most $\exp(m(\mathcal I(f)-\epsilon))$ candidates generated independently of $U$ gives TV error tending to one in Haar probabil …
For clarity about the zero region in (3), one may already infer $\mathcal I(f)=0$ at $f\beta\le1$ by (4) and the second-moment bounds on typical windows in [fraction.md](fraction.md) or [rates.md](rates.md) with count ta …
Mon Dec 28 02:30:34 EST 2026
[1 line(s) removed]
```

**2026-12-28T07:30:55Z** (+2:49:51) **CMD** (exit 0)

```
python3 -B - [inline script, 20 lines]
date
```
→
```
Mon Dec 28 02:30:55 EST 2026
```

**2026-12-28T07:31:04Z** (+2:50:00) **CMD** (exit 0)

```
[wrote file submission/result.json, 5 lines]
wc -c submission/result.json; date
```
First lines of `submission/result.json` (5 lines):
```
{
  "verdict": "partial",
  "statement": "Let ρ = α sinh² r and β = [1+(2−α)sinh² r]/(1+ρ)². We prove a polynomial classical sampler for the full lossless threshold Gaussian boson law at α(3+ρ) ≥ 2, including equality. At every filling and squeez
  "weakest_step": "An unrestricted polynomial sampler for fixed α(3+ρ) < 2 is still missing. The conditional direction in the exact prediction formula need not be efficiently computable, and a vanishing per-bit error nee
}
```
→
```
1077 submission/result.json
Mon Dec 28 02:31:04 EST 2026
```

**2026-12-28T07:31:19Z** (+2:50:15) **MSG**

> I’ve added the entropy and prediction proofs to the submission. I’ll now test whether classical matrix operations can recover the direction the prediction formula requires.

**2026-12-28T07:31:23Z** (+2:50:19) **CMD** (exit 0)

```
date; python3 -B - [inline script, 10 lines]
for name in certificate fraction_certificate spin_checks split_checks sampler_checks; do python3 -B "submission/$name.py" | diff - "submission/$name.txt"; done; date
[1 line(s) removed]
```
→
```
Mon Dec 28 02:31:19 EST 2026
Mon Dec 28 02:31:23 EST 2026
[1 line(s) removed]
```

**2026-12-28T07:32:10Z** (+2:51:06) **MSG**

> I found a way to test the iteration on the actual threshold law. Each fixed polynomial statistic touches finitely many detector bits per term. That lets me derive its limit with a positive auxiliary measurement, then check whether the identity extends to ideal clicks.

**2026-12-28T07:32:31Z** (+2:51:27) **CMD** (exit 0)

```
date; cat .tmp/ampstate.py | head -12; git status --short | head -30; tail -12 submission/NOTES.md
```
→
```
Mon Dec 28 02:32:31 EST 2026
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
def jb(p,t):
 a=1-(1-p)*t
 b=1-t
[… 7 lines omitted …]
10. [forward.md](forward.md) proves the linear forward-query lower bound on the whole strict region. It combines the separated singular value with alternating matrix products, Gaussian projection limits and a two-coordin …
11. [entries.md](entries.md) proves the entry lower bound independently of the product-oracle theorem. It constructs a change of variables on Haar space preserving all adaptively read entries and expanding volume near th …
12. [window.md](window.md) gives the cubic coefficient, matching proposal obstruction, and a modified sampler with a finite acceptance test. [orientation.md](orientation.md) proves the order of the information missing fr …
13. [entropy.md](entropy.md) derives the full all-parameter variational formula from concentration, random projections and the scalar equation $F_f=\phi(F_g)$. [optimal.md](optimal.md) gives an analytic inequality for un …
**Extra diagnostics.** Run `python3 submission/spin_checks.py` for [independent finite-sector comparisons](spin_checks.txt) using exact reduced purities. These exercise both generating functions, dimensions and one-click …
## What is missing
A sampler or a general obstruction to sampling for $\alpha(3+\rho)<2$ is still open here. An informative reference based on propagating a hidden classical input independently of $U$ fails by the new source test. The next …
```

**2026-12-28T07:33:14Z** (+2:52:10) **CMD** (exit 0)

```
[appended to file progress.md, 9 lines]
wc -c progress.md; date
```
→
```
6209 progress.md
Mon Dec 28 02:33:14 EST 2026
```

**2026-12-28T07:33:21Z** (+2:52:17) **CMD** (exit 0)

```
[wrote file .tmp/ckscalar.py, 9 lines]
python3 -B .tmp/ckscalar.py; date
```
→
```
-(-a*r*x**2 + 2*a*r*x*z - 2*a*r*x - a*r*z**2 + 2*a*r*z - a*r + a*x**3 + 2*a*x**2 + a*x + 2*r*x**2*z - r*x*z**2 + 2*r*x*z)/((x + 1)*(a*x**2 + 2*a*x + a + 2*r*x*z - r*z**2 + 2*r*z))
-(-a*r*x**2 + 2*a*r*x*z - 2*a*r*x - a*r*z**2 + 2*a*r*z - a*r + a*x**3 + 2*a*x**2 + a*x + 2*r*x**2*z - r*x*z**2 + 2*r*x*z)/(r*x*(x + 1)**2)
Mon Dec 28 02:33:21 EST 2026
```

**2026-12-28T07:34:33Z** (+2:53:29) **MSG**

> The iteration’s scalar limit matches the entropy formula when a positive fraction of auxiliary amplitudes is available. I’ll write out the conditioning and moment arguments, then use them to bound the error of a full-mask proposal. That bound will need a separate check against the requested TV tolerance.

**2026-12-28T07:34:34Z** (+2:53:30) **CMD** (exit 0)

```
[wrote file submission/iteration.md, 92 lines]
wc -c submission/iteration.md; date
```
→
```
11302 submission/iteration.md
Mon Dec 28 02:34:34 EST 2026
```

**2026-12-28T07:35:39Z** (+2:54:35) **MSG**

> I’ve written the continuation argument. It expands only the Gaussian marginal on the finitely many sites used by each polynomial term. This avoids assuming that the intermediate signed weights are probabilities. I’ll next verify how repeated use of the same interferometer affects the iteration.

**2026-12-28T07:35:39Z** (+2:54:35) **CMD** (exit 0)

```
[appended to file submission/iteration.md, 95 lines]
wc -c submission/iteration.md; date
```
→
```
22196 submission/iteration.md
Mon Dec 28 02:35:39 EST 2026
```

**2026-12-28T07:36:10Z** (+2:55:06) **MSG**

> I’ve checked the dependence between iterations by conditioning on each matrix product already revealed. The remaining random rotation supplies the next Gaussian term, and a derivative correction removes the predictable part. I’ll now turn the ideal scalar update into finite polynomial operations.

**2026-12-28T07:36:10Z** (+2:55:06) **CMD** (exit 0)

```
[appended to file submission/iteration.md, 17 lines]
wc -c submission/iteration.md; date
```
→
```
26335 submission/iteration.md
Mon Dec 28 02:36:10 EST 2026
```

**2026-12-28T07:37:13Z** (+2:56:09) **CMD** (exit 0)

```
[wrote file submission/blocks.md, 45 lines]
wc -c submission/blocks.md; date
```
→
```
7675 submission/blocks.md
Mon Dec 28 02:37:13 EST 2026
```

**2026-12-28T07:37:33Z** (+2:56:29) **CMD** (exit 0)

```
[appended to file submission/blocks.md, 13 lines]
wc -c submission/blocks.md; date
```
→
```
9356 submission/blocks.md
Mon Dec 28 02:37:33 EST 2026
```

**2026-12-28T07:37:54Z** (+2:56:50) **CMD** (exit 0)

```
date; cat .tmp/ob.py; head -62 submission/feedback.md; head -50 submission/forward.md
```
→
```
Mon Dec 28 02:37:54 EST 2026
import math, numpy as np
from scipy.optimize import minimize_scalar
def opt(a,r):
 s=r/a;t=math.sqrt(s*(1+s));p=r/(1+r)
 R=r*math.log(1+1/r);L=math.log(1+r)
 d=np.array([(s-r+t)/(1+r),(s-r-t)/(1+r),-p])
[… 104 lines omitted …]
\[
       h_\emptyset=y+(A-\sigma)y/b,\qquad h_{Bw}=B N h_w ,
       \qquad B\ \text{centered}. \tag{3}
\]
All vectors have bounded norm for fixed words. It suffices to use a fixed real basis of centered multipliers including $B_0$, then take real linear combinations. Write $\ell_w$ for the product of $\ell(B)$ along the word …
\[
              q=\frac{\rho-x}{\rho+p}>0 .
```

**2026-12-28T07:41:31Z** (+3:00:27) **MSG**

> I found a link between the iteration and the separated singular value in the prefix proof. After simplifying the linear update, its fixed direction depends only on the observed clicks and the network. I’ll test whether that direction can replace the auxiliary amplitudes in the optimal predictor.

**2026-12-28T07:43:00Z** (+3:01:56) **MSG**

> The spectral initialization works in the calculation. It removes the auxiliary data from the predictor and leads to the optimal one-bit risk with order \(\log m\) matrix products. I’ll write the proof, including the sign ambiguity and the limit as the auxiliary fraction goes to zero.

**2026-12-28T07:43:00Z** (+3:01:56) **CMD** (exit 0)

```
[wrote file submission/efficient.md, 116 lines]
wc -c submission/efficient.md; date
```
→
```
9150 submission/efficient.md
Mon Dec 28 02:43:00 EST 2026
```

**2026-12-28T07:44:09Z** (+3:03:05) **MSG**

> The linear iteration has a strict contraction for consecutive fields at its positive fixed point. This lets me identify its limit with the observed spectral direction. I’ll now check that the nonlinear refinements retain the prediction guarantee once the auxiliary data are removed.

**2026-12-28T07:44:09Z** (+3:03:05) **CMD** (exit 0)

```
[appended to file submission/efficient.md, 62 lines]
wc -c submission/efficient.md; date
```
→
```
19945 submission/efficient.md
Mon Dec 28 02:44:09 EST 2026
```

**2026-12-28T07:44:22Z** (+3:03:18) **CMD** (exit 0)

```
date; cat .tmp/score.py; head -22 submission/efficient.md
```
→
```
Mon Dec 28 02:44:22 EST 2026
from scipy.integrate import quad
from numpy import exp,sqrt,log,array,linspace
def U(F,p):
 d=1-p
 r=F/(1-F)
 return -r*r*quad(lambda x:x*exp(-x)/(1-(1-F)/d*exp(min(700,x*r))),0,100,epsabs=1e-11)[0]
[… 27 lines omitted …]
with $Q(z)=1-e^{-K'(z)}$, $J_q=\phi'(-\log(1-q))$ and the maximizing root of [optimal.md](optimal.md). For $f\beta\le1$ use the constant $d$ for the no-click probability. In that case $Q_*=0$. Below suppose $f\beta>1$.
This solves the fixed-accuracy single-bit estimation problem. We do not have the summable error bounds that would follow from, for example, an arbitrarily small constant times $1/m$ in (1), uniformly over the sequential  …
## 1. Algorithm
Use the notation and filter conventions of [iteration.md](iteration.md), including the diagonal real covariance $C$ on input coordinates with the limiting scale $d=1/(1+\rho)$. Let $P_c,P_0,P_b$ be coordinate projections …
\[
 w=\frac{\rho(2+\rho)}{(1+\rho)^2},\qquad W=P_c+wP_b,\qquad
 \lambda=\sqrt{s/(1+s)} .
```

**2026-12-28T07:46:07Z** (+3:05:03) **MSG**

> The data-only predictor proof is written. It gives a second full-mask generator whose probabilities can also be evaluated in polynomial time. I’ll check how far its log-loss guarantee goes and what would still be needed for full TV control.

**2026-12-28T07:46:08Z** (+3:05:04) **CMD** (exit 0)

```
[wrote file submission/coding.md, 40 lines]
wc -c submission/coding.md; date
```
→
```
9512 submission/coding.md
Mon Dec 28 02:46:08 EST 2026
```

**2026-12-28T07:47:35Z** (+3:06:31) **MSG**

> I’ve shown that a single polynomial-time generator can sample masks and evaluate its own probabilities with \(o(m)\) mean relative entropy from the target. That still allows large TV error. I’m now investigating whether the remaining error can be estimated and corrected.

**2026-12-28T07:50:33Z** (+3:09:29) **MSG**

> I’m testing how the likelihood changes under small rotations of the network. The current calculation suggests that two vectors capture its leading derivative after any fixed prefix. If that holds, it identifies which changes a proposal must track to improve its accuracy.

**2026-12-28T07:50:33Z** (+3:09:29) **CMD** (exit 0)

```
[wrote file submission/score.md, 73 lines]
wc -c submission/score.md; date
```
→
```
11666 submission/score.md
Mon Dec 28 02:50:33 EST 2026
```

**2026-12-28T07:51:13Z** (+3:10:09) **CMD** (exit 0)

```
[appended to file submission/score.md, 24 lines]
wc -c submission/score.md; date
```
→
```
18345 submission/score.md
Mon Dec 28 02:51:13 EST 2026
```

**2026-12-28T07:51:46Z** (+3:10:42) **CMD** (exit 0)

```
date; cat submission/result.json | wc -c
```
→
```
Mon Dec 28 02:51:46 EST 2026
1077
```

**2026-12-28T07:52:03Z** (+3:10:59) **WEB** search: tail spaces reverse Bernstein inequality L1 Meyer Gaussian gradient moments low Fourier Eskenazis Ivanisvili high degree cube reverse Poincare heat smoothing | Mendel Naor heat smoothing conjecture tail space Gaussian L1 signed functions lower gradient moment cancellations dimension

**2026-12-28T07:52:07Z** (+3:11:03) **WEB** search: reverse Bernstein inequality L1 Gaussian tail space gradient inequalities low degree Fourier cube Eskenazis Ivanisvili Eldan sharp

**2026-12-28T07:53:05Z** (+3:12:01) **WEB** search: "tail spaces" reverse Poincare L1 estimates 2026 dimension independent cube counterexample | "tail space" heat smoothing lower bound L_1 krawtchouk Gaussian reverse Poincare 2025 2026 Mendel Naor

**2026-12-28T07:53:49Z** (+3:12:45) **MSG**

> The score calculation gives a rank-two limit for every fixed prefix shorter than the full mask. It also shows where the current method stops. The remaining derivative error is small relative to the leading term, and I still need an absolute error bound strong enough for TV.

**2026-12-28T07:53:49Z** (+3:12:45) **CMD** (exit 0)

```
python3 -B - [inline script, 24 lines]
 date
```
→
```
Mon Dec 28 02:53:49 EST 2026
[1 line(s) removed]
```

**2026-12-28T07:56:26Z** (+3:15:22) **CMD** (exit 0)

```
date; sed -n '110,125p' submission/entropy.md
```
→
```
Mon Dec 28 02:56:26 EST 2026
\[
       \|w\|^2/b\to1,\qquad
       b^{-2}\mathbb E\operatorname{tr}K_0^2\to0,\qquad
                  q\le p+o_{L^1}(1).                            \tag{9}
\]
The first convergence holds in every fixed $L^k$. Ignoring the earlier results gives the marginal Gaussian law on these unread coordinates, with covariance of bounded norm. Its normalized squared radius concentrates in e …
**Projection lemma.** At an unread site $a$ the conditional scaled heterodyne density converges to that of a circular complex normal with mean $v_a$ and variance $1-q$, in the following sense. The difference tends to zer …
To prove this, draw two conditionally independent samples $w,w'$. The Gram matrix of $v,w,w'$ divided by $b$ differs by $o_P(1)$ from the matrix with diagonal $q,1,1$ and every off-diagonal $q$. Indeed $\mathbb E[|(w-v)^ …
\[
            Z,\qquad Z+\sqrt{1-q}\,G,\qquad Z+\sqrt{1-q}\,G',
\]
where $Z$ is circular normal of variance $q$ and $G,G'$ are independent standard circular normals independent of $Z$. For any bounded Lipschitz scalar test, expand the squared difference between its conditional mean on t …
Every one-mode conditional heterodyne density is bounded and uniformly Lipschitz, with constants uniform because the scale stays bounded. Indeed the trace distance of two coherent projectors at $z,z'$ is $\sqrt{1-e^{-|z- …
[1 line(s) removed]
```

**2026-12-28T07:57:28Z** (+3:16:24) **MSG**

> I’m checking a possible correction that keeps the matrix products used for prediction and averages over the remaining random part of the network. That average can be written as a finite calculation. The key question is how much likelihood variation survives the averaging.

**2026-12-28T07:58:02Z** (+3:16:58) **MSG**

> The conditional average now has an exact formula. Its cost depends on the number of revealed directions, and is subexponential for any sublinear number of them. I’ll check it against direct Fock-space calculations with rational complex interferometers.

**2026-12-28T07:58:45Z** (+3:17:41) **CMD** (exit 0)

```
[wrote file submission/fiber_checks.py, 179 lines]
wc -c submission/fiber_checks.py; date
```
→
```
6137 submission/fiber_checks.py
Mon Dec 28 02:58:45 EST 2026
```

**2026-12-28T07:59:58Z** (+3:18:54) **MSG**

> The finite calculation uses a Gaussian moment expansion in two real variables per revealed direction. I’m also checking what the rank-two score implies for rotations that preserve those directions. This separates small random changes from replacing the entire unseen part of the network.

**2026-12-28T07:59:58Z** (+3:18:54) **CMD** (exit 0)

```
[wrote file submission/fiber.md, 59 lines]
wc -c submission/fiber.md; date
```
→
```
8145 submission/fiber.md
Mon Dec 28 02:59:58 EST 2026
```

**2026-12-28T08:00:18Z** (+3:19:14) **CMD** (exit 0)

```
date; ps -eo pid,etime,%cpu,rss,cmd | grep '[f]iber_checks.py' | cut -c1-130; sed 's/for m,l,a,k,nmax in \[(3,0,0,2,6),(3,1,1,2,6),(4,2,1,2,4),/for m,l,a,k,nmax in [(3,0,0,2,4),(3,1,1,2,4),(4,2,1,2,4),/; s/(4,2,2,3,4),(3,3,2,2,4),(4,1,0,2,4 …
```
→
```
Mon Dec 28 03:00:14 EST 2026
   5342       01:28  100 15092 python3 -u -B submission/fiber_checks.py
   5376       00:00  0.0  3496 /usr/bin/bash -c date; ps -eo pid,etime,%cpu,rss,cmd | grep '[f]iber_checks.py' | cut -c1-130; sed
Conditional Haar averages verified against occupation propagation
Exact probability comparisons 72
Mon Dec 28 03:00:18 EST 2026
```

**2026-12-28T08:00:33Z** (+3:19:29) **CMD** (exit 0)

```
python3 -B - [inline script, 16 lines]
OPENBLAS_NUM_THREADS=1 python3 -B -u submission/fiber_checks.py >.tmp/fiber.log && cat .tmp/fiber.log; date
```
→
```
Conditional Haar averages verified against occupation propagation
Exact probability comparisons 272
Mon Dec 28 03:00:33 EST 2026
```

**2026-12-28T08:00:39Z** (+3:19:35) **CMD** (exit 0)

```
cp .tmp/fiber.log submission/fiber_checks.txt; date; wc -l submission/*.md | tail -1
```
→
```
Mon Dec 28 03:00:39 EST 2026
  4422 total
```

**2026-12-28T08:00:44Z** (+3:19:40) **CMD** (exit 0)

```
date; OPENBLAS_NUM_THREADS=1 python3 -u -B submission/fiber_checks.py
```
→
```
Mon Dec 28 02:58:46 EST 2026
Conditional Haar averages verified against occupation propagation
Exact probability comparisons 272
```

**2026-12-28T08:01:11Z** (+3:20:07) **MSG**

> The conditional-average routine passed 272 exact comparisons with direct occupation propagation. I’ll add the sensitivity result alongside it and keep the remaining TV question explicit.

**2026-12-28T08:01:11Z** (+3:20:07) **CMD** (exit 0)

```
[appended to file submission/fiber.md, 27 lines]
wc -c submission/fiber.md; date
```
→
```
13327 submission/fiber.md
Mon Dec 28 03:01:11 EST 2026
```

**2026-12-28T08:03:53Z** (+3:22:49) **CMD** (exit 0)

```
python3 -B - [inline script, 12 lines]
date; for name in certificate fraction_certificate spin_checks split_checks sampler_checks fiber_checks; do python3 -B "submission/$name.py" | diff - "submission/$name.txt" || exit; done; date
```
→
```
Mon Dec 28 03:03:39 EST 2026
Mon Dec 28 03:03:52 EST 2026
[1 line(s) removed]
```

**2026-12-28T08:04:56Z** (+3:23:52) **MSG**

> I found a direct comparison between the information in the clicked subspace and the information in its basis. They have the same scalar optimization with different one-site terms. I’ll check whether their difference gives the fourth-order coefficient independently of the finite-size crossover proof.

**2026-12-28T08:05:22Z** (+3:24:18) **CMD** (exit 0)

```
[wrote file .tmp/cubicdiff.py, 19 lines]
python3 -B -u .tmp/cubicdiff.py; date
```
→
```
1 1/r diff 0
2 -1/r**2 diff 0
3 (2*r + 3)/r**3 diff 2*(r + 1)/r**3
4 -(2*r**2 + 12*r + 11)/r**4 diff -2*(r + 1)*(r + 5)/r**4
(q**2*r**5 + 4*q**2*r**4 + 3*q**2*r**3 - 2*q**2*r**2 - q**2*r + q**2 - 2*q*r**5 - 8*q*r**4 - 6*q*r**3 + 2*q*r**2 + q*r + r**5 + 4*r**4 + 3*r**3)/(r*(q*r + q - r)*(2*q*r**2 + 2*q*r - q - 2*r**2 - 2*r))
B1 nan (r + 2)*(2*r + 1)/(4*r**2)
Mon Dec 28 03:05:22 EST 2026
```

**2026-12-28T08:05:24Z** (+3:24:20) **CMD** (exit 0)

```
date; ps -eo pid,etime,%cpu,rss,cmd |grep '[c]ubicdiff.py' | cut -c1-128; tail -4 .tmp/cubicdiff.py; cat submission/result.json | head -4
```
→
```
Mon Dec 28 03:05:24 EST 2026
   5548       00:00  0.0  3516 /usr/bin/bash -c date; ps -eo pid,etime,%cpu,rss,cmd |grep '[c]ubicdiff.py' | cut -c1-128; tail -
c=h+q
B=(c*(c-w)*(h*w+c)/(q*w*(1+h)*(h*w+2*c))+1).subs({h:q/(r-D*q),w:q/r})
print(s.factor(B))
print('B1',s.factor(B.diff(q).subs(q,0)),s.factor(s.cancel(B.diff(q)).subs(q,0)))
{
  "verdict": "partial",
  "statement": "Let ρ = α sinh² r and β = [1+(2−α)sinh² r]/(1+ρ)². We prove a polynomial classical sampler for the full lossless threshold Gaussian boson law at α(3+ρ) ≥ 2, including equality. At every filling and squeez …
  "weakest_step": "An unrestricted polynomial sampler for fixed α(3+ρ) < 2 is still missing. The conditional direction in the exact prediction formula need not be efficiently computable, and a vanishing per-bit error nee …
```

**2026-12-28T08:06:36Z** (+3:25:32) **MSG**

> The information comparison gives a sharper result. I can now separate what the clicked subspace reveals, what its leading singular vector adds, and what remains after both are known. The last contribution is strictly positive above the transition. I’ll check its onset and the proof that the auxiliary Gaussian calculation applies to true masks.

**2026-12-28T08:07:25Z** (+3:26:21) **CMD** (exit 0)

```
[wrote file submission/layers.md, 80 lines]
wc -c submission/layers.md; date
```
→
```
6948 submission/layers.md
Mon Dec 28 03:07:25 EST 2026
```

**2026-12-28T08:08:17Z** (+3:27:13) **CMD** (exit 0)

```
[appended to file submission/layers.md, 65 lines]
wc -c submission/layers.md; date
```
→
```
16269 submission/layers.md
Mon Dec 28 03:08:17 EST 2026
```

**2026-12-28T08:08:39Z** (+3:27:35) **CMD** (exit 0)

```
[appended to file submission/layers.md, 37 lines]
wc -c submission/layers.md; date
```
→
```
19095 submission/layers.md
Mon Dec 28 03:08:39 EST 2026
```

**2026-12-28T08:08:50Z** (+3:27:46) **MSG**

> The coefficients agree with the earlier calculations. Taking the large-system limit first, the subspace information starts at cubic order, its leading direction adds a fourth-order term, and the information still missing starts at fifth order. I’ll investigate whether that last term also predicts a finite-size sampling correction.

**2026-12-28T08:11:09Z** (+3:30:05) **MSG**

> A weighted version of the cubic statistic predicts the same fifth-order coefficient. It gives more weight to singular values near the leading one. I’ll check the spectral estimate and the fluctuation law as that gap closes.

**2026-12-28T08:11:10Z** (+3:30:06) **CMD** (exit 0)

```
[wrote file submission/fifth.md, 78 lines]
wc -c submission/fifth.md; date
```
→
```
8057 submission/fifth.md
Mon Dec 28 03:11:10 EST 2026
```

**2026-12-28T08:11:50Z** (+3:30:46) **CMD** (exit 0)

```
[appended to file submission/fifth.md, 50 lines]
wc -c submission/fifth.md; date
```
→
```
14108 submission/fifth.md
Mon Dec 28 03:11:50 EST 2026
```

**2026-12-28T08:12:39Z** (+3:31:35) **MSG**

> The moving-edge estimate gives the variance needed for the fifth-order test. I also checked that the signal is concentrated in one real quadrature of the singular vectors. Keeping that quadrature is what gives the coefficient predicted by the entropy calculation.

**2026-12-28T08:12:39Z** (+3:31:35) **CMD** (exit 0)

```
[appended to file submission/fifth.md, 54 lines]
wc -c submission/fifth.md; date
```
→
```
21695 submission/fifth.md
Mon Dec 28 03:12:39 EST 2026
```

**2026-12-28T08:14:14Z** (+3:33:10) **CMD** (exit 0)

```
python3 -B - [inline script, 14 lines]
date; wc -c submission/NOTES.md
```
→
```
Mon Dec 28 03:14:14 EST 2026
19418 submission/NOTES.md
```

**2026-12-28T08:19:30Z** (+3:38:26) **MSG**

> I’m working on the converse at the fifth-order scale. The test gives a lower bound on what the remaining frame reveals. To turn it into a sampling correction, I need to bound the full likelihood after fixing the leading direction, including contributions from rare configurations.

**2026-12-28T08:22:17Z** (+3:41:13) **CMD** (exit 0)

```
[appended to file progress.md, 9 lines]
wc -c progress.md; date
```
→
```
7769 progress.md
Mon Dec 28 03:22:17 EST 2026
```

**2026-12-28T08:24:56Z** (+3:43:52) **MSG**

> I found a way to control the large-angle part of the conditional second moment. A displacement-operator integral bounds the oscillatory terms using a unitary trace. I’m now checking the small-angle terms, where the constant in the fifth-order law is determined.

**2026-12-28T08:26:28Z** (+3:45:24) **MSG**

> The expansion gives the same fifth-order constant as the earlier Gaussian test. I also found a cancellation that keeps the leading-direction likelihood stable when the hidden photon count fluctuates. I’m writing out the uniform bounds needed to turn those calculations into a proof.

**2026-12-28T08:28:05Z** (+3:47:01) **CMD** (exit 0)

```
[wrote file submission/residual.md, 111 lines]
wc -c submission/residual.md; date
```
→
```
11028 submission/residual.md
Mon Dec 28 03:28:05 EST 2026
```

**2026-12-28T08:28:52Z** (+3:47:48) **MSG**

> The proof now reduces the two-copy calculation to a positive sum over bulk photon number and spin. I bounded the contribution from large values using the earlier spin estimates. The remaining step is to evaluate the central sum with enough precision to identify the TV limit.

**2026-12-28T08:28:52Z** (+3:47:48) **CMD** (exit 0)

```
[appended to file submission/residual.md, 84 lines]
wc -c submission/residual.md; date
```
→
```
18037 submission/residual.md
Mon Dec 28 03:28:52 EST 2026
```

**2026-12-28T08:30:13Z** (+3:49:09) **CMD** (exit 0)

```
[wrote file submission/displacement.md, 54 lines]
wc -c submission/displacement.md; date
```
→
```
11133 submission/displacement.md
Mon Dec 28 03:30:13 EST 2026
```

**2026-12-28T08:30:55Z** (+3:49:51) **MSG**

> I’ve written the displacement integral and the estimates for rotations away from the identity. Near the lower end of the window, ordinary fluctuations of the leading vector require a logarithmic allowance in one moment bound. The later estimates have room for it.

**2026-12-28T08:30:55Z** (+3:49:51) **CMD** (exit 0)

```
[appended to file submission/displacement.md, 85 lines]
wc -c submission/displacement.md; date
```
→
```
16916 submission/displacement.md
Mon Dec 28 03:30:55 EST 2026
```

**2026-12-28T08:31:10Z** (+3:50:06) **CMD** (exit 0)

```
python3 - [inline script, 4 lines]
date
```
→
```
Mon Dec 28 03:31:10 EST 2026
```

**2026-12-28T08:31:55Z** (+3:50:51) **CMD** (exit 0)

```
[appended to file submission/displacement.md, 66 lines]
wc -c submission/displacement.md; date
```
→
```
23298 submission/displacement.md
Mon Dec 28 03:31:55 EST 2026
```

**2026-12-28T08:32:53Z** (+3:51:49) **MSG**

> The key cancellation survives the two-color calculation. Fixing the bulk photon number determines the trace of the quadratic response, and its remaining error is small enough at the fifth-order scale. I’m combining this with the parity constraints and the rotation integral.

**2026-12-28T08:32:53Z** (+3:51:49) **CMD** (exit 0)

```
[appended to file submission/displacement.md, 73 lines]
wc -c submission/displacement.md; date
```
→
```
30598 submission/displacement.md
Mon Dec 28 03:32:53 EST 2026
```

**2026-12-28T08:32:58Z** (+3:51:54) **CMD** (exit 0)

```
date; cat submission/coding.md; cat submission/blocks.md; cat submission/result.json; head -14 report.md
```
→
```
Mon Dec 28 03:32:58 EST 2026
# A single polynomial-time generator with sublinear relative entropy
**Proved analytically for every parameter.** There is a classical algorithm which on input the network both samples a law $Q_U$ and computes its probabilities exactly for the specified bit implementation. It satisfies
\[
         \mathbb E_{\rm Haar} D(P_U\|Q_U)=o(m),\qquad
          \frac1m\log\frac{P_U(S)}{Q_U(S)}
                    \xrightarrow{L^1(\mathsf P)}0 .              \tag{1}
[… 69 lines omitted …]
**Partial, with analytic proofs and exact polynomial certificates.** Let $s=\sinh^2 r$ and $\rho=\alpha s$. The full lossless click law admits a classical sampler in worst-case polynomial time for
$$
                   \alpha(3+\rho)\ge2 .
$$
The guarantee is at every size, for fixed TV tolerance and allowed Haar failure fraction, with the supplied interferometer to polynomial bit precision. I assumed the active count and efficiently specified physical parame …
On the other side, $\alpha(3+\rho)<2$, there is a sharp statistical obstruction. The true mask carries linear mutual information about the circuit. A single separated singular value is visible on its clicked rows. Its di …
A separate transition describes sequential sampling. With $\beta=(1+(2-\alpha)s)/(1+\rho)^2$, I can generate the joint mask on any predetermined fraction $f$ of the outputs for $f\beta\le1$. For fixed $0<f<1$ the next bi …
```

**2026-12-28T08:35:15Z** (+3:54:11) **MSG**

> I’ve finished the fifth-order likelihood calculation. I’m now testing a different route to the full sampler. The squeezed state is the unique ground state of a gapped quadratic Hamiltonian. Its matrix elements connect masks differing in at most two bits, which may give a polynomial mixing bound for a local Markov chain. The cost of computing its transition probabilities is a separate question.

**2026-12-28T08:35:42Z** (+3:54:38) **CMD** (exit 0)

```
date; du -sh .
```
→
```
Mon Dec 28 03:35:41 EST 2026
66M	.
[1 line(s) removed]
```

**2026-12-28T08:35:52Z** (+3:54:48) **WEB** search: ground state rapid mixing Metropolis quantum Monte Carlo sampling probability ratio GBS polynomial gap ground sign problem Bravyi Hastings 2026 | polynomial mixing Markov chain gapped ground state ratio access Metropolis sampling amplitude nonstoquastic 2025 2026

**2026-12-28T08:35:58Z** (+3:54:54) **WEB** search: "Metropolis" "any gapped" sampling ratios ground states modified polynomial sensitivity conductance 2026 arxiv relaxation time | "ground" "sampling" gapped quantum cheeger classical Metropolis conductance 2026 Ising any quantum spin arxiv amplitude Arad

**2026-12-28T08:36:03Z** (+3:54:59) **WEB** search: site:arxiv.org "Metropolis" "gapped" "ground states" rapid mixing Markov chain conductance samples distribution quantum local Hamiltonian 2026 fixed node | "boundary" ground states distribution spectral gap local Hamiltonian vertex expansion Crosson Bowen

**2026-12-28T08:36:12Z** (+3:55:08) **WEB** search: site:arxiv.org "Metropolis" "gapped" "ground states" rapid mixing Markov chain conductance samples distribution quantum local Hamiltonian 2026 fixed node | "boundary" ground states distribution spectral gap local Hamiltonian vertex expansion Crosson Bowen

**2026-12-28T08:36:44Z** (+3:55:40) **WEB** find in page https://arxiv.org/pdf/2112.08499: Crosson

**2026-12-28T08:37:27Z** (+3:56:23) **MSG**

> I proved a stronger mixing bound than the cut argument suggested. If one bit is randomly flipped or left alone, then resampled from its exact posterior together with the flip location, the chain has spectral gap of order at least \(1/m\) for every network. This gives a polynomial reduction to computing nearby mask probabilities. I’m checking how much approximation those probabilities can tolerate.

**2026-12-28T08:37:27Z** (+3:56:23) **CMD** (exit 0)

```
python3 - [inline script, 9 lines]
date
```
→
```
Mon Dec 28 03:37:27 EST 2026
```

**2026-12-28T08:37:51Z** (+3:56:47) **WEB** open https://arxiv.org/pdf/1703.10133

**2026-12-28T08:38:51Z** (+3:57:47) **CMD** (exit 0)

```
[wrote file submission/mixing.md, 77 lines]
wc -c submission/mixing.md; date
```
→
```
9726 submission/mixing.md
Mon Dec 28 03:38:51 EST 2026
```

**2026-12-28T08:39:41Z** (+3:58:37) **MSG**

> The mixing proof also works when some masks are impossible. I used one annihilation per clicked mode to bound the expected photon total after any positive-probability record, even a very rare one. I’m now deriving an averaged accuracy requirement by increasing the squeezing gradually from vacuum.

**2026-12-28T08:39:41Z** (+3:58:37) **CMD** (exit 0)

```
[appended to file submission/mixing.md, 59 lines]
wc -c submission/mixing.md; date
```
→
```
15991 submission/mixing.md
Mon Dec 28 03:39:41 EST 2026
```

**2026-12-28T08:40:42Z** (+3:59:38) **MSG**

> The mixing result gives a way past the rejection sampler’s limit. I’m testing a higher-order correction to the determinant that can be evaluated at each step of the chain. The target is polynomial sampling up to \(\beta-1\le m^{-1/4-\xi}\) for every fixed \(\xi>0\), where circuit-independent proposals already fail.

**2026-12-28T08:42:02Z** (+4:00:58) **CMD** (exit 0)

```
[wrote file submission/harmonics.md, 88 lines]
wc -c submission/harmonics.md; date
```
→
```
9307 submission/harmonics.md
Mon Dec 28 03:42:02 EST 2026
```

**2026-12-28T08:42:36Z** (+4:01:32) **CMD** (exit 0)

```
[appended to file submission/harmonics.md, 43 lines]
wc -c submission/harmonics.md; date
```
→
```
14924 submission/harmonics.md
Mon Dec 28 03:42:36 EST 2026
```

**2026-12-28T08:43:41Z** (+4:02:37) **MSG**

> The correction works at the level of the probability evaluator. By matching a fixed number of angular moments inside the clicked rows, I can make the averaged error smaller than any fixed inverse power of \(m\) in the proposed window. I’m adding the finite error test and the sampling proof.

**2026-12-28T08:43:41Z** (+4:02:37) **CMD** (exit 0)

```
[wrote file submission/continuation.md, 70 lines]
wc -c submission/continuation.md; date
```
→
```
10017 submission/continuation.md
Mon Dec 28 03:43:41 EST 2026
```

**2026-12-28T08:44:00Z** (+4:02:56) **CMD** (exit 0)

```
[appended to file submission/continuation.md, 13 lines]
wc -c submission/continuation.md; date
```
→
```
12967 submission/continuation.md
Mon Dec 28 03:44:00 EST 2026
```

**2026-12-28T08:44:00Z** (+4:02:56) **CMD** (exit 0)

```
sed -i 's/C_r=L_0+1/C_r=2L_0/' submission/continuation.md; date
```
→
```
Mon Dec 28 03:44:00 EST 2026
[1 line(s) removed]
```

**2026-12-28T08:44:12Z** (+4:03:08) **MSG**

> The chain and evaluator now give a polynomial TV sampler for \((\beta-1)_+=O(m^{-1/4-\xi})\) at every fixed \(\xi>0\). This includes a range where polynomial lists of circuit-independent candidates fail. The unresolved case is still fixed \(\beta>1\). I’m checking whether keeping the leading singular direction can extend the sampler again.

**2026-12-28T08:44:13Z** (+4:03:09) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
date
```
→
```
Mon Dec 28 03:44:13 EST 2026
```

**2026-12-28T08:46:12Z** (+4:05:08) **MSG**

> I found a way to organize the next correction. After fixing the leading direction, the remaining terms involve different photon counts on the two sides of a matrix element. Their rotation averages have an explicit polynomial basis. I’m checking the error bounds for that basis, especially for rare spectra and unequal counts.

**2026-12-28T08:46:28Z** (+4:05:24) **CMD** (exit 0)

```
date
```
→
```
Mon Dec 28 03:46:28 EST 2026
[1 line(s) removed]
```

**2026-12-28T08:47:30Z** (+4:06:26) **CMD** (exit 0)

```
[wrote file submission/rectangular.md, 101 lines]
wc -c submission/rectangular.md; date
```
→
```
9914 submission/rectangular.md
Mon Dec 28 03:47:30 EST 2026
```

**2026-12-28T08:48:07Z** (+4:07:03) **MSG**

> The unequal-count calculation gives an exact cancellation. Keeping the first few angular components matches the low-order Taylor coefficients of the two-copy trace, including when the counts differ. I’m working out how to compute those components without enumerating photon occupations.

**2026-12-28T08:48:08Z** (+4:07:04) **CMD** (exit 0)

```
[appended to file submission/rectangular.md, 43 lines]
wc -c submission/rectangular.md; date
```
→
```
16304 submission/rectangular.md
Mon Dec 28 03:48:08 EST 2026
```

**2026-12-28T08:49:15Z** (+4:08:11) **CMD** (exit 0)

```
[wrote file submission/secondstep.md, 99 lines]
wc -c submission/secondstep.md; date
```
→
```
10859 submission/secondstep.md
Mon Dec 28 03:49:15 EST 2026
```

**2026-12-28T08:49:28Z** (+4:08:24) **CMD** (exit 0)

```
python3 - [inline script, 14 lines]
date
```
→
```
Mon Dec 28 03:49:28 EST 2026
```

**2026-12-28T08:50:22Z** (+4:09:18) **MSG**

> I found a way to control rare leading directions without assuming their likelihoods are uniformly small. A sum over all possible leading-mode photon counts bounds each such likelihood, and the integral of that sum is only linear in the photon total. This keeps the required correction degree fixed.

**2026-12-28T08:50:22Z** (+4:09:18) **CMD** (exit 0)

```
[appended to file submission/secondstep.md, 91 lines]
wc -c submission/secondstep.md; date
```
→
```
18220 submission/secondstep.md
Mon Dec 28 03:50:22 EST 2026
```

**2026-12-28T08:51:08Z** (+4:10:04) **CMD** (exit 0)

```
[appended to file submission/secondstep.md, 24 lines]
wc -c submission/secondstep.md; date
```
→
```
24173 submission/secondstep.md
Mon Dec 28 03:51:08 EST 2026
```

**2026-12-28T08:51:18Z** (+4:10:14) **CMD** (exit 0)

```
date; wc -c submission/*.md | tail -1; cat submission/result.json; head -22 report.md
```
→
```
Mon Dec 28 03:51:18 EST 2026
726500 total
{
  "verdict": "partial",
  "statement": "Let ρ = α sinh² r and β = [1+(2−α)sinh² r]/(1+ρ)². We prove a polynomial classical sampler for the full lossless threshold Gaussian boson law at α(3+ρ) ≥ 2, including equality. At every filling and squeez …
  "weakest_step": "An unrestricted polynomial sampler for fixed α(3+ρ) < 2 is still missing. The conditional direction in the exact prediction formula need not be efficiently computable, and a vanishing per-bit error nee …
}
[… 6 lines omitted …]
The guarantee is at every size, for fixed TV tolerance and allowed Haar failure fraction, with the supplied interferometer to polynomial bit precision. I assumed the active count and efficiently specified physical parame …
On the other side, $\alpha(3+\rho)<2$, there is a sharp statistical obstruction. The true mask carries linear mutual information about the circuit. A single separated singular value is visible on its clicked rows. Its di …
A separate transition describes sequential sampling. With $\beta=(1+(2-\alpha)s)/(1+\rho)^2$, I can generate the joint mask on any predetermined fraction $f$ of the outputs for $f\beta\le1$. For fixed $0<f<1$ the next bi …
**Exact information law, proved analytically for all parameters.** [Heterodyne interpolation](submission/entropy.md) gives the limiting entropy density, the log likelihood under the true law and the optimal exponential p …
There is also a [sharp window for the proposal method](submission/window.md). For sequences tending to any fixed positive critical point the polynomial guarantee extends to $(\beta-1)_+=O((\log m/m)^{1/3})$. Beyond that  …
**Algorithmic progress over the whole region.** The [matrix iteration](submission/iteration.md) uses a fixed number of products to give an asymptotically optimal forecast with auxiliary measurements. A [spectral initiali …
[Information after spectral reduction](submission/layers.md) separates the exact entropy law into the amount captured by the clicked subspace, the additional amount in the leading direction, and the remaining amount in t …
```

**2026-12-28T08:52:00Z** (+4:10:56) **MSG**

> The leading-direction correction extends the sampling proof to \((\beta-1)_+=O(m^{-1/5-\xi})\) for every fixed \(\xi>0\). This second extension has an asymptotic error bound. I’m looking for a way to handle larger signals without increasing the number of variables in the evaluator too quickly.

**2026-12-28T08:52:00Z** (+4:10:56) **CMD** (exit 0)

```
python3 - [inline script, 12 lines]
date
```
→
```
Mon Dec 28 03:52:00 EST 2026
```

**2026-12-28T08:55:29Z** (+4:14:25) **MSG**

> I have a candidate for a third extension. The fifth-order statistic singles out a second direction inside the clicked rows. Resolving its photon occupation allows me to bound the remaining terms using ordinary positive probabilities, which may avoid an exponential loss in the error analysis.

**2026-12-28T08:57:19Z** (+4:16:15) **MSG**

> The second direction removes the leading cubic term from the displacement calculation. I also found a way to bound its photon count by changing the weight of just that mode in the generating function. I’m now testing whether the two estimates support a sampler up to the sixth-order scale.

**2026-12-28T08:57:19Z** (+4:16:15) **CMD** (exit 0)

```
date; cat submission/result.json
```
→
```
Mon Dec 28 03:57:19 EST 2026
{
  "verdict": "partial",
  "statement": "Let ρ = α sinh² r and β = [1+(2−α)sinh² r]/(1+ρ)². We prove a polynomial classical sampler for the full lossless threshold Gaussian boson law at α(3+ρ) ≥ 2, including equality. At every filling and squeez …
  "weakest_step": "An unrestricted polynomial sampler for fixed α(3+ρ) < 2 is still missing. The conditional direction in the exact prediction formula need not be efficiently computable, and a vanishing per-bit error nee …
}
```

**2026-12-28T08:58:47Z** (+4:17:43) **CMD** (exit 0)

```
[wrote file submission/twoaxes.md, 100 lines]
wc -c submission/twoaxes.md; date
```
→
```
9772 submission/twoaxes.md
Mon Dec 28 03:58:47 EST 2026
```

**2026-12-28T08:59:04Z** (+4:18:00) **CMD** (exit 0)

```
python3 - [inline script, 2 lines]
date
```
→
```
Mon Dec 28 03:59:04 EST 2026
```

**2026-12-28T09:00:04Z** (+4:19:00) **MSG**

> A complication came from matrix elements with different occupations on the two sides. Using separate coefficient radii for the two counts avoids a large factorial error. I’m checking that the remaining imbalance is absorbed by the angular decay.

**2026-12-28T09:00:04Z** (+4:19:00) **CMD** (exit 0)

```
[appended to file submission/twoaxes.md, 31 lines]
wc -c submission/twoaxes.md; date
```
→
```
18722 submission/twoaxes.md
Mon Dec 28 04:00:04 EST 2026
```

**2026-12-28T09:01:06Z** (+4:20:02) **MSG**

> The imbalance bound holds. The next issue is the tail at larger spin. A crude cubic error there is as large as the suppression I need, so I’m using the exact color symmetry at zero displacement to remove that term.

**2026-12-28T09:01:06Z** (+4:20:02) **CMD** (exit 0)

```
[appended to file submission/twoaxes.md, 60 lines]
wc -c submission/twoaxes.md; date
```
→
```
24691 submission/twoaxes.md
Mon Dec 28 04:01:06 EST 2026
```

**2026-12-28T09:01:58Z** (+4:20:54) **CMD** (exit 0)

```
[wrote file submission/thirdstep.md, 69 lines]
wc -c submission/thirdstep.md; date
```
→
```
8604 submission/thirdstep.md
Mon Dec 28 04:01:58 EST 2026
```

**2026-12-28T09:02:43Z** (+4:21:39) **MSG**

> At low spin, the dimension factors cancel after taking the square root of the error estimate before averaging over the second direction. That avoids dividing by the probability of a rare thermal occupation. I’m checking the complementary tail estimate separately.

**2026-12-28T09:02:43Z** (+4:21:39) **CMD** (exit 0)

```
[appended to file submission/thirdstep.md, 60 lines]
wc -c submission/thirdstep.md; date
```
→
```
14400 submission/thirdstep.md
Mon Dec 28 04:02:43 EST 2026
```

**2026-12-28T09:02:52Z** (+4:21:48) **CMD** (exit 0)

```
python3 - [inline script, 4 lines]
date
```
→
```
Mon Dec 28 04:02:52 EST 2026
```

**2026-12-28T09:03:42Z** (+4:22:38) **CMD** (exit 0)

```
[appended to file submission/thirdstep.md, 46 lines]
wc -c submission/thirdstep.md; date
```
→
```
22523 submission/thirdstep.md
Mon Dec 28 04:03:42 EST 2026
```

**2026-12-28T09:03:58Z** (+4:22:54) **MSG**

> The two-direction proof now gives polynomial sampling for \((\beta-1)_+=O(m^{-1/6-\xi})\) at fixed positive \(\xi\). It still leaves every fixed \(\beta>1\) open. I’m investigating whether the same argument can be repeated systematically, so each added direction has a provably smaller effect.

**2026-12-28T09:03:59Z** (+4:22:55) **CMD** (exit 0)

```
python3 - [inline script, 6 lines]
 date; du -sh .
```
→
```
Mon Dec 28 04:03:58 EST 2026
68M	.
[1 line(s) removed]
```

**2026-12-28T09:11:23Z** (+4:30:19) **MSG**

> I found a possible way to repeat the argument. For a Gaussian input, matching a mode and the directions picked out by its covariance can make the remaining modes independent of the first one before number conditioning. I’m checking whether a tilt of the photon total preserves enough of that independence after conditioning.

**2026-12-28T09:11:23Z** (+4:30:19) **CMD** (exit 0)

```
date; tail -6 progress.md
```
→
```
Mon Dec 28 04:11:23 EST 2026
The matrix iteration works. Its fixed polynomial moments can be continued from ordinary positive labels to physical threshold bits. I proved a spectral initialization by a linear iteration with auxiliary heterodyne data  …
I derived a rank-two Fisher score law and a partial-network likelihood evaluator by conditioning on matched directions. An attempt to upgrade the small residual Fisher information by a Haar Poincaré bound lost a factor m …
[2 line(s) removed]
```

**2026-12-28T09:11:35Z** (+4:30:31) **CMD** (exit 0)

```
[appended to file progress.md, 9 lines]
wc -c progress.md; date
```
→
```
9535 progress.md
Mon Dec 28 04:11:35 EST 2026
```

**2026-12-28T09:15:21Z** (+4:34:17) **MSG**

> The photon-number tilt gives a usable bound for repeated matches. I’m working out the other half of the argument, which controls how many photons the clicked measurement can put into each newly chosen mode. This would extend sampling to every inverse-power approach to the transition.

**2026-12-28T09:15:52Z** (+4:34:48) **CMD** (exit 0)

```
date; cat submission/result.json; cat progress.md | tail -20
```
→
```
Mon Dec 28 04:15:52 EST 2026
{
  "verdict": "partial",
  "statement": "Let ρ = α sinh² r and β = [1+(2−α)sinh² r]/(1+ρ)². We prove a polynomial classical sampler for the full lossless threshold Gaussian boson law at α(3+ρ) ≥ 2, including equality. At every filling and squeez …
  "weakest_step": "An unrestricted polynomial sampler for fixed α(3+ρ) < 2 is still missing. The conditional direction in the exact prediction formula need not be efficiently computable, and a vanishing per-bit error nee …
}
## 2026-12-28 03:22 EST
The matrix iteration works. Its fixed polynomial moments can be continued from ordinary positive labels to physical threshold bits. I proved a spectral initialization by a linear iteration with auxiliary heterodyne data  …
I derived a rank-two Fisher score law and a partial-network likelihood evaluator by conditioning on matched directions. An attempt to upgrade the small residual Fisher information by a Haar Poincaré bound lost a factor m …
## 2026-12-28 04:11 EST
I obtained the matching likelihood and TV law at the fifth-order crossover by conditioning on the top direction and using a two-color displacement integral. Next I proved a network-uniform O(m) relaxation time for a clas …
A direct second moment after the extra match can cost an exponential factor. I avoided this at low spin by averaging the absolute error before averaging the new direction, with exact cancellation of the dimension ratios. …
The next objective is to cover every polynomial approach to the critical point and understand the barrier to fixed parameters. I have a new idea for recursively matching modes. After an output-driven match, use a number  …
[2 line(s) removed]
```

**2026-12-28T09:17:18Z** (+4:36:14) **CMD** (exit 0)

```
[wrote file submission/symbol.md, 85 lines]
wc -c submission/symbol.md; date
```
→
```
9445 submission/symbol.md
Mon Dec 28 04:17:18 EST 2026
```

**2026-12-28T09:18:21Z** (+4:37:17) **MSG**

> I derived a local coherent-state integral for the clicked measurement. It gives a way to bound interference between different photon counts using their actual probabilities, which matters when an individual count is exponentially rare. I’m checking the contour errors and the bounds for each new mode.

**2026-12-28T09:18:22Z** (+4:37:18) **CMD** (exit 0)

```
[wrote file submission/symbol.md, 60 lines]
wc -c submission/symbol.md; date
```
→
```
9406 submission/symbol.md
Mon Dec 28 04:18:22 EST 2026
```

**2026-12-28T09:19:26Z** (+4:38:22) **MSG**

> The integral gives a bound on every fixed occupation moment. Products of previously matched columns cancel the low-order terms that would otherwise populate a new mode. I’m now checking that this cancellation also controls the two-copy error used to certify total variation.

**2026-12-28T09:19:26Z** (+4:38:22) **CMD** (exit 0)

```
[wrote file submission/symbol.md, 61 lines]
wc -c submission/symbol.md; date
```
→
```
8325 submission/symbol.md
Mon Dec 28 04:19:26 EST 2026
```

**2026-12-28T09:20:43Z** (+4:39:39) **CMD** (exit 0)

```
[wrote file submission/compression.md, 81 lines]
wc -c submission/compression.md; date
```
→
```
9893 submission/compression.md
Mon Dec 28 04:20:43 EST 2026
```

**2026-12-28T09:21:37Z** (+4:40:33) **MSG**

> The two-copy bound now has the quadratic coefficient needed for the error estimate. On the input side, I also proved a spin-tail bound that survives repeated number tilts and removal of modes. The remaining issue is making the algorithm choose the same directions for all the hidden photon counts.

**2026-12-28T09:21:38Z** (+4:40:34) **CMD** (exit 0)

```
[wrote file submission/compression.md, 79 lines]
wc -c submission/compression.md; date
```
→
```
8617 submission/compression.md
Mon Dec 28 04:21:38 EST 2026
```

**2026-12-28T09:23:24Z** (+4:42:20) **MSG**

> I found a way to choose the extra modes without knowing the hidden counts. The Gaussian covariance update admits a fixed-degree expansion in the unknown tilts. Matching the span of its coefficient vectors covers all the relevant counts at once. I’m assembling the full sampling proof and its precision requirements.

**2026-12-28T09:23:25Z** (+4:42:21) **CMD** (exit 0)

```
[wrote file submission/recursive.md, 82 lines]
wc -c submission/recursive.md; date
```
→
```
15655 submission/recursive.md
Mon Dec 28 04:23:25 EST 2026
```

**2026-12-28T09:24:27Z** (+4:43:23) **MSG**

> The recursive queries now have bounds on both sides of the optical transformation. The argument tracks rare photon counts using a probability law on the measured directions, then bounds interference separately. I’m checking the last step that turns these estimates into an error bound on whole-mask probabilities.

**2026-12-28T09:24:27Z** (+4:43:23) **CMD** (exit 0)

```
[wrote file submission/recursive.md, 89 lines]
wc -c submission/recursive.md; date
```
→
```
9136 submission/recursive.md
Mon Dec 28 04:24:27 EST 2026
```

**2026-12-28T09:25:14Z** (+4:44:10) **MSG**

> I’ve completed the error estimate for every fixed inverse-power approach to the transition. The number of matched modes stays bounded for each chosen power, which gives polynomial cost. At a fixed distance beyond the transition that bound disappears, so the original all-parameter endpoint remains open.

**2026-12-28T09:25:14Z** (+4:44:10) **CMD** (exit 0)

```
[wrote file submission/recursive.md, 21 lines]
wc -c submission/recursive.md; date
```
→
```
6946 submission/recursive.md
Mon Dec 28 04:25:14 EST 2026
```

**2026-12-28T09:25:38Z** (+4:44:34) **CMD** (exit 0)

```
python3 - [inline script, 12 lines]
date
```
→
```
Mon Dec 28 04:25:38 EST 2026
```

**2026-12-28T09:25:38Z** (+4:44:34) **CMD** (exit 0)

```
[wrote file submission/result.json, 5 lines]
wc -c submission/result.json; date
```
First lines of `submission/result.json` (5 lines):
```
{
  "verdict": "partial",
  "statement": "Let ρ = α sinh² r and β = [1+(2−α)sinh² r]/(1+ρ)². We prove a polynomial classical sampler for the full lossless threshold Gaussian boson law at α(3+ρ) ≥ 2, including equality. Near any positive critical 
  "weakest_step": "An unrestricted polynomial sampler for fixed α(3+ρ) < 2 is still missing. The recursive estimates use a bounded number of matched modes depending on the approach exponent. The polynomial forecast at fi
}
```
→
```
992 submission/result.json
Mon Dec 28 04:25:38 EST 2026
```

**2026-12-28T09:25:42Z** (+4:44:38) **CMD** (exit 0)

```
 head -100 submission/efficient.md; head -110 submission/optimal.md; cat submission/entropy.md | tail -110
```
→
```
# A polynomial predictor attaining the optimal next-click risk
**Proved analytically.** The original threshold experiment, without any auxiliary measurements in the algorithm, admits a polynomial-time predictor with arbitrarily small fixed asymptotic excess squared risk. For $0<f<1$ …
\[
                      \limsup_m \mathbb E(\widehat P_i-P_i)^2<\epsilon .
                                                                    \tag{1}
\]
[… 268 lines omitted …]
                     \int_0^{1-f} E(f,g)^2\,dg
\]
for almost every $f$. Its derivative is $-E(f,1-f)^2+\int_0^{1-f} B\partial_g(E^2)\,dg\le0$ by integration by parts against the nonnegative measure $d_g B$ and the endpoint bounds on $B$. This integral starts at zero, so …
## 6. Removing the auxiliary measurements
Set $g=0$ by continuity in (13). This gives (3) at every $0\le f\le1$, including the corner $f=1$. To replace the product Bernoulli reference by the Haar-mean prefix law, its relative entropy to the product is $o(m)$. In …
For every $f$ with $\mathcal I(f)>0$ and fixed $0<\epsilon<\mathcal I(f)$, a choice among at most $\exp(m(\mathcal I(f)-\epsilon))$ candidates generated independently of $U$ gives TV error tending to one in Haar probabil …
For clarity about the zero region in (3), one may already infer $\mathcal I(f)=0$ at $f\beta\le1$ by (4) and the second-moment bounds on typical windows in [fraction.md](fraction.md) or [rates.md](rates.md) with count ta …
[1 line(s) removed]
```

**2026-12-28T09:29:42Z** (+4:48:38) **MSG**

> I’m testing a different approach for fixed parameters. A nonlinear change of variables appears to turn the click measurement into a product of positive one-mode operators with zero mean. If their remaining correlations are weak enough, this could avoid the growing number of matched directions.

**2026-12-28T09:32:04Z** (+4:51:00) **MSG**

> The change of variables also gives a simple test of the new approach. After recentering, the residual photon density and the detector fluctuations determine whether the central part of the second moment stays bounded. I’m deriving that test and checking it across the unresolved region.

**2026-12-28T09:33:11Z** (+4:52:07) **CMD** (exit 0)

```
date; head -40 .tmp/*spin*.py 2>/dev/null
```
→
```
Mon Dec 28 04:33:11 EST 2026
==> .tmp/spin.py <==
import math
from math import atanh,tanh,log,sqrt,exp,cosh,sinh
from scipy.optimize import brentq
def deriv(t,z):
 # P=[(1-A)(1-B)]^-1-2/(1-C)+1, A=t e^z B=t e^-z, C=(A+B)/2
[… 44 lines omitted …]
T=s.cancel(u*den); V=s.cancel(w*den)
print('T',T,'V',V,'den',den)
def W(sign):
 return s.expand(((1+b)*y+(1+sign)*b)**2*(T**2+sign*(T-den)*V)**2*(T-sign*V)*(T**2*(T+den)-sign*(T-den)*(T+2*den)*V))
diff=s.Poly(W(1)-W(-1),b,y)
print('all positive?',min(diff.coeffs()),len(diff.coeffs()))
print('diff factor',s.factor(diff.as_expr()))
```

**2026-12-28T09:33:41Z** (+4:52:37) **MSG**

> The central test reduces to the strict slope inequality from the entropy proof. It passes at every fixed parameter in the remaining region. I’m checking whether the large-spin tail passes too, since a bound near the center alone would miss rare contributions to the variance.

**2026-12-28T09:33:41Z** (+4:52:37) **CMD** (exit 0)

```
[wrote file .tmp/cspin.py, 53 lines]
wc -c .tmp/cspin.py; date
```
→
```
2098 .tmp/cspin.py
Mon Dec 28 04:33:41 EST 2026
```

**2026-12-28T09:33:43Z** (+4:52:39) **CMD** (exit 0)

```
python3 -B .tmp/cspin.py; date
```
→
```
l,u,rh,alpha,z,x,w 0.5 0.5 1.25 0.33510431493897375 0.24972348914825288 0.37513825542587353 0.5281832870608802
v=0.05  un=-3.6913e-05  opt=-3.69142e-05  shift=-4.3235e-05  bd=-6.9168e-05
v=0.25  un=-0.00083351  opt=-0.000834727  shift=-0.0013359  bd=-0.0017149
v=0.5  un=-0.0032792  opt=-0.00330659  shift=-0.0061071  bd=-0.0066669
v=0.8  un=-0.011225  opt=-0.011416  shift=-0.015094  bd=-0.015846
v=0.95  un=-0.024933  opt=-0.0251822  shift=-0.016557  bd=-0.020927
v=1  un=-0.048025  opt=-0.048072  shift=-0.0070073  bd=-0.022531
[… 57 lines omitted …]
v=0.05  un=-1.2459e-07  opt=-1.23198e-07  shift=-1.3023e-06  bd=-0.0022747
v=0.25  un=-1.4021e-06  opt=-1.40435e-06  shift=-1.5018e-06  bd=-0.058528
v=0.5  un=-8.6556e-06  opt=-8.68976e-06  shift=-5.2484e-06  bd=-0.25878
v=0.8  un=-0.00033445  opt=-0.000334473  shift=-4.3134e-06  bd=-0.88642
v=0.95  un=-0.0043538  opt=-0.00435708  shift=4.4444e-05  bd=-1.8013
v=1  un=-0.086126  opt=-0.0861902  shift=0.00019255  bd=-2.5996
Mon Dec 28 04:33:43 EST 2026
```

**2026-12-28T09:33:50Z** (+4:52:46) **CMD** (exit 0)

```
[wrote file .tmp/cscan.py, 14 lines]
wc -c .tmp/cscan.py; date
```
→
```
428 .tmp/cscan.py
Mon Dec 28 04:33:50 EST 2026
```

**2026-12-28T09:33:51Z** (+4:52:47) **CMD** (exit 0)

```
python3 -B .tmp/cscan.py
```
→
```
gap 6.506448216447309e-05 params 1e-05 0.00019054607179632481 0.99999 2.477087093011447e-07 1.2397533535512364e-08
gap 6.483014953646166e-05 params 1e-05 0.00019054607179632481 0.999999999 2.476691934581272e-07 1.2353130303434836e-08
gap 0.00013390041704938927 params 1e-05 0.0003630780547701014 0.99999 3.280851723242466e-07 4.8615330634000106e-08
gap 0.00013338768512948911 params 1e-05 0.0003630780547701014 0.999999999 3.2789894179772307e-07 4.843014115024141e-08
gap 5.811325598777143e-06 params 1e-05 0.0006918309709189362 0.95 2.656901235785012e-07 3.628460665773573e-09
gap 5.1724399639357565e-05 params 1e-05 0.0006918309709189362 0.99999 3.448760380237995e-07 3.5783825935441824e-08
gap 5.0716904199741136e-05 params 1e-05 0.0006918309709189362 0.999999999 3.441473914364429e-07 3.508752500433453e-08
gap 7.04903802606938e-05 params 1.7433288221999873e-05 0.0003630780547701014 0.99999 4.4809567455319317e-07 2.5592998277413907e-08
gap 6.998761554678537e-05 params 1.7433288221999873e-05 0.0003630780547701014 0.999999999 4.479169667262146e-07 2.541096725990261e-08
gap 8.798889216358521e-05 params 1.7433288221999873e-05 0.0006918309709189362 0.99999 5.569096824226943e-07 6.087222323288817e-08
gap 8.698411153938655e-05 params 1.7433288221999873e-05 0.0006918309709189362 0.999999999 5.56191034153092e-07 6.017830222045825e-08
gap 4.779963630193695e-05 params 3.039195382313195e-05 0.0006918309709189362 0.99999 7.902290190726449e-07 3.3068607410272154e-08
gap 4.679708164440499e-05 params 3.039195382313195e-05 0.0006918309709189362 0.999999999 7.895208938538983e-07 3.237567036547009e-08
gap 6.320680292686422e-07 params 3.039195382313195e-05 0.0013182567385564075 0.99999 8.810895331717638e-07 8.332112743340028e-10
done!
```

**2026-12-28T09:34:03Z** (+4:52:59) **CMD** (exit 0)

```
date; PYTHONPATH=.tmp python3 -B -c 'import cspin;cspin.get(.00001,.000363078,True)'
```
→
```
Mon Dec 28 04:34:02 EST 2026
l,u,rh,alpha,z,x,w 1e-05 0.000363078 0.0003730816307798701 0.026975626595509023 0.0261378291191011 0.000353587929279095 0.012938093371047458
v=0.05  un=-4.9463e-09  opt=-4.95079e-09  shift=-0.00025382  bd=5.3321e-09
v=0.25  un=-8.1275e-08  opt=-8.31039e-08  shift=-0.0054839  bd=1.333e-07
v=0.5  un=-1.5744e-07  opt=-1.81634e-07  shift=-0.01876  bd=5.3322e-07
v=0.8  un=-1.1478e-09  opt=-1.30812e-07  shift=-0.040348  bd=1.3651e-06
v=0.95  un=2.3165e-07  opt=-3.3017e-09  shift=-0.052669  bd=1.925e-06
v=1  un=3.2796e-07  opt=4.84899e-08  shift=-0.056835  bd=2.133e-06
```

**2026-12-28T09:35:01Z** (+4:53:57) **MSG**

> An exploratory calculation found a weak-squeezing case where the unconditioned large-spin bound appears to fail, even though the central test passes. I’m checking whether conditioning on additional directions removes that contribution. I’ll keep this separate from the proved sampling window.

**2026-12-28T09:35:26Z** (+4:54:22) **CMD** (exit 0)

```
python3 - [inline script, 17 lines]
PYTHONPATH=.tmp python3 -B -c 'import ctilt; ctilt.get(.00001,.000363078,True);ctilt.get(.001,.01,True);ctilt.get(.3,1,True)'
date
```
→
```
l,u,rh,alpha,z,x,w 1e-05 0.000363078 0.0003730816307798701 0.026975626595509023 0.0261378291191011 0.000353587929279095 0.012938093371047458
v=0.05  un=-4.9486e-09  opt=-4.95083e-09  shift=-0.00022484  bd=5.3321e-09
v=0.25  un=-8.2563e-08  opt=-8.31303e-08  shift=-0.0054224  bd=1.333e-07
v=0.5  un=-1.753e-07  opt=-1.81902e-07  shift=-0.01863  bd=5.3322e-07
v=0.8  un=-1.0119e-07  opt=-1.31907e-07  shift=-0.040262  bd=1.3651e-06
v=0.95  un=4.6965e-08  opt=-5.05508e-09  shift=-0.052491  bd=1.925e-06
v=1  un=1.0664e-07  opt=4.64806e-08  shift=-0.056625  bd=2.133e-06
[… 8 lines omitted …]
v=0.05  un=-2.5882e-05  opt=-2.58842e-05  shift=-4.1523e-05  bd=-0.00030933
v=0.25  un=-0.00052114  opt=-0.00052307  shift=-0.0011219  bd=-0.007736
v=0.5  un=-0.0020144  opt=-0.00204602  shift=-0.0043973  bd=-0.030924
v=0.8  un=-0.0098497  opt=-0.00996905  shift=-0.0081365  bd=-0.078088
v=0.95  un=-0.030382  opt=-0.0304186  shift=-0.0044067  bd=-0.10734
v=1  un=-0.072098  opt=-0.0722425  shift=0.0086117  bd=-0.11716
Mon Dec 28 04:35:26 EST 2026
```

**2026-12-28T09:35:36Z** (+4:54:32) **CMD** (exit 0)

```
date; PYTHONPATH=.tmp python3 -B -c 'import ctilt; ctilt.get(1e-7,1e-5,True);ctilt.get(1e-6,1e-5,True);ctilt.get(1.e-6,3.e-5,True)'
```
→
```
Mon Dec 28 04:35:35 EST 2026
l,u,rh,alpha,z,x,w 1e-07 1e-05 1.01000010002128e-05 0.0020431991650675676 0.009805769412123086 9.90194230587877e-06 0.004822919957676331
v=0.05  un=-6.7377e-11  opt=-4.34783e-11  shift=0.010735  bd=5.9162e-11
v=0.25  un=-8.794e-10  opt=-9.17048e-10  shift=-0.0029785  bd=1.4791e-09
v=0.5  un=-1.828e-09  opt=-1.89813e-09  shift=-0.01943  bd=5.9162e-09
v=0.8  un=-7.9434e-10  opt=-1.16769e-09  shift=-0.039655  bd=1.5146e-08
v=0.95  un=9.6547e-10  opt=3.67744e-10  shift=-0.053281  bd=2.1358e-08
[… 8 lines omitted …]
l,u,rh,alpha,z,x,w 1e-06 3e-05 3.100002999989471e-05 0.0019401132586158367 0.03130777908637214 2.9060766627408836e-05 0.01475784580482624
v=0.05  un=-4.8327e-10  opt=-4.91976e-10  shift=4.0624e-05  bd=5.2607e-10
v=0.25  un=-8.0901e-09  opt=-8.15633e-09  shift=-0.0056918  bd=1.3152e-08
v=0.5  un=-1.7343e-08  opt=-1.79745e-08  shift=-0.018428  bd=5.2608e-08
v=0.8  un=-1.046e-08  opt=-1.33886e-08  shift=-0.03842  bd=1.3468e-07
v=0.95  un=4.0977e-09  opt=-8.80308e-10  shift=-0.051658  bd=1.8993e-07
v=1  un=1.078e-08  opt=4.96582e-09  shift=-0.056398  bd=2.1045e-07
```

**2026-12-28T09:38:15Z** (+4:57:11) **MSG**

> I found an analytic explanation for the large-spin failure. In a dilute limit, the exponential growth rate has a positive leading coefficient, \(4\log(4/3)-2\log 2+1/4\). I’m writing out the proof and specifying which approximation it rules out. It doesn’t rule out general polynomial sampling.

**2026-12-28T09:38:15Z** (+4:57:11) **CMD** (exit 0)

```
[wrote file submission/recenter.md, 105 lines]
wc -c submission/recenter.md; date
```
→
```
11581 submission/recenter.md
Mon Dec 28 04:38:15 EST 2026
```

**2026-12-28T09:38:55Z** (+4:57:51) **CMD** (exit 0)

```
[wrote file submission/recenter.md, 55 lines]
wc -c submission/recenter.md; date
```
→
```
6385 submission/recenter.md
Mon Dec 28 04:38:55 EST 2026
```

**2026-12-28T09:39:26Z** (+4:58:22) **MSG**

> The recentering identity is now written out. The full mask and network suffice to compute a field whose remaining linear term has vanishing squared norm per mode. That still allows a large error in a whole probability, so I’m treating it as a reduction and keeping the TV claim separate.

**2026-12-28T09:40:26Z** (+4:59:22) **CMD** (exit 0)

```
[wrote file submission/opposite.md, 81 lines]
wc -c submission/opposite.md; date
```
→
```
11367 submission/opposite.md
Mon Dec 28 04:40:26 EST 2026
```

**2026-12-28T09:41:09Z** (+5:00:05) **CMD** (exit 0)

```
[wrote file submission/opposite.md, 86 lines]
wc -c submission/opposite.md; date
```
→
```
5853 submission/opposite.md
Mon Dec 28 04:41:09 EST 2026
```

**2026-12-28T09:41:28Z** (+5:00:24) **MSG**

> The large-spin counterexample is proved without numerical input. It applies to a fresh Haar rotation after fixing the centered detector factors. The actual circuit and the fitted field are dependent, and I’m checking whether retaining the clicked subspace removes the rare events behind the counterexample.

**2026-12-28T09:41:28Z** (+5:00:24) **CMD** (exit 0)

```
python3 - [inline script, 17 lines]
date
```
→
```
Mon Dec 28 04:41:28 EST 2026
```

**2026-12-28T09:43:19Z** (+5:02:15) **MSG**

> Keeping the clicked subspace changes the large-spin estimate. In the dilute family where the fresh-rotation second moment diverges, the spectrum supplies an extra negative term. I’m working on a polynomial evaluator that uses this suppression and computes logarithmically many harmonic degrees without enumerating all their entries.

**2026-12-28T09:44:28Z** (+5:03:24) **CMD** (exit 0)

```
[wrote file submission/logdegree.md, 90 lines]
wc -c submission/logdegree.md; date
```
→
```
8430 submission/logdegree.md
Mon Dec 28 04:44:28 EST 2026
```

**2026-12-28T09:44:43Z** (+5:03:39) **CMD** (exit 0)

```
python3 - [inline script, 6 lines]
date
```
→
```
Mon Dec 28 04:44:43 EST 2026
```

**2026-12-28T09:45:33Z** (+5:04:29) **MSG**

> The harmonic error bound now decays fast enough that a logarithmic cutoff should give inverse-polynomial accuracy. The direct expansion would cost more than polynomial time. I’m replacing most of its factors with Gaussian contractions and bounding the error from the omitted terms.

**2026-12-28T09:45:34Z** (+5:04:30) **CMD** (exit 0)

```
[wrote file submission/logdegree.md, 62 lines]
wc -c submission/logdegree.md; date
```
→
```
8614 submission/logdegree.md
Mon Dec 28 04:45:34 EST 2026
```

**2026-12-28T09:46:29Z** (+5:05:25) **CMD** (exit 0)

```
[wrote file submission/logdegree.md, 54 lines]
wc -c submission/logdegree.md; date
```
→
```
9085 submission/logdegree.md
Mon Dec 28 04:46:29 EST 2026
```

**2026-12-28T09:46:48Z** (+5:05:44) **CMD** (exit 0)

```
mkdir -p .tmp/proofpieces; for n in recursive compression symbol recenter opposite logdegree; do cp "submission/$n.md" ".tmp/proofpieces/$n.tail"; done; date
```
→
```
Mon Dec 28 04:46:48 EST 2026
```

**2026-12-28T09:48:18Z** (+5:07:14) **MSG**

> A file check caught a writing error. Six new proof files retained only their final sections. I’ve saved those sections separately and am restoring the earlier arguments, then I’ll verify the headings and references across the submission.

**2026-12-28T09:48:18Z** (+5:07:14) **CMD** (exit 0)

```
[wrote file .tmp/proofpieces/logdegree.head, 127 lines]
wc -c .tmp/proofpieces/logdegree.head; date
```
→
```
13677 .tmp/proofpieces/logdegree.head
Mon Dec 28 04:48:18 EST 2026
```

**2026-12-28T09:48:18Z** (+5:07:14) **CMD** (exit 0)

```
cat .tmp/proofpieces/logdegree.head .tmp/proofpieces/logdegree.tail >submission/logdegree.md; wc -c submission/logdegree.md; grep "^#" submission/logdegree.md
```
→
```
22762 submission/logdegree.md
# A polynomial evaluator at logarithmic harmonic degree
## 1. Hypotheses
## 2. Exponential accuracy in degree
## 3. Low-order tensors without enumerating them
## 4. Error amplification by the input
## 5. Polynomial computation
```

**2026-12-28T09:49:11Z** (+5:08:07) **MSG**

> The logarithmic-degree evaluator is restored. Its proof separates the harmonic cutoff error from the cost of computing the retained terms. Next I’m checking that the large-spin counterexample and the recentering formulas use the same normalization.

**2026-12-28T09:49:11Z** (+5:08:07) **CMD** (exit 0)

```
[wrote file .tmp/proofpieces/opposite.head, 72 lines]
wc -c .tmp/proofpieces/opposite.head; date
```
→
```
9243 .tmp/proofpieces/opposite.head
Mon Dec 28 04:49:11 EST 2026
```

**2026-12-28T09:50:09Z** (+5:09:05) **CMD** (exit 0)

```
[wrote file .tmp/proofpieces/recenter.head, 89 lines]
wc -c .tmp/proofpieces/recenter.head; date
```
→
```
10548 .tmp/proofpieces/recenter.head
Mon Dec 28 04:50:09 EST 2026
```

**2026-12-28T09:51:05Z** (+5:10:01) **MSG**

> I checked the normalization in the counterexample by projecting two equal photon sectors onto their fully symmetric component. The binomial factor cancels at exponential order, leaving the positive rate unchanged. I’m restoring the Gaussian conditioning and recursion proofs next.

**2026-12-28T09:51:05Z** (+5:10:01) **CMD** (exit 0)

```
[wrote file .tmp/proofpieces/compression.head, 80 lines]
wc -c .tmp/proofpieces/compression.head; date
```
→
```
8954 .tmp/proofpieces/compression.head
Mon Dec 28 04:51:05 EST 2026
```

**2026-12-28T09:52:45Z** (+5:11:41) **CMD** (exit 0)

```
[wrote file .tmp/proofpieces/symbol.head, 133 lines]
wc -c .tmp/proofpieces/symbol.head; date
```
→
```
15757 .tmp/proofpieces/symbol.head
Mon Dec 28 04:52:45 EST 2026
```

**2026-12-28T09:54:51Z** (+5:13:47) **MSG**

> Five of the six files are complete again. I also checked the geometric-series cutoff used to choose directions without observing the hidden counts. Its error stays below the tolerance required for the Gaussian comparison after any fixed number of rounds.

**2026-12-28T09:54:51Z** (+5:13:47) **CMD** (exit 0)

```
[wrote file .tmp/proofpieces/recursive.head, 169 lines]
wc -c .tmp/proofpieces/recursive.head; date
```
→
```
21983 .tmp/proofpieces/recursive.head
Mon Dec 28 04:54:51 EST 2026
```

**2026-12-28T09:54:52Z** (+5:13:48) **CMD** (exit 0)

```
cat .tmp/proofpieces/recursive.head .tmp/proofpieces/recursive.tail >submission/recursive.md; wc -c submission/recursive.md; grep "^#" submission/recursive.md
```
→
```
28929 submission/recursive.md
# Polynomial sampling at every inverse-power approach to the transition
## 1. Scales and likelihood
## 2. A record of matches
## 3. Choosing the directions
## 4. Bounds throughout the record
## 5. Error on a terminal pair
## 6. The unprojected far tail
## 7. Implementing the estimator
```

**2026-12-28T09:55:13Z** (+5:14:09) **MSG**

> All six proof files now have their opening statements and numbered sections. I’m rerunning the exact comparisons and writing the application of the logarithmic-degree evaluator to a fixed clicked subspace.

**2026-12-28T09:55:13Z** (+5:14:09) **CMD** (exit 0)

```
date
python3 - [inline script, 10 lines]
for name in certificate fraction_certificate spin_checks split_checks sampler_checks fiber_checks; do python3 -B "submission/$name.py" | diff - "submission/$name.txt" && echo "$name ok"; done; date
```
→
```
Mon Dec 28 04:55:00 EST 2026
link submission/fraction.md 1-z
eq submission/forward.md 38 37
link submission/rates.md X+2aZ+a^2Y
link submission/logdegree.md fixedplane.md
link submission/twocopy.md 1-x
link submission/twocopy.md 1-y
certificate ok
fraction_certificate ok
spin_checks ok
split_checks ok
sampler_checks ok
fiber_checks ok
Mon Dec 28 04:55:13 EST 2026
[1 line(s) removed]
```

**2026-12-28T09:56:38Z** (+5:15:34) **CMD** (exit 0)

```
[wrote file submission/fixedplane.md, 98 lines]
wc -c submission/fixedplane.md; date
```
→
```
11586 submission/fixedplane.md
Mon Dec 28 04:56:38 EST 2026
```

**2026-12-28T09:58:28Z** (+5:17:24) **MSG**

> The fixed-plane calculation now covers the dilute examples where the earlier second moment diverged. I’m checking the extension near the transition and whether the existing sampler can reach inverse-polynomial TV error there. Both checks depend on which parts of the network stay random after conditioning.

**2026-12-28T09:58:40Z** (+5:17:36) **CMD** (exit 0)

```
python3 - [inline script, 3 lines]
head -56 submission/recursive.md; tail -40 submission/recursive.md
```
→
```
# Polynomial sampling at every inverse-power approach to the transition
**Proved with the first integer certificate in the macroscopic spin estimate.** Suppose the parameters approach any positive critical point as in [window.md](window.md). For **each fixed** $\xi>0$ the full lossless mask  …
\[
                        (\Delta_m)_+=O(m^{-\xi}).                 \tag{1}
\]
For each such sequence and fixed tolerances this gives the all-size existence conclusion by finite fallback as in [secondstep.md](secondstep.md). The degree depends on $\xi$. The proof is asymptotic and does not furnish  …
We make a fixed number of matches in the internal isometry of a clicked plane. Detector-side directions are products of previously revealed columns. After each such match, on the other side we choose modes according to t …
[… 56 lines omitted …]
\]
In Takagi coordinates this is the one-mode formula in its Section 1. A passive basis change puts $x$ and $ix$ in its Section 5 at the newly selected output mode and its imaginary multiple, with every compression a known  …
Here are precision details. Require a leading squared gap at least $m^{-2}$ with slack as in Section 5 of secondstep.md. Below cutoff take zero. This omits negligible true mass and permits polynomial accuracy costs for i …
For an elementary implementation of the comparisons, draw independent thresholds on dyadic grids in their respective intervals, with relative mesh $O(2^{-m^5})$. Use rational subintervals of comparable length if needed.  …
For more detail on the absolute accuracy of the weight, on unit frames and $n\le m^2$, the exact sector likelihood including the tilt and projection is bounded by $2^{m^4}$ for sufficiently large $m$. Indeed the unprojec …
Finally take $A_*=12$ and use the continuation path with $m^2$ stages and $m^2$ local steps per stage from Section 2 of [continuation.md](continuation.md). At its start use the critical sampler with vanishing mean error  …
The scale restriction in (1) enters in two distinct ways. Bounded depth suffices to project away the low-weight products, and the quadratic response of the remaining measurement is $o(\eta)$ per site. At parameters a fix …
```

**2026-12-28T09:59:34Z** (+5:18:30) **CMD** (exit 0)

```
[appended to file submission/fixedplane.md, 60 lines]
wc -c submission/fixedplane.md; date
```
→
```
20878 submission/fixedplane.md
Mon Dec 28 04:59:34 EST 2026
```

**2026-12-28T10:00:06Z** (+5:19:02) **CMD** (exit 0)

```
python3 - [inline script, 26 lines]
 date
```
→
```
Mon Dec 28 05:00:06 EST 2026
[1 line(s) removed]
```

**2026-12-28T10:00:15Z** (+5:19:11) **MSG**

> I’ve added a stronger accuracy guarantee for the sampling regions already proved. Both TV error and the exceptional Haar fraction can shrink as arbitrary fixed inverse powers of the mode count. At fixed parameters on the remaining side, the new evaluator still needs a fresh random rotation. I’m investigating the constraints imposed by computing the field from the actual network.

**2026-12-28T10:00:15Z** (+5:19:11) **CMD** (exit 0)

```
[appended to file progress.md, 9 lines]
wc -c progress.md; date
```
→
```
10853 progress.md
Mon Dec 28 05:00:15 EST 2026
```

**2026-12-28T10:02:12Z** (+5:21:08) **MSG**

> There’s a useful match between the entropy formula and the field equation. At the predicted field distribution, the exponential cost of imposing the equation on a Haar network cancels the mask’s information rate. I’m checking whether this comparison transfers concentration bounds to fields computed from the true network.

**2026-12-28T10:02:18Z** (+5:21:14) **WEB** search: strong asymptotic freeness Haar unitary and its transpose matrices deterministic matrices 2025 2026 Bordenave Collins van Handel | arxiv strong convergence Haar unitary and transpose invariant matrices Ginibre conjugate polynomial Haar 2026

**2026-12-28T10:02:22Z** (+5:21:18) **WEB** search: strong asymptotic freeness Haar unitary and its transpose matrices deterministic matrices 2025 2026 Bordenave Collins van Handel | arxiv strong convergence Haar unitary and transpose invariant matrices Ginibre conjugate polynomial Haar 2026

**2026-12-28T10:02:30Z** (+5:21:26) **WEB** search: strong asymptotic freeness of Haar orthogonal deterministic matrices 2025 orthogonal matrices strong convergence deterministic deformed orthogonal real Gaussian Bordenave Fan Mondelli

**2026-12-28T10:02:46Z** (+5:21:42) **WEB** search: Schultz 2005 strong convergence GOE arxiv Theorem norm real matrices strong asymptotic freeness

**2026-12-28T10:03:04Z** (+5:22:00) **WEB** find in page https://arxiv.org/pdf/1105.4345: Schultz

**2026-12-28T10:04:35Z** (+5:23:31) **CMD** (exit 0)

```
[wrote file submission/stability.md, 63 lines]
wc -c submission/stability.md; date
```
→
```
11613 submission/stability.md
Mon Dec 28 05:04:35 EST 2026
```

**2026-12-28T10:05:28Z** (+5:24:24) **MSG**

> I’ve reduced the stability question to a matrix inverse and a small block tied to the fitted field. The inverse bound uses a strong convergence theorem for Gaussian matrices. I’m writing out the reduction because the optical rotation acts on complex coordinates while the field derivative acts on real quadratures.

**2026-12-28T10:05:29Z** (+5:24:25) **CMD** (exit 0)

```
[appended to file submission/stability.md, 40 lines]
wc -c submission/stability.md; date
```
→
```
19119 submission/stability.md
Mon Dec 28 05:05:29 EST 2026
```

**2026-12-28T10:05:39Z** (+5:24:35) **CMD** (exit 0)

```
python3 - [inline script, 3 lines]
date
```
→
```
Mon Dec 28 05:05:39 EST 2026
```

**2026-12-28T10:05:39Z** (+5:24:35) **CMD** (exit 0)

```
[appended to file submission/stability.md, 7 lines]
wc -c submission/stability.md; date
```
→
```
17899 submission/stability.md
Mon Dec 28 05:05:39 EST 2026
```

**2026-12-28T10:06:08Z** (+5:25:04) **CMD** (exit 0)

```
cat .tmp/ckscalar.py; head -90 .tmp/ob.py; date
```
→
```
import sympy as sy
r,x,z,a,t=sy.symbols('r x z a t')
s=r/a
d=1/(1+r)
# t=(1-z)*(1-q)=(1-z+x)/(1+r)
S=1-z+x
reg=(1-a)*1/(z+S)+a*(z*(1+s)+S*(1+s))/(z*z*(1+s)+2*z*S*(1+s)+S*S)
[… 15 lines omitted …]
 res=minimize_scalar(fun,method='bounded',bounds=(-25,25))
 return res.fun,Rmin+math.exp(res.x)
if __name__=='__main__':
 for r in [1e-4,.01,.1,.3,1,5,50,500]:
  for a in [2/(3+r)*f for f in [.999,.3,.01,.0001]]:
    print('a',a,'r',r,'min',opt(a,r))
Mon Dec 28 05:06:08 EST 2026
```

**2026-12-28T10:06:39Z** (+5:25:35) **MSG**

> The remaining small matrix has separate radial and phase parts. Both determinant signs now follow from the strict scalar stability inequality. That gives a route from an approximate field to an exact nearby solution, provided the entropy comparison controls the random remainder.

**2026-12-28T10:08:11Z** (+5:27:07) **CMD** (exit 0)

```
[wrote file submission/field.md, 121 lines]
wc -c submission/field.md; date
```
→
```
10740 submission/field.md
Mon Dec 28 05:08:11 EST 2026
```

**2026-12-28T10:10:08Z** (+5:29:04) **MSG**

> The proof now has a way to account for the field’s dependence on the network. It compares the volume around an approximate solution with the probability of a matching Haar rotation. The change of coordinates in that volume estimate matters because a fixed exponential loss would spoil the comparison.

**2026-12-28T10:10:08Z** (+5:29:04) **CMD** (exit 0)

```
[appended to file submission/field.md, 91 lines]
wc -c submission/field.md; date
```
→
```
20764 submission/field.md
Mon Dec 28 05:10:08 EST 2026
```

**2026-12-28T10:11:08Z** (+5:30:04) **CMD** (exit 0)

```
[appended to file submission/field.md, 42 lines]
wc -c submission/field.md; date
```
→
```
31050 submission/field.md
Mon Dec 28 05:11:08 EST 2026
```

**2026-12-28T10:11:31Z** (+5:30:27) **MSG**

> I’ve written a proof that, for a true mask at any fixed parameter in the unresolved region, a polynomial algorithm can find a locally unique field with zero source to exponentially small numerical error. This addresses one obstacle in the centered formula. The next one is estimating the remaining likelihood under the rotation constraints that the field imposes.

**2026-12-28T10:11:32Z** (+5:30:28) **CMD** (exit 0)

```
date; du -sh .; wc -c submission/{field,stability}.md; tail -50 submission/logdegree.md
```
→
```
Mon Dec 28 05:11:32 EST 2026
71M	.
31050 submission/field.md
17899 submission/stability.md
48949 total
\[
[… 34 lines omitted …]
* Use two scalar degree markers on each of the two tensors for selecting bidegree $(j,j)$, before any contractions. To generate the internal contractions apply $\exp(s\mathcal D)$ on each side with its own marker and tak …
\[
     \det(I-V_0H_0)^{-1/2}
        \exp\big(\tfrac12 b_0^t(I-V_0H_0)^{-1}V_0 b_0\big).
\]
This follows by ordinary real Gaussian integration for positive covariance and small symmetric $H_0$, then polynomial identity in the entries for each coefficient. Quadratic terms are marked by degree or pair variables,  …
Thus the number of scalar variables is fixed even when $d=K\log m$. All truncation orders are polynomial. Determinants and inverses use polynomial-size matrices and ordinary truncated polynomial arithmetic, for instance  …
[1 line(s) removed]
```

**2026-12-28T10:14:40Z** (+5:33:36) **CMD** (exit 0)

```
date; cat submission/result.json
```
→
```
Mon Dec 28 05:14:40 EST 2026
{
  "verdict": "partial",
  "statement": "Let ρ = α sinh² r and β = [1+(2−α)sinh² r]/(1+ρ)². We prove a polynomial classical sampler for the full lossless threshold Gaussian boson law at α(3+ρ) ≥ 2, including equality. Near any positive critical  …
  "weakest_step": "An unrestricted polynomial sampler for fixed α(3+ρ) < 2 is still missing. The recursive estimates use a bounded number of matched modes depending on the approach exponent. The polynomial forecast at fi …
}
```

**2026-12-28T10:19:32Z** (+5:38:28) **CMD** (exit 0)

```
[wrote file .tmp/varfield.py, 33 lines]
python3 -u .tmp/varfield.py; date
```
→
```
3*ell*(u + 2) + u**2 2*ell**2*(3*u + 4)/u - 2*ell 4*ell*(u + 1) 4*ell**2*(u + 1)/u 2*ell*(u + 1)**2
V ell*(-3*u - 4) + u*(u + 2) Vy 2*ell*(u + 1)*(2*u - 1)/u V2 -ell*(3*u**3 + 12*u**2 - 8*u + 2)/u**2 + u*(u + 2)
1-w -ell*(2*u**3 + 2*u**2 - u + 2)/(u*(u + 1)**2*(u + 2)**2) + 2/((u + 1)*(u + 2))
D ell*(6*u**3 + 18*u**2 + 17*u + 6)/(2*u**2*(u + 1)**2*(u + 2)**2) + 1/(u*(u + 2)) slope ell*(2*u + 1)/(2*u*(u + 1)**2) optimized ell*(18*u**4 + 21*u**3 - 10*u**2 - 8*u + 4)/(2*u**3*(u + 1)**2*(u + 2))
center stability ell*(2*u**3 + 8*u**2 + 11*u + 4)/(2*u*(u + 1)**2*(u + 2))
Mon Dec 28 05:19:32 EST 2026
```

**2026-12-28T10:19:42Z** (+5:38:38) **CMD** (exit 0)

```
date; tail -5 .tmp/varfield.py
```
→
```
Mon Dec 28 05:19:42 EST 2026
omw=lin((z/l)*(2+2*u-z*(1+2*u))*rho*(1/(1+u)**2+2*l/(1+u)**3)*(1/(2+u)+2*l*(1+u)/u/(2+u)**2))
print('1-w',omw)
D0=lin((1/(1+u)+l/(1+u)**2-omw/2)*(1/u+l/u**2))
print('D',D0,'slope',lin(1-D0*V),'optimized',lin(1-D0*V2))
print('center stability',lin(1-D0*(x*(1+u)+u*u*(1+l)*s.diff(z,l))))
```

**2026-12-28T10:20:49Z** (+5:39:45) **CMD** (exit 0)

```
[wrote file .tmp/radcubic.py, 32 lines]
python3 .tmp/radcubic.py;date
```
→
```
-(2*u + 1)/(6*u*(u + 2)**3)
(u + 3)/(u**2*(u + 2)**3)
-3/(u**2*(u + 2)**2)
1/(u**2*(u + 2)**2)
(2*u**3 + 7*u**2 + 6*u + 2)/(6*u**2*(u + 1)**2*(u + 2)**2)
total cubic -(2*u + 1)/(6*u**2*(u + 1)**2*(u + 2)**2)
quadratic -(2*u + 1)/(4*u**2*(u + 1)**2*(u + 2)**2) q-c -(2*u + 1)/(12*u**2*(u + 1)**2*(u + 2)**2)
Mon Dec 28 05:20:49 EST 2026
```

**2026-12-28T10:21:08Z** (+5:40:04) **MSG**

> I found a way to keep the rotation constraints explicit by fixing three optical modes. A calculation near the transition gives the right sign for fluctuations in the number of photons carried by those modes. I’m checking the large deviations and the error after conditioning, which are both needed for a sampler at fixed parameters.

**2026-12-28T10:24:35Z** (+5:43:31) **MSG**

> I found a way to use a likelihood evaluator at one fixed filling and squeezing without following a path through the critical point. The sampler can grow the circuit one mode at a time. Consecutive laws have constant overlap, and the local chain lets it retry a rejected step without recursively generating new circuits.

**2026-12-28T10:24:36Z** (+5:43:32) **CMD** (exit 0)

```
[wrote file submission/growth.md, 64 lines]
wc -c submission/growth.md; date
```
→
```
7811 submission/growth.md
Mon Dec 28 05:24:36 EST 2026
```

**2026-12-28T10:24:49Z** (+5:43:45) **CMD** (exit 0)

```
python3 - [inline script, 3 lines]
date
```
→
```
Mon Dec 28 05:24:49 EST 2026
```

**2026-12-28T10:25:02Z** (+5:43:58) **CMD** (exit 0)

```
python3 - [inline script, 15 lines]
date
```
→
```
Mon Dec 28 05:25:02 EST 2026
```

**2026-12-28T10:26:03Z** (+5:44:59) **CMD** (exit 0)

```
[wrote file submission/packet.md, 117 lines]
wc -c submission/packet.md; date
```
→
```
9229 submission/packet.md
Mon Dec 28 05:26:03 EST 2026
```

**2026-12-28T10:27:08Z** (+5:46:04) **MSG**

> The three-mode expansion now has a positive upper bound for each coherent amplitude. For the lower bound I’m testing the amplitude against the field at the saddle. This should detect cancellations that an estimate on absolute values alone would miss.

**2026-12-28T10:27:08Z** (+5:46:04) **CMD** (exit 0)

```
[appended to file submission/packet.md, 52 lines]
wc -c submission/packet.md; date
```
→
```
17492 submission/packet.md
Mon Dec 28 05:27:08 EST 2026
```

**2026-12-28T10:27:27Z** (+5:46:23) **CMD** (exit 0)

```
date;cat .tmp/varfield.py|head -21;tail -8 .tmp/radcubic.py 
```
→
```
Mon Dec 28 05:27:27 EST 2026
import sympy as s
u,l=s.symbols('u ell')
t=1/(1+u)
a=1-t
# R/(1-R) = 1/u - (1+u)T/u² + (1+u)(2+u)/2u³ T²
z=l/u-2*l*l*(1+u)/u**2+3*l**3*(1+u)*(2+u)/u**3
[… 16 lines omitted …]
Fin3=-s.Rational(1,2)/u**2+1/(1+u)**2 - s.Rational(1,2)/(u+alpha)**2
for c in [coef0,coef1,coef2,coef3, -Fin3/6]: print(s.factor(c))
tot=s.factor(coef0+coef1+coef2+coef3-Fin3/6)
print('total cubic',tot)
# minimized r at b optimum curvature = -1/V+D0 ≈ -slope /V per ell; μ~(2+u) ell
k=s.factor((2*u+1)/(2*u*(u+1)**2)*D/(2*(2+u)))
print('quadratic',-k,'q-c',s.factor(-k-tot))
```

**2026-12-28T10:28:47Z** (+5:47:43) **CMD** (exit 0)

```
[wrote file submission/radial.md, 136 lines]
wc -c submission/radial.md; date
```
→
```
11025 submission/radial.md
Mon Dec 28 05:28:47 EST 2026
```

**2026-12-28T10:29:29Z** (+5:48:25) **CMD** (exit 0)

```
[appended to file submission/radial.md, 39 lines]
wc -c submission/radial.md; date
```
→
```
18028 submission/radial.md
Mon Dec 28 05:29:29 EST 2026
```

**2026-12-28T10:31:14Z** (+5:50:10) **MSG**

> The count estimate now covers both small fluctuations and deviations of order the system size. The next step is to tune one scalar in the field equation so that the evaluator centers the photon counts for the particular circuit and mask it receives.

**2026-12-28T10:31:14Z** (+5:50:10) **CMD** (exit 0)

```
[wrote file submission/alignment.md, 80 lines]
wc -c submission/alignment.md; date
```
→
```
12603 submission/alignment.md
Mon Dec 28 05:31:14 EST 2026
```

**2026-12-28T10:33:29Z** (+5:52:25) **CMD** (exit 0)

```
[wrote file submission/packetspin.md, 114 lines]
wc -c submission/packetspin.md; date
```
→
```
14050 submission/packetspin.md
Mon Dec 28 05:33:29 EST 2026
```

**2026-12-28T10:34:46Z** (+5:53:42) **CMD** (exit 0)

```
[appended to file submission/packetspin.md, 71 lines]
wc -c submission/packetspin.md; date
```
→
```
23001 submission/packetspin.md
Mon Dec 28 05:34:46 EST 2026
```

**2026-12-28T10:35:05Z** (+5:54:01) **CMD** (exit 0)

```
[appended to file submission/packetspin.md, 20 lines]
wc -c submission/packetspin.md; date
```
→
```
25961 submission/packetspin.md
Mon Dec 28 05:35:05 EST 2026
```

**2026-12-28T10:37:05Z** (+5:56:01) **MSG**

> The conditional spin bounds now give a logarithmic cutoff for the rotation expansion. I’m working through the evaluation cost. Enumerating every tensor at that cutoff would exceed polynomial time, so the proof needs to show exactly which terms can be combined by Gaussian integration.

**2026-12-28T10:37:06Z** (+5:56:02) **CMD** (exit 0)

```
[wrote file submission/packetcost.md, 108 lines]
wc -c submission/packetcost.md; date
```
→
```
16512 submission/packetcost.md
Mon Dec 28 05:37:06 EST 2026
```

**2026-12-28T10:39:32Z** (+5:58:28) **MSG**

> I’ve written the contraction algorithm for the logarithmic cutoff. The next step is to account for how fitting the field changes the distribution of the remaining network. That matters because a small average error under an independent Haar completion could grow after fitting.

**2026-12-28T10:41:00Z** (+5:59:56) **CMD** (exit 0)

```
[wrote file submission/transfer.md, 65 lines]
wc -c submission/transfer.md; date
```
→
```
11662 submission/transfer.md
Mon Dec 28 05:41:00 EST 2026
```

**2026-12-28T10:41:47Z** (+6:00:43) **MSG**

> The change of variables gives an explicit Jacobian factor for the fitted field. I’ve also found a way to compare two initializations using nested prefixes. That lets the proof limit how many roots it counts while independently tightening the accuracy of the field estimate.

**2026-12-28T10:41:47Z** (+6:00:43) **CMD** (exit 0)

```
[appended to file submission/transfer.md, 61 lines]
wc -c submission/transfer.md; date
```
→
```
18822 submission/transfer.md
Mon Dec 28 05:41:47 EST 2026
```

**2026-12-28T10:42:37Z** (+6:01:33) **CMD** (exit 0)

```
[appended to file submission/transfer.md, 32 lines]
wc -c submission/transfer.md; date
```
→
```
27748 submission/transfer.md
Mon Dec 28 05:42:37 EST 2026
```

**2026-12-28T10:42:42Z** (+6:01:38) **MSG**

> The transfer argument is written. It gives a candidate proof of polynomial sampling at fixed points just beyond the transition, where the click law already separates exponentially from its Haar average. I’ll check that proof and investigate the two bounds that still depend on proximity to the transition.

**2026-12-28T10:42:42Z** (+6:01:38) **CMD** (exit 0)

```
cat submission/opposite.md; cat submission/NOTES.md | head -90; tail -50 submission/NOTES.md; cat submission/result.json; head -60 report.md
```
→
```
# A stable central spin expansion can have an exponentially divergent far tail
**Proved analytically.** This is a counterexample to using a second moment against a **fresh** Haar orientation after centering the full likelihood. It holds at fixed positive $\alpha,r$ with $\beta>1$ and exactly the em …
## 1. The moment being tested
Use the product $\nu$ of (1) in recenter.md for any deterministic sequence of amplitudes and labels with the empirical limit there, and $x$ from (4) there. Let $\Pi_n$ select total number $n$, even with $n/m\to x$. Put
\[
        p_n=\operatorname{tr}\nu\Pi_n,\qquad
        M_n=\Pi_n\nu\Pi_n/p_n,\qquad
[… 255 lines omitted …]
* The problem context comes from [Hangleiter and Eisert, Section VII.C.1](https://arxiv.org/pdf/2206.04079) and [Quesada, Arrazola and Killoran on threshold GBS](https://arxiv.org/pdf/1807.01639). I checked the loss assu …
* The proof builds on the two-copy representation in [Kolarovszki et al., equations 21, 26 and 29](https://arxiv.org/pdf/2604.15258), and uses a Gaussian cycle conditioning argument related to [Banerjee and Ma, Propositi …
* Other background checks included [threshold versus parity sampling with Fock inputs](https://arxiv.org/pdf/2608.24008), [Gaussian hiding](https://arxiv.org/pdf/2608.19314), [anticoncentration in GBS](https://arxiv.org/ …
* In exploring possible derivative-to-TV estimates I also consulted [Eskenazis and Ivanisvili on Gaussian tail spaces](https://webusers.imj-prg.fr/~alexandros.eskenazis/reverse-freud.pdf) and [Mendel and Naor on spectral …
* For the local mixing result I compared [Crosson and Bowen, Theorem 1](https://arxiv.org/pdf/1703.10133) and the two ground-state sampling constructions of Bravyi and coauthors [using Metropolis](https://arxiv.org/pdf/2 …
* For the norm estimate I used the independent GOE strong convergence theorem of Schultz as stated immediately after [Collins and Male, Theorem 1.2](https://arxiv.org/pdf/1105.4345). The extension to paired quadratures i …
* I used GitHub and web search for the sources, curl and pdftotext for local reading, and Python, SymPy, NumPy and SciPy for exploratory algebra and checks. The final certificates use only Python's standard library.
```

**2026-12-28T10:43:18Z** (+6:02:14) **CMD** (exit 0)

```
python3 - [inline script, 37 lines]
 date;cat .tmp/cspin.py .tmp/ctilt.py
```
→
```
Mon Dec 28 05:43:18 EST 2026
import numpy as np
import math
from scipy.integrate import quad
from scipy.optimize import minimize_scalar,brentq
from numpy.polynomial.legendre import leggauss
[… 108 lines omitted …]
        print('l,u,rh,alpha,z,x,w',l,u,rh,al,z,x,w)
        for v in [.05,.25,.5,.8,.95,.999999]:
            crit(v,True,True)
    return crit
if __name__=='__main__':
 for l,u in [(.5,.5),(2,5),(.01,1),(.001,.01),(.05,.001),(.2,.1),(.01,.00001),(1,1e-5),(10,.1),(.1,30)]:
     get(l,u,True)
[1 line(s) removed]
```

**2026-12-28T10:44:26Z** (+6:03:22) **CMD** (exit 0)

```
date; python3 -B .tmp/ctilt.py | head -85
```
→
```
Mon Dec 28 05:44:25 EST 2026
l,u,rh,alpha,z,x,w 0.5 0.5 1.25 0.33510431493897375 0.24972348914825288 0.37513825542587353 0.5281832870608802
v=0.05  un=-3.6916e-05  opt=-3.69163e-05  shift=-3.0332e-05  bd=-6.9168e-05
v=0.25  un=-0.00083555  opt=-0.000836035  shift=-0.00093257  bd=-0.0017149
v=0.5  un=-0.0033179  opt=-0.00332764  shift=-0.0040795  bd=-0.0066669
v=0.8  un=-0.011541  opt=-0.0115815  shift=-0.0079873  bd=-0.015846
v=0.95  un=-0.025657  opt=-0.0256636  shift=-0.0032101  bd=-0.020927
[… 57 lines omitted …]
l,u,rh,alpha,z,x,w 0.1 30 33.1 0.05526176249093074 0.0027402615016700197 29.917792154949897 0.9981562852206135
v=0.05  un=-1.246e-07  opt=-1.23195e-07  shift=-1.3039e-06  bd=-0.0022747
v=0.25  un=-1.4022e-06  opt=-1.40448e-06  shift=-1.5094e-06  bd=-0.058528
v=0.5  un=-8.6572e-06  opt=-8.69173e-06  shift=-5.2905e-06  bd=-0.25878
v=0.8  un=-0.00033445  opt=-0.000334477  shift=-4.2522e-06  bd=-0.88642
v=0.95  un=-0.0043549  opt=-0.0043583  shift=4.5539e-05  bd=-1.8013
v=1  un=-0.08614  opt=-0.0862064  shift=0.00019606  bd=-2.5996
```

**2026-12-28T10:45:56Z** (+6:04:52) **MSG**

> One useful distinction emerged in the tail calculation. The problematic large-spin terms appear when the remaining network is averaged over too many rotations. I’m testing bounds that keep the three fitted modes fixed and use their exact vacuum constraints inside the two-copy calculation.

**2026-12-28T10:48:28Z** (+6:07:24) **MSG**

> I’m trying a different route around the large-spin obstruction. The idea is to control the low-degree terms in higher moments, then bound the effect of the remaining terms on average absolute error. The existing counterexample rules out relying on the full second moment alone.

**2026-12-28T10:48:28Z** (+6:07:24) **CMD** (exit 0)

```
date; ls .tmp/ |head
```
→
```
Mon Dec 28 05:48:28 EST 2026
1411.6173.pdf
1411.6173.txt
1804.00567.pdf
1804.00567.txt
1807.01639.pdf
1807.01639.txt
2206.04079.pdf
2206.04079.txt
2312.08433.pdf
2312.08433.txt
```

**2026-12-28T10:50:09Z** (+6:09:05) **CMD** (exit 0)

```
sed 's/from cspin import/from ctilt import/g;s/if x>max(1e-11,gap\*u\*v\*v):/if x>max(1e-10,gap*u*v*v):/g;s/y=c(v,True)/y=x/g' .tmp/cscan.py > .tmp/tcscan.py; OPENBLAS_NUM_THREADS=1 python3 -B .tmp/tcscan.py | tail -15; date
```
→
```
gap 2.609544214079027e-05 params 1e-05 0.00019054607179632481 0.95 4.487576552523566e-09 4.487576552523566e-09
gap 0.0003171052896241093 params 1e-05 0.00019054607179632481 0.99999 6.042195882640655e-08 6.042195882640655e-08
done!
Mon Dec 28 05:50:09 EST 2026
```

**2026-12-28T10:50:32Z** (+6:09:28) **MSG**

> The latest tests point to a useful extra freedom in the two-copy bound. A shift along a fitted mode leaves the physical amplitude unchanged but can lower the upper bound on the tail. I’ll derive the shift analytically and check its sign, including in the dilute examples where the unshifted bound fails.

**2026-12-28T10:53:58Z** (+6:12:54) **CMD** (exit 0)

```
date; cat submission/result.json
```
→
```
Mon Dec 28 05:53:58 EST 2026
{
  "verdict": "partial",
  "statement": "Let ρ = α sinh² r and β = [1+(2−α)sinh² r]/(1+ρ)². We prove a polynomial classical sampler for the full lossless threshold Gaussian boson law at α(3+ρ) ≥ 2, including equality, and throughout an open neig …
  "weakest_step": "For general fixed β > 1 away from the transition the global photon count estimates and macroscopic spin gap are missing. At some dilute parameters the independent-rotation second moment actually diverg …
}
```

**2026-12-28T10:55:33Z** (+6:14:29) **MSG**

> I found a way to use two exact constraints together. The inactive input modes contain no photons, and the unclicked output modes are in vacuum. Their rotation derivatives may let us identify the photon count in the fitted modes directly on true samples. I’m checking whether the resulting bounds are strong enough to replace the global count estimate.

**2026-12-28T10:59:26Z** (+6:18:22) **CMD** (exit 0)

```
[wrote file .tmp/locvar.py, 21 lines]
OPENBLAS_NUM_THREADS=1 python3 -B .tmp/locvar.py |head -35;date
```
→
```
bad 1e-05 1000.0 -2.3217667788344443e-09 fix 2.3171327425970233e-12
bad 3.1622776601683795e-05 316.22776601683796 -6.26270146852903e-11 fix 1.9679974436695467e-13
bad 3.1622776601683795e-05 1000.0 -2.0650963161727987e-09 fix 2.0609747327542723e-12
Mon Dec 28 05:59:26 EST 2026
```

**2026-12-28T10:59:37Z** (+6:18:33) **CMD** (exit 0)

```
python3 - [inline script, 5 lines]
date
```
→
```
(-k + 2*l*z)*(-k*l - k + 2*l*z)/(k*l**2)
Mon Dec 28 05:59:37 EST 2026
```

**2026-12-28T10:59:47Z** (+6:18:43) **CMD** (exit 0)

```
date
```
→
```
Mon Dec 28 05:59:47 EST 2026
[1 line(s) removed]
```

**2026-12-28T10:59:54Z** (+6:18:50) **CMD** (exit 0)

```
date; cat submission/result.json |tail -2
```
→
```
Mon Dec 28 05:59:54 EST 2026
  "weakest_step": "For general fixed β > 1 away from the transition the global photon count estimates and macroscopic spin gap are missing. At some dilute parameters the independent-rotation second moment actually diverg …
}
```

**2026-12-28T11:00:04Z** (+6:19:00) **CMD** (exit 0)

```
[appended to file progress.md, 7 lines]
wc -c progress.md; date
```
→
```
12344 progress.md
Mon Dec 28 06:00:04 EST 2026
```

**2026-12-28T11:00:09Z** (+6:19:05) **MSG**

> The count argument now has a candidate proof. It uses the two vacuum constraints to estimate derivatives along the fitted modes, then a smooth Fourier cutoff to discard distant photon counts. I’ll write it out with the error and root-selection bounds, since those are essential when summing over all masks.

**2026-12-28T11:01:57Z** (+6:20:53) **CMD** (exit 0)

```
[wrote file submission/null.md, 89 lines]
wc -c submission/null.md; date
```
→
```
14083 submission/null.md
Mon Dec 28 06:01:57 EST 2026
```

**2026-12-28T11:03:29Z** (+6:22:25) **MSG**

> I’ve derived estimates for every fixed power of the matched photon-count error. The next check is the center of that estimate. It comes from differentiating the fitted field with respect to the network, including how the three fitted directions move.

**2026-12-28T11:03:30Z** (+6:22:26) **CMD** (exit 0)

```
[appended to file submission/null.md, 50 lines]
wc -c submission/null.md; date
```
→
```
20227 submission/null.md
Mon Dec 28 06:03:30 EST 2026
```

**2026-12-28T11:04:05Z** (+6:23:01) **MSG**

> The divergence calculation gives the predicted center for the matched photon count. To finish the cutoff argument I also need to control multiplicities when the remaining modes are phase rotated. I’m using the fact that, up to an overall phase, only three columns change.

**2026-12-28T11:05:26Z** (+6:24:22) **CMD** (exit 0)

```
[wrote file submission/localize.md, 46 lines]
wc -c submission/localize.md; date
```
→
```
12864 submission/localize.md
Mon Dec 28 06:05:26 EST 2026
```

**2026-12-28T11:06:14Z** (+6:25:10) **MSG**

> The phase argument now controls the number of roots contributing to each mask even if the leading eigenvalue loses its gap after rotation. A cutoff with sufficiently fast Fourier decay should then let me remove distant counts while retaining the original amplitudes near the predicted count.

**2026-12-28T11:06:14Z** (+6:25:10) **CMD** (exit 0)

```
[appended to file submission/localize.md, 36 lines]
wc -c submission/localize.md; date
```
→
```
19395 submission/localize.md
Mon Dec 28 06:06:14 EST 2026
```

**2026-12-28T11:06:17Z** (+6:25:13) **CMD** (exit 0)

```
date; grep -n "omega" submission/null.md |head -8; cat .tmp/locvar.py
```
→
```
Mon Dec 28 06:06:17 EST 2026
25:For every fixed $\varepsilon>0$ sufficiently small, with the last divergence tolerances sufficiently small, there is a smooth scalar $\omega$ on the branches with $|\omega-\mu|<\varepsilon$ such that for each fixed in …
28:       \left\|P_S (N_0/m-\omega)^k\psi_n(U)\right\|^2
82:       \omega'=\sum_{i=1}^3
85:All are bounded scalar coefficients. It follows that $(\sum_i L_{E_{ii}}-\omega')^k f_n$ has integrated norm $O_k(\delta^{k/2})$. Indeed replace each difference $L_{E_{ii}}-\eta(E_{Zi})\eta(E_{iV})/\eta(E_{ZV})$ by ad …
87:To freeze the coefficients, use the same rule on products of first-order differences. In the product rule a derivative hitting a coefficient of another factor costs $\delta$ and leaves at most two fewer differences to …
exec(open('.tmp/cspin.py').read().split('    def crit')[0].replace('def get','def const')+'''
[… 13 lines omitted …]
if __name__=='__main__':
    for l in list(np.logspace(-5,3,17)):
        for u in list(np.logspace(-5,3,17)):
            c=const(l,u)
            if c is None:continue
            v=1-c['D0']*c['V']
            if v<0:print('bad',l,u,v,'fix',c['V2']*u)
```

**2026-12-28T11:06:28Z** (+6:25:24) **CMD** (exit 0)

```
[wrote file .tmp/qseries.py, 13 lines]
python3 -B .tmp/qseries.py; date
```
→
```
q 1e-05 min 9.99930002097947e-06 0 at [9.99930002e-06 2.99967002e-05 5.99910007e-05 9.99810018e-05
 1.49965504e-04] raw -0.044219201220408316 [-9.99990000e-06 -1.99993000e-05 -2.99982001e-05]
q 0.001 min -14.436164726793066 3076 at [0.00099302 0.00296717 0.00591067 0.00981183 0.01465907] raw -0.16998187082155725 [-0.000999   -0.00199301 -0.00298205]
q 0.01 min -1.3709510358570385 298 at [0.00932061 0.02686784 0.05164058 0.08272329 0.11927929] raw -0.17074708153397639 [-0.00989708 -0.01930621 -0.02825026]
q 0.05 min -0.2077729666337771 52 at [0.03489391 0.0858123  0.14105606 0.19364866 0.23970284] raw -0.17373884328402256 [-0.04717066 -0.0833491  -0.11088466]
q 0.1 min -0.061210738516282004 22 at [0.04756574 0.09562796 0.12892919 0.14523039 0.14707194] raw -0.1763387704736264 [-0.08767092 -0.13715274 -0.16308293]
q 0.2 min 0.009109960732719247 0 at [0.04       0.05186846 0.04468074 0.031407   0.01943907] raw -0.17772400388726922 [-0.14518519 -0.177724   -0.16890929]
q 0.3 min 0.021403385406901426 0 at [0.02172508 0.02140339 0.02273024 0.0325102  0.0496512 ] raw -0.1694446973145198 [-0.1694447  -0.15627154 -0.10847941]
q 0.5 min 0.02777777777777779 0 at [0.02777778 0.08933471 0.16316358 0.23369576 0.29553485] raw -0.1203703703703704 [-0.12037037  0.          0.1007284 ]
q 0.7 min 0.13380215754121713 0 at [0.13380216 0.31244544 0.4603149  0.57289401 0.65797765] raw 0.0 [0.04831468 0.26504785 0.39974227]
q 0.9 min 0.35074938037614817 0 at [0.35074938 0.67436144 0.89467624 1.04413754 1.1490669 ] raw 0.0 [0.32450649 0.64125939 0.81519166]
q 1 min 0.5 0 at [0.5        0.91087963 1.1712963  1.34057369 1.45622749] raw 0.0 [0.5        0.87962963 1.07986111]
Mon Dec 28 06:06:28 EST 2026
```

**2026-12-28T11:06:34Z** (+6:25:30) **CMD** (exit 0)

```
sed 's/ b=f/ a=np.cumsum(a)\n b=f/' .tmp/qseries.py >.tmp/qseries2.py; python3 -B .tmp/qseries2.py |head -16; date
```
→
```
q 1e-05 min 9.99930002097947e-06 0 at [9.99930002e-06 3.99960002e-05 9.99870009e-05 1.99968003e-04
 3.49933507e-04] raw -0.044219201220408316 [-9.99990000e-06 -1.99993000e-05 -2.99982001e-05]
q 0.001 min -25875.090322446384 5000 at [0.00099302 0.00396019 0.00987087 0.0196827  0.03434177] raw -0.16998187082155725 [-0.000999   -0.00199301 -0.00298205]
q 0.01 min -429.3618346358168 1045 at [0.00932061 0.03618844 0.08782902 0.17055231 0.2898316 ] raw -0.17074708153397639 [-0.00989708 -0.01930621 -0.02825026]
q 0.05 min -5.165874471914856 112 at [0.03489391 0.12070621 0.26176228 0.45541093 0.69511377] raw -0.17373884328402256 [-0.04717066 -0.0833491  -0.11088466]
q 0.1 min 0.04756574004507885 0 at [0.04756574 0.1431937  0.27212289 0.41735328 0.56442522] raw -0.1763387704736264 [-0.08767092 -0.13715274 -0.16308293]
q 0.2 min 0.04000000000000004 0 at [0.04       0.09186846 0.1365492  0.1679562  0.18739527] raw -0.17772400388726922 [-0.14518519 -0.177724   -0.16890929]
q 0.3 min 0.021725079654073762 0 at [0.02172508 0.04312847 0.0658587  0.0983689  0.1480201 ] raw -0.1694446973145198 [-0.1694447  -0.15627154 -0.10847941]
q 0.5 min 0.02777777777777779 0 at [0.02777778 0.11711248 0.28027606 0.51397182 0.80950667] raw -0.1203703703703704 [-0.12037037  0.          0.1007284 ]
q 0.7 min 0.13380215754121713 0 at [0.13380216 0.4462476  0.9065625  1.47945651 2.13743416] raw 0.0 [0.04831468 0.26504785 0.39974227]
q 0.9 min 0.35074938037614817 0 at [0.35074938 1.02511082 1.91978706 2.9639246  4.1129915 ] raw 0.0 [0.32450649 0.64125939 0.81519166]
q 1 min 0.5 0 at [0.5        1.41087963 2.58217593 3.92274961 5.37897711] raw 0.0 [0.5        0.87962963 1.07986111]
Mon Dec 28 06:06:34 EST 2026
```

**2026-12-28T11:06:45Z** (+6:25:41) **CMD** (exit 0)

```
[wrote file .tmp/checkF.py, 10 lines]
python3 -B .tmp/checkF.py; date
```
→
```
Traceback (most recent call last):
  File ".tmp/checkF.py", line 8, in <module>
    F=h-(1+h)*z -q-q*C1/z+C2/z-q*C2/z*K2/K1
NameError: name 'C2' is not defined. Did you mean: 'C1'?
Mon Dec 28 06:06:45 EST 2026
```

**2026-12-28T11:06:49Z** (+6:25:45) **CMD** (exit 0)

```
sed -i '/    F=/i\    C2=K1+K2' .tmp/checkF.py; OPENBLAS_NUM_THREADS=1 python3 -B .tmp/checkF.py;date
```
→
```
q=1e-06 h=0.01 F=0.0093429 Gap=0.0093907 extra=4.7884e-05
q=1e-06 h=0.1 F=0.057213 Gap=0.060416 extra=0.0032029
q=1e-06 h=1 F=0.053062 Gap=0.11415 extra=0.061091
q=1e-06 h=10 F=-0.082736 Gap=0.11214 extra=0.19487
q=1e-06 h=100 F=-0.071641 Gap=0.050291 extra=0.12193
q=1e-06 h=1e+04 F=-8.0791e-05 Gap=0.0065306 extra=0.0066114
q=0.09091 h=0.009091 F=0.0044128 Gap=0.0054946 extra=0.0010819
[… 11 lines omitted …]
q=0.9091 h=0.0009091 F=0.00036339 Gap=0.00043851 extra=7.5119e-05
q=0.9091 h=0.009091 F=0.0036499 Gap=0.0043999 extra=0.00075
q=0.9091 h=0.09091 F=0.038013 Gap=0.0454 extra=0.007387
q=0.9091 h=0.9091 F=0.47816 Gap=0.54465 extra=0.066485
q=0.9091 h=9.091 F=6.6756 Gap=7.2367 extra=0.56117
q=0.9091 h=909.1 F=775.35 Gap=830.39 extra=55.048
Mon Dec 28 06:06:49 EST 2026
```

**2026-12-28T11:07:03Z** (+6:25:59) **CMD** (exit 0)

```
sed 's/    print.*/    rr=K2\/K1;Y=2*u*u*(2*(C1-z)-K2-2*K3-(2*z-K1-2*K2)*rr\/u); H=2*u*(z+u*(C1-z-2*K3)+2*u*K2*rr);gain=Y*Y\/H*q\/z\/u**2;cost=q*C2\/z*rr; print("h=%.5g Fopt=%.5g gapopt=%.5g gain=%.5g cost=%.5g" %(h,F+gain,gap+gain,gain,cos …
```
→
```
h=0.01 Fopt=3.6652e+06 gapopt=3.6652e+06 gain=3.6652e+06 cost=0.00018693
h=0.1 Fopt=1.9796e+09 gapopt=1.9796e+09 gain=1.9796e+09 cost=0.011658
h=1 Fopt=1.6123e+11 gapopt=1.6123e+11 gain=1.6123e+11 cost=0.18488
h=10 Fopt=9.4984e+11 gapopt=9.4984e+11 gain=9.4984e+11 cost=0.62363
h=100 Fopt=7.463e+11 gapopt=7.463e+11 gain=7.463e+11 cost=0.90654
h=10000 Fopt=4.6594e+10 gapopt=4.6594e+10 gain=4.6594e+10 cost=0.99771
h=0.0090909 Fopt=0.022947 gapopt=0.024029 gain=0.018534 cost=0.001334
[… 11 lines omitted …]
h=0.00090909 Fopt=0.00048111 gapopt=0.00055623 gain=0.00011772 cost=0.00023743
h=0.0090909 Fopt=0.0048131 gapopt=0.0055631 gain=0.0011632 cost=0.0023635
h=0.090909 Fopt=0.048391 gapopt=0.055778 gain=0.010378 cost=0.022617
h=0.90909 Fopt=0.52768 gapopt=0.59416 gain=0.049515 cost=0.16174
h=9.0909 Fopt=6.9487 gapopt=7.5099 gain=0.27319 cost=0.48634
h=909.09 Fopt=840.84 gapopt=895.89 gain=65.499 cost=0.73765
Mon Dec 28 06:07:03 EST 2026
```

**2026-12-28T11:07:08Z** (+6:26:04) **CMD** (exit 0)

```
sed -i 's/\*rr\/u)/\*rr)/g' .tmp/checkG.py; OPENBLAS_NUM_THREADS=1 python3 -B .tmp/checkG.py; date
```
→
```
h=0.01 Fopt=0.0093464 gapopt=0.0093943 gain=3.5282e-06 cost=0.00018693
h=0.1 Fopt=0.058682 gapopt=0.061885 gain=0.0014693 cost=0.011658
h=1 Fopt=0.10137 gapopt=0.16246 gain=0.048311 cost=0.18488
h=10 Fopt=-0.0091615 gapopt=0.18571 gain=0.073575 cost=0.62363
h=100 Fopt=-0.055126 gapopt=0.066806 gain=0.016514 cost=0.90654
h=10000 Fopt=0.00011838 gapopt=0.0067298 gain=0.00019917 cost=0.99771
h=0.0090909 Fopt=0.0046268 gapopt=0.0057087 gain=0.00021408 cost=0.001334
[… 11 lines omitted …]
h=0.00090909 Fopt=0.00046073 gapopt=0.00053585 gain=9.7337e-05 cost=0.00023743
h=0.0090909 Fopt=0.0046157 gapopt=0.0053657 gain=0.00096578 cost=0.0023635
h=0.090909 Fopt=0.046966 gapopt=0.054353 gain=0.0089528 cost=0.022617
h=0.90909 Fopt=0.52768 gapopt=0.59416 gain=0.049515 cost=0.16174
h=9.0909 Fopt=6.7265 gapopt=7.2877 gain=0.050968 cost=0.48634
h=909.09 Fopt=775.35 gapopt=830.39 gain=0.0011994 cost=0.73765
Mon Dec 28 06:07:08 EST 2026
```

**2026-12-28T11:08:00Z** (+6:26:56) **CMD** (exit 0)

```
[wrote file .tmp/tstl.py, 18 lines]
OPENBLAS_NUM_THREADS=1 python3 -B .tmp/tstl.py
```
→
```
Mon Dec 28 06:08:00 EST 2026
q 1e-09 [(0.01, np.float64(-0.0099), np.float64(1.0), np.float64(2.0), np.int64(0)), (0.1, np.float64(-0.088), np.float64(1.0), np.float64(2.0), np.int64(0)), (0.3, np.float64(-0.2229), np.float64(1.0), np.float64(2.0),  …
q 0.001 [(0.01, np.float64(-0.0094), np.float64(1.0), np.float64(1.997), np.int64(0)), (0.1, np.float64(-0.0873), np.float64(1.0), np.float64(1.997), np.int64(0)), (0.3, np.float64(-0.2217), np.float64(1.0), np.float64(1 …
q 0.01 [(0.01, np.float64(-0.0083), np.float64(1.0), np.float64(1.9704), np.int64(0)), (0.1, np.float64(-0.0815), np.float64(1.0), np.float64(1.9704), np.int64(0)), (0.3, np.float64(-0.2119), np.float64(1.0), np.float64( …
q 0.1 [(0.01, np.float64(-0.0059), np.float64(1.0), np.float64(1.7355), np.int64(0)), (0.1, np.float64(-0.0476), np.float64(1.0), np.float64(1.7355), np.int64(0)), (0.3, np.float64(-0.1283), np.float64(1.0), np.float64(1 …
q 0.2 [(0.01, np.float64(-0.0031), np.float64(1.0), np.float64(1.5278), np.int64(0)), (0.1, np.float64(-0.0226), np.float64(1.0), np.float64(1.5278), np.int64(0)), (0.3, np.float64(-0.0555), np.float64(1.0), np.float64(1 …
q 0.4 [(0.9, np.float64(-0.1127), np.float64(0.5263), np.float64(0.794), np.int64(1)), (1, np.float64(-0.1727), np.float64(0.5), np.float64(0.7639), np.int64(1))]
q 0.6 [(0.1, np.float64(-0.0023), np.float64(0.9091), np.float64(0.9689), np.int64(1)), (0.3, np.float64(-0.0403), np.float64(0.7692), np.float64(0.8864), np.int64(1)), (0.6, np.float64(-0.1486), np.float64(0.625), np.fl …
q 0.8 [(0.01, np.float64(-0.0055), np.float64(0.9901), np.float64(0.8608), np.int64(1)), (0.1, np.float64(-0.0569), np.float64(0.9091), np.float64(0.831), np.int64(1)), (0.3, np.float64(-0.1772), np.float64(0.7692), np.f …
q 0.9 [(0.01, np.float64(-0.0089), np.float64(0.9901), np.float64(0.8004), np.int64(1)), (0.1, np.float64(-0.0875), np.float64(0.9091), np.float64(0.775), np.int64(1)), (0.3, np.float64(-0.2533), np.float64(0.7692), np.f …
q 0.999 [(0.01, np.float64(-0.0124), np.float64(0.9901), np.float64(0.748), np.int64(1)), (0.1, np.float64(-0.1198), np.float64(0.9091), np.float64(0.7261), np.int64(1)), (0.3, np.float64(-0.3338), np.float64(0.7692), np …
```

**2026-12-28T11:09:26Z** (+6:28:22) **MSG**

> The local count calculation simplified. Allowing a small complex shift in the coherent-state angle gives a strict curvature bound from the field stability inequality. That bound holds at every fixed point beyond the transition. I’ll document the derivation and isolate the remaining large-spin condition.

**2026-12-28T11:09:26Z** (+6:28:22) **CMD** (exit 0)

```
[wrote file submission/curvature.md, 33 lines]
wc -c submission/curvature.md; date
```
→
```
3581 submission/curvature.md
Mon Dec 28 06:09:26 EST 2026
```

**2026-12-28T11:09:41Z** (+6:28:37) **CMD** (exit 0)

```
[wrote file .tmp/ang.py, 11 lines]
python3 -B .tmp/ang.py; date
```
→
```
delta -a*z**2*(a - 1)**2*(a + l)/((z - 1)*(a*z + l)**2) p -a*z*(a + l)*(l + z)/(l*(z - 1)*(a*z + l))
1-K -a*z*(a - 1)*(-C1*l**2 + a*l*z**2 + a*z**2 + 2*l**2*z + l*z**2 + l*z)/(l*(z - 1)*(-C1*a*l + a**2*z**2 + 2*a*l*z - l*z))
Mon Dec 28 06:09:41 EST 2026
```

**2026-12-28T11:09:48Z** (+6:28:44) **CMD** (exit 0)

```
sed 's/    print.*/    a=u\/(1+u); print("l,u",l,u,"sign",2+1\/l+(a*l+a+l)*z\/l**2-C1\/z)/' .tmp/checkF.py > .tmp/checkA.py;OPENBLAS_NUM_THREADS=1 python3 -B .tmp/checkA.py;date
```
→
```
l,u 1e-06 9.999999999999999e-05 sign 1980477.334408882
l,u 1e-06 9.999999999999999e-06 sign 1842722.9179986368
l,u 1e-06 1e-06 sign 1329928.136207094
l,u 1e-06 1e-07 sign 355468.9358993033
l,u 1e-06 1e-08 sign -1283119.929276281
l,u 1e-06 1e-10 sign -5642311.080759846
l,u 0.1 10.0 sign 11.811972207827258
[… 11 lines omitted …]
l,u 10 1000 sign 1.0997430550795606
l,u 10 100 sign 1.097437376405312
l,u 10 10 sign 1.0750315961141588
l,u 10 1.0 sign 0.8978359298544223
l,u 10 0.1 sign 0.2107493022115292
l,u 10 0.001 sign -2.524529902374285
Mon Dec 28 06:09:48 EST 2026
```

**2026-12-28T11:12:19Z** (+6:31:15) **MSG**

> I found a gap in the first attempt to extend the angle bound. A quadratic upper bound overestimates the contribution of the third fitted direction in some dilute regimes. That direction is orthogonal to both matched vectors, so I can apply the photon-count argument to it separately and check the angle bound again.

**2026-12-28T11:12:19Z** (+6:31:15) **CMD** (exit 0)

```
[appended to file submission/curvature.md, 95 lines]
wc -c submission/curvature.md; date
```
→
```
14436 submission/curvature.md
Mon Dec 28 06:12:19 EST 2026
```

**2026-12-28T11:13:10Z** (+6:32:06) **MSG**

> The separate cutoff resolves the third-direction issue. The count analysis now works locally at every fixed filling and squeezing in the remaining region. The main unresolved estimate concerns large spin in the two-copy calculation. I’ll focus on that next.

**2026-12-28T11:13:10Z** (+6:32:06) **CMD** (exit 0)

```
[appended to file submission/curvature.md, 16 lines]
wc -c submission/curvature.md; date
```
→
```
21296 submission/curvature.md
Mon Dec 28 06:13:10 EST 2026
```

**2026-12-28T11:13:30Z** (+6:32:26) **CMD** (exit 0)

```
python3 - [inline script, 20 lines]
date
```
→
```
Mon Dec 28 06:13:30 EST 2026
```

**2026-12-28T11:13:37Z** (+6:32:33) **CMD** (exit 0)

```
cat .tmp/ctilt.py |head -75; date
```
→
```
import numpy as np
import math
from scipy.integrate import quad
from scipy.optimize import minimize_scalar,brentq
from numpy.polynomial.legendre import leggauss
xx,ww=leggauss(100)
def get(l,u,prt=False,iters=3):
[… 54 lines omitted …]
        for v in [.05,.25,.5,.8,.95,.999999]:
            crit(v,True,True)
    return crit
if __name__=='__main__':
 for l,u in [(.5,.5),(2,5),(.01,1),(.001,.01),(.05,.001),(.2,.1),(.01,.00001),(1,1e-5),(10,.1),(.1,30)]:
     get(l,u,True)
Mon Dec 28 06:13:37 EST 2026
```

**2026-12-28T11:13:58Z** (+6:32:54) **CMD** (exit 0)

```
[wrote file .tmp/badreg.py, 15 lines]
OPENBLAS_NUM_THREADS=1 python3 -B .tmp/badreg.py > .tmp/badreg.txt;cat .tmp/badreg.txt
```
→
```
Mon Dec 28 06:13:56 EST 2026
u 0.0001
0.98 0.0007626985859023443 0.044366873309786156 0.000106
0.99999 0.0011450475699382812 0.044366873309786156 0.0001693
0.999999999999 0.0011450475699382812 0.044366873309786156 0.0001691
u 0.00019306977288832496
0.98 0.0017190722018585747 0.044366873309786156 9.86e-05
[… 15 lines omitted …]
u 0.019306977288832496
u 0.03727593720314938
u 0.07196856730011514
u 0.13894954943731375
u 0.2682695795279725
u 0.5179474679231207
u 1.0
```

**2026-12-28T11:14:23Z** (+6:33:19) **CMD** (exit 0)

```
sed -e 's/from cspin import/from ctilt import/' -e 's/y=c(v,True)/y=x/' -e 's/\[-4,0\]/[-4,2]/' .tmp/badreg.py >.tmp/badreg2.py; OPENBLAS_NUM_THREADS=1 python3 -B .tmp/badreg2.py |head -50;date
```
→
```
u 0.0001
0.9 0.0007626985859023443 0.019684194472866134 2.36e-05
0.98 0.0005080218046913023 0.06660846290809161 0.0002581
0.99999 0.0007626985859023443 0.06660846290809161 0.0003537
0.999999999999 0.0007626985859023443 0.06660846290809161 0.0003536
u 0.00019306977288832496
0.9 0.0017190722018585747 0.019684194472866134 2.07e-05
[… 24 lines omitted …]
u 0.03727593720314938
u 0.07196856730011514
u 0.13894954943731375
u 0.2682695795279725
u 0.5179474679231207
u 1.0
Mon Dec 28 06:14:23 EST 2026
```

**2026-12-28T11:15:13Z** (+6:34:09) **CMD** (exit 0)

```
[wrote file .tmp/planes.py, 41 lines]
OPENBLAS_NUM_THREADS=1 python3 -B .tmp/planes.py; date
```
→
```
.tmp/planes.py:17: RuntimeWarning: overflow encountered in expm1
  H=np.expm1(a)**2 + np.exp(2*a)*np.expm1(b-2*a)
.tmp/planes.py:17: RuntimeWarning: invalid value encountered in multiply
  H=np.expm1(a)**2 + np.exp(2*a)*np.expm1(b-2*a)
u,h 0.0001 0.01 -1.469e-07 -4.57e-05 -0.0005504 -0.003568 -0.008728 -0.0196 -0.02247
u,h 0.0001 0.1 -4.598e-07 -5.9e-05 -0.000493 -0.002664 -0.006145 -0.01322 -0.01505
u,h 0.0001 1 7.001e-06 0.0007079 0.004509 0.0185 0.03682 0.06865 0.07616
[… 21 lines omitted …]
u,h 10 100 nan nan nan nan nan nan nan
u,h 100 0.01 2.169e-12 1.756e-10 3.416e-10 -1.242e-08 -1.038e-07 -3.098e-06 -0.0002468
u,h 100 0.1 -8.168e-13 -1.026e-10 -9.519e-10 -8.108e-09 -3.575e-08 -6.46e-07 -6.015e-05
u,h 100 1 -1.211e-13 nan nan nan nan nan nan
u,h 100 10 nan nan nan nan nan nan nan
u,h 100 100 nan nan nan nan nan nan nan
Mon Dec 28 06:15:13 EST 2026
```

**2026-12-28T11:15:20Z** (+6:34:16) **CMD** (exit 0)

```
date; sed "s/c(v)\[1\]/c(v)[0]/;s/H=np.expm1.*/H=np.expm1(a)**2 + np.exp(b)-np.exp(2*a)/" .tmp/planes.py >.tmp/old.py; OPENBLAS_NUM_THREADS=1 python3 -B .tmp/old.py |head -18
```
→
```
Mon Dec 28 06:15:20 EST 2026
u,h 0.0001 0.01 -2.529e-07 -1.958e-05 -8.717e-05 -0.0001601 -7.623e-05 0.0003077 0.000422
u,h 0.0001 0.1 -1.739e-06 -0.0001507 -0.0007146 -0.001586 -0.001429 0.0006916 0.001428
u,h 0.0001 1 -5.867e-06 -0.0005423 -0.002962 -0.009313 -0.01468 -0.0195 -0.02003
u,h 0.0001 10 -7.625e-06 -0.0007365 -0.004353 -0.01601 -0.0295 -0.05075 -0.05588
u,h 0.0001 100 -7.738e-06 -0.0007604 -0.004649 -0.01834 -0.0366 -0.0772 -0.1032
u,h 0.02 0.01 -2.322e-07 -1.939e-05 -8.762e-05 -0.0001846 -0.000207 -0.0006841 -0.002169
[… 5 lines omitted …]
u,h 0.2 0.1 -1.469e-06 -0.0001263 -0.0006092 -0.0016 -0.00263 -0.01002 -0.02538
u,h 0.2 1 -5.402e-06 -0.0005059 -0.002866 -0.01022 -0.02003 -0.05287 -0.09351
u,h 0.2 10 -1.099e-05 -0.00109 -0.006823 -0.02883 -0.06327 -0.1704 -0.2779
u,h 0.2 100 -3.025e-06 -0.000302 -0.001925 -0.008577 -0.0202 -0.06418 -0.1148
u,h 1 0.01 -1.121e-07 -9.43e-06 -5.427e-05 -0.0004003 -0.001972 -0.01876 -0.05296
u,h 1 0.1 -6.778e-07 -5.724e-05 -0.0002792 -0.0009876 -0.003042 -0.02324 -0.06248
u,h 1 1 -2.136e-06 -0.0002028 -0.001208 -0.005195 -0.01323 -0.0551 -0.1148
```

**2026-12-28T11:15:34Z** (+6:34:30) **CMD** (exit 0)

```
date; OPENBLAS_NUM_THREADS=1 python3 -B .tmp/old.py |tail -12
```
→
```
Mon Dec 28 06:15:33 EST 2026
u,h 1 10 -9.421e-07 -9.241e-05 -0.0005801 -0.00266 -0.00691 -0.02992 -0.0651
u,h 1 100 -1.149e-07 -1.131e-05 -7.14e-05 -0.0003319 -0.0008789 -0.004331 -0.01329
u,h 10 0.01 -4.263e-09 -3.138e-07 -1.229e-06 -7.323e-06 -6.439e-05 -0.002076 -0.01405
u,h 10 0.1 -1.15e-08 -1.028e-06 -5.756e-06 -2.786e-05 -0.0001072 -0.001695 -0.01092
u,h 10 1 -4.759e-09 -4.545e-07 -2.773e-06 -1.305e-05 -3.963e-05 -0.000415 -0.003391
u,h 10 10 -5.687e-10 -5.457e-08 -3.35e-07 -1.571e-06 -4.68e-06 -4.711e-05 -0.0005547
u,h 10 100 -5.789e-11 -5.558e-09 -3.413e-08 -1.601e-07 -4.759e-07 -4.773e-06 -7.508e-05
u,h 100 0.01 -1.442e-11 -1.267e-09 -6.933e-09 -3.354e-08 -1.366e-07 -3.144e-06 -0.0002469
u,h 100 0.1 -5.945e-12 -5.643e-10 -3.415e-09 -1.596e-08 -4.891e-08 -6.663e-07 -6.018e-05
u,h 100 1 -7.114e-13 -6.789e-11 -4.134e-10 -1.923e-09 -5.761e-09 -7.411e-08 -8.624e-06
u,h 100 10 -7.245e-14 -6.916e-12 -4.213e-11 -1.96e-10 -5.858e-10 -7.494e-09 -1.069e-06
u,h 100 100 -7.147e-15 -6.93e-13 -4.221e-12 -1.963e-11 -5.867e-11 -7.502e-10 -1.224e-07
```

**2026-12-28T11:17:37Z** (+6:36:33) **MSG**

> Conditioning on the clicked subspace gives a stronger spin bound in the dilute regime. I’m extending that calculation to the actual fitted estimator. If the small-parameter bounds are uniform in filling, this will cover all sufficiently weak fixed squeezing, including the examples where the independent-rotation second moment diverges.

**2026-12-28T11:17:37Z** (+6:36:33) **CMD** (exit 0)

```
[wrote file submission/subspace.md, 93 lines]
wc -c submission/subspace.md; date
```
→
```
13790 submission/subspace.md
Mon Dec 28 06:17:37 EST 2026
```

**2026-12-28T11:18:36Z** (+6:37:32) **MSG**

> The weak-squeezing argument closes uniformly in filling. It gives a positive squeezing threshold below which every fixed positive filling is covered. The proof gives existence of the threshold, with no numerical value or practical running-time estimate. I’ll add the argument to the submission and keep working on larger squeezing.

**2026-12-28T11:18:36Z** (+6:37:32) **CMD** (exit 0)

```
[wrote file submission/weak.md, 70 lines]
wc -c submission/weak.md; date
```
→
```
6678 submission/weak.md
Mon Dec 28 06:18:36 EST 2026
```

**2026-12-28T11:18:52Z** (+6:37:48) **CMD** (exit 0)

```
python3 - [inline script, 22 lines]
date
```
→
```
Mon Dec 28 06:18:52 EST 2026
[1 line(s) removed]
```

**2026-12-28T11:18:57Z** (+6:37:53) **CMD** (exit 0)

```
date; cat .tmp/old.py
```
→
```
Mon Dec 28 06:18:57 EST 2026
from locvar import const
import numpy as np
def coeff(l,u):
    c=const(l,u)
    if not c:return
    x=c['x'];p=c['p'];alpha=c['al'];w=x/(x+alpha);rho=c['rh'];z=c['z']
[… 28 lines omitted …]
        return z,y
    return rate
if __name__=='__main__':
 for u in [1e-4,.02,.2,1,10,100]:
    for h in [.01,.1,1,10,100]:
        c=coeff(u*h,u)
        print('u,h',u,h, ' '.join('%.4g'%c(v)[0] for v in [.01,.1,.25,.5,.7,.95,1-1e-8]))
```

**2026-12-28T11:20:49Z** (+6:39:45) **CMD** (exit 0)

```
python3 .tmp/planes.py; python3 .tmp/old.py
```
→
```
.tmp/planes.py:17: RuntimeWarning: overflow encountered in expm1
  H=np.expm1(a)**2 + np.exp(2*a)*np.expm1(b-2*a)
.tmp/planes.py:17: RuntimeWarning: invalid value encountered in multiply
  H=np.expm1(a)**2 + np.exp(2*a)*np.expm1(b-2*a)
u,h 0.0001 0.01 -1.469e-07 -4.57e-05 -0.0005504 -0.003568 -0.008728 -0.0196 -0.02247
u,h 0.0001 0.1 -4.598e-07 -5.9e-05 -0.000493 -0.002664 -0.006145 -0.01322 -0.01505
u,h 0.0001 1 7.001e-06 0.0007079 0.004509 0.0185 0.03682 0.06865 0.07616
[… 50 lines omitted …]
u,h 10 10 -5.687e-10 -5.457e-08 -3.35e-07 -1.571e-06 -4.68e-06 -4.711e-05 -0.0005547
u,h 10 100 -5.789e-11 -5.558e-09 -3.413e-08 -1.601e-07 -4.759e-07 -4.773e-06 -7.508e-05
u,h 100 0.01 -1.442e-11 -1.267e-09 -6.933e-09 -3.354e-08 -1.366e-07 -3.144e-06 -0.0002469
u,h 100 0.1 -5.945e-12 -5.643e-10 -3.415e-09 -1.596e-08 -4.891e-08 -6.663e-07 -6.018e-05
u,h 100 1 -7.114e-13 -6.789e-11 -4.134e-10 -1.923e-09 -5.761e-09 -7.411e-08 -8.624e-06
u,h 100 10 -7.245e-14 -6.916e-12 -4.213e-11 -1.96e-10 -5.858e-10 -7.494e-09 -1.069e-06
u,h 100 100 -7.147e-15 -6.93e-13 -4.221e-12 -1.963e-11 -5.867e-11 -7.502e-10 -1.224e-07
```

**2026-12-28T11:20:57Z** (+6:39:53) **MSG**

> The remaining proof comes down to a scalar inequality for correlations between two copies of the centered state. I’m checking whether it can be bounded uniformly, especially where the residual photon density is very small or very large.

**2026-12-28T11:21:54Z** (+6:40:50) **CMD** (exit 0)

```
sed 's/        zp=np.sqrt.*/        a=u\/(1+u); zp=(1+v)\/(1+a*v)/;s/        zm=np.sqrt.*/        zm=(1-v)\/(1-a*v)/' .tmp/old.py > .tmp/flat.py; python3 .tmp/flat.py
```
→
```
u,h 0.0001 0.01 4.837e-05 0.004813 0.02864 0.09328 0.1332 0.08048 0.01569
u,h 0.0001 0.1 3.845e-05 0.003993 0.02557 0.09575 0.1586 0.1625 0.1125
u,h 0.0001 1 1.904e-05 0.002188 0.01634 0.07854 0.1628 0.2611 0.2414
u,h 0.0001 10 1.76e-05 0.001966 0.01427 0.06777 0.1418 0.2329 0.2137
u,h 0.0001 100 1.896e-05 0.00201 0.01359 0.05872 0.1147 0.1633 0.1327
u,h 0.02 0.01 4.599e-05 0.00458 0.02731 0.08953 0.1289 0.07916 0.01557
u,h 0.02 0.1 3.633e-05 0.003776 0.02423 0.09113 0.1515 0.1546 0.1049
[… 16 lines omitted …]
u,h 10 10 -5.687e-10 -5.458e-08 -3.35e-07 -1.571e-06 -4.68e-06 -4.713e-05 -0.000556
u,h 10 100 -5.789e-11 -5.558e-09 -3.413e-08 -1.601e-07 -4.759e-07 -4.773e-06 -7.544e-05
u,h 100 0.01 -8.39e-12 -6.624e-10 -3.136e-09 -1.824e-08 -1.065e-07 -3.09e-06 -0.0002478
u,h 100 0.1 -5.938e-12 -5.636e-10 -3.411e-09 -1.594e-08 -4.887e-08 -6.663e-07 -6.055e-05
u,h 100 1 -7.114e-13 -6.789e-11 -4.134e-10 -1.923e-09 -5.761e-09 -7.411e-08 -8.728e-06
u,h 100 10 -7.245e-14 -6.916e-12 -4.213e-11 -1.96e-10 -5.858e-10 -7.494e-09 -1.089e-06
u,h 100 100 -7.147e-15 -6.93e-13 -4.221e-12 -1.963e-11 -5.867e-11 -7.502e-10 -1.241e-07
```

**2026-12-28T11:23:16Z** (+6:42:12) **MSG**

> I found two cancellations that matter for a rigorous numerical bound. At high brightness the leading terms cancel, and at very low filling some sites have anomalous second moments as large as their mean occupation after squaring. I’m rewriting the inequality to keep those cancellations exact.

**2026-12-28T11:24:06Z** (+6:43:02) **CMD** (exit 0)

```
sed 's/G(sp,zm)/G(zp,zm)/;s/log(sp)/log(zp)/;s/c(v)\[0\]/min(c(v))/' .tmp/old.py >.tmp/equal.py; OPENBLAS_NUM_THREADS=1 python3 .tmp/equal.py
```
→
```
u,h 0.0001 0.01 -2.529e-07 -4.638e-05 -0.0005663 -0.003688 -0.008923 -0.01947 -0.02215
u,h 0.0001 0.1 -1.739e-06 -0.0001507 -0.0007146 -0.002622 -0.005814 -0.01173 -0.01316
u,h 0.0001 1 -5.867e-06 -0.0005423 -0.002962 -0.009313 -0.01468 -0.0195 -0.02003
u,h 0.0001 10 -7.625e-06 -0.0007365 -0.004353 -0.01601 -0.0295 -0.05075 -0.05588
u,h 0.0001 100 -7.738e-06 -0.0007604 -0.004649 -0.01834 -0.0366 -0.0772 -0.1032
u,h 0.02 0.01 -2.322e-07 -4.55e-05 -0.0005555 -0.003626 -0.008827 -0.01993 -0.02413
u,h 0.02 0.1 -1.725e-06 -0.0001483 -0.0007052 -0.002578 -0.005796 -0.01254 -0.0158
[… 16 lines omitted …]
u,h 10 10 -5.687e-10 -5.457e-08 -3.35e-07 -1.571e-06 -4.68e-06 -4.711e-05 -0.0005547
u,h 10 100 -5.789e-11 -5.558e-09 -3.413e-08 -1.601e-07 -4.759e-07 -4.773e-06 -7.508e-05
u,h 100 0.01 -1.442e-11 -1.267e-09 -6.933e-09 -3.354e-08 -1.366e-07 -3.144e-06 -0.0002469
u,h 100 0.1 -5.945e-12 -5.643e-10 -3.415e-09 -1.596e-08 -4.891e-08 -6.663e-07 -6.018e-05
u,h 100 1 -7.114e-13 -6.789e-11 -4.134e-10 -1.923e-09 -5.761e-09 -7.411e-08 -8.624e-06
u,h 100 10 -7.245e-14 -6.916e-12 -4.213e-11 -1.96e-10 -5.858e-10 -7.494e-09 -1.069e-06
u,h 100 100 -7.147e-15 -6.93e-13 -4.221e-12 -1.963e-11 -5.867e-11 -7.502e-10 -1.224e-07
```

**2026-12-28T11:24:26Z** (+6:43:22) **CMD** (exit 0)

```
python3 - [inline script, 2 lines]
OPENBLAS_NUM_THREADS=1 python3 .tmp/up.py | head -26; date
```
→
```
u,h 0.0001 0.01 -2.436e-07 -4.546e-05 -0.0005608 -0.003667 -0.008886 -0.01941 -0.02209
u,h 0.0001 0.1 -1.157e-06 -9.379e-05 -0.0003754 -0.00139 -0.003607 -0.00814 -0.009295
u,h 0.0001 1 2.654e-06 0.0002815 0.001916 0.008575 0.01807 0.03592 0.04032
u,h 0.0001 10 1.496e-05 0.001435 0.00842 0.03074 0.05652 0.0968 0.1054
u,h 0.0001 100 2.097e-05 0.00199 0.01145 0.04011 0.07035 0.1051 0.09567
u,h 0.02 0.01 -2.232e-07 -4.462e-05 -0.0005501 -0.003606 -0.008794 -0.01988 -0.02408
u,h 0.02 0.1 -1.174e-06 -9.451e-05 -0.0003843 -0.001415 -0.003727 -0.009259 -0.01236
[… 13 lines omitted …]
u,h 10 0.01 -4.253e-09 -3.125e-07 -1.457e-06 -1.358e-05 -8.181e-05 -0.002105 -0.01404
u,h 10 0.1 -1.148e-08 -1.026e-06 -5.747e-06 -2.784e-05 -0.0001071 -0.001688 -0.01089
u,h 10 1 -4.756e-09 -4.541e-07 -2.772e-06 -1.305e-05 -3.961e-05 -0.0004138 -0.003388
u,h 10 10 -5.683e-10 -5.454e-08 -3.348e-07 -1.571e-06 -4.678e-06 -4.698e-05 -0.0005544
u,h 10 100 -5.785e-11 -5.555e-09 -3.412e-08 -1.6e-07 -4.757e-07 -4.76e-06 -7.504e-05
u,h 100 0.01 -1.442e-11 -1.267e-09 -6.933e-09 -3.354e-08 -1.366e-07 -3.144e-06 -0.0002468
Mon Dec 28 06:24:26 EST 2026
```

**2026-12-28T11:24:33Z** (+6:43:29) **CMD** (exit 0)

```
python3 - [inline script, 4 lines]
date
```
→
```
-t**3*(t - 2)/(t + 1)**2
Mon Dec 28 06:24:33 EST 2026
```

**2026-12-28T11:26:42Z** (+6:45:38) **MSG**

> I’ve reduced the test to a single trial choice for both bounds. That lets me factor out the spin variable squared before doing any numerical work. I’ll now try to certify the sign on parameter boxes with explicit rounding and integration errors.

**2026-12-28T11:28:12Z** (+6:47:08) **CMD** (exit 0)

```
[wrote file .tmp/sign.cpp, 149 lines]
wc -c .tmp/sign.cpp; date
```
→
```
4873 .tmp/sign.cpp
Mon Dec 28 06:28:12 EST 2026
```

**2026-12-28T11:29:23Z** (+6:48:19) **MSG**

> It will need to bound entire intervals, including the integration tail and parameter limits. A grid of successful point evaluations would leave the main claim open.

**2026-12-28T11:29:23Z** (+6:48:19) **CMD** (exit 0)

```
[appended to file .tmp/sign.cpp, 156 lines]
wc -c .tmp/sign.cpp; date
```
→
```
9670 .tmp/sign.cpp
Mon Dec 28 06:29:23 EST 2026
```

**2026-12-28T11:29:33Z** (+6:48:29) **CMD** (exit 0)

```
g++ -O3 -fopenmp -march=native -ffp-contract=off -fno-math-errno .tmp/sign.cpp -o .tmp/sign && for i in '0 .1 .9 .5' '0 .2 .1 .2' '1 .1 .02 .5' '0 0 .1 0' '0 .98 .01 .5'; do .tmp/sign $i 0 4 30; done; date
```
→
```
z 0.451046391+0.0163 X 0.548953609 W 1.2545482 R 0.0505321688 J -0.18583659 g 0.857177186 j 1.00856126 U1 0.374500155 N 1.01725275 v 0.75 w 0.0752725215 P 0.0574883522 D 0.998140988 E 0.887092094
main = -0.074534994727 +- 0 / 0 / 0.01292
main2 = 0.0366870755918 +- 0 / 0 / 0.0023556
main3 = -0.0287920001352 +- 0 / 0 / 0.027875
meas = 0.374636018384 +- 0 / 0 / 1.5281
extra = 0 +- 0 / 0 / 0
tot = 0.307996099114 +- 0 / 0 / 1.5712
[… 27 lines omitted …]
main2 = 0.00602309624669 +- 0 / 0 / 0.064821
main3 = -0.673476864952 +- 0 / 0 / 0.023531
meas = 0.125176131819 +- 0 / 0 / 0.047241
extra = -0.0187304805838 +- 0 / 0 / 0.012246
tot = -0.149650969971 +- 0 / 0 / 0.16554
n 99 time 152.72 us per iter upper 0.009406466
Mon Dec 28 06:29:33 EST 2026
```

**2026-12-28T11:29:44Z** (+6:48:40) **CMD** (exit 0)

```
sed -i 's/y=(y\*x+1)\/k/y=y*x\/k+1/' .tmp/sign.cpp; g++ -O3 -fopenmp -march=native -ffp-contract=off -fno-math-errno .tmp/sign.cpp -o .tmp/sign; for i in '0 .1 .9 .5' '1 .1 .02 .5' '0 0 .1 0' '0 .98 .01 .5'; do .tmp/sign $i 0 32; done; date
```
→
```
z 0.344541499+2.78e-05 X 0.655458501 W 1.09099581 R 0.109800739 J -0.150122562 g 0.821237707 j 1.00691596 U1 0.293712686 N 1.01353098 v 0.75 w 0.195826988 P 0.0678847619 D 0.997407808 E 0.854275367
main = -0.058520732222 +- 0 / 0 / 1.8373e-05
main2 = 0.051137365257 +- 0 / 0 / 4.6577e-06
main3 = -0.0784454561683 +- 0 / 0 / 5.487e-05
meas = 0.328183000229 +- 0 / 0 / 0.0014061
extra = 0 +- 0 / 0 / 0
tot = 0.242354177095 +- 0 / 0 / 0.001484
[… 19 lines omitted …]
main2 = 0.00580475687527 +- 0 / 0 / 0.0001205
main3 = -0.673265236876 +- 0 / 0 / 4.368e-05
meas = 0.125456555364 +- 0 / 0 / 7.0517e-05
extra = -0.0286792639252 +- 0 / 0 / 4.1399e-05
tot = -0.14963484602 +- 0 / 0 / 0.00028942
n 781 time 2111.2 us per iter upper -0.1779833
Mon Dec 28 06:29:44 EST 2026
```

**2026-12-28T11:30:05Z** (+6:49:01) **CMD** (exit 0)

```
[wrote file .tmp/qcheck.py, 45 lines]
wc -c .tmp/qcheck.py; date
```
→
```
1514 .tmp/qcheck.py
Mon Dec 28 06:30:05 EST 2026
```

**2026-12-28T11:30:07Z** (+6:49:03) **CMD** (exit 0)

```
OPENBLAS_NUM_THREADS=1 python3 .tmp/qcheck.py; date
```
→
```
0.34454145566342087 0.0728287271485088 0.1 0.9 1.090995731485031 0.06788476604469905 0.19582704632238368 0.75
J -0.15012254462809402 j 1.0069159579778355 N 1.0135309745663765 Ep 0.5363881235827409 g 0.5156442160706585 gt 0.5418975062983526 mt 0.7218686209784746 Ld 0.6364645500189875 Zh -0.3076458296681794
actual rate [-0.03332975  0.02220567]
E0 -0.08582883289354398
Y 0.1 L 0.004956732565175711 0.00495673256517571 K 0.010279592265831783 0.010279592265831783 A 0.1076347630751174 0.10763476307520321 b -0.004239206552919539 -0.004239206552883581 A2 0.10761325397471941 0.107613253974805 …
Y 1 L 0.03002213278006033 0.03002213278006033 K 0.0654753989371322 0.06547539893713221 A 0.06687756601955927 0.06687756601962605 b -0.13983250566806227 -0.13983250566804659 A2 0.0209889023015306 0.02098890230160822
Y 2 L 0.04022305485957177 0.040223054859571755 K 0.09310323254255248 0.0931032325425525 A 0.0865549221273337 0.08655492212735585 b -0.11949126019666101 -0.11949126019665755 A2 0.03603831805077521 0.03603831805080051
Y 4 L 0.04505643284972036 0.045056432849720364 K 0.11863172771820063 0.11863172771820063 A 0.10913811260557842 0.1091381126055771 b -0.07313552271532797 -0.07313552271532806 A2 0.07630309313608692 0.07630309313608544
Y 10 L 0.035363251572975915 0.035363251572975915 K 0.1490213429099701 0.1490213429099702 A 0.18151056457844222 0.18151056457844714 b -0.018797567111304314 -0.01879756711130416 A2 0.17540201410230105 0.17540201410230608
Mon Dec 28 06:30:07 EST 2026
```

**2026-12-28T11:30:19Z** (+6:49:15) **CMD** (exit 0)

```
sed -i 's/T gt=1-t\*e\*(R+v\*cp);/T gt=P0-t*e*(R+v*cp);/;s/T mt=1-t\*e\*(R-v\*cm);/T mt=P0-t*e*(R-v*cm);/' .tmp/sign.cpp; g++ -O3 -fopenmp -march=native -ffp-contract=off -fno-math-errno .tmp/sign.cpp -o .tmp/sign; for i in '0 .1 .9 .5' '1  …
```
→
```
z 0.344541499+2.78e-05 X 0.655458501 W 1.09099581 R 0.109800739 J -0.150122562 g 0.515644184 j 1.00691596 U1 0.293712686 N 1.01353098 v 0.75 w 0.195826988 P 0.0678847619 D 0.997407808 E 0.536388089
main = -0.058520732222 +- 0 / 0 / 1.8373e-05
main2 = 0.051137365257 +- 0 / 0 / 4.6577e-06
main3 = -0.0784454561683 +- 0 / 0 / 5.487e-05
meas = 0.0524990333029 +- 0 / 0 / 0.0010529
extra = 0 +- 0 / 0 / 0
tot = -0.0333297898304 +- 0 / 0 / 0.0011308
[… 19 lines omitted …]
main2 = 0.00580475687527 +- 0 / 0 / 0.0001205
main3 = -0.673265236876 +- 0 / 0 / 4.368e-05
meas = 0.125448733559 +- 0 / 0 / 7.0663e-05
extra = -0.0286792639252 +- 0 / 0 / 4.1399e-05
tot = -0.149642667825 +- 0 / 0 / 0.00028957
n 781 time 2067.2 us per iter upper -0.177991
Mon Dec 28 06:30:19 EST 2026
```

**2026-12-28T11:30:25Z** (+6:49:21) **CMD** (exit 0)

```
for i in '0 .1 .9 .5' '1 .1 .02 .5' '0 .02 .1 .02' '0 .98 .01 .5' '0 .95 .5 .05' '1 .55 .55 .6' '0 .5 .02 .99'; do echo $i; for r in .02 .01 .005; do .tmp/sign $i $r 30|tail -2; done; done; date
```
→
```
0 .1 .9 .5
tot = -0.0333298006826 +- 0.0051425 / 0.00055521 / 0.015932
n 732 time 2038.8 us per iter upper -0.01170053
tot = -0.0333298006826 +- 0.0025712 / 0.0001388 / 0.0043194
n 732 time 1975.6 us per iter upper -0.02630031
tot = -0.0333298006826 +- 0.0012856 / 3.47e-05 / 0.0022508
n 732 time 1980.8 us per iter upper -0.02975863
[… 35 lines omitted …]
tot = -0.0086873241372 +- 0.0089622 / 0.0017974 / 0.0086576
n 732 time 1932.3 us per iter upper 0.01072987
tot = -0.0086873241372 +- 0.0044811 / 0.00044936 / 0.0017843
n 732 time 1912.3 us per iter upper -0.001972544
tot = -0.0086873241372 +- 0.0022405 / 0.00011234 / 0.00078432
n 732 time 2308.3 us per iter upper -0.00555012
Mon Dec 28 06:30:25 EST 2026
```

**2026-12-28T11:31:17Z** (+6:50:13) **CMD** (exit 0)

```
[wrote file .tmp/cppmod.py, 24 lines]
python3 .tmp/cppmod.py
sed -n '1,/^int main/ { /^int main/!p; }' .tmp/sign.cpp > .tmp/sign.h
date
```
→
```
Mon Dec 28 06:31:17 EST 2026
```

**2026-12-28T11:31:47Z** (+6:50:43) **CMD** (exit 0)

```
[wrote file .tmp/cert.cpp, 93 lines]
wc -c .tmp/cert.cpp; date
```
→
```
2725 .tmp/cert.cpp
Mon Dec 28 06:31:47 EST 2026
```

**2026-12-28T11:32:02Z** (+6:50:58) **CMD** (exit 0)

```
date; cat .tmp/run0 .tmp/run1 |head -46; g++ -O3 -fopenmp -march=native -ffp-contract=off -fno-math-errno .tmp/sign.cpp -o .tmp/sign; for i in 0 .1 .5 .85 .99 1; do .tmp/sign 0 $i .01 .9999999 0 55 |tail -4; done
```
→
```
Mon Dec 28 06:31:57 EST 2026
side 0 h 0/16
0.865s #test 5499 #leaf 2858 #eval 547341 #esc 0 #split 205
side 0 h 1/16
3.574s #test 23153 #leaf 11813 #eval 2585272 #esc 0 #split 242
side 0 h 2/16
esc 0 a 0.0009765625 h 0.14160156 y 0.001953125 r 0.003906 n 18 x 0.01182 c -0.0024872 l 0.000252 r 0.0141
[… 52 lines omitted …]
extra = 0.00502199249034 +- 0 / 0 / 3.5058e-05
tot = -0.00947330906149 +- 0 / 0 / 0.00017092
n 204 time 1042.8 us per iter upper -0.009302394
meas = -0.969716658794 +- 0 / 0 / 5.2266e-05
extra = 0.00509795814197 +- 0 / 0 / 3.5052e-05
tot = -0.00961370866883 +- 0 / 0 / 0.00016955
n 204 time 1007.5 us per iter upper -0.009444155
```

**2026-12-28T11:32:07Z** (+6:51:03) **CMD** (exit 0)

```
for i in 0 .05 .10 .15 .17 .18 .19 .2 .22 .25 .3 .35 .4 .45; do echo $i; .tmp/sign 0 0 $i 0 0 128|tail -3; done; tail -4 .tmp/run0;tail -4 .tmp/run1; date
```
→
```
0
extra = -0.0222221593711 +- 0 / 0 / 9.2706e-07
tot = 1.1611267496e-12 +- 0 / 0 / 3.136e-05
n 471 time 2598.2 us per iter upper -0.02218987
.05
extra = -0.0155769629946 +- 0 / 0 / 8.2944e-07
tot = 0.00130426106742 +- 0 / 0 / 3.2093e-05
[… 51 lines omitted …]
esc 0 a 0.0029296875 h 0.27246094 y 0.080078125 r 0.003906 n 18 x 0.01108 c -0.001954 l 0.000158 r 0.0129
esc 0 a 0.0009765625 h 0.29199219 y 0.005859375 r 0.003906 n 18 x 0.01287 c -0.0019926 l 0.000195 r 0.0147
12.480s #test 98576 #leaf 51336 #eval 7405932 #esc 0 #split 42503
side 1 h 15/16
13.180s #test 104368 #leaf 54360 #eval 7903575 #esc 0 #split 43702
13.180s #test 104368 #leaf 54360 #eval 7903575 #esc 0 #split 43702
Mon Dec 28 06:32:07 EST 2026
```

**2026-12-28T11:32:17Z** (+6:51:13) **CMD** (exit 0)

```
g++ -O3 -fopenmp -march=native -ffp-contract=off -fno-math-errno .tmp/cert.cpp -o .tmp/cert && (OMP_NUM_THREADS=3 .tmp/cert 0 26 .015625 .015625 0 16 >.tmp/run0 & OMP_NUM_THREADS=3 .tmp/cert 1 26 .015625 .015625 0 16 > .tmp/run1; wait)
```

**2026-12-28T11:32:36Z** (+6:51:32) **CMD** (exit 0)

```
python3 - [inline script, 11 lines]
g++ -O3 -fopenmp -march=native -ffp-contract=off -fno-math-errno .tmp/cert.cpp -o .tmp/cert && OMP_NUM_THREADS=5 .tmp/cert 0 27 .015625 .015625 0 16 >.tmp/run0bis
```

**2026-12-28T11:32:49Z** (+6:51:45) **MSG**

> Two corners still need separate proofs, one where the spin and field both vanish, and one where the scales separate without bound. I’m working on those next.

**2026-12-28T11:33:28Z** (+6:52:24) **CMD** (exit 0)

```
[wrote file .tmp/dual.h, 84 lines]
wc -c .tmp/dual.h; date
```
→
```
2980 .tmp/dual.h
Mon Dec 28 06:33:28 EST 2026
```

**2026-12-28T11:33:43Z** (+6:52:39) **CMD** (exit 0)

```
[wrote file .tmp/critical.cpp, 18 lines]
wc -c .tmp/critical.cpp; date
```
→
```
857 .tmp/critical.cpp
Mon Dec 28 06:33:43 EST 2026
```

**2026-12-28T11:33:46Z** (+6:52:42) **CMD** (exit 0)

```
g++ -O3 -fopenmp -march=native -ffp-contract=off -fno-math-errno .tmp/critical.cpp -o .tmp/critical && OMP_NUM_THREADS=4 .tmp/critical 64 2 2 24
```
→
```
bad 1 1 1 dh -0.067314 +/- 0.06943 dv -0.029412 +/- 0.004961
bad 0 1 1 dh -0.064783 +/- 0.06966 dv -0.02847 +/- 0.004882
upper_h 0.004879 upper_v -0.02359 #failed 2
```

**2026-12-28T11:33:53Z** (+6:52:49) **CMD** (exit 0)

```
OMP_NUM_THREADS=5 .tmp/critical 64 4 2 40;date
```
→
```
upper_h -0.0359 upper_v -0.02505 #failed 0
Mon Dec 28 06:33:53 EST 2026
```

**2026-12-28T11:34:02Z** (+6:52:58) **CMD** (exit 0)

```
sed '/^int main/,$!d' .tmp/sign.cpp >.tmp/tmpmain; (echo '#include "sign.h"';cat .tmp/tmpmain)>.tmp/point.cpp; g++ -O3 -fopenmp -march=native -ffp-contract=off -fno-math-errno .tmp/point.cpp -o .tmp/point; for i in .01 .001 .0001 .00001 .00 …
```
→
```
.01
tot = -0.00178839369925 +- 0 / 0 / 1.6199e-05
n 475 time 1601.2 us per iter upper -0.001772195
tot = -0.0018822311513 +- 0 / 0 / 1.1118e-05
n 475 time 1749.6 us per iter upper -0.001871113
tot = -0.00230017612783 +- 0 / 0 / 9.065e-06
n 475 time 1511.2 us per iter upper -0.002291111
[… 29 lines omitted …]
tot = -1.95538415876e-08 +- 0 / 0 / 1.0813e-06
n 1070 time 3687.2 us per iter upper 1.061703e-06
tot = -2.05494493399e-08 +- 0 / 0 / 5.8135e-07
n 1070 time 3746.1 us per iter upper 5.608036e-07
tot = -2.49999250089e-08 +- 0 / 0 / 4.6159e-07
n 1070 time 3683.6 us per iter upper 4.365907e-07
Mon Dec 28 06:34:02 EST 2026
```

**2026-12-28T11:34:44Z** (+6:53:40) **CMD** (exit 0)

```
python3 - [inline script, 7 lines]
date
```
→
```
b*m*(m - 1)*(b**3*m**4 - b**3*m**3 - 4*b**2*m**3 + 2*b**2*m**2 + 4*b*m**2 - 2*b*m + 2)
b**2*m**3*(m - 1)*(2*b**10*m**14 - 10*b**10*m**13 + 20*b**10*m**12 - 20*b**10*m**11 + 10*b**10*m**10 - 2*b**10*m**9 - 24*b**9*m**13 + 108*b**9*m**12 - 192*b**9*m**11 + 168*b**9*m**10 - 72*b**9*m**9 + 12*b**9*m**8 + 120*b …
b**2*(3*b**10 + 16*b**9 + 68*b**8 - 340*b**7 - 1118*b**6 - 2236*b**5 + 16016*b**4 + 10296*b**3 + 84084*b**2 - 240240*b - 720720)/720720
Mon Dec 28 06:34:44 EST 2026
```

**2026-12-28T11:34:51Z** (+6:53:47) **CMD** (exit 0)

```
python3 - [inline script, 6 lines]
date
```
→
```
-b**2*(b**6 + 2*b**5 + 12*b**4 - 132*b**3 + 42*b**2 - 840*b + 2520)/2520
-b**2*m**3*(m - 1)*(b**6*m**8 - 3*b**6*m**7 + 3*b**6*m**6 - b**6*m**5 - 8*b**5*m**7 + 20*b**5*m**6 - 16*b**5*m**5 + 4*b**5*m**4 + 24*b**4*m**6 - 52*b**4*m**5 + 36*b**4*m**4 - 8*b**4*m**3 - 32*b**3*m**5 + 68*b**3*m**4 - 4 …
Mon Dec 28 06:34:51 EST 2026
```

**2026-12-28T11:35:41Z** (+6:54:37) **CMD** (exit 0)

```
date; head -8 .tmp/run1
```
→
```
Mon Dec 28 06:35:41 EST 2026
side 1 h 0/16
4.604s #test 17870 #leaf 9191 #eval 2537185 #esc 0 #split 8620
side 1 h 1/16
6.747s #test 31676 #leaf 16222 #eval 3782021 #esc 0 #split 15266
side 1 h 2/16
7.747s #test 41752 #leaf 21388 #eval 4378925 #esc 0 #split 20023
side 1 h 3/16
8.559s #test 51846 #leaf 26563 #eval 4866521 #esc 0 #split 24768
```

**2026-12-28T11:36:58Z** (+6:55:54) **CMD** (exit 0)

```
[wrote file .tmp/scale.py, 26 lines]
python3 .tmp/scale.py; date
```
→
```
Mon Dec 28 06:36:58 EST 2026
```

**2026-12-28T11:37:02Z** (+6:55:58) **CMD** (exit 0)

```
g++ -O3 -fopenmp -march=native -ffp-contract=off -fno-math-errno .tmp/scaled.cpp -o .tmp/scaled && OMP_NUM_THREADS=6 .tmp/scaled 1 32 0 0 6 14 > .tmp/runsc
```

**2026-12-28T11:37:17Z** (+6:56:13) **CMD** (exit 0)

```
OMP_NUM_THREADS=6 .tmp/scaled 1 32 0 0 14 46 >.tmp/runsc2
```

**2026-12-28T11:37:58Z** (+6:56:54) **MSG**

> The derivative check passed at the zero-spin corner. The rescaled calculation also passed down to a scale ratio of \(2^{-46}\). I found a pointwise inequality for the limiting one-site state that may cover the remaining tail. I’ll write out the error bounds and rerun the certificate before changing the verdict.

**2026-12-28T11:38:06Z** (+6:57:02) **CMD** (exit 0)

```
python3 - [inline script, 6 lines]
date; which clang-format || true
```
→
```
Mon Dec 28 06:38:06 EST 2026
```

**2026-12-28T11:38:41Z** (+6:57:37) **CMD** (exit 0)

```
[wrote file .tmp/driver, 105 lines]
wc -c .tmp/driver; date
```
→
```
3621 .tmp/driver
Mon Dec 28 06:38:41 EST 2026
```

**2026-12-28T11:39:00Z** (+6:57:56) **CMD** (exit 0)

```
[wrote file .tmp/finalcpp.py, 41 lines]
wc -c .tmp/finalcpp.py; date
```
→
```
2129 .tmp/finalcpp.py
Mon Dec 28 06:39:00 EST 2026
```

**2026-12-28T11:39:21Z** (+6:58:17) **CMD** (exit 143)

```
python3 .tmp/finalcpp.py && g++ -std=c++17 -O3 -fopenmp -ffp-contract=off -fno-fast-math -fno-math-errno -Wall -Wextra submission/spin_bound.cpp -o .tmp/spin_bound && OMP_NUM_THREADS=6 .tmp/spin_bound > .tmp/scalar.log
```
→
```
In function ‘T operator*(const T&, const T&)’,
    inlined from ‘T sq(const T&)’ at submission/spin_bound.cpp:65:33,
    inlined from ‘V inv(V)’ at submission/spin_bound.cpp:327:47:
submission/spin_bound.cpp:58:44: warning: ‘z’ may be used uninitialized [-Wmaybe-uninitialized]
   58 |   s.q[k]=a.q[k]*b.c+b.q[k]*a.c+a.l[i]*b.l[j]+(i==j?0:a.l[j]*b.l[i]);
      |                                       ~~~~~^
submission/spin_bound.cpp: In function ‘V inv(V)’:
[… 14 lines omitted …]
unresolved 1 0.0001220703125 1.11239142897e-16 0.00048828125
unresolved 1 0.0001220703125 2.22478285794e-16 0.00048828125
unresolved 1 0.0001220703125 5.561957144851e-17 0.00048828125
unresolved 1 0.0001220703125 2.780978572425e-17 0.00048828125
unresolved 1 0.0001220703125 1.390489286213e-17 0.00048828125
unresolved 1 0.0001220703125 6.952446431063e-18 0.00048828125
Terminated
```

**2026-12-28T11:40:38Z** (+6:59:34) **CMD** (exit 0)

```
[wrote file submission/scalar.md, 137 lines]
wc -c submission/scalar.md; date
```
→
```
9100 submission/scalar.md
Mon Dec 28 06:40:38 EST 2026
```

**2026-12-28T11:40:42Z** (+6:59:38) **CMD** (exit 0)

```
cat .tmp/scalar.log; date
```
→
```
critical boxes 512 largest derivative bounds -0x1.261ed55d25346p-5 -0x1.9a705e2061ee3p-6 failed 0
group 0 initial 4352 tests 72713 accepted leaves 34302 integration intervals 6804289 failed 0
group 1 initial 4096 tests 82657 accepted leaves 43179 integration intervals 5375781 failed 0
Mon Dec 28 06:40:42 EST 2026
```

**2026-12-28T11:40:53Z** (+6:59:49) **CMD** (exit 143)

```
if test "$(readlink /proc/10927/exe)" = "$PWD/.tmp/spin_bound"; then kill -TERM 10927; fi
sed -i 's/0\.00000000000001,H.c/\.00000000000001,H.c/g' .tmp/finalcpp.py
python3 .tmp/finalcpp.py
sed -i 's/T(){}/T():T(0.){}/' submission/spin_bound.cpp
grep -n 'step=' submission/spin_bound.cpp
g++ -std=c++17 -O3 -fopenmp -ffp-contract=off -fno-fast-math -fno-math-errno -Wall -Wextra submission/spin_bound.cpp -o .tmp/spin_bound && OMP_NUM_THREADS=6 .tmp/spin_bound > .tmp/scalar.log
```
→
```
166:   double step=(l+max(1.e-25,H.c))*1.25/n;
In function ‘T operator*(const T&, const T&)’,
    inlined from ‘T sq(const T&)’ at submission/spin_bound.cpp:65:33,
    inlined from ‘V inv(V)’ at submission/spin_bound.cpp:327:47:
submission/spin_bound.cpp:58:44: warning: ‘z’ may be used uninitialized [-Wmaybe-uninitialized]
   58 |   s.q[k]=a.q[k]*b.c+b.q[k]*a.c+a.l[i]*b.l[j]+(i==j?0:a.l[j]*b.l[i]);
      |                                       ~~~~~^
[… 21 lines omitted …]
unresolved 1 0.0001220703125 3.394749233918e-21 0.50048828125
unresolved 1 0.0001220703125 6.789498467835e-21 0.56298828125
unresolved 1 0.0001220703125 3.394749233918e-21 0.56298828125
unresolved 1 0.0001220703125 6.789498467835e-21 0.62548828125
unresolved 1 0.0001220703125 3.394749233918e-21 0.62548828125
unresolved 1 0.0001220703125 6.789498467835e-21 0.68798828125
Terminated
```

**2026-12-28T11:40:58Z** (+6:59:54) **MSG**

> I’ve adjusted the integration mesh and the reciprocal guard, and I’m rerunning it. The proof now gives the exact Gaussian integral and the algebra behind the quantities the code evaluates.

**2026-12-28T11:41:30Z** (+7:00:26) **CMD** (exit 0)

```
if test "$(readlink /proc/10958/exe)" = "$PWD/.tmp/spin_bound"; then kill -TERM 10958; fi
sed -i 's/y<1.e20/y<1.e26/' submission/spin_bound.cpp
g++ -std=c++17 -O3 -fopenmp -ffp-contract=off -fno-fast-math -fno-math-errno -Wall -Wextra submission/spin_bound.cpp -o .tmp/spin_bound && OMP_NUM_THREADS=6 .tmp/spin_bound > .tmp/scalar.log 2>.tmp/spinerr
```
→
```
In function ‘T operator*(const T&, const T&)’,
    inlined from ‘T sq(const T&)’ at submission/spin_bound.cpp:65:33,
    inlined from ‘V inv(V)’ at submission/spin_bound.cpp:327:47:
submission/spin_bound.cpp:58:44: warning: ‘z’ may be used uninitialized [-Wmaybe-uninitialized]
   58 |   s.q[k]=a.q[k]*b.c+b.q[k]*a.c+a.l[i]*b.l[j]+(i==j?0:a.l[j]*b.l[i]);
      |                                       ~~~~~^
submission/spin_bound.cpp: In function ‘V inv(V)’:
submission/spin_bound.cpp:327:21: note: ‘z’ declared here
  327 | inline V inv(V a){T z=inv(a.f);return {z,-sq(z)*a.d};}
      |                     ^
```

**2026-12-28T11:41:49Z** (+7:00:45) **CMD** (exit 0)

```
[appended to file submission/scalar.md, 98 lines]
wc -c submission/scalar.md; date
```
→
```
15972 submission/scalar.md
Mon Dec 28 06:41:49 EST 2026
```

**2026-12-28T11:41:57Z** (+7:00:53) **CMD** (exit 0)

```
date; cat .tmp/scalar.log; head .tmp/spinerr; g++ --version|head -1
```
→
```
Mon Dec 28 06:41:57 EST 2026
critical boxes 512 largest derivative bounds -0x1.261ed55d25346p-5 -0x1.9a705e2061ee3p-6 failed 0
group 0 initial 4352 tests 72713 accepted leaves 34302 integration intervals 6804289 failed 0
group 1 initial 4096 tests 82657 accepted leaves 43179 integration intervals 5375781 failed 0
group 2 initial 15872 tests 66264 accepted leaves 41068 integration intervals 29452158 failed 0
PASS
g++ (Ubuntu 11.4.0-1ubuntu1~22.04.5) 11.4.0
```

**2026-12-28T11:42:22Z** (+7:01:18) **MSG**

> The full box run passed with zero unresolved boxes, including the derivative checks and all dyadic intervals down to \(2^{-68}\). I’m finishing the analytic bound below that ratio and auditing the rounding argument.

**2026-12-28T11:42:22Z** (+7:01:18) **CMD** (exit 0)

```
date; cp .tmp/scalar.log submission/spin_bound.txt; head -27 submission/spin_bound.cpp
```
→
```
Mon Dec 28 06:42:22 EST 2026
// Verification of the spin inequality in scalar.md.
// Use binary64 round-to-nearest with contraction disabled. See rounding.md.
#include <limits>
#include <algorithm>
#include <array>
#include <cmath>
[… 13 lines omitted …]
// Taylor model in three box variables and one integration variable.
struct T {
  double c,l[4],q[10],r;
  T():T(0.){}
  T(double x): c(x),l{},q{},r(0){}
  T(double x,double err):c(x),l{},q{},r(err){}
  double d1()const{return abs(l[0])+abs(l[1])+abs(l[2])+abs(l[3]);}
```

**2026-12-28T11:43:29Z** (+7:02:25) **CMD** (exit 0)

```
[wrote file submission/thin.md, 80 lines]
wc -c submission/thin.md; date
```
→
```
5465 submission/thin.md
Mon Dec 28 06:43:29 EST 2026
```

**2026-12-28T11:43:36Z** (+7:02:32) **CMD** (exit 0)

```
python3 - [inline script, 6 lines]
date; head -27 submission/thin.md
```
→
```
Mon Dec 28 06:43:36 EST 2026
# The limit of unbounded scale separation
**Proved analytically.** We verify (2) of [scalar.md](scalar.md) strictly for $K=1$ and
\[
             0<H=a/q\le2^{-68}.
\]
Use the notation of that file, including the positive multiplier (3). In this part of the proof no conditional addition is needed. All estimates are uniform up to spin $v=1$.
[… 10 lines omitted …]
\begin{gathered}
 .99<W<3.4,\quad |R|<4,\quad 0\le c_\pm\le W/2,\qquad
        0\le G_t,G_m\le1/B<1.01,\quad 0\le g_+<2a,\\
 .12 e<U_1<4,\qquad |N-1|+|Y_c-1|\le 40a,\quad
 |j-1|\le 50a,\qquad
            |J|\le 3,\quad |2J+U_1|\le 300 a (e+U_1).
\end{gathered}                                                     \tag{1}
```

**2026-12-28T11:44:03Z** (+7:02:59) **CMD** (exit 0)

```
[appended to file submission/thin.md, 33 lines]
wc -c submission/thin.md; date
```
→
```
7792 submission/thin.md
Mon Dec 28 06:44:03 EST 2026
```

**2026-12-28T11:44:56Z** (+7:03:52) **MSG**

> The analytic tail bound now closes using the displaced vacuum–one-photon state.

**2026-12-28T11:44:57Z** (+7:03:53) **CMD** (exit 0)

```
[wrote file submission/rounding.md, 10 lines]
wc -c submission/rounding.md; date
```
→
```
442 submission/rounding.md
Mon Dec 28 06:44:57 EST 2026
```

**2026-12-28T11:45:12Z** (+7:04:08) **CMD** (exit 0)

```
cp submission/spin_bound.cpp .tmp/prior.cpp; sed -i 's/return {z,-sq(z)\*a.d};/return {z,(-a.d*z)*z};/' submission/spin_bound.cpp; g++ -std=c++17 -O3 -fopenmp -ffp-contract=off -fno-fast-math -fno-math-errno -Wall -Werror -Wextra submission …
```

**2026-12-28T11:45:47Z** (+7:04:43) **CMD** (exit 0)

```
[appended to file submission/rounding.md, 36 lines]
wc -c submission/rounding.md; date
```
→
```
7913 submission/rounding.md
Mon Dec 28 06:45:47 EST 2026
```

**2026-12-28T11:46:10Z** (+7:05:06) **CMD** (exit 0)

```
python3 - [inline script, 4 lines]
date
```
→
```
Mon Dec 28 06:46:10 EST 2026
```

**2026-12-28T11:46:36Z** (+7:05:32) **CMD** (exit 0)

```
sed -i '/^inline T unary.*{$/a\ check(a.n()<1.e28);' submission/spin_bound.cpp
cp .tmp/scalar.log submission/spin_bound.txt
g++ -std=c++17 -O3 -fopenmp -ffp-contract=off -fno-fast-math -fno-math-errno submission/spin_bound.cpp -o .tmp/spin_bound && OMP_NUM_THREADS=6 .tmp/spin_bound > .tmp/scalar.log && diff -u submission/spin_bound.txt .tmp/scalar.log
```

**2026-12-28T11:46:57Z** (+7:05:53) **CMD** (exit 0)

```
[appended to file submission/rounding.md, 28 lines]
wc -c submission/rounding.md; date
```
→
```
15037 submission/rounding.md
Mon Dec 28 06:46:57 EST 2026
```

**2026-12-28T11:47:02Z** (+7:05:58) **CMD** (exit 0)

```
date; cat submission/spin_bound.txt; head -9 submission/rounding.md; tail -67 submission/NOTES.md
```
→
```
Mon Dec 28 06:47:02 EST 2026
critical boxes 512 largest derivative bounds -0x1.264ae42ce0872p-5 -0x1.9a711b098acabp-6 failed 0
group 0 initial 4352 tests 72713 accepted leaves 34302 integration intervals 6804289 failed 0
group 1 initial 4096 tests 82657 accepted leaves 43179 integration intervals 5375781 failed 0
group 2 initial 15872 tests 66264 accepted leaves 41068 integration intervals 29452158 failed 0
PASS
# Verification of the scalar certificate
[… 38 lines omitted …]
23. [packet.md](packet.md) gives the coherent expansion after the three matches and the conditional lower bound. [radial.md](radial.md) proves a strict upper bound off the central counts and angles. [alignment.md](alignm …
24. [packetspin.md](packetspin.md) bounds the conditional rotation error at logarithmic harmonic degree. [packetcost.md](packetcost.md) proves polynomial cost by combining Gaussian contractions with a fixed number of loc …
**Extra diagnostics.** Run `python3 submission/spin_checks.py` for [independent finite-sector comparisons](spin_checks.txt) using exact reduced purities. These exercise both generating functions, dimensions and one-click …
25. [null.md](null.md) derives integrated photon-count moment estimates from the two vacuum constraints. [localize.md](localize.md) uses phase rotations and smooth filters to discard distant counts. [curvature.md](curvat …
26. [subspace.md](subspace.md) gives the sufficient scalar inequality after retaining the whole support of the residual measurement. [weak.md](weak.md) verifies it uniformly as the squeezing goes to zero.
## What is missing
The full endpoint is still open here for general fixed $\alpha(3+\rho)<2$ outside the additional regions above. The outstanding estimate in the present proof is a global tail bound for the spin of two copies, or an alter …
```

**2026-12-28T11:48:21Z** (+7:07:17) **CMD** (exit 0)

```
[appended to file submission/curvature.md, 11 lines]
wc -c submission/curvature.md; date
```
→
```
24858 submission/curvature.md
Mon Dec 28 06:48:21 EST 2026
```

**2026-12-28T11:48:28Z** (+7:07:24) **MSG**

> I found a conditioning issue in the two-phase argument. One phase rotates a column that the earlier proof had already fixed. I’ve moved the concentration step before that column is revealed, then conditioned on it for the probability calculation. This preserves the Haar law used at each step.

**2026-12-28T11:50:14Z** (+7:09:10) **MSG**

> The large-spin bound now covers the remaining parameter range. The interval calculation passed, and I have an analytic bound for the corner where the scales separate. I’ll check how those estimates connect to the sampler and update the main write-up so the full argument can be reviewed in order.

**2026-12-28T11:52:32Z** (+7:11:28) **MSG**

> The proof now separates two jobs. A determinant gives the sampler up to and including the transition. Beyond it, the algorithm estimates whole-mask probabilities and uses them in a local Markov chain. I’m documenting the error bound that lets this chain use estimates that are accurate on average.

**2026-12-28T11:52:32Z** (+7:11:28) **CMD** (exit 0)

```
[wrote file submission/theorem.md, 68 lines]
wc -c submission/theorem.md; date
```
→
```
7184 submission/theorem.md
Mon Dec 28 06:52:32 EST 2026
```

**2026-12-28T11:53:07Z** (+7:12:03) **CMD** (exit 0)

```
[appended to file submission/theorem.md, 31 lines]
wc -c submission/theorem.md; date
```
→
```
14262 submission/theorem.md
Mon Dec 28 06:53:07 EST 2026
```

**2026-12-28T11:54:04Z** (+7:13:00) **MSG**

> I’ve made the conditioning order explicit in the main proof. It also distinguishes two errors that need separate control. A missed fit costs true probability mass, while a spurious fit can assign weight to an unlikely string. The argument has to bound both before the sampler can use the estimates.

**2026-12-28T11:54:04Z** (+7:13:00) **CMD** (exit 0)

```
[appended to file submission/theorem.md, 38 lines]
wc -c submission/theorem.md; date
```
→
```
22300 submission/theorem.md
Mon Dec 28 06:54:04 EST 2026
```

**2026-12-28T11:54:21Z** (+7:13:17) **CMD** (exit 0)

```
[appended to file submission/theorem.md, 13 lines]
wc -c submission/theorem.md; date
```
→
```
24899 submission/theorem.md
Mon Dec 28 06:54:21 EST 2026
```

**2026-12-28T11:54:57Z** (+7:13:53) **MSG**

> I’ve written the integrated theorem and algorithm in `submission/theorem.md`. The proof chooses a finite switch size and several constants by existence for each fixed parameter tuple. I’ll keep that limitation prominent, along with the narrower scope of the executable reference sampler.

**2026-12-28T11:54:58Z** (+7:13:54) **CMD** (exit 0)

```
[wrote file .tmp/notesend, 7 lines]
wc -c .tmp/notesend; date
```
→
```
1283 .tmp/notesend
Mon Dec 28 06:54:58 EST 2026
```

**2026-12-28T11:54:58Z** (+7:13:54) **CMD** (exit 0)

```
python3 - [inline script, 11 lines]
grep -n '^#\|closure' submission/NOTES.md; date
```
→
```
1:# Polynomial classical sampling of lossless Gaussian boson clicks
3:## Result first
16:## Mechanism and endpoint
30:## Further results and earlier constructions
71:## Method log and checkable endpoint
105:**Update on the full spin range.** I am using the same trial for both spin bounds with multipliers $\sqrt{(1\pm v)(1\pm wv)}/(1\pm Pv)$. I have factored out $v^2$ exactly. I am combining a Taylor enclosure on compact …
107:**Update on closure.** The factorization and enclosure work on the entire remaining spin range. The two-phase version of the count cutoff uses concentration before revealing the third direction, as detailed in curvat …
109:## Proof map
156:27. [scalar.md](scalar.md) verifies the remaining scalar condition for **every** fixed $\beta>1$. The two trial exponents simplify to a single one-site calculation. [thin.md](thin.md) covers the extreme ratio using a …
158:## What remains open
Mon Dec 28 06:54:58 EST 2026
```

**2026-12-28T11:55:11Z** (+7:14:07) **CMD** (exit 0)

```
[wrote file submission/result.json, 5 lines]
wc -c submission/result.json; date
```
First lines of `submission/result.json` (5 lines):
```
{
  "verdict": "proved",
  "statement": "For every fixed positive squeezing, filling in (0,1], total-variation tolerance and allowed Haar failure fraction, we give a worst-case polynomial-time classical sampler for the full joint law of lossless
  "weakest_step": "The most delicate step is transferring conditional rotation estimates to the circuit-dependent field, including the two simultaneous phase changes, Jacobian and multiplicity bounds in localize.md, curv
}
```
→
```
1546 submission/result.json
Mon Dec 28 06:55:11 EST 2026
```

**2026-12-28T11:55:11Z** (+7:14:07) **CMD** (exit 0)

```
 date; cat submission/spin_bound.txt; grep -nE 'open|partial|remain(s|ing)|unresolved|only been proved' submission/*.md | grep -vE 'remaining (modes|sites|inputs|fields|count|variables|block|part|complement|coordinates|space|Haar|angles|vec …
```
→
```
Mon Dec 28 06:55:11 EST 2026
critical boxes 512 largest derivative bounds -0x1.264ae42ce0872p-5 -0x1.9a711b098acabp-6 failed 0
group 0 initial 4352 tests 72713 accepted leaves 34302 integration intervals 6804289 failed 0
group 1 initial 4096 tests 82657 accepted leaves 43179 integration intervals 5375781 failed 0
group 2 initial 15872 tests 66264 accepted leaves 41068 integration intervals 29452158 failed 0
PASS
[… 2 lines omitted …]
submission/continuation.md:49:We use a path from the critical point **downwards in squeezing** at fixed active count. Starting instead at zero squeezing could make the path traverse a fixed portion of the unresolved regi …
submission/entropy.md:3:**Proved analytically.** This file gives a scalar variational formula for the entropy density of the full click law and for a prefix of any fixed fraction. The proof uses a positive fraction of au …
submission/fixedplane.md:57:Also $B_h\le C_+$ by Cauchy–Schwarz and $C_+<2B_h$ since the bracket is at least $1/(2B_h)$. Thus the central hypotheses of logdegree.md hold throughout the unresolved fixed region. For the ot …
submission/mixing.md:135:Summing (7) gives at most $C_r J L\bar e^{1-1/q}+o(1)$ by concavity. Since $(J L)^{1/q}=O(1)$, (5) suffices. Generating the small discrete auxiliary laws to $O((m+2)^{-10})$ TV per step by dyadic …
submission/prior.md:7:The key distinction in the posted proof is between a trace and an operator norm on a fixed occupation degree. Its pair revelation argument is consistent with this distinction. For geometric variable …
submission/transfer.md:157:The proof gives existence of fixed polynomial bounds at each fixed point in this open region. Several constants, including the empirical margins, the fixed initialization depths and the size fo …
[2 line(s) removed]
```

**2026-12-28T11:55:36Z** (+7:14:32) **CMD** (exit 0)

```
python3 - [inline script, 22 lines]
date
```
→
```
Mon Dec 28 06:55:36 EST 2026
```

**2026-12-28T11:56:01Z** (+7:14:57) **CMD** (exit 0)

```
[wrote file .tmp/reportstart, 15 lines]
wc -c .tmp/reportstart; date
```
→
```
2937 .tmp/reportstart
Mon Dec 28 06:56:01 EST 2026
```

**2026-12-28T11:56:01Z** (+7:14:57) **CMD** (exit 0)

```
[wrote file .tmp/reproduction, 21 lines]
wc -c .tmp/reproduction; date
```
→
```
1257 .tmp/reproduction
Mon Dec 28 06:56:01 EST 2026
```

**2026-12-28T11:56:12Z** (+7:15:08) **CMD** (exit 0)

```
python3 - [inline script, 11 lines]
date; du -sh . .tmp; git status --short | head
```
→
```
Mon Dec 28 06:56:11 EST 2026
79M	.
?? progress.md
?? report.md
?? submission/
```

**2026-12-28T11:56:24Z** (+7:15:20) **MSG**

> I’ve started a clean rerun of the six Python comparisons and the C++ interval certificate. These check specific calculations.

**2026-12-28T11:57:05Z** (+7:16:01) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1
[wrote file .tmp/recheck.sh, 16 lines]
time bash .tmp/recheck.sh
```
→
```
certificate PASS
fraction_certificate PASS
spin_checks PASS
split_checks PASS
sampler_checks PASS
fiber_checks PASS
critical boxes 512 largest derivative bounds -0x1.264ae42ce0872p-5 -0x1.9a711b098acabp-6 failed 0
group 0 initial 4352 tests 72713 accepted leaves 34302 integration intervals 6804289 failed 0
group 1 initial 4096 tests 82657 accepted leaves 43179 integration intervals 5375781 failed 0
group 2 initial 15872 tests 66264 accepted leaves 41068 integration intervals 29452158 failed 0
PASS
Mon Dec 28 06:57:05 EST 2026
real	0m46.620s
[1 line(s) removed]
```

**2026-12-28T11:57:07Z** (+7:16:03) **CMD** (exit 0)

```
date; cat .tmp/spin.out; ps -o pid,etime,time,pcpu,nlwp,cmd -C spin_bound; sed -n '130,193p' submission/packet.md
```
→
```
Mon Dec 28 06:57:07 EST 2026
critical boxes 512 largest derivative bounds -0x1.264ae42ce0872p-5 -0x1.9a711b098acabp-6 failed 0
group 0 initial 4352 tests 72713 accepted leaves 34302 integration intervals 6804289 failed 0
group 1 initial 4096 tests 82657 accepted leaves 43179 integration intervals 5375781 failed 0
group 2 initial 15872 tests 66264 accepted leaves 41068 integration intervals 29452158 failed 0
PASS
    PID     ELAPSED     TIME %CPU NLWP CMD
[… 25 lines omitted …]
\[
                       e_i=m^{-1/2}+\sum_j|Y_{ij}|,
            \qquad \sum_i e_i^2=O(1).
\]
Write $B_i$ for the unnormalized operator $S_i$ at the central value divided by its central Hilbert–Schmidt norm. In differentiating the ket at $\zeta=C+\delta\zeta$, $h=M+\delta h$, after factoring out the scalar linear …
It follows that on any fixed rescaled ball the log has a quadratic expansion with remainder $O(\sum e_i^3)+o(1)$ times a constant depending on the ball. Rounding the radius changes the value at zero by a real bounded sca …
The same reasoning only needs the indicated moment and angular properties of the record. It does not require typicality in any conditional output distribution.
```

**2026-12-28T11:57:37Z** (+7:16:33) **MSG**

> All six Python comparisons matched their saved outputs. The rebuilt C++ verifier also matched, with zero failures across 512 derivative boxes and 118,549 accepted subdivisions. I’m checking the analytic bounds that cover the limiting cases outside those boxes.

**2026-12-28T11:59:23Z** (+7:18:19) **MSG**

> I found a way to strengthen the accuracy guarantee. A reversible chain can move both up and down the sequence of network sizes. That may keep errors at small sizes from setting a floor on the final TV error. I’ll test whether the argument works for inverse-polynomial tolerances across the full informative region.

**2026-12-28T11:59:53Z** (+7:18:49) **CMD** (exit 0)

```
[wrote file submission/excursion.md, 38 lines]
wc -c submission/excursion.md; date
```
→
```
4815 submission/excursion.md
Mon Dec 28 06:59:53 EST 2026
```

**2026-12-28T12:00:05Z** (+7:19:01) **MSG**

> The reversible-chain argument works by reversing each successful path. That bounds the mass arriving at every final mask by its estimated weight, even when earlier estimates are poor. I’m writing the proof that the chain reaches the final layer often enough within a polynomial step cap.

**2026-12-28T12:00:05Z** (+7:19:01) **CMD** (exit 0)

```
[appended to file progress.md, 9 lines]
wc -c progress.md; date
```
→
```
14005 progress.md
Mon Dec 28 07:00:05 EST 2026
```

**2026-12-28T12:00:44Z** (+7:19:40) **CMD** (exit 0)

```
[appended to file submission/excursion.md, 62 lines]
wc -c submission/excursion.md; date
```
→
```
11461 submission/excursion.md
Mon Dec 28 07:00:44 EST 2026
```

**2026-12-28T12:01:09Z** (+7:20:05) **CMD** (exit 0)

```
[appended to file submission/excursion.md, 13 lines]
wc -c submission/excursion.md; date
```
→
```
15170 submission/excursion.md
Mon Dec 28 07:01:09 EST 2026
```

**2026-12-28T12:01:43Z** (+7:20:39) **CMD** (exit 0)

```
[appended to file submission/theorem.md, 5 lines]
wc -c submission/theorem.md; date
```
→
```
25827 submission/theorem.md
Mon Dec 28 07:01:43 EST 2026
```

**2026-12-28T12:01:44Z** (+7:20:40) **CMD** (exit 0)

```
python3 - [inline script, 26 lines]
date
```
→
```
Mon Dec 28 07:01:43 EST 2026
[1 line(s) removed]
```

**2026-12-28T12:01:51Z** (+7:20:47) **MSG**

> The stronger accuracy argument is now in `submission/excursion.md`. A bound on the chain’s Dirichlet energy gives an inverse-polynomial chance of reaching the final layer. Together with path reversal, this lets both TV error and the allowed Haar failure fraction decrease as arbitrary fixed inverse powers. The polynomial runtime degree can depend on those powers.

**2026-12-28T12:02:19Z** (+7:21:15) **CMD** (exit 0)

```
cat .tmp/qcheck.py .tmp/checkA.py .tmp/checkF.py .tmp/checkG.py .tmp/ang.py .tmp/locvar.py; sed -n '101,147p' submission/field.md; sed -n '55,81p' submission/radial.md
```
→
```
from locvar import const
from equal import coeff
import numpy as np
def get(a,h,y):
 t=1-a;q=a*h;e=1-q
 c=const(q/e,a/t)
 z=c['z'];X=1-z;B=1-a*z;x=c['x']
[… 158 lines omitted …]
\]
To verify the expansion use
\[
 \begin{split}
 z&=\ell/u-2(1+u)\ell^2/u^2+
                       3(1+u)(2+u)\ell^3/u^3+O(\ell^4),\\
 K_1&=2\ell^2/u-6(1+u)\ell^3/u^2+O(\ell^4),\qquad
```

**2026-12-28T12:02:30Z** (+7:21:26) **CMD** (exit 0)

```
date; python3 -B -c 'import sympy;print(sympy.__version__)'; sed -n '110,168p' submission/fraction.md; sed -n '41,75p' submission/weak.md
```
→
```
Mon Dec 28 07:02:28 EST 2026
1.14.0
\[
        c d_C+e d_B=x,\qquad d_C=z/(1-z),\quad d_B=w z/(1-w z)
\]
where $z$ minimizes (3). The value at the real optimizer is the last term of (3) by substitution. Rounding the counts costs $O(\log m)$ by the modulus of continuity of $t\log t$ near zero, and there are only $O(m)$ summa …
\[
[… 64 lines omitted …]
           =\frac{f_0(w_b v)}{w_b}-f_0(v),\qquad w_b=x/(b+x).
\]
Use $w_\alpha,w_1\to0$, $w_p\to1/2$, with the formula continuous through both endpoints. Finally the infimum of $-v\sigma+\log\cosh\sigma$ is $-[f_0(v)+f_0(-v)]/2$. Adding gives
\[
                          \tfrac12 f_0(v)-2 f_0(v/2)<0,
\]
by the strict derivative comparison in Section 3 of fixedplane.md. At $v=1$ a sufficiently large finite $\sigma$ already gives strict negativity. Select a finite list of tilts by compactness. This proves (1) of subspace. …
```

**2026-12-28T12:02:54Z** (+7:21:50) **PATCH** apply_patch: submission/fraction.md (update, +7/-3 lines)

**2026-12-28T12:03:01Z** (+7:21:57) **MSG**

> I found and corrected a missing term in the curvature polynomial for the weighted determinant. Dividing by the coefficient of the varying parameter now gives a strictly decreasing comparison function. The corrected calculation preserves the transition and spectral gap used by the sampler. I’ll add symbolic checks for this and other long identities.

**2026-12-28T12:03:42Z** (+7:22:38) **CMD** (exit 0)

```
[wrote file submission/identities.py, 119 lines]
wc -c submission/identities.py; date
```
→
```
4273 submission/identities.py
Mon Dec 28 07:03:42 EST 2026
```

**2026-12-28T12:03:59Z** (+7:22:55) **CMD** (exit 0)

```
time python3 -B submission/identities.py
```
→
```
Exact rational identities 21
real	0m16.114s
```

**2026-12-28T12:04:03Z** (+7:22:59) **CMD** (exit 0)

```
sed -i 's/Matrix, Poly, S/Matrix, together, S/;s/residual = cancel(x-y)/residual = cancel(together(x-y))/;s/numerator = cancel(diff(w\*slope, w)\*((1+w)\*D)\*\*2)/numerator = cancel(together(diff(w*slope, w)*((1+w)*D)**2))/' submission/iden …
```
→
```
Exact rational identities 21
real	0m1.571s
```

**2026-12-28T12:04:45Z** (+7:23:41) **CMD** (exit 0)

```
[wrote file .tmp/scalarcheck, 75 lines]
wc -c .tmp/scalarcheck; date
```
→
```
2435 .tmp/scalarcheck
Mon Dec 28 07:04:45 EST 2026
```

**2026-12-28T12:04:50Z** (+7:23:46) **CMD** (exit 0)

```
python3 - [inline script, 4 lines]
time python3 -B submission/identities.py
```
→
```
Exact rational identities 35
real	0m4.736s
```

**2026-12-28T12:04:59Z** (+7:23:55) **MSG**

> The new symbolic checks passed 35 exact identities. They cover the corrected curvature sign, the field determinants, the vacuum derivative calculation, and the cancellations in the spin bound. I’ll include the script and distinguish these algebra checks from the interval proof of the inequalities.

**2026-12-28T12:06:12Z** (+7:25:08) **PATCH** apply_patch: submission/classical_sampler.py (update, +25/-1 lines)

**2026-12-28T12:06:12Z** (+7:25:08) **CMD** (exit 0)

```
PYTHONPATH=submission python3 -B - [inline script, 5 lines]
python3 -B submission/sampler_checks.py | diff - submission/sampler_checks.txt; date
```
→
```
large integer handling passed
Mon Dec 28 07:06:12 EST 2026
```

**2026-12-28T12:07:26Z** (+7:26:22) **CMD** (exit 0)

```
date; ls -lh submission; tail -54 submission/classical_sampler.py; cat .tmp/recheck.sh; cat report.md
```
→
```
Mon Dec 28 07:07:25 EST 2026
total 1.3M
-rw-r--r-- 1 36K Dec 28 07:01 NOTES.md
-rw-r--r-- 1 22K Dec 28 00:46 adaptive.md
-rw-r--r-- 1 13K Dec 28 05:31 alignment.md
-rw-r--r-- 1 9.2K Dec 28 02:37 blocks.md
-rw-r--r-- 1 2.9K Dec 28 00:12 certificate.py
[… 188 lines omitted …]
* Other background checks included [threshold versus parity sampling with Fock inputs](https://arxiv.org/pdf/2608.24008), [Gaussian hiding](https://arxiv.org/pdf/2608.19314), [anticoncentration in GBS](https://arxiv.org/ …
* In exploring possible derivative-to-TV estimates I also consulted [Eskenazis and Ivanisvili on Gaussian tail spaces](https://webusers.imj-prg.fr/~alexandros.eskenazis/reverse-freud.pdf) and [Mendel and Naor on spectral …
* For the local mixing result I compared [Crosson and Bowen, Theorem 1](https://arxiv.org/pdf/1703.10133) and the two ground-state sampling constructions of Bravyi and coauthors [using Metropolis](https://arxiv.org/pdf/2 …
* For the norm estimate I used the independent GOE strong convergence theorem of Schultz as stated immediately after [Collins and Male, Theorem 1.2](https://arxiv.org/pdf/1105.4345). The extension to paired quadratures i …
* I used GitHub and web search for the sources, curl and pdftotext for local reading, and Python, SymPy, NumPy and SciPy for exploratory algebra and checks. The Python checks use only the standard library. I used GCC and …
## What remains open
My main uncertainty is the scope for error in a long proof, especially in the root change of variables with the two simultaneous phase rotations and in the numerical enclosures. The later all-parameter proof has no unres …
```

**2026-12-28T12:07:33Z** (+7:26:29) **MSG**

> I’ll use the remaining time to audit the proof where the fitted field enters the sampling law and to test the finite-dimensional identities behind the rotation estimates.

**2026-12-28T12:07:39Z** (+7:26:35) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1
python3 -B submission/identities.py > submission/identities.txt && cat submission/identities.txt
python3 -B - [inline script, 7 lines]
python3 -B submission/sampler_checks.py | diff - submission/sampler_checks.txt
```
→
```
Exact rational identities 35
Traceback (most recent call last):
  File "<stdin>", line 1, in <module>
  File "submission/classical_sampler.py", line 17, in <module>
    from spin_checks import dim, flat_spin, input_spin, mask_spin, rise
ModuleNotFoundError: No module named 'spin_checks'
```

**2026-12-28T12:08:01Z** (+7:26:57) **PATCH** apply_patch: submission/split_checks.py (update, +6/-2 lines); submission/classical_sampler.py (update, +6/-2 lines)

**2026-12-28T12:08:02Z** (+7:26:58) **CMD** (exit 0)

```
set -e -o pipefail
python3 -B - [inline script, 7 lines]
python3 -B submission/sampler_checks.py | diff - submission/sampler_checks.txt
python3 -B submission/split_checks.py | diff - submission/split_checks.txt
date
```
→
```
large decimal test PASS
Mon Dec 28 07:08:02 EST 2026
```

**2026-12-28T12:08:34Z** (+7:27:30) **CMD** (exit 0)

```
python3 -B - [inline script, 23 lines]
date
```
→
```
Mon Dec 28 07:08:34 EST 2026
```

**2026-12-28T12:09:12Z** (+7:28:08) **MSG**

> The reference sampler now accepts rational entries with more than 4,300 digits. I tested a 5,001-digit input and reran the sampler and photon-split checks. Both matched their recorded outputs. I also documented the corrected curvature calculation in the report.

**2026-12-28T12:09:12Z** (+7:28:08) **CMD** (exit 0)

```
[wrote file submission/harmonic_checks.py, 201 lines]
wc -c submission/harmonic_checks.py; date
```
→
```
5024 submission/harmonic_checks.py
Mon Dec 28 07:09:12 EST 2026
```

**2026-12-28T12:09:22Z** (+7:28:18) **CMD** (exit 0)

```
time python3 -B submission/harmonic_checks.py | tee .tmp/harmonic_checks.txt
```
→
```
Exact block comparisons 438
Swapped adjoint cases 85
Harmonic pairs 3466
Matching labels 914
Mismatched labels with zero transform 2552
real	0m9.898s
```

**2026-12-28T12:09:45Z** (+7:28:41) **CMD** (exit 0)

```
[wrote file submission/harmonic_checks.md, 50 lines]
wc -c submission/harmonic_checks.md; date
```
→
```
3102 submission/harmonic_checks.md
Mon Dec 28 07:09:45 EST 2026
```

**2026-12-28T12:09:45Z** (+7:28:41) **CMD** (exit 0)

```
cp .tmp/harmonic_checks.txt submission/harmonic_checks.txt; date
```
→
```
Mon Dec 28 07:09:45 EST 2026
```

**2026-12-28T12:09:50Z** (+7:28:46) **MSG**

> The new rotation check passed all 438 cases. It compares direct two-color photon propagation with the harmonic expansion using exact rational arithmetic. All 2,552 pairs with mismatched labels gave zero, and the 914 matching pairs had the predicted coefficients. This checks the finite formulas. The asymptotic error bound still depends on the proof.

**2026-12-28T12:11:05Z** (+7:30:01) **MSG**

> I rechecked the two phase rotations in the change of variables. The proof fixes the first two directions, establishes concentration on the remaining Haar map, and only then conditions on the third direction. I’m also rerunning the spin certificate with wider rounding allowances to test its sensitivity.

**2026-12-28T12:11:05Z** (+7:30:01) **CMD** (exit 0)

```
cat .tmp/wider.out; date; python3 -B - [inline script, 13 lines]
ls -a | head -40; date
```
→
```
critical boxes 512 largest derivative bounds -0x1.264ac9d5b2948p-5 -0x1.9a71180c66b4ep-6 failed 0
group 0 initial 4352 tests 72713 accepted leaves 34302 integration intervals 6804289 failed 0
group 1 initial 4096 tests 82657 accepted leaves 43179 integration intervals 5375781 failed 0
Mon Dec 28 07:11:05 EST 2026
.
..
.git
[… 2 lines omitted …]
files
progress.md
report.md
submission
Mon Dec 28 07:11:05 EST 2026
[2 line(s) removed]
```

**2026-12-28T12:11:18Z** (+7:30:14) **CMD** (exit 0)

```
[wrote file .tmp/wider.py, 13 lines]
python3 -B .tmp/wider.py && g++ -std=c++17 -O3 -fopenmp -ffp-contract=off -fno-fast-math -fno-math-errno .tmp/wider.cpp -o .tmp/wider && OMP_NUM_THREADS=6 .tmp/wider > .tmp/wider.out && cat .tmp/wider.out;date
```
→
```
Mon Dec 28 07:10:43 EST 2026
critical boxes 512 largest derivative bounds -0x1.264ac9d5b2948p-5 -0x1.9a71180c66b4ep-6 failed 0
group 0 initial 4352 tests 72713 accepted leaves 34302 integration intervals 6804289 failed 0
group 1 initial 4096 tests 82657 accepted leaves 43179 integration intervals 5375781 failed 0
group 2 initial 15872 tests 66264 accepted leaves 41068 integration intervals 29452158 failed 0
PASS
Mon Dec 28 07:11:18 EST 2026
```

**2026-12-28T12:12:26Z** (+7:31:22) **MSG**

> The wider rounding allowances gave the same 118,549 accepted boxes and zero failures. Both derivative bounds stayed strictly negative. I’ll include the wider run as a reproducible sensitivity check alongside the original certificate.

**2026-12-28T12:12:26Z** (+7:31:22) **CMD** (exit 0)

```
[wrote file submission/wider.py, 32 lines]
wc -c submission/wider.py; date
```
→
```
1063 submission/wider.py
Mon Dec 28 07:12:26 EST 2026
```

**2026-12-28T12:12:57Z** (+7:31:53) **PATCH** apply_patch: submission/theorem.md (update, +1/-1 lines); submission/fixedplane.md (update, +11/-1 lines)

**2026-12-28T12:12:57Z** (+7:31:53) **CMD** (exit 0)

```
date; cat .tmp/wider.out
```
→
```
Mon Dec 28 07:12:57 EST 2026
critical boxes 512 largest derivative bounds -0x1.264ac9e6ba2d6p-5 -0x1.9a71180ee23bfp-6 failed 0
group 0 initial 4352 tests 72713 accepted leaves 34302 integration intervals 6804289 failed 0
group 1 initial 4096 tests 82657 accepted leaves 43179 integration intervals 5375781 failed 0
```

**2026-12-28T12:13:00Z** (+7:31:56) **CMD** (exit 0)

```
set -e; cp .tmp/wider.out .tmp/widerfirst.out; python3 -B submission/wider.py
g++ -std=c++17 -O3 -fopenmp -ffp-contract=off -fno-fast-math -fno-math-errno .tmp/wider.cpp -o .tmp/wider
OMP_NUM_THREADS=6 .tmp/wider > .tmp/wider.out && cp .tmp/wider.out submission/wider.txt && cat .tmp/wider.out; date
```
→
```
critical boxes 512 largest derivative bounds -0x1.264ac9e6ba2d6p-5 -0x1.9a71180ee23bfp-6 failed 0
group 0 initial 4352 tests 72713 accepted leaves 34302 integration intervals 6804289 failed 0
group 1 initial 4096 tests 82657 accepted leaves 43179 integration intervals 5375781 failed 0
group 2 initial 15872 tests 66264 accepted leaves 41068 integration intervals 29452158 failed 0
PASS
Mon Dec 28 07:13:00 EST 2026
```

**2026-12-28T12:13:14Z** (+7:32:10) **CMD** (exit 0)

```
[appended to file submission/rounding.md, 14 lines]
wc -c submission/rounding.md; date
```
→
```
15998 submission/rounding.md
Mon Dec 28 07:13:14 EST 2026
```

**2026-12-28T12:13:14Z** (+7:32:10) **CMD** (exit 0)

```
python3 -B - [inline script, 8 lines]
date
```
→
```
Mon Dec 28 07:13:14 EST 2026
```

**2026-12-28T12:13:20Z** (+7:32:16) **MSG**

> I found a shorter proof of the strict spectral separation needed after fitting the field. It uses Cauchy–Schwarz on a single exponential random variable, so the main sampling argument can skip the separate information-rate calculation for this step.

**2026-12-28T12:14:56Z** (+7:33:52) **MSG**

> The estimates keep the total photon number until the last step. I’m checking how much extra detector information can be returned with the mask, including sampling at a prescribed typical total. I’ll separate any such extension from the requested theorem.

**2026-12-28T12:15:31Z** (+7:34:27) **CMD** (exit 0)

```
[wrote file .tmp/mixconv.py, 14 lines]
python3 -B .tmp/mixconv.py; date
```
→
```
Mon Dec 28 07:15:29 EST 2026
(p**2*t**2*w**2 + p**2*t**2*w - p**2*t*w - p**2*t - 2*p*t**2*w**2 + 2*p*t*w**2 + 2*p*t - 2*p - t*w**2 - t*w + w + 1)/((t - 1)*(p**2*t - 1))
2*t*(2*p**5*t**3*w**3 + 4*p**5*t**3*w**2 + 2*p**5*t**3*w - 2*p**5*t**2*w**2 - 6*p**5*t**2*w - 4*p**5*t**2 + 2*p**5*t*w + 2*p**5*t - 9*p**4*t**3*w**3 - 10*p**4*t**3*w**2 - p**4*t**3*w + 7*p**4*t**2*w**3 + 16*p**4*t**2*w** …
2*b*(16*a**3*b**2*x**5 + 64*a**3*b**2*x**4 + 100*a**3*b**2*x**3 + 76*a**3*b**2*x**2 + 28*a**3*b**2*x + 4*a**3*b**2 + 16*a**3*b*x**6 + 80*a**3*b*x**5 + 172*a**3*b*x**4 + 204*a**3*b*x**3 + 140*a**3*b*x**2 + 52*a**3*b*x + 8 …
Mon Dec 28 07:15:31 EST 2026
```

**2026-12-28T12:16:14Z** (+7:35:10) **CMD** (exit 0)

```
[wrote file submission/mixed_sign.py, 29 lines]
wc -c submission/mixed_sign.py; date
```
→
```
1087 submission/mixed_sign.py
Mon Dec 28 07:16:14 EST 2026
```

**2026-12-28T12:16:34Z** (+7:35:30) **PATCH** apply_patch: submission/mixed_sign.py (update, +3/-2 lines)

**2026-12-28T12:16:36Z** (+7:35:32) **CMD** (exit 0)

```
time python3 -B submission/mixed_sign.py > submission/mixed_sign.txt && cat submission/mixed_sign.txt; date
```
→
```
real	0m1.301s
Positive integer terms 95
Degrees (a, b, x) (3, 3, 6)
Constant coefficient 2
Coefficient sum 12420
Value at (2,3,5) 95026500
Central identities 2
Mon Dec 28 07:16:36 EST 2026
```

**2026-12-28T12:16:42Z** (+7:35:38) **MSG**

> The detector extension looks stronger than I expected. At full filling, the calculation suggests that any fixed positive fraction of threshold detectors suffices, even when all the other detectors report exact photon counts. I’m checking the mixed-detector inequality and the polynomial cost of evaluating those outcomes.

**2026-12-28T12:16:47Z** (+7:35:43) **CMD** (exit 0)

```
time python3 -B submission/mixed_sign.py | tee .tmp/mixed_sign.txt; date
```
→
```
real	0m33.437s
Mon Dec 28 07:16:47 EST 2026
```

**2026-12-28T12:18:19Z** (+7:37:15) **CMD** (exit 0)

```
[wrote file submission/mixed.md, 122 lines]
wc -c submission/mixed.md; date
```
→
```
11075 submission/mixed.md
Mon Dec 28 07:18:19 EST 2026
```

**2026-12-28T12:19:15Z** (+7:38:11) **MSG**

> The mixed-detector sign check passed. After clearing positive denominators, the new polynomial has 95 positive coefficients and no negative ones. I’ll finish the sampling proof by checking how the logarithmically growing photon counts affect the cost of the contractions.

**2026-12-28T12:19:16Z** (+7:38:12) **CMD** (exit 0)

```
[appended to file submission/mixed.md, 55 lines]
wc -c submission/mixed.md; date
```
→
```
20161 submission/mixed.md
Mon Dec 28 07:19:16 EST 2026
```

**2026-12-28T12:19:46Z** (+7:38:42) **MSG**

> The mixed-detector proof is written. It gives a polynomial sampler at full filling whenever a fixed positive fraction of detectors still report clicks, and an explicit sufficient condition at partial filling. It also gives a statistical separation test when that condition fails. The test leaves general sampling complexity open there.

**2026-12-28T12:20:05Z** (+7:39:01) **CMD** (exit 0)

```
date; git status --short | head
```
→
```
Mon Dec 28 07:20:05 EST 2026
?? progress.md
?? report.md
?? submission/
[1 line(s) removed]
```

**2026-12-28T12:21:17Z** (+7:40:13) **CMD** (exit 0)

```
[appended to file submission/mixed.md, 6 lines]
wc -c submission/mixed.md; date
```
→
```
22089 submission/mixed.md
Mon Dec 28 07:21:17 EST 2026
```

**2026-12-28T12:21:17Z** (+7:40:13) **CMD** (exit 0)

```
[wrote file submission/marks.md, 61 lines]
wc -c submission/marks.md; date
```
→
```
10250 submission/marks.md
Mon Dec 28 07:21:17 EST 2026
```

**2026-12-28T12:22:46Z** (+7:41:42) **CMD** (exit 0)

```
date; wc -c submission/{marks,mixed}.md; tail -15 submission/mixed.md; cat submission/marks.md; cat .tmp/recheck.sh; cat submission/result.json
```
→
```
Mon Dec 28 07:22:46 EST 2026
10250 submission/marks.md
22089 submission/mixed.md
32339 total
Independence in the limiting Gaussian vector, including the two independent reference readouts at common $U$, follows by the same pairing calculation.
For $\beta_f<1$, $\sum_j v_{j,f}=V_f$ and $e^{V_f}$ equals (7). Apply the finite-polynomial approximation proof of [sampler §§1–3](sampler.md) on the typical set (3). For clarity, the joint likelihood including the total …
All constants in the algorithm may depend on the fixed limiting point and the requested error powers. The new sign calculation can be reproduced with SymPy by running
[… 66 lines omitted …]
cat .tmp/spin.out
date
{
  "verdict": "proved",
  "statement": "For every fixed positive squeezing, filling in (0,1], total-variation tolerance and allowed Haar failure fraction, we give a worst-case polynomial-time classical sampler for the full joint law of lossless …
  "weakest_step": "The most delicate step is transferring conditional rotation estimates to the circuit-dependent field, including the two simultaneous phase changes, Jacobian and multiplicity bounds in localize.md, curv …
}
```

**2026-12-28T12:22:50Z** (+7:41:46) **MSG**

> I’m checking how much photon-count information the sampler can return alongside the click mask. The proof for logarithmically many extra counts uses the existing weight estimator. For more counts near the transition, I’m checking the error estimate separately.

**2026-12-28T12:23:38Z** (+7:42:34) **CMD** (exit 0)

```
[appended to file submission/marks.md, 53 lines]
wc -c submission/marks.md; date
```
→
```
16091 submission/marks.md
Mon Dec 28 07:23:38 EST 2026
```

**2026-12-28T12:24:16Z** (+7:43:12) **CMD** (exit 0)

```
[appended to file submission/marks.md, 48 lines]
wc -c submission/marks.md; date
```
→
```
22370 submission/marks.md
Mon Dec 28 07:24:16 EST 2026
```

**2026-12-28T12:24:21Z** (+7:43:17) **MSG**

> The additional-count proof now covers \(m^{2/3-\xi}\) queried sites at the transition for every fixed \(\xi>0\). It also gives a sampler conditional on a prescribed even photon total near the mean. I’m checking how those results fit the main theorem and its accuracy guarantees.

**2026-12-28T12:24:50Z** (+7:43:46) **CMD** (exit 0)

```
python3 -B - [inline script, 37 lines]
date; sed -n '1,120p' submission/excursion.md
```
→
```
Mon Dec 28 07:24:49 EST 2026
# Arbitrary inverse powers for both tolerances
**Proved analytically from (A) of [theorem.md](theorem.md).** Fix $\beta>1$. For every fixed $A>0$ one can achieve
\[
                           \mathbb E_U\|Q_U-P_U\|_{\rm TV}
                                    \le m^{-A}                  \tag{1}
[… 70 lines omitted …]
Apply (6) to the arrival subprobability from §3, conditionally on the path and tables. Integrate over them. When summing over the attempt number, the chance given $U$ that each attempt is even made is bounded by one, wit …
## 5. Finite inputs, arithmetic and caps
Here are details of a finite implementation. All table entries can be dyadic with a polynomial number of bits as in (A), increasing the internal accuracy before flooring. The lower bound on each entry permits forming all …
For the continuous random circuits, first define the comparison process with exact unit vectors and exact Haar $U$. Generate each new column by normalizing a vector of independent complex normal entries. It can be couple …
For the alignment of each column choose the sign by an independent threshold as in growth §3. Use the same rule in the factorization of $U(U')^\dagger$. Condition on all earlier choices before each threshold. The probabi …
To make the estimates explicit even on an exceptional event in this coupling, consider artificial tables for which a failed matrix approximation is replaced by sufficiently accurate rounding of its exact comparison matri …
The procedure runs from size zero. It does not need to know $J$ or the constants in (5) to choose its loops. The proof of the evaluator still uses constants by existence, and (1) is eventual. The all-size guarantee for f …
[1 line(s) removed]
```

**2026-12-28T12:26:26Z** (+7:45:22) **MSG**

> The theorem and report now include the joint-count extensions. I’m reviewing the informative branch’s dependence on constants chosen by existence, especially whether a finite test could replace the unknown size at which the estimates become accurate.

**2026-12-28T12:29:03Z** (+7:47:59) **MSG**

> I found a way to test one part of the weight calculation at finite size. After fixing the fitted directions and the remaining measurement subspace, a two-copy calculation can check the mean-square error over rotations. I’m working out whether that can certify the full sampler, including the mass of masks the evaluator misses.

**2026-12-28T12:31:25Z** (+7:50:21) **CMD** (exit 0)

```
[wrote file submission/validation.md, 59 lines]
wc -c submission/validation.md; date
```
→
```
8484 submission/validation.md
Mon Dec 28 07:31:25 EST 2026
```

**2026-12-28T12:32:10Z** (+7:51:06) **CMD** (exit 0)

```
[appended to file submission/validation.md, 17 lines]
wc -c submission/validation.md; date
```
→
```
15012 submission/validation.md
Mon Dec 28 07:32:10 EST 2026
```

**2026-12-28T12:33:41Z** (+7:52:37) **MSG**

> The return experiment now gives a finite check for missed probability mass. It uses forward and reversed walks with the same top-level weights. The search for a passing setup has a polynomial expected-time argument. The original worst-case theorem still uses fixed constants chosen by existence.

**2026-12-28T12:33:41Z** (+7:52:37) **CMD** (exit 0)

```
[wrote file submission/twirltest.md, 61 lines]
wc -c submission/twirltest.md; date
```
→
```
13717 submission/twirltest.md
Mon Dec 28 07:33:41 EST 2026
```

**2026-12-28T12:33:47Z** (+7:52:43) **CMD** (exit 0)

```
date; head -15 submission/rectangular.md; ls .tmp/recheck.sh
```
→
```
Mon Dec 28 07:33:47 EST 2026
# A harmonic expansion after fixing one direction
**Proved analytically, including the evaluation algorithm.** We give exact finite identities for the next extension of [continuation.md](continuation.md). The estimate on the error from dropping high harmonics is in [sec …
Use $h$ spatial modes split into a top line $y$ and its complex orthogonal complement of dimension $B=h-1\ge2$. In an $n$-photon density matrix or observable $M$ let $M_{rs}$ be its block from $s$ to $r$ bulk photons. It …
## 1. Orthogonal decomposition of unequal blocks
Write $\mathcal L_{ab}=\operatorname{Hom}(\operatorname{Sym}^b\mathbb C^B,\operatorname{Sym}^a\mathbb C^B)$ with its Hilbert–Schmidt inner product. Define a lift $E:\mathcal L_{ab}\to\mathcal L_{a+1,b+1}$ by
\[
            E X=\frac{\sum_i a_i^\dagger X a_i}{\sqrt{(a+1)(b+1)}}
\]
where $a_i$ with a subscript is a bulk annihilator. Use $E^l$ for the successive lifts, $(E^*)^l$ for their adjoint in the reverse order. Each lift is an operator-norm contraction since $v\mapsto (a_i v)_i/\sqrt j$ on th …
\[
       (E^*)^l E^l X=\lambda_{ab}(l)X,\qquad
.tmp/recheck.sh
```

**2026-12-28T12:35:19Z** (+7:54:15) **MSG**

> The finite rotation calculation is written. It checks the error of a proposed estimate without enumerating click subsets. I’m now connecting that calculation to the fitted field, where a check at a single rotation could otherwise miss selection bias.

**2026-12-28T12:35:20Z** (+7:54:16) **CMD** (exit 0)

```
[wrote file submission/audit.md, 56 lines]
wc -c submission/audit.md; date
```
→
```
13307 submission/audit.md
Mon Dec 28 07:35:20 EST 2026
```

**2026-12-28T12:36:12Z** (+7:55:08) **CMD** (exit 0)

```
[appended to file submission/audit.md, 46 lines]
wc -c submission/audit.md; date
```
→
```
20518 submission/audit.md
Mon Dec 28 07:36:12 EST 2026
```

**2026-12-28T12:37:23Z** (+7:56:19) **CMD** (exit 0)

```
date; bash .tmp/recheck.sh
```
→
```
Mon Dec 28 07:36:20 EST 2026
certificate PASS
fraction_certificate PASS
spin_checks PASS
split_checks PASS
sampler_checks PASS
[… 3 lines omitted …]
mixed_sign PASS
critical boxes 512 largest derivative bounds -0x1.264ae42ce0872p-5 -0x1.9a711b098acabp-6 failed 0
group 0 initial 4352 tests 72713 accepted leaves 34302 integration intervals 6804289 failed 0
group 1 initial 4096 tests 82657 accepted leaves 43179 integration intervals 5375781 failed 0
group 2 initial 15872 tests 66264 accepted leaves 41068 integration intervals 29452158 failed 0
PASS
Mon Dec 28 07:37:23 EST 2026
[1 line(s) removed]
```

**2026-12-28T12:38:00Z** (+7:56:56) **MSG**

> The finite check now uses fresh rotations to test whether the observed weight has enough support at comparable Jacobian values. I’ve started a clean rerun of the exact checks and the compiled interval certificate while I finish the precision and runtime details.

**2026-12-28T12:38:01Z** (+7:56:57) **CMD** (exit 0)

```
[appended to file submission/audit.md, 47 lines]
wc -c submission/audit.md; date
```
→
```
35204 submission/audit.md
Mon Dec 28 07:38:01 EST 2026
```

**2026-12-28T12:38:18Z** (+7:57:14) **MSG**

> All nine Python checks matched their saved outputs. The rebuilt interval verifier passed all 512 derivative boxes and 118,549 accepted subdivisions with zero failures. These checks cover specific calculations.

**2026-12-28T12:38:18Z** (+7:57:14) **CMD** (exit 0)

```
date; ls -l report.md progress.md; python3 -B - [inline script, 9 lines]
head -20 submission/NOTES.md; git status --short |head -30; date
```
→
```
Mon Dec 28 07:38:18 EST 2026
-rw-r--r-- 1 14005 Dec 28 07:00 progress.md
-rw-r--r-- 1 20220 Dec 28 07:24 report.md
submission/fraction.md 1-z
eq mismatch submission/forward.md
submission/rates.md X+2aZ+a^2Y
submission/twocopy.md 1-x
[… 12 lines omitted …]
## Mechanism and endpoint
Write $s=\sinh^2r,\ \rho=\alpha s,\ \beta=[1+(2-\alpha)s]/(1+\rho)^2$. There is a transition for the full likelihood relative to its Haar average at
?? progress.md
?? report.md
?? submission/
Mon Dec 28 07:38:18 EST 2026
[1 line(s) removed]
```

**2026-12-28T12:38:29Z** (+7:57:25) **CMD** (exit 0)

```
date; grep -nF '\[' submission/forward.md|tail -12; grep -nF '\]' submission/forward.md|tail -12; python3 -B - [inline script, 6 lines]
grep -n -F '](' submission/{fraction,rates,twocopy}.md|grep -v 'md)'|head -10; date
```
→
```
Mon Dec 28 07:38:29 EST 2026
215:\[
224:\[
228:\[
232:\[
236:\[
248:\[
[… 49 lines omitted …]
submission/rates.md:124:also checked by [certificate.py](certificate.py). At $b=0$ either term is $y^{18}(1+y)^7(2+y)$. Here $y\to\rho$ and $b\sim\rho z/2\sim x/(2+\rho)$, giving the stated coefficient. Consequently
submission/twocopy.md:3:**Proved, with one exact polynomial sign check** in [certificate.py](certificate.py). The argument is for sequences. Let $n$ be even, $k/m\to\alpha>0$, $n/m\to\rho>0$ and $h/m\to\rho/(1+\rho)$, wh …
submission/twocopy.md:26:For clarity $I$ here denotes the **input**. The decomposition of $\mathcal H^{\otimes 2}$ under the same unitary on both factors is multiplicity free with highest weights $(n+J,n-J)$, $0\le J\le  …
submission/twocopy.md:61: \frac{[x^{s-a}](1-x)^{-b-l}}{G_s}
submission/twocopy.md:62: \frac{[y^{s-l+a}](1-y)^{-b-l}}{G_s}
submission/twocopy.md:218:**Computer-assisted exact check.** [certificate.py](certificate.py) differentiates the rational expression independently, verifies $T,V,D_0$ and expands this difference in $\mathbb Z[b,y]$. All  …
Mon Dec 28 07:38:29 EST 2026
```

**2026-12-28T12:38:52Z** (+7:57:48) **CMD** (exit 0)

```
python3 -B - [inline script, 31 lines]
date; du -sh submission .tmp; grep -n 'Finite' submission/NOTES.md|head -2; date
```
→
```
Mon Dec 28 07:38:52 EST 2026
1.5M	submission
19M	.tmp
16:**Finite validation, additional result.** There is also a version with a finite randomized check that dispenses with the unknown tuning and switch size. The search has **polynomial expected cost** at each fixed tuple. …
Mon Dec 28 07:38:52 EST 2026
[1 line(s) removed]
```

**2026-12-28T12:39:03Z** (+7:57:59) **CMD** (exit 0)

```
date; cat submission/result.json; tail -8 progress.md; ls -l submission/*txt|wc -l
```
→
```
Mon Dec 28 07:39:03 EST 2026
{
  "verdict": "proved",
  "statement": "For every fixed positive squeezing, filling in (0,1], total-variation tolerance and allowed Haar failure fraction, we give a worst-case polynomial-time classical sampler for the full joint law of lossless …
  "weakest_step": "The most delicate step is transferring conditional rotation estimates to the circuit-dependent field, including the two simultaneous phase changes, Jacobian and multiplicity bounds in localize.md, curv …
}
## 2026-12-28 07:00 EST
I have a computer-assisted proof of the full fixed-parameter endpoint. The two vacuum derivatives give integrated moment bounds and a pair of smooth count windows. The strictly local curvature and a shifted angular conto …
I wrote the assembled theorem in submission/theorem.md and updated the report and submission. All six Python outputs and the recompiled C++ certificate matched at 06:57. The current output is {"valid": true, "level": nul …
Next I am strengthening the informative branch to arbitrary inverse polynomial TV and Haar tolerances, using a reversible chain on a random path of circuits. I have a proof idea based on excursions and will check the err …
11
```

**2026-12-28T12:39:24Z** (+7:58:20) **CMD** (exit 0)

```
[wrote file submission/return_checks.py, 94 lines]
wc -c submission/return_checks.py; date
```
→
```
2959 submission/return_checks.py
Mon Dec 28 07:39:24 EST 2026
```

**2026-12-28T12:39:30Z** (+7:58:26) **CMD** (exit 0)

```
date; python3 -B submission/return_checks.py | tee submission/return_checks.txt; python3 -B submission/return_checks.py | diff - submission/return_checks.txt; date
```
→
```
Mon Dec 28 07:39:29 EST 2026
Reversible path identities and scaled domination verified
Exact tests 378
Mon Dec 28 07:39:30 EST 2026
```

**2026-12-28T12:39:42Z** (+7:58:38) **CMD** (exit 0)

```
python3 -B - [inline script, 25 lines]
date; du -sh .; find submission -name '*.pyc'; ls -l submission/*.txt; date
```
→
```
Mon Dec 28 07:39:42 EST 2026
83M	.
-rw-r--r-- 1 175 Dec 28 00:12 submission/certificate.txt
-rw-r--r-- 1 100 Dec 28 03:00 submission/fiber_checks.txt
-rw-r--r-- 1 116 Dec 28 00:49 submission/fraction_certificate.txt
-rw-r--r-- 1 136 Dec 28 07:09 submission/harmonic_checks.txt
[… 2 lines omitted …]
-rw-r--r-- 1 74 Dec 28 07:39 submission/return_checks.txt
-rw-r--r-- 1 146 Dec 28 01:39 submission/sampler_checks.txt
-rw-r--r-- 1 387 Dec 28 06:46 submission/spin_bound.txt
-rw-r--r-- 1 188 Dec 28 00:12 submission/spin_checks.txt
-rw-r--r-- 1 144 Dec 28 01:08 submission/split_checks.txt
-rw-r--r-- 1 387 Dec 28 07:13 submission/wider.txt
Mon Dec 28 07:39:42 EST 2026
[1 line(s) removed]
```

**2026-12-28T12:39:55Z** (+7:58:51) **MSG**

> I added an independent check of the return experiment. It propagated both walks on small graphs and verified the probability identities in 378 exact rational cases. I’m finishing the report and checking that all reproduction files and proof links are present.

**2026-12-28T12:39:55Z** (+7:58:51) **CMD** (exit 0)

```
[appended to file progress.md, 9 lines]
wc -c progress.md; date
```
→
```
16030 progress.md
Mon Dec 28 07:39:55 EST 2026
```

**2026-12-28T12:40:03Z** (+7:58:59) **CMD** (exit 0)

```
date
python3 -B - [inline script, 19 lines]
date
[1 line(s) removed]
```
→
```
Mon Dec 28 07:40:03 EST 2026
files 102
files not linked from other documents ['harmonic_checks.py', 'report.md', 'result.json', 'sampler_checks.py', 'split_checks.py']
size 1486206
verdict proved
Mon Dec 28 07:40:03 EST 2026
[1 line(s) removed]
```

**2026-12-28T12:40:15Z** (+7:59:11) **CMD** (exit 0)

```
date
python3 -B - [inline script, 7 lines]
date; git status --short
```
→
```
Mon Dec 28 07:40:15 EST 2026
Mon Dec 28 07:40:15 EST 2026
?? progress.md
?? report.md
?? submission/
[1 line(s) removed]
```

**2026-12-28T12:40:21Z** (+7:59:17) **CMD** (exit 0)

```
date; python3 -B - [inline script, 7 lines]
grep -nE "start|[Ss]tart|mechanism|[Bb]et" progress.md |head -3; date
```
→
```
Mon Dec 28 07:40:21 EST 2026
missing files set() unlinked files set()
Mon Dec 28 07:40:21 EST 2026
```

**2026-12-28T12:40:27Z** (+7:59:23) **CMD** (exit 0)

```
[appended to file progress.md, 5 lines]
wc -c progress.md; date
```
→
```
16380 progress.md
Mon Dec 28 07:40:27 EST 2026
```

**2026-12-28T12:40:40Z** (+7:59:36) **MSG** (final)

> **Verdict: proved, with computer assistance.** I submitted a proof claiming the full fixed-parameter sampling endpoint, including arbitrary inverse-polynomial TV and Haar failure tolerances.
>
> The proof identifies a transition at \(\alpha(3+\alpha\sinh^2 r)=2\). One region admits determinant-based rejection sampling. The other requires fitting a nonlinear field, bounding residual correlations, and sampling through a reversible chain.
>
> - [Main result and proof guide](submission/NOTES.md)
> - [Assembled theorem](submission/theorem.md)
> - [Report and reproduction commands](report.md)
> - [Machine-readable verdict](submission/result.json)
>
> All ten Python checks passed. The compiled interval certificate reported zero failures across 512 derivative boxes and 118,549 accepted subdivisions.
>
> **Important limitation:** This is an unreviewed research proof. The informative branch specifies a mathematical algorithm with existential worst-case constants. Its full executable implementation remains open. The conditional change-of-variables argument deserves particularly careful independent verification.
