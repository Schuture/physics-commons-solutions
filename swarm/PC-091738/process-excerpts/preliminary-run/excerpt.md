# Research process excerpt

- Agent: Codex CLI (0.177.3), model gpt-6.3-astra, reasoning effort "max"
- Run start 2026-12-31 23:27:28Z, end 2026-12-31 23:55:06Z (UTC; 0.46 h wall clock)
- Each entry: UTC timestamp, elapsed time since run start, then the item.
- Legend: **MSG** agent progress message · **CMD** command run (exit code, duration) with `→` output excerpt · **WEB** literature search/page open · **PATCH** file edit · **IMG** image viewed

**2026-12-31T23:27:34Z** (+0:00:06) **MSG**

> I’ll keep the search record and any calculations in the workspace.

**2026-12-31T23:27:42Z** (+0:00:14) **WEB** open https://arxiv.org/pdf/2611.10039

**2026-12-31T23:27:47Z** (+0:00:19) **WEB** open https://arxiv.org/pdf/2611.10039

**2026-12-31T23:28:06Z** (+0:00:38) **WEB** search: "Hubbard" "one hole" "QMA-hard" complexity Hubbard model square bipartite December 2026 | Hubbard "QMA-complete" "one-hole" doped ground state complexity charge gap hopping 2026 | "Hubbard" "QMA-hardness" bipartite graphs away half filling Kramers 2026

**2026-12-31T23:28:12Z** (+0:00:44) **CMD** (exit 0)

```
for a in gha goe wp; do head -90 .tmp/$a.txt; done; head -170 .tmp/ray.txt; head -100 .tmp/gro.txt
```
→
```
Skip to main content
HEXAGON
beta
Submit
Guidelines
About
[… 478 lines omitted …]
the curve: the projectors fix the doublon/holon occupations along the curve, while the remaining sites evolve with their full
Hubbard Hamiltonian.
tially small in Lx , the linear size along x. Specifically,           electrons. The key idea is to bound |Wµ (γ)| from above
|E(ϕ) − E(0)| ≤ C|ϕ|A⊥ e−cLx , where A⊥ is the trans-                 by Z(µ)gµ (γ), where gµ (γ) is a geometrical factor that
verse cross-sectional area and c scales as log(U/W ) and              depends only on the path γ. The partition function then
C is a constant.                                                      cancels out completely, reducing the bound to essentially
[2 line(s) removed]
```

**2026-12-31T23:28:22Z** (+0:00:54) **WEB** search: "Fermi-Hubbard" "QMA" December 2026 hardness without fields -Bose

**2026-12-31T23:28:22Z** (+0:00:54) **WEB** search: "Hubbard" "QMA-hard" "bipartite" fermionic -Bose -Hubbard-Stratonovich

**2026-12-31T23:28:23Z** (+0:00:55) **WEB** search: site:arxiv.org "one hole" "QMA" Hubbard model charge gap -Bose

**2026-12-31T23:28:24Z** (+0:00:56) **WEB** search: "one-hole" "QMA-complete" Hubbard fermions complexity Nagaoka -Bose

**2026-12-31T23:28:24Z** (+0:00:56) **WEB** search: site:arxiv.org Hubbard half filling efficient simulation after:2026-10-31 "Kramers" quantum monte carlo

**2026-12-31T23:28:26Z** (+0:00:58) **WEB** search: site:arxiv.org "Fermi-Hubbard" "QMA" after:2026-10-31 -Bose

**2026-12-31T23:28:27Z** (+0:00:59) **WEB** search: site:arxiv.org "charge gap" QMA complexity Hubbard after:2026-10-31

**2026-12-31T23:28:48Z** (+0:01:20) **MSG**

> The November algorithm estimates the ground energy over the full Fock space. I’ll check the step that identifies it with the half-filled energy, and whether any newer result reaches the one-hole sector.

**2026-12-31T23:29:03Z** (+0:01:35) **CMD** (exit 0)

```
tail -30 .tmp/hexs.txt; grep -E -i 'qma|computational complexity|algorithm|kramers|Lee.Yang|sampling|quantum monte carlo' .tmp/hexs.txt|cut -c1-230|head -50; python3 - [inline script, 2 lines]
ls -lh .tmp/*pdf; date
```
→
```
Version 2
A mix of human-written and AI-generated
text
Human understanding:
no parts
✓
Lean: Palomar
[… 28 lines omitted …]
-rw-r--r-- 1 725K Dec 31 18:28 .tmp/ghapdf.pdf
-rw-r--r-- 1 572K Dec 31 18:28 .tmp/goepdf.pdf
-rw-r--r-- 1 494K Dec 31 18:28 .tmp/gro.pdf
-rw-r--r-- 1 728K Dec 31 18:28 .tmp/og.pdf
-rw-r--r-- 1 682K Dec 31 18:28 .tmp/ray.pdf
-rw-r--r-- 1 275K Dec 31 18:28 .tmp/wppdf.pdf
Thu Dec 31 18:29:03 EST 2026
```

**2026-12-31T23:29:26Z** (+0:01:58) **WEB** search: "Hubbard" "charge gap" "QMA" complexity one electron -Bose -computing-electronic

**2026-12-31T23:29:27Z** (+0:01:59) **WEB** search: "Hubbard" "QMA" "half-filling" without magnetic field quantum complexity Hamiltonian -Bose 2026

**2026-12-31T23:29:27Z** (+0:01:59) **WEB** search: site:github.com QMA hardness "Hubbard" spin ground energy one hole -Bose

**2026-12-31T23:29:27Z** (+0:01:59) **WEB** search: "Kramers symmetry" Hubbard "classical simulation" 2026 fermionic Lee yang fixed filling

**2026-12-31T23:29:28Z** (+0:02:00) **WEB** search: site:journals.aps.org Hubbard Fermi ground energy QMA one-hole complexity -Bose

**2026-12-31T23:30:10Z** (+0:02:42) **CMD** (exit 0)

```
cat .tmp/list-quant-ph-2026-11.html; head -34 .tmp/guid.txt; cat .tmp/usrx.json|cut -c1-500; python3 - [inline script, 4 lines]
```
→
```
Skip to main
Communities
My dashboard
Log in
Sign up
Info:
[… 49 lines omitted …]
      <div class='meta'>
        <div class='list-title mathjax'><span class='descriptor'>Title:</span>
          Photonic implementation of the coexistence between Hardy nonlocality and KCBS contextuality enabled by local compatibility
        </div>
        <div class='list-authors'><a href="https://arxiv.org/search/quant-ph?searchtype=author&amp;query=He,+H">Haoran He</a>, <a href="https://arxiv.org/search/quant-ph?searchtype=author&amp;query=Zhang,+D">Dongkai Zhan …
        <div class='list-subjects'><span class='descriptor'>Subjects:</span>
          <spa
[1 line(s) removed]
```

**2026-12-31T23:30:32Z** (+0:03:04) **CMD** (exit 0)

```
date; tail -9 .tmp/novdec.log; tail -5 .tmp/list.log; python3 - [inline script, 2 lines]
```
→
```
Thu Dec 31 18:30:32 EST 2026
list-cond-mat.str-el-2026-11 400 text/html; charset=utf-8 80 https://arxiv.org/list/cond-mat.str-el/2026-11?show=5000  None
list-cs.CC-2026-12 400 text/html; charset=utf-8 80 https://arxiv.org/list/cs.CC/2026-12?show=5000  None
list-cs.CC-2026-11 400 text/html; charset=utf-8 80 https://arxiv.org/list/cs.CC/2026-11?show=5000  None
list-math-ph-2026-12 400 text/html; charset=utf-8 80 https://arxiv.org/list/math-ph/2026-12?show=5000  None
list-math-ph-2026-11 400 text/html; charset=utf-8 80 https://arxiv.org/list/math-ph/2026-11?show=5000  None
list-cs.DS-2026-12 400 text/html; charset=utf-8 80 https://arxiv.org/list/cs.DS/2026-12?show=5000  None
list-cs.DS-2026-11 400 text/html; charset=utf-8 80 https://arxiv.org/list/cs.DS/2026-11?show=5000  None
list-cond-mat.stat-mech-2026-12 400 text/html; charset=utf-8 80 https://arxiv.org/list/cond-mat.stat-mech/2026-12?show=5000  None
list-cond-mat.stat-mech-2026-11 400 text/html; charset=utf-8 80 https://arxiv.org/list/cond-mat.stat-mech/2026-11?show=5000  None
lst-quant-ph-2026-12-1 200 text/html; charset=utf-8 1236841 https://arxiv.org/list/quant-ph/2026-12?skip=2000&show=2000  Quantum Physics Dec 2026
lst-quant-ph-2026-11-0 200 text/html; charset=utf-8 3092071 https://arxiv.org/list/quant-ph/2026-11?show=2000  Quantum Physics Nov 2026
1
['QMA-completeness of uniform XXZ chains and dilute repulsive Fermi-Hubbard chains']
```

**2026-12-31T23:30:51Z** (+0:03:23) **MSG**

> I found a distinction that affects the reduction. A randomized estimate of the neutral energy can support the QMA verifier, but a deterministic many-one reduction must also set its thresholds deterministically. I’ll check how the proposed subproblems handle that step.

**2026-12-31T23:31:00Z** (+0:03:32) **CMD** (exit 0)

```
sed -n '36899,36918p;41529,41552p' .tmp/qph.txt; python3 .tmp/open.py pid https://research-information.bris.ac.uk/ws/portalfiles/portal/196096034/Final_Copy_2019_01_23_Piddock_S_PhD.pdf pm https://arxiv.org/pdf/1506.04014 cm https://arxiv.o …
```
→
```
Quantum Physics (quant-ph)
; Emerging Technologies (cs.ET)
[1720]
arXiv:2612.40049
[
pdf
,
[… 40 lines omitted …]
line 200 application/pdf 732846 https://arxiv.org/pdf/2612.40049                                                                     The Local Hamiltonian problem
cm 200 application/pdf 1607701 https://arxiv.org/pdf/1701.05182                                                        Universal quantum Hamiltonians
arXiv:1701.05182
pid 200 application/pdf 2210540 https://research-information.bris.ac.uk/ws/portalfiles/portal/196096034/Final_Copy_2019_01_23_Piddock_S_PhD.pdf  This electronic thesis or dissertation has been
downloaded from the University of Bristol Research
Portal
[1 line(s) removed]
```

**2026-12-31T23:31:05Z** (+0:03:37) **WEB** search: "Fermi-Hubbard" QMA-complete Hubbard at fixed particle number site dependent fields fermionic interaction | "one hole" Hubbard "QMA" hardness Fermi-Hubbard charge gap bipartite | polynomial-time algorithm Kramers partition function doped Hubbard fermion critical spin gap

**2026-12-31T23:31:16Z** (+0:03:48) **CMD** (exit 0)

```
[wrote file .tmp/novdec.py, 13 lines]
python3 .tmp/novdec.py >.tmp/novdec.log 2>&1
```

**2026-12-31T23:31:23Z** (+0:03:55) **CMD** (exit 0)

```
[wrote file .tmp/list.py, 17 lines]
python3 .tmp/list.py >.tmp/list.log 2>&1
```

**2026-12-31T23:32:13Z** (+0:04:45) **CMD** (exit 0)

```
[wrote file submission/check_ring.py, 83 lines]
OPENBLAS_NUM_THREADS=1 python3 submission/check_ring.py; date
```
→
```
U/t  last/t    Q-min        E3-E4        D1-Q         D2-Q
 12   1.00  0.011725312  0.399863404 -0.011725312 -0.011725312
 24   1.00  0.000000000  0.437150804  0.002487415  0.002487415
 24   0.00  0.008821775  0.440079731 -0.008821775 -0.002971696
 28   0.50  0.000003948  0.449036349 -0.000003948  0.003161680
 30   0.50  0.000000000  0.451663920  0.000387696  0.003151809
crossing U/t = 28.017606276893, first 6 spread = 6.66e-16, D2-Q = 0.0031617218, gap above 8 = 0.0267714084
[… 2 lines omitted …]
site 1 compressed Sz = [-0.34468305 -0.33312274 -0.20146722 -0.19459037  0.19459037  0.20146722
  0.33312274  0.34468305] operator error at least 0.07504634
site 2 compressed Sz = [-0.34468305 -0.33312274 -0.20146722 -0.19459037  0.19459037  0.20146722
  0.33312274  0.34468305] operator error at least 0.07504634
site 3 compressed Sz = [-0.40673349 -0.40531695 -0.40221507 -0.38519444  0.38519444  0.40221507
  0.40531695  0.40673349] operator error at least 0.01076952
Thu Dec 31 18:32:13 EST 2026
```

**2026-12-31T23:32:26Z** (+0:04:58) **MSG**

> At the proposed crossing, even the best site misses the required spin operator by about 0.01077 in operator norm. I’ll put a reproducible bound in the report and check whether a larger cell avoids it.

**2026-12-31T23:32:32Z** (+0:05:04) **WEB** search: "Efficient classical simulation of Fermi-Hubbard models with Kramers symmetry" sign-free half-filled polynomial algorithm fixed magnetization canonical | fermionic Lee-Yang theorem algorithms Hubbard spin gap charge doping ground energy zero free 2026 Rayudu quantum model | December 2026 "charge gap" "Hubbard" rigorous bound Grover improvements Hubbard Mott gap 2026

**2026-12-31T23:32:52Z** (+0:05:24) **CMD** (exit 0)

```
grep -inE 'half filling|filling|sector|dop(ed|ing)|ground energy|repulsive|particle number' .tmp/ly.txt | head -40; head -28 .tmp/lyg.txt; for f in flg psp hp; do grep -A3 '^Abstract' .tmp/$f.txt | head -c1050;done; sed -n '40,56p' .tmp/kt. …
date
```
→
```
17:                                                   models such as the attractive Hubbard model, repulsive Hubbard model on bipartite graphs,
143:Efficient quantum algorithm for ground energy estimation. An immediate algorithmic
203:Repulsive Hubbard model on bipartite graphs. Another family consists of spinful repulsive
222:the repulsive interaction becomes attractive, and the staggered field becomes uniform, thereby
224:    The theorem generalizes to spinless repulsive bipartite Hubbard models as well. Take
237:Doped Hubbard model. The Hamiltonian in Eq. (10) has no chemical potential, so the system
239:is at half filling. One can also dope the system by adding a chemical potential −µ i (ni↑ + ni↓ ).
[… 51 lines omitted …]
1
Abstract
The quantum Monte Carlo (QMC) sign problem is a central barrier to unbiased simulation of frustrated quantum magnets, chiral spin materials, and doped correlated fermions. Existing results establish worst-case NP-hardnes …
Author comments:
Version 2
Provenance statement
Thu Dec 31 18:32:52 EST 2026
```

**2026-12-31T23:33:27Z** (+0:05:59) **CMD** (exit 0)

```
date; sed -n '1258,1265p' .tmp/ray.txt; grep -nE 'Theorem 4[56]|square lattice|geometrically' .tmp/cm.txt | tail -30
```
→
```
Thu Dec 31 18:33:27 EST 2026
                                               24
[CL26]      Xiaoyu Chen and Kuikui Liu. An fpras for counting common bases of two matroids,
            October 2026. arXiv:2610.06724.
[CRC+ 25]   Hongrui Chen, Cambyse Rouzé, Jielun Chen, Jiaqing Jiang, Samuel O. Scalet, Yongtao
            Zhan, Garnet Kin-Lic Chan, Lexing Ying, and Yu Tong. Convergence of the cumulant
            expansion and polynomial-time algorithm for weakly interacting fermions, 2025. arXiv:
[… 18 lines omitted …]
3491:using a subdivision gadget so that the crossing gadget fits on the square lattice.
3525:Heisenberg interaction on a square lattice can efficiently simulate any spatially
3537:edges of a 2D square lattice.
3606:lator Hamiltonian occur on a square lattice. As there exist families of spatially
3609:putation on a square lattice. For example, Heisenberg interactions are universal
3610:for quantum computation even when restricted to a 2D square lattice; as are
3874:            systems on a two-dimensional square lattice. Quantum Inf.
```

**2026-12-31T23:33:41Z** (+0:06:13) **WEB** search: "Heisenberg" "one-dimensional" QMA complete Heisenberg chain ladder without fields "QMA-hard" triangular strip spins Hamiltonian | "one-hole" "Hubbard model" spin permutation tree one hole ground energy bipartite Nagaoka finite U theorem square cactus kinetic ferromagnetism | antiferromagnetic exchange Hubbard ferromagnetic plaquette 3 electrons doublet quartet gap Nagaoka quantum computation quantum dots

**2026-12-31T23:33:46Z** (+0:06:18) **CMD** (exit 0)

```
python3 .tmp/open.py ch https://arxiv.org/pdf/2610.06724 wym https://harvest.aps.org/v2/journals/articles/10.1103/PhysRevB.98.180101/fulltext nag https://harvest.aps.org/v2/journals/articles/10.1103/PhysRev.147.392/fulltext gl https://arxiv …
```
→
```
gl 200 text/html; charset=utf-8 40422 https://arxiv.org/abs/cond-mat/9607126  [cond-mat/9607126] Nagaoka State and Degeneracy in the U=infinity Hubbard Model
wym 401 application/json 66 https://harvest.aps.org/v2/journals/articles/10.1103/PhysRevB.98.180101/fulltext  b'{"errors":[{"title":"10.1103/PhysRevB.98.180101 not authorized"}]}'
nag 401 application/json 63 https://harvest.aps.org/v2/journals/articles/10.1103/PhysRev.147.392/fulltext  b'{"errors":[{"title":"10.1103/PhysRev.147.392 not authorized"}]}'
Syntax Warning: Mismatch between font type and embedded font file
ch 200 application/pdf 927751 https://arxiv.org/pdf/2610.06724                                          An FPRAS for Counting Common Bases of Two Matroids
```

**2026-12-31T23:34:17Z** (+0:06:49) **WEB** search: "Exact results on itinerant ferromagnetism and the 15-puzzle problem" arxiv theorem square graphs | "Hubbard" "single hole" Nagaoka nonseparable graphs ferromagnetism tree plaquettes permutation cactus loops one-hole exact theorem | Hubbard Lieb spin reflection positivity balanced ground state half filled chemical potential bipartite hole gap theorem Kubo Kishi attractive spin gap one hole

**2026-12-31T23:34:20Z** (+0:06:52) **MSG**

> The November–December search now covers 10,450 distinct arXiv titles across six relevant categories. I also found a way to justify the half-filled sector directly and a separate route to its classical estimate using a recent counting theorem. I’ll spell out which claims still depend on preprints.

**2026-12-31T23:34:24Z** (+0:06:56) **CMD** (exit 0)

```
python3 .tmp/open.py nak https://arxiv.org/pdf/1804.02347 naka https://arxiv.org/abs/1804.02347 rav https://arxiv.org/pdf/2207.09498 mon https://www.rintonpress.com/journals/doi/QIC17.7-8-6.html arx https://arxiv.org/abs/2611.10039 argv htt …
```
→
```
naka 200 text/html; charset=utf-8 42877 https://arxiv.org/abs/1804.02347  [1804.02347] Exact Results on Itinerant Ferromagnetism and the 15-puzzle Problem
rav 200 application/pdf 746628 https://arxiv.org/pdf/2207.09498                                                         Exact Hole-induced Resonating-Valence-Bond Ground
arx 200 text/html; charset=utf-8 40060 https://arxiv.org/abs/2611.10039  [2611.10039] Efficient classical simulation of Fermi-Hubbard models with Kramers symmetry
argv 200 text/html; charset=utf-8 42851 https://arxiv.org/abs/2612.19847  [2612.19847] Rigorous lower bound on the Mott gap in the Hubbard model on arbitrary graphs
arg 200 text/html; charset=utf-8 40280 https://arxiv.org/abs/2609.23942  [2609.23942] Lee-Yang theorem for fermions
ref 200 text/html; charset=utf-8 42681 https://arxiv.org/abs/1701.05182  [1701.05182] Universal Quantum Hamiltonians
mon 465 text/html; charset=utf-8 4234 https://www.rintonpress.com/journals/doi/QIC17.7-8-6.html  Access Denied
nak 200 application/pdf 1589619 https://arxiv.org/pdf/1804.02347                                                               Exact Results on Itinerant Ferromagnetism an
```

**2026-12-31T23:34:51Z** (+0:07:23) **CMD** (exit 0)

```
PYTHONPATH=submission OPENBLAS_NUM_THREADS=1 python3 -B - [inline script, 7 lines]
date
```
→
```
3 28.0176 [-1.78077641 -0.28077641] 1.7807764064044158
[[0.40531695]
 [0.34468305]
 [0.34468305]
 [0.40531695]]
3 28.01762 [-1.78077641 -0.28077641] 1.7807764064044158
[[0.40531695]
[… 7 lines omitted …]
 [-0.38519444  0.40221507  0.40673349]]
2 28.01762 [-1.78077641 -1.78077632 -1.69219248 -0.94212169] 29.798396406404425
[[-0.38519445  0.40221507  0.40673349]
 [-0.20146722  0.19459037  0.33312274]
 [-0.20146722  0.19459037  0.33312274]
 [-0.38519445  0.40221507  0.40673349]]
Thu Dec 31 18:34:51 EST 2026
```

**2026-12-31T23:35:16Z** (+0:07:48) **CMD** (exit 0)

```
[wrote file submission/ring_certificate.py, 75 lines]
OPENBLAS_NUM_THREADS=1 python3 -B submission/ring_certificate.py; date
```
→
```
site 0 absolute compressed spectrum at left endpoint [0.3851944, 0.4022151, 0.405317, 0.4067335]
site 1 absolute compressed spectrum at left endpoint [0.1945904, 0.2014672, 0.3331227, 0.344683]
site 2 absolute compressed spectrum at left endpoint [0.1945904, 0.2014672, 0.3331227, 0.344683]
site 3 absolute compressed spectrum at left endpoint [0.3851944, 0.4022151, 0.405317, 0.4067335]
Verified the spin crossing bracket and contact error > 0.0106 on the bracket.
Thu Dec 31 18:35:16 EST 2026
```

**2026-12-31T23:35:23Z** (+0:07:55) **WEB** search: "t-J model" "QMA-hard" Hubbard doped fermions one hole sign exchange gap -Bose | "QMA" "Fermi-Hubbard model" "without" local magnetic fields hardness on a square lattice or bipartite graph -Bose | "QMA-hardness" "Fermi-Hubbard" charges one electron ionization energies gapped complexity Hamiltonian 2026 -Bose | computational complexity "charge gap" "QMA-complete" ground state fermionic doped Mott insulator QMA one-hole -Bose

**2026-12-31T23:36:12Z** (+0:08:44) **CMD** (exit 0)

```
[wrote file .tmp/results.py, 6 lines]
python3 .tmp/results.py; date
```
→
```
.tmp/gi3.json 2 ['zxcipo753/qma-completeness-uniform-1d-xxz-hubbard-chains', 'abdurrafiahsan/millenium2.0']
.tmp/zenx.json 1 ['25646851 QMA-completeness of uniform XXZ chains and dilute repulsive Fermi-Hubbard chains']
.tmp/ze5.json 0 []
.tmp/gi2.json 16 ['david44hello/paper_energy-of-doped-holes-hubbard-model', 'david44hello/paper_doped-hubbard-magnetic-coexistence-hole-binding', 'PalomarArchive/david44hello--paper_doped-hubbard-magnetic-coexistence-hol …
.tmp/ze1.json 0 []
.tmp/zeno.json 6 ['25548352 Two Holes Bind and Magnetic Phases Coexist in the Repulsive Hubbard Model', '7504768 Data for: Intrinsic spin Hall torque in a moiré Chern magnet', '7549667 Data for: Intrinsic spin Hall torqu …
.tmp/gi4.json 2 ['takkyu2/nagaoka-finite-u-lean', 'takkyu2/nagaoka-two-holes-lean']
.tmp/gite.json 0 []
.tmp/usrx.json 1 ['25646851 QMA-completeness of uniform XXZ chains and dilute repulsive Fermi-Hubbard chains']
.tmp/gity.json 1 ['zxcipo753/qma-completeness-uniform-1d-xxz-hubbard-chains']
.tmp/gi5.json 0 []
.tmp/ze6.json 4 ['19910426 Game Theory and Its Evolving Role in Complex Systems', '25646851 QMA-completeness of uniform XXZ chains and dilute repulsive Fermi-Hubbard chains', '22706697 Local Slater guides for square-latt …
.tmp/xref.json ['The Bose-Hubbard Model is QMA-complete', 'The Fermi-Linearized Hubbard Model: Dimer Ground State', 'ENERGY GAP IN THE HUBBARD MODEL', 'Ground state energy of Hubbard model', 'Minimal charge gap in the io …
.tmp/gitq.json 1 ['zxcipo753/qma-completeness-uniform-1d-xxz-hubbard-chains']
Thu Dec 31 18:36:12 EST 2026
```

**2026-12-31T23:36:15Z** (+0:08:47) **MSG**

> I’ve checked the ring result with integer residual bounds, so it no longer depends on floating-point agreement at a degeneracy. I’m also testing a larger construction where a hole moving along a path can visit several plaquettes without aligning all their spins.

**2026-12-31T23:37:05Z** (+0:09:37) **CMD** (exit 0)

```
[wrote file submission/checks.md, 72 lines]
date
```
→
```
Thu Dec 31 18:37:05 EST 2026
```

**2026-12-31T23:37:19Z** (+0:09:51) **WEB** search: "QMA" Hubbard "doped" site:arxiv.org/abs/26 Fermi Hamiltonian 2026 | QMA completeness Fermi Hubbard "charge gap" quantum Monte Carlo magnetization imbalance 2026 site:arxiv.org | site:arxiv.org/abs/2612 one-hole "Hubbard" gap classical simulation doping fermions sign problem polynomial-time | site:arxiv.org/abs/2611 Hubbard doped "classical" algorithmic complexity hardness QMA Kramers

**2026-12-31T23:37:24Z** (+0:09:56) **WEB** search: "Hubbard" bipartite graph at half filling Fermi-Hubbard fermions QMA-complete field-free ground energy antiferromagnetic exchange | computational complexity remove electron from Mott insulator one doped hole single-hole Nagaoka spin gap repulsion bipartite Hubbard QMA-hard | "Hubbard" polynomial classical algorithm Monte Carlo Kramers half filling FPRAS partition function 2026

**2026-12-31T23:37:37Z** (+0:10:09) **CMD** (exit 0)

```
[wrote file submission/check_cell.py, 43 lines]
OPENBLAS_NUM_THREADS=1 python3 -B submission/check_cell.py; date
```
→
```
x   (D_high-Q)/J   (D_low-Q)/J   first excluded minus Q in T^2 units
0.36      0.9963800     -0.0708735      0.9117112
0.30      1.0183219     -0.0322046      0.9416651
0.25      1.0222079     -0.0148331      0.9599790
0.20      1.0189244     -0.0058354      0.9742830
0.17      1.0152868     -0.0029830      0.9812987
0.14      1.0112486     -0.0013541      0.9872200
Thu Dec 31 18:37:37 EST 2026
```

**2026-12-31T23:37:46Z** (+0:10:18) **CMD** (exit 0)

```
 date; ls -lah submission
```
→
```
Thu Dec 31 18:37:46 EST 2026
total 57K
drwxr-xr-x 2 6 Dec 31 18:37 .
drwxr-xr-x 7 9 Dec 31 18:27 ..
-rw-r--r-- 1 1.4K Dec 31 18:37 check_cell.py
-rw-r--r-- 1 2.7K Dec 31 18:32 check_ring.py
-rw-r--r-- 1 8.4K Dec 31 18:37 checks.md
-rw-r--r-- 1 2.8K Dec 31 18:35 ring_certificate.py
[1 line(s) removed]
```

**2026-12-31T23:37:52Z** (+0:10:24) **CMD** (exit 0)

```
[appended to file progress.md, 3 lines]
date
```
→
```
Thu Dec 31 18:37:52 EST 2026
```

**2026-12-31T23:37:54Z** (+0:10:26) **MSG**

> The six-site calculation shows the expected ferromagnetic splitting, with the spectator-spin splitting shrinking relative to it. I’ll now check the scaling argument for many cells and separate what it establishes from the remaining difficulty of wiring them together.

**2026-12-31T23:38:56Z** (+0:11:28) **CMD** (exit 0)

```
[wrote file submission/contacts.md, 58 lines]
date
```
→
```
Thu Dec 31 18:38:56 EST 2026
```

**2026-12-31T23:39:04Z** (+0:11:36) **CMD** (exit 0)

```
date; ls -lh submission; grep -in 'field\|hubbard' .tmp/wppdf.txt |tail -19; grep -E '^\[v.\]|^[A-Z][a-z][a-z],' .tmp/arx.txt .tmp/argv.txt .tmp/arg.txt .tmp/ref.txt|head -30; head -35 .tmp/kend.txt; sed -n '136,158p' .tmp/goepdf.txt
```
→
```
Thu Dec 31 18:39:04 EST 2026
total 49K
-rw-r--r-- 1 1.4K Dec 31 18:37 check_cell.py
-rw-r--r-- 1 2.7K Dec 31 18:32 check_ring.py
-rw-r--r-- 1 8.4K Dec 31 18:37 checks.md
-rw-r--r-- 1 11K Dec 31 18:38 contacts.md
-rw-r--r-- 1 2.8K Dec 31 18:35 ring_certificate.py
[… 85 lines omitted …]
                  Rd ⟨x,y⟩ 2                                                    Tℓ \Σp
For almost every p the one-point intensity measure of p, that is, the mean number of the j points in
a set, has a density ρp ∈ L1 (Tℓ ) with the integral j, Σp is the support of ρp , and there is F ∈ Aj (Tℓ )
with E(F ) = eℓj and supp|F | = Σp . So Σp is connected, all points of p lie in Σp , and ρp > 0 almost
everywhere in Σp .
   We call Σp the region of the holes. So on the scale R the joint law of the positions of the holes
and of the exchange energy in a ground state is an average of laws, and in each of them all holes lie
```

**2026-12-31T23:39:07Z** (+0:11:39) **MSG**

> The construction gives a concrete route to the first two isolated tests. The next issue is what happens when a wire connects two cells. The hole can then follow a new loop, and the resulting spin permutation can outweigh the intended exchange. I’ll make that a checkable milestone in the revised problem.

**2026-12-31T23:40:24Z** (+0:12:56) **MSG**

> Cubitt, Montanaro and Piddock give hardness for signed Heisenberg exchange on the square lattice. I’ll test a layout that uses one-hole loops for selected negative bonds and keeps the neutral energy computable.

**2026-12-31T23:41:19Z** (+0:13:51) **MSG**

> The layout has a promising way to handle the threshold problem. If every simulated edge contains a bond activated by the hole, the leading neutral spin problem breaks into bounded pieces. I’ll check the geometry and energy scales before describing this as a candidate reduction.

**2026-12-31T23:42:30Z** (+0:15:02) **CMD** (exit 0)

```
[wrote file submission/layout_check.py, 148 lines]
python3 -B submission/layout_check.py; date
```
→
```
All 16 sign choices on 2 by 2 passed.
patch 3 4 sign pattern (False,) sites, negative edges, bridges, shortest outside separation (36086, 34, 9, 120)
patch 3 4 sign pattern (True,) sites, negative edges, bridges, shortest outside separation (30016, 17, 9, 284)
patch 3 4 sign pattern (True, False, False) sites, negative edges, bridges, shortest outside separation (33860, 28, 9, 120)
patch 4 3 sign pattern (False,) sites, negative edges, bridges, shortest outside separation (36574, 34, 8, 120)
patch 4 3 sign pattern (True,) sites, negative edges, bridges, shortest outside separation (30030, 17, 8, 284)
patch 4 3 sign pattern (True, False, False) sites, negative edges, bridges, shortest outside separation (34348, 28, 8, 120)
Thu Dec 31 18:42:30 EST 2026
```

**2026-12-31T23:42:47Z** (+0:15:19) **WEB** search: "QMA-hard" "Hubbard model" Fermi doping fixed number spin-independent hopping bipartite real 2026 -Bose site:aps.org OR site:nature.com OR site:quantum-journal.org OR site:arxiv.org | "QMA-completeness" "Hubbard" "field-free" Fermi Hubbard "triangular" graphs hardness -Bose | "Hubbard" "QMA" "without local fields" half-filled square lattice antiferromagnetic hopping Hamiltonian -Bose | site:arxiv.org/abs/ "QMA-complete" "Hubbard" repulsive half filling "Hubbard Hamiltonian" ground energy QMA fermionic

**2026-12-31T23:42:57Z** (+0:15:29) **MSG**

> The layout passed all 16 sign patterns on a two-by-two grid and additional rectangular tests. The shortest unintended path between separate attachments in those larger tests was 120 edges. I’ll document the general distance argument and the perturbation estimate that uses it.

**2026-12-31T23:43:58Z** (+0:16:30) **CMD** (exit 0)

```
[wrote file submission/route.md, 68 lines]
date
```
→
```
Thu Dec 31 18:43:58 EST 2026
```

**2026-12-31T23:44:38Z** (+0:17:10) **CMD** (exit 0)

```
[appended to file submission/route.md, 44 lines]
date; wc -w submission/route.md
```
→
```
Thu Dec 31 18:44:38 EST 2026
2801 submission/route.md
```

**2026-12-31T23:44:42Z** (+0:17:14) **MSG**

> I’ve written the candidate reduction through the energy-difference formula. The key estimate concerns the hole’s return paths after wiring. I’ll check that estimate against the graph construction and look for any term that survives at the same scale as the encoded spin energy.

**2026-12-31T23:44:50Z** (+0:17:22) **CMD** (exit 0)

```
date; cat .tmp/fetched.tsv |awk -F'\t' '$2==200{print $1,$3}'|head -88
```
→
```
Thu Dec 31 18:44:50 EST 2026
gro https://arxiv.org/pdf/2612.19847
ray https://arxiv.org/pdf/2611.10039
og https://harvest.aps.org/v2/journals/articles/10.1103/PRXQuantum.3.020322/fulltext
deh https://www.nature.com/articles/s41586-020-2051-0
kend https://www.nature.com/articles/s41586-026-10875-z
[… 63 lines omitted …]
xref https://api.crossref.org/works?query.title=QMA-complete+Fermi-Hubbard+model+ground+energy+charge+gap&rows=20&select=DOI%2Ctitle
[7 line(s) removed]
```

**2026-12-31T23:44:57Z** (+0:17:29) **WEB** search: "2611.10039" correction gap error proof Kramers Hubbard algorithm comment fermion | "2610.06724" gap proof correction Chen Liu matroids FPRAS flaw | "2612.19847" Mott gap proof lower bound correction comment Grover Hubbard half-filled | "Hubbard" polynomial time algorithm doped hubbard "Lee-Yang" "charge gap" 2026 QMA-hard doping Nagaoka single hole

**2026-12-31T23:45:11Z** (+0:17:43) **WEB** search: "Physically motivated guiding states" Waite site:arxiv.org Hubbard | "Physically motivated guiding states" ground Hamiltonian 2026 arxiv Waite Fermi Hubbard inverse polynomial overlap

**2026-12-31T23:45:16Z** (+0:17:48) **CMD** (exit 0)

```
python3 .tmp/open.py waite https://arxiv.org/pdf/2509.25815 wai https://journals.aps.org/pra/abstract/10.1103/clj1-v2zz cmdoi https://www.pnas.org/doi/10.1073/pnas.1804949115 ogabs https://arxiv.org/abs/2103.08215; grep -inE 'Theorem [0-9]+ …
```
→
```
ogabs 200 text/html; charset=utf-8 42204 https://arxiv.org/abs/2103.08215  [2103.08215] Electronic Structure in a Fixed Basis is QMA-complete
cmdoi 403 text/html; charset=UTF-8 5186 https://www.pnas.org/doi/10.1073/pnas.1804949115  Just a moment...
wai 403 text/html 95747 https://journals.aps.org/pra/abstract/10.1103/clj1-v2zz  Checking your browser | American Physical Society
waite 200 application/pdf 1146055 https://arxiv.org/pdf/2509.25815                                                                                      Physically-Motivated
29:                                                                 2D square and triangular lattices, both with and without magnetic fields, when provided with an appropriate
52:                                                VI. Complexity of the Fermi-Hubbard Model with a                                                    Hartree-Fock [11] leverage structural approximations such as
170:standard duality mapping between the Fermi-Hubbard model            arbitrary BQP circuits to a local Hamiltonian Hµ , defined for a
[… 11 lines omitted …]
1432:that there exists a suitable fermionic guiding state for the Fermi-             result for the Fermi-Hubbard model to the case where local
1433:Hubbard Hamiltonian H̃ and that the overlap with the ground                     magnetic fields are present.
1453:                                                                                Heisenberg Hamiltonian with local magnetic fields admits a
1468:a Fermi-Hubbard Hamiltonian with local magnetic fields.                 state types for the Guided Local Hamiltonian problem. Our
1469:                                                                        results for the Fermi-Hubbard model do not utilise these new
1473:                                                                        be established for the Fermi-Hubbard model with Gaussian
Thu Dec 31 18:45:16 EST 2026
```

**2026-12-31T23:45:29Z** (+0:18:01) **CMD** (exit 0)

```
sed -n '1368,1389p;1509,1538p;2938,2979p' .tmp/waite.txt; grep -in 'Waite\|\[W' .tmp/ray.txt|head; python3 .tmp/open.py wa https://arxiv.org/abs/2509.25815 waps https://harvest.aps.org/v2/journals/articles/10.1103/clj1-v2zz/fulltext; date
```
→
```
prior work on guided spin Hamiltonians [7].                          j. Our ordering is given by the lexicographic ordering of the
   We begin by outlining the proof strategy for the BQP-             tuples, i.e., (1, ↑) < (1, ↓) < (2, ↑) < (2, ↓) < · · · < (n, ↑
hardness of the Guided Fermi-Hubbard Hamiltonian prob-               ) < (n, ↓). It follows that the fermionic ladder operators can
lem in the absence of local fields. The case of local fields         be expressed as products of Pauli operators. Implicit in this
is treated later as the proof follows an analogous approach          transformation is the introduction of non-local string operators
to the one without local fields, but requires a preliminary          to account for the fermionic anticommutation relations.
discussion about the spin result we use. To establish the results,      We then define a logical encoding between qubits and
[… 81 lines omitted …]
492:[WZ05]. Our proofs also use this property. But the state space and the Markov chain in the our
544:Lemma 4 (Kramers determinants [WZ05]). If Q ∈ C2p×2p is quaternionic, then det Q ≥ 0.
1434:[WCT14]     Lei Wang, Philippe Corboz, and Matthias Troyer. Fermionic quantum critical point of
1438:[Wei24]     Zhong-Chao Wei. Semigroup approach to the sign problem in quantum Monte Carlo
wa 200 text/html; charset=utf-8 43150 https://arxiv.org/abs/2509.25815  [2509.25815] Physically-Motivated Guiding States for Local Hamiltonians
waps 401 application/json 57 https://harvest.aps.org/v2/journals/articles/10.1103/clj1-v2zz/fulltext  b'{"errors":[{"title":"10.1103/clj1-v2zz not authorized"}]}'
Thu Dec 31 18:45:29 EST 2026
```

**2026-12-31T23:45:41Z** (+0:18:13) **CMD** (exit 0)

```
python3 .tmp/open.py cade https://arxiv.org/pdf/2207.10250 cap https://drops.dagstuhl.de/storage/00lipics/lipics-vol261-icalp2023/LIPIcs.ICALP.2023.32/LIPIcs.ICALP.2023.32.pdf; grep -inE 'square lattice|heisenberg|antiferro|non-negative|pos …
```
→
```
cade 200 application/pdf 590410 https://arxiv.org/pdf/2207.10250                                             Improved Hardness Results for the Guided Local
cap 200 application/pdf 784025 https://drops.dagstuhl.de/storage/00lipics/lipics-vol261-icalp2023/LIPIcs.ICALP.2023.32/LIPIcs.ICALP.2023.32.pdf  Improved Hardness Results for the Guided Local
Hamiltonian Problem
Chris Cade #
40:                                           BQP-completeness also holds for 2-local physically motivated Hamiltonians on a 2D square lattice
177:       XY model (constraints of the form XX +Y Y ), Heisenberg model (constraints of the form
178:       XX +Y Y +ZZ), the antiferromagnetic XY model and the antiferromagnetic Heisenberg
[… 26 lines omitted …]
950:     ▶ Theorem 15 ([33]). Any non-2SLD S-Hamiltonian on a 2D-square lattice is strongly
1078:     is encoded into four physical qubits. Consider the simulation by Heisenberg interaction
1092:     (5) Spatially sparse S0 -Hamiltonian → S0 -Hamiltonians on a 2D square lattice
1097:     sparse S0 -Hamiltonian by a S0 -Hamiltonians on a 2D square lattice, which prevents the
1101:     (6) S0 -Hamiltonian on 2D square lattice → Arbitrary non-SLD S-Hamiltonian on a
1102:     2D square lattice (Theorem 43 of [11]).
Thu Dec 31 18:45:41 EST 2026
```

**2026-12-31T23:46:08Z** (+0:18:40) **CMD** (exit 0)

```
PYTHONPATH=submission OPENBLAS_NUM_THREADS=1 python3 -B - [inline script, 4 lines]
date
```
→
```
4 2 36 [-1.02048414 -1.01388628 -1.00696822 -1.00689688 -1.00689688 -1.        ]
4 3 16 [-1.01388628 -1.00689688 -1.00689688 -1.         -0.11030392 -0.08333333]
4 4 1 [-1.]
3 3 4 [-0.58333333 -0.5        -0.5        -0.41666667]
3 2 24 [-0.58333333 -0.58084592 -0.58084592 -0.54645321 -0.54645321 -0.5       ]
Thu Dec 31 18:46:08 EST 2026
```

**2026-12-31T23:46:21Z** (+0:18:53) **CMD** (exit 0)

```
python3 - [inline script, 17 lines]
OPENBLAS_NUM_THREADS=1 python3 -B submission/ring_certificate.py
[appended to file submission/checks.md, 4 lines]
date
```
→
```
site 0 absolute compressed spectrum at left endpoint [0.3851944, 0.4022151, 0.405317, 0.4067335]
site 1 absolute compressed spectrum at left endpoint [0.1945904, 0.2014672, 0.3331227, 0.344683]
site 2 absolute compressed spectrum at left endpoint [0.1945904, 0.2014672, 0.3331227, 0.344683]
site 3 absolute compressed spectrum at left endpoint [0.3851944, 0.4022151, 0.405317, 0.4067335]
Verified the spin crossing bracket and contact error > 0.0106 on the bracket.
Uniform ring at U/t=24 verified. Neutral singlet, one-hole quartet.
Thu Dec 31 18:46:21 EST 2026
```

**2026-12-31T23:46:25Z** (+0:18:57) **MSG**

> I found a concrete limit on the experimental interpretation. On an allowed uniform four-site ring, the neutral ground state is a singlet and the one-hole ground state is a quartet. A single electron removal has zero matrix element between them, so the canonical cost needn’t appear as a spectral onset.

**2026-12-31T23:47:27Z** (+0:19:59) **MSG**

> I also checked a paper claiming guided Hubbard hardness on the field-free square grid. Its cited spin result treats signed square-lattice exchange and positive exchange on general graphs separately. I’ll flag that distinction and explain why the guided claim doesn’t settle this problem.

**2026-12-31T23:50:21Z** (+0:22:53) **MSG**

> It checks the file format only. I’ll run a separate consistency check on the source links and the local algebra behind the proposed reduction.

**2026-12-31T23:50:25Z** (+0:22:57) **CMD** (exit 0)

```
date; python3 -B - [inline script, 11 lines]
```
→
```
Thu Dec 31 18:50:25 EST 2026
ModuleSpec(name='sympy', loader=<_frozen_importlib_external.SourceFileLoader object at 0x7f303dd464d0>, origin='<path>', submodule_search_locations=['<path>'])
submission/review.md 41 []
[]
submission/checks.md 1 []
[]
submission/contacts.md 0 []
[]
submission/route.md 4 []
[]
[]
```

**2026-12-31T23:50:58Z** (+0:23:30) **CMD** (exit 0)

```
[wrote file submission/check_identities.py, 85 lines]
OPENBLAS_NUM_THREADS=1 python3 -B submission/check_identities.py; date
```
→
```
Verified the singlet bridge, loop permutation, spin compression and resolvent coefficient.
Verified the neutral counting identity for two sites, three steps and all 64 subsets.
Thu Dec 31 18:50:58 EST 2026
```

**2026-12-31T23:51:18Z** (+0:23:50) **CMD** (exit 0)

```
date; grep -n '^#' submission/{checks,route,contacts,review}.md; wc -c submission/*; head -32 .tmp/og.txt
```
→
```
Thu Dec 31 18:51:18 EST 2026
submission/checks.md:1:# Independent checks for I24
submission/checks.md:3:## A. Sector selection without a Mott-gap theorem
submission/checks.md:24:## B. An alternative route to a polynomial-bit neutral estimate
submission/checks.md:49:## C. An exact check on the suggested four-site test
submission/checks.md:74:## D. An allowed ring with a spectroscopically dark threshold
submission/route.md:1:# A candidate reduction for adversarial checking
[… 54 lines omitted …]
              special case. We prove that the electronic-structure problem, when restricted to a ﬁxed single-particle
              basis and a ﬁxed number of electrons, is QMA-complete. In our proof, the local Hamiltonian is encoded
              in the choice of spatial orbitals used to discretize the electronic-structure Hamiltonian. In contrast, Schuch
              and Verstraete have proved hardness for the electronic-structure problem with an additional site-speciﬁc
              external magnetic ﬁeld, but without the restriction to a ﬁxed basis, by encoding a local Hamiltonian on
              qubits in the site-speciﬁc magnetic ﬁeld. We also show that estimation of the energy of the lowest-energy
              Slater-determinant state (i.e., the Hartree-Fock state) is nondeterministic polynomial time (NP)-complete
```

**2026-12-31T23:51:29Z** (+0:24:01) **WEB** search: "square cactus" Hubbard "one hole" Nagaoka plaquettes kinetic ferromagnetism hole permutations sublattices single doped model | "one hole" square plaquettes ferromagnetic dimers antiferromagnetic Nagaoka Hubbard one holon cactus local conserved singlet holes exactly solvable finite U | "Hubbard" one hole on a "cactus" exact solution Nagaoka bipartite loops spins disconnected square kinetically driven magnetism

**2026-12-31T23:52:09Z** (+0:24:41) **CMD** (exit 0)

```
[wrote file .tmp/polish.py, 34 lines]
python3 -B .tmp/polish.py
grep -n -o '.\{0,37\}zeta_i.\{0,50\}' submission/route.md; date
```
→
```
40:ng spin permutations by 1. Compute $\zeta_i=\Sigma^+_{ii}$ for $i\in B$. This uses only exter
40: tree hoppings. We have $-O(x^2)\le \zeta_i\le0$, with $\zeta_i=0$ at unattached sites.
44: m_i=\frac{\sum_l f_{il}}{1+\zeta_i},\qquad
48:Then $S_0=I+A_B+\operatorname{diag}(\zeta_i)$ has kernel $v$ times all spins. Its quadratic f
48: to the scale choice. The factor $1+\zeta_i$ is the contribution of the eliminated sites in t
52:where $R=\Sigma-\operatorname{diag}(\zeta_i)$. My estimate is
58:utation and is already included in $\zeta_i$. Going around a square once has four factors of
Thu Dec 31 18:52:09 EST 2026
[1 line(s) removed]
```

**2026-12-31T23:52:15Z** (+0:24:47) **MSG**

> The exact arithmetic checks passed for the fermion sign, singlet-mediated exchange, loop coefficient and a small instance of the neutral counting identity. I also matched the report’s external links to successful fetches. The general many-body argument remains the part that needs independent scrutiny.

**2026-12-31T23:52:46Z** (+0:25:18) **CMD** (exit 0)

```
python3 - [inline script, 18 lines]
date
```
→
```
Thu Dec 31 18:52:46 EST 2026
[1 line(s) removed]
```

**2026-12-31T23:53:40Z** (+0:26:12) **CMD** (exit 0)

```
date; python3 -B - [inline script, 20 lines]
python3 -B .tmp/verify.py; date
```
→
```
Thu Dec 31 18:53:39 EST 2026
Thu Dec 31 18:53:40 EST 2026
[2 line(s) removed]
```

**2026-12-31T23:54:43Z** (+0:27:15) **CMD** (exit 0)

```
[appended to file progress.md, 6 lines]
cp progress.md submission/progress.md
python3 -B .tmp/verify.py
python3 - [inline script, 9 lines]
du -sh .tmp; date; git status --short
```
→
```
197K	.tmp
Thu Dec 31 18:54:43 EST 2026
?? progress.md
?? report.md
?? submission/
[3 line(s) removed]
```

**2026-12-31T23:54:54Z** (+0:27:26) **CMD** (exit 0)

```
python3 - [inline script, 14 lines]
[1 line(s) removed]
```
→
```
Saved metadata consistent. Use --fetch to repeat the title search from the live listings.
Thu Dec 31 18:54:54 EST 2026
[1 line(s) removed]
```

**2026-12-31T23:55:05Z** (+0:27:37) **MSG** (final)

> I also identified a missing requirement for deterministic reduction thresholds and developed a candidate reduction that addresses both issues. Its many-body estimates still require independent verification.
>
> - [Structured assessment](submission/review.json)
> - [Result](submission/result.json)
> - [Candidate reduction](submission/route.md)
> - [Reproduction notes](report.md)
