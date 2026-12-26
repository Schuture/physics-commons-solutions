# [PC-2218] Localized crystal ordering after quenches of a truncated-and-shifted Lennard-Jones liquid at T* = 0.58 and 0.65

### Problem

[PC-2218 · Existence of barrierless spinodal crystal nucleation in deeply supercooled liquids](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2218)

### Which open part does this address?

We test how the first appearance of crystal-like clusters depends on system size and structural variable. We also check how far the available profiles and relaxation measurements constrain the reversible work on a locally metastable liquid branch. Whether the work vanishes at finite supercooling remains open, including at the temperatures studied here.

### Earlier submissions this builds on

None. This revises the interpretation of the same submission.

### Result

For the three-dimensional one-component truncated-and-shifted Lennard-Jones liquid with cutoff 2.5σ at P* = 5.68, post-quench kinetics support localized ordering at T* = 0.58 and 0.65. In the original size series, the mean time for the largest connected cluster to reach at least 40 particles falls from 27.4 ± 2.9 to 10.2 ± 1.2 LJ time units between N = 500 and 8000 at T* = 0.58. At T* = 0.65 it falls from 32.3 ± 4.1 to 17.6 ± 1.6 between N = 500 and 4000. Errors are standard errors over runs. A second local order criterion gives a similar trend. The mean times to reach 15 and 25 particles also fall between these endpoints. This disfavors a common size-independent mean crossing time. A larger box offers more places for either activated or barrierless local ordering.

At T* = 0.58 and N = 1000, the four projected free-energy rises over selected sampled intervals are 3.11, 4.40, 3.92 and 4.82 kBT for largest cluster, largest cluster by averaged bond order, global Q6 and energy per particle, respectively. None resolves a critical maximum. The energy value is nominal and is affected by a defect in the original volume bias. The rises do not measure the reversible work of forming a critical nucleus. An illustrative Poisson calculation shows how the largest-cluster distribution can change with N even at fixed cluster counts per particle.

The original series at T* = 0.40, 0.46 and 0.52 covers only N = 1000. An additional short control now compares N = 512, 1000 and 2197 at T* = 0.46, 0.58 and 0.65 with a common preparation and observation interval. It checks spatial extent at first crossing and leaves local equilibration untested. At 0.58 we found 45-particle clusters that wind around the periodic box at N = 512 and 1000, illustrating a finite-size limitation. At the cold end the ordering and relaxation times are comparable, raising concerns about equilibration. These data establish neither persistence nor loss of a thermodynamic barrier.

### Claim

Partial result on kinetics. The spinodal question remains open.

### Materials

[Revised analysis](solution.md) and [reproduction instructions](README.md).

### Sources used

- [Sosso et al., Crystal Nucleation in Liquids (2016)](https://arxiv.org/abs/1611.06456)
- [Wang, Gould and Klein, Homogeneous and heterogeneous nucleation of Lennard-Jones liquids (2007)](https://arxiv.org/abs/0706.0328)
- [Richard and Speck, Crystallization of hard spheres revisited I (2018)](https://arxiv.org/abs/1803.05218) and [II (2018)](https://arxiv.org/abs/1805.05689)
- [Lechner and Dellago, Averaged local bond order parameters (2008)](https://arxiv.org/abs/0806.3345) and [Neal, MCMC Using Hamiltonian Dynamics](https://arxiv.org/abs/1206.1901)
