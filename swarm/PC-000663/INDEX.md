# PC-663 reading index

The manuscript is `NOTES.md`. Line numbers below refer to that file, counting from one.
The first eight sections form a self-contained proof of the first extension.
The named selections locate the main arguments. Cross-references in them refer to
the full notes, including auxiliary lemmas and the numerical comparisons.

Run `python3 submission/read_notes.py` from the parent directory to regenerate this index.
Append the name below to print that selection, or give section numbers or ranges
separated by spaces, for example `python3 submission/read_notes.py 9-15 43 95`.

| Selection | Purpose | Sections |
|---|---|---|
| `direct` | Self-contained extension of #1916 | 1-8 |
| `long` | Longer window with the deterministic DHH inputs | 1-17 |
| `bulk` | The long window and the two logarithms in the mean | 1-19 23 26-31 |
| `fixed` | Core of the fixed diagonal interaction proof including local finiteness | 1-21 23 35-38 43-46 47 91-96 109-113 163-164 181-186 |
| `transport` | Two-measurement tightness and escape | 1 8 18-19 32 63-64 173-176 |
| `clean` | Erasure, weak regions and pointwise escape in the clean chain | 1 8 18-19 32 63-64 116-124 173-180 |
| `sources` | Comparisons, checks of the prior submission and limitations | sources |

## Part I. A direct iteration 

| Section | Lines | Contents |
|---|---|---|
| 1 | 51–89 | Statement and scope |
| 2 | 90–110 | Short directions and initial exact rotation |
| 3 | 111–155 | Local norms and the first perturbative step |
| 4 | 156–205 | Inverting a corrected diagonal Hamiltonian |
| 5 | 206–240 | Iteration and probability |
| 6 | 241–278 | Exact box diagonalization and the exterior |
| 7 | 279–309 | Loss comparison |
| 8 | 310–323 | Thermodynamic and time limits |

## Part II. Longer times using sparse resonances 

| Section | Lines | Contents |
|---|---|---|
| 9 | 326–375 | A stronger result |
| 10 | 376–445 | Physical gaps and slopes on the treatment intervals |
| 11 | 446–486 | Deterministic diagonalization facts used from DHH |
| 12 | 487–506 | A disjoint treatment schedule and the first scales |
| 13 | 507–566 | Variation in a block with fixed exchange |
| 14 | 567–609 | Probability of any late failed test |
| 15 | 610–626 | Consequences inside the large box |
| 16 | 627–684 | Recovering the dimer at a specified site |
| 17 | 685–723 | Integration and dynamics |

## Part III. Fixed-disorder consequences 

| Section | Lines | Contents |
|---|---|---|
| 18 | 726–756 | Statements |
| 19 | 757–797 | Avoidance in an iid sample and proof of Theorem 3 |
| 20 | 798–871 | Avoidance by stationary resampling |
| 21 | 872–895 | Permanent memory in the modified law |

## Part IV. An arbitrarily small interaction modification with iid fields 

| Section | Lines | Contents |
|---|---|---|
| 22 | 898–919 | Statement |
| 23 | 920–961 | Two deterministic properties of a good box |
| 24 | 962–1020 | Local correction with exactly zero short coefficients |
| 25 | 1021–1056 | Placing cells and taking limits |

## Part V. The next term in the spin response 

| Section | Lines | Contents |
|---|---|---|
| 26 | 1059–1102 | A local reduction and two logarithms |
| 27 | 1103–1145 | Comparing two lengths without a long-time phase estimate |
| 28 | 1146–1247 | A finite-dimensional expansion away from two simultaneous resonances |
| 29 | 1248–1270 | Two independent small directions |
| 30 | 1271–1297 | Evaluation of the logarithms |
| 31 | 1298–1426 | Bulk constant and crossover function |

## Part VI. A constraint on thermalization in the iid chain 

| Section | Lines | Contents |
|---|---|---|
| 32 | 1429–1478 | Propagation, low frequencies and currents |
| 33 | 1479–1503 | How a good interval limits propagation |
| 34 | 1504–1537 | Integrated currents |

## Part VII. A planted inclusion, with no hypothesis on its spectrum 

| Section | Lines | Contents |
|---|---|---|
| 35 | 1540–1577 | Coupling a finite system to two arms |
| 36 | 1578–1618 | Prefix restrictions and spectral tests |
| 37 | 1619–1642 | Opening the shells |
| 38 | 1643–1661 | Responses and passage to the arms of infinite length |

## Part VIII. Exactly preserving the coarse disorder 

| Section | Lines | Contents |
|---|---|---|
| 39 | 1664–1691 | A bounded change of each field |
| 40 | 1692–1714 | Uniformity on translated product boxes |
| 41 | 1715–1736 | Resampling with the bin indices held fixed |
| 42 | 1737–1752 | Memory and accuracy |

## Part IX. A summability criterion for the original model 

| Section | Lines | Contents |
|---|---|---|
| 43 | 1755–1786 | What finite-interval estimate would suffice |
| 44 | 1787–1828 | Treatment and activation tests with nesting |
| 45 | 1829–1935 | Geometry with only summable tails |
| 46 | 1936–1948 | Passing to infinite time under the criterion |

## Part X. An expansion to arbitrary order 

| Section | Lines | Contents |
|---|---|---|
| 47 | 1951–2100 | Accuracy from a fixed number of spins |
| 48 | 2101–2122 | Asymptotic structure |

## Part XI. Rare losses and the number of independent resonances 

| Section | Lines | Contents |
|---|---|---|
| 49 | 2125–2188 | Estimating a spin sum on a cube |
| 50 | 2189–2223 | A tagged sign under balanced moves |
| 51 | 2224–2243 | A probability bound at every rank |

## Part XII. The first rare-event threshold in the actual spin model 

| Section | Lines | Contents |
|---|---|---|
| 52 | 2246–2287 | A logarithmic law at loss $3/8$ |
| 53 | 2288–2321 | Uniform bounds near one hyperplane |
| 54 | 2322–2375 | Critical scaling |

## Part XIII. A lower bound on transport at positive frequencies 

| Section | Lines | Contents |
|---|---|---|
| 55 | 2378–2407 | Both currents in the original iid model |
| 56 | 2408–2479 | Two-well calculation |
| 57 | 2480–2520 | Insulating the matrix elements from the exterior |
| 58 | 2521–2536 | Counting the events in the high-temperature trace |

## Part XIV. Off-zero spectral weight at a fixed site, almost surely 

| Section | Lines | Contents |
|---|---|---|
| 59 | 2539–2555 | Local support in frequency |
| 60 | 2556–2601 | Local energy samples on logarithmic intervals |
| 61 | 2602–2642 | Finding an energy difference and transferring its weight |
| 62 | 2643–2664 | From the polarized sector to high temperature |

## Part XV. A necessary transport signature of any failure of memory 

| Section | Lines | Contents |
|---|---|---|
| 63 | 2667–2700 | A single-cut test with two conserved quantities |
| 64 | 2701–2763 | Proof and interpretation |

## Part XVI. Preserving all few-spin terms, even at arbitrary distances 

| Section | Lines | Contents |
|---|---|---|
| 65 | 2766–2799 | Two stronger interaction modifications |
| 66 | 2800–2860 | Smooth separated intervals with small derivatives |
| 67 | 2861–2913 | Parity construction |
| 68 | 2914–2940 | Stationary placement and summable placement |

## Part XVII. A logarithmic lower bound on operator spreading in the iid chain 

| Section | Lines | Contents |
|---|---|---|
| 69 | 2943–2977 | Results |
| 70 | 2978–3048 | Geometry and one-particle estimates |
| 71 | 3049–3129 | An overlap that dominates the other three |
| 72 | 3130–3155 | A dimension-independent moving-energy estimate |
| 73 | 3156–3219 | Interaction shift and detection by spins |
| 74 | 3220–3264 | Transfer to the infinite two-particle spectrum |
| 75 | 3265–3278 | Every fixed site |
| 76 | 3279–3305 | Lower bound in the high-temperature trace |

## Part XVIII. Resonances, phase averaging and the reverse order of limits 

| Section | Lines | Contents |
|---|---|---|
| 77 | 3308–3344 | Many-level resonances in a finite chain |
| 78 | 3345–3379 | Moving the exposed end |
| 79 | 3380–3389 | Loops and null sets |
| 80 | 3390–3441 | Dephasing in finite volume at arbitrary disorder |
| 81 | 3442–3475 | The plateau to arbitrary order at large disorder |

## Part XIX. A high-temperature commutator front at growing distances 

| Section | Lines | Contents |
|---|---|---|
| 82 | 3478–3504 | The joint strong-disorder and distance limit |
| 83 | 3505–3557 | First nonzero connected coefficient |
| 84 | 3558–3644 | Control of the mixed energy at growing distance |
| 85 | 3645–3697 | From local levels to the trace |
| 86 | 3698–3725 | Counting and the limiting profile |

## Part XX. The disorder-averaged longitudinal front 

| Section | Lines | Contents |
|---|---|---|
| 87 | 3728–3800 | Rare events change the power of disorder |
| 88 | 3801–3839 | A mixed difference with two resonant dimers |
| 89 | 3840–3866 | Uniformity of the resonant calculation |
| 90 | 3867–3886 | The resonances in the full diagonal basis |

## Part XXI. Permanent memory with independent random interactions 

| Section | Lines | Contents |
|---|---|---|
| 91 | 3889–3929 | A model without a level-statistics hypothesis |
| 92 | 3930–3956 | The tests and initial probabilities |
| 93 | 3957–4017 | A partial diagonalization and exterior spectral groups |
| 94 | 4018–4046 | Distinguishing an eigenstate pair by a high-weight perturbation |
| 95 | 4047–4093 | Closing the probability induction |
| 96 | 4094–4105 | Memory and strong-disorder accuracy |

## Part XXII. Infinite-chain dephasing with memory 

| Section | Lines | Contents |
|---|---|---|
| 97 | 4108–4142 | Singular continuous frequencies |
| 98 | 4143–4170 | A limiting basis and its flip frequencies |
| 99 | 4171–4199 | Quantitative separation of all ordered transitions |
| 100 | 4200–4232 | The spectral measures and the two time averages |
| 101 | 4233–4249 | Commutators in the infinite-temperature trace |

## Part XXIII. Pointwise relaxation after infinite length 

| Section | Lines | Contents |
|---|---|---|
| 102 | 4252–4288 | What can be upgraded |
| 103 | 4289–4334 | Localization up to one time window |
| 104 | 4335–4408 | Bounds on specified patterns of the labels |
| 105 | 4409–4491 | Conditional phase averaging on the physical interaction variables |
| 106 | 4492–4501 | Infinite-volume consequences |

## Part XXIV. Entanglement across a fixed cut 

| Section | Lines | Contents |
|---|---|---|
| 107 | 4504–4539 | Purity and the change back to the physical basis |
| 108 | 4540–4569 | The relative evolution and its limit |

## Part XXV. Independent randomness **only in diagonal potentials** 

| Section | Lines | Contents |
|---|---|---|
| 109 | 4572–4602 | An unchanged exchange operator |
| 110 | 4603–4639 | Exterior labels and a polynomial estimate for derivatives |
| 111 | 4640–4680 | The two-copy estimate for the same exterior label |
| 112 | 4681–4707 | Testing a diagonal observable exactly on a large set of signs |
| 113 | 4708–4748 | Two resolutions close the induction |

## Part XXVI. Diagonal changes at rare sites only 

| Section | Lines | Contents |
|---|---|---|
| 114 | 4751–4781 | A locally finite perturbation |
| 115 | 4782–4811 | Probability estimates with feedback |

## Part XXVII. Erasure in the clean chain and an upper bound at weak disorder 

| Section | Lines | Contents |
|---|---|---|
| 116 | 4814–4843 | The endpoint $W=0$ |
| 117 | 4844–4893 | Commuting unitaries from a moving spin |
| 118 | 4894–4934 | An exact boost on the line |
| 119 | 4935–4963 | Spectral averaging |
| 120 | 4964–5023 | A uniform pointwise rate |
| 121 | 5024–5036 | Adding weak fields |

## Part XXVIII. Rare intervals forcing small memory and large spin transfer 

| Section | Lines | Contents |
|---|---|---|
| 122 | 5039–5058 | What a weak region can force regardless of its neighbors |
| 123 | 5059–5142 | Clean one-cut estimates |
| 124 | 5143–5148 | Transfer to a rare region |

## Part XXIX. The frequency measures with only diagonal randomness 

| Section | Lines | Contents |
|---|---|---|
| 125 | 5151–5192 | What the diagonal modification permits |
| 126 | 5193–5241 | One and two separated intervals |
| 127 | 5242–5302 | Consequences of an equality on the four labels |
| 128 | 5303–5388 | Testing with one distant particle |
| 129 | 5389–5419 | Separated discrepancies and proof of Theorem 31 |

## Part XXX. Pointwise dephasing and logarithmic entanglement with unchanged hopping 

| Section | Lines | Contents |
|---|---|---|
| 130 | 5422–5462 | Conclusions and the phase tests |
| 131 | 5463–5506 | Isolating a term by diagonal observables |
| 132 | 5507–5551 | Returning to physical dynamics |

## Part XXXI. Only the original iid inputs and a fixed polynomial rule 

| Section | Lines | Contents |
|---|---|---|
| 133 | 5554–5585 | A translation-invariant choice of coefficients |
| 134 | 5586–5612 | Three finite-matrix estimates needed for the array |
| 135 | 5613–5649 | Polynomial interpolation across many translates |
| 136 | 5650–5680 | Averaging over the auxiliary array |
| 137 | 5681–5700 | Uniformity in the disorder and completion |

## Part XXXII. Spectral tests with an arbitrary interval of fields fixed 

| Section | Lines | Contents |
|---|---|---|
| 138 | 5703–5743 | Probing the end of an interacting segment |
| 139 | 5744–5798 | Two more spins and a rational function |
| 140 | 5799–5876 | Uniform estimates for the anchored spectral tests |

## Part XXXIII. Keeping the exact iid law on every window of prescribed length 

| Section | Lines | Contents |
|---|---|---|
| 141 | 5879–5921 | The field law |
| 142 | 5922–5969 | Resampling whole tiles |
| 143 | 5970–6009 | Simultaneous correction of the marginals |

## Part XXXIV. Conditioning on arbitrarily spaced fields 

| Section | Lines | Contents |
|---|---|---|
| 144 | 6012–6078 | A uniform small-value estimate |
| 145 | 6079–6129 | Forbidden events uniform after scattered fields are fixed |

## Part XXXV. Any prescribed finite order of independence 

| Section | Lines | Contents |
|---|---|---|
| 146 | 6132–6179 | Exact iid marginals at arbitrary separations |
| 147 | 6180–6225 | The two expansions and absolute summability |
| 148 | 6226–6254 | Removing all marginal deviations through order $b$ |
| 149 | 6255–6301 | Mixing, coupling, and the spin conclusion |

## Part XXXVI. Exact independence on infinite subsets 

| Section | Lines | Contents |
|---|---|---|
| 150 | 6304–6381 | A law matching whole periodic samples |
| 151 | 6382–6440 | Correcting infinitely many coordinates at once |
| 152 | 6441–6454 | Sizes of the families and conclusion |

## Part XXXVII. Fixed interactions or a linear coupling to the iid fields 

| Section | Lines | Contents |
|---|---|---|
| 153 | 6457–6514 | Two further models without additional random inputs |
| 154 | 6515–6541 | Three exceptional events for generic fixed coefficients |
| 155 | 6542–6569 | Fixed interaction, using the derivative of a spectral projection |
| 156 | 6570–6604 | Interpolation by linear functions of translates |
| 157 | 6605–6667 | Local response and completion for the linear coupling |

## Part XXXVIII. Large-frequency tails at every nonzero disorder 

| Section | Lines | Contents |
|---|---|---|
| 158 | 6670–6692 | A two-sided bound on intervals of fixed relative width |
| 159 | 6693–6726 | The highest possible degree for a prescribed transition |
| 160 | 6727–6752 | Many orientations give a norming set |
| 161 | 6753–6793 | A determinant bound for simultaneous cancellation |
| 162 | 6794–6817 | Energy, total currents, and measures |

## Part XXXIX. One fixed interaction for a half-line of disorder strengths 

| Section | Lines | Contents |
|---|---|---|
| 163 | 6820–6855 | Fixing the diagonal potential first |
| 164 | 6856–6869 | Freezing without a countability restriction on $W$ |
| 165 | 6870–6884 | One fixed translation-invariant linear coupling |

## Part XL. Exact iid marginals on **every** locally sparse set 

| Section | Lines | Contents |
|---|---|---|
| 166 | 6887–6906 | Removing the restriction to periodic sampling |
| 167 | 6907–6943 | Compressing the avoidance condition |
| 168 | 6944–6973 | The inverse and its connected terms |
| 169 | 6974–6992 | Positivity, mixing and infinite volume |

## Part XLI. Preserving all coarse observations and arbitrary sparse exact observations 

| Section | Lines | Contents |
|---|---|---|
| 170 | 6995–7023 | Simultaneous approximation of the disorder |
| 171 | 7024–7086 | Uniform tests inside bins |
| 172 | 7087–7101 | Coupling and dynamics |

## Part XLII. Transfer probabilities and memory, without a variance assumption 

| Section | Lines | Contents |
|---|---|---|
| 173 | 7104–7133 | A tightness and escape dichotomy |
| 174 | 7134–7195 | Local twists and a decreasing upper bound |
| 175 | 7196–7244 | From positive return to tightness in a fixed direction |
| 176 | 7245–7286 | Simultaneity and the memory test |

## Part XLIII. Pointwise escape at clean cuts and in rare regions 

| Section | Lines | Contents |
|---|---|---|
| 177 | 7289–7332 | A bound uniform in the measured direction |
| 178 | 7333–7373 | Growing the support in the mixing bound |
| 179 | 7374–7408 | Two interior tests of the mean |
| 180 | 7409–7431 | Completing the pointwise estimate |

## Part XLIV. One locally finite diagonal interaction for all large disorders 

| Section | Lines | Contents |
|---|---|---|
| 181 | 7434–7465 | Leaving a specified interval entirely untouched |
| 182 | 7466–7481 | The full auxiliary model and spin reversal |
| 183 | 7482–7506 | Deleting intervals near the origin |
| 184 | 7507–7558 | Arms and an arbitrary central region |
| 185 | 7559–7574 | Freezing the interaction |
| 186 | 7575–7600 | Spatial bounds after deleting the terms |

Comparisons and limitations occupy lines 7601–7658.
