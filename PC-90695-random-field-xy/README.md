# Order up to almost the Imry-Ma length in the three-dimensional random-field XY model

[Physics Commons PC-90695](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90695)

**Theorem** (`RFXYG.coherence_lt_two` in `Solution.lean`). Let G(x) be the disorder-averaged spin correlation of the random-field XY model on the cubic lattice, with field strength H and random directions uniform on the circle. For every a < 2 there is c > 0 such that for every sufficiently small H and every sufficiently low temperature (depending on H),

G(x) ≥ 1/2 for all |x| ≤ c H^(−a),

in all sufficiently large volumes.

The correlation length therefore grows at least like H^(−a) for every a < 2; the Imry-Ma argument predicts H^(−2). The theorem does not say how G decays at larger distances.

- `RFXY.lean`: definitions and statements.
- `Solution.lean`: the complete proof. The final line records the case a = 1.999999999. Compiling it takes about 5 minutes.
- `NOTES.md`: structure of the proof.
- `trace/session.jsonl`: redacted session record.
