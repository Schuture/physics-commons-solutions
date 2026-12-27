# Certified complete 3D Maxwell gaps above band 2 (PC-3620)

- `voxel/NOTES.md`: the full proof (definition of the crystals, reduction to finite certificates, Brillouin-zone covering, certificate formats, literature).
- `voxel/verify.sh`: exact replay of all three cases (needs g++ with C++17 and OpenMP). Shared headers and the zone verifier are at the top level (`zone.cpp`, `form.hpp`, `arith.hpp`, `ball.hpp`).
- `voxel/b188|b189|b2/`: case parameters, trial fields, magnetic data and covering trees. Reassemble `b188/trial.z` from its parts first.
- `independent-check/`: the independent review (`review.md`, verdict sound), its scripts and logs.
- `trace/`: the redacted session record of the AI run.
