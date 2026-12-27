# Certificate map

**Computer-assisted (certified).** This is the logical order in [verify.py](verify.py).
Each conclusion is conditional on the branch assumptions and all earlier tests in the branch.
Use [NOTES.md](NOTES.md) for the proof, [row_index.tsv](row_index.tsv) for the arguments
of each test and [verify.log](verify.log) for the full verification. Regenerate this table
with `python3 -B -S chain.py`. Generating the table checks the stage descriptions and covers only.

Here x and y denote the dimensions of σ and ε, t and u denote λσσε and λεεε
with t positive, and c denotes c_T/c_B. The upper starting endpoint 3 in y is for
the top-edge test. Until that test the dimension cuts refer to an appearing ε if one exists.
The single-correlator tests on the top edge separately rule out its absence.
The OPE and central charge intervals are open. Only changed intervals are shown.
Row uses count repeated obligations before removing duplicates.

| Tests | Function |
|---|---|
| exclude | Exclude dimension rectangles without OPE bounds |
| discard | Exclude dimension rectangles using the previous interval for t |
| slo, sup | Prove a lower or upper bound on t |
| elo, eup | Use the new t interval to prove a lower or upper bound on u |
| box | Exclude the preceding OPE box over a dimension tile or an unwanted strip of the OPE box |
| clo, cup | Prove a lower or upper bound on c |
| affine | Prove an affine inequality on the dimensions and OPE coefficients |
| joint | Combine necessary inequalities using the same values of the unknowns |

The separate four [coarse rows](coarse.json) apply on the first branch after
`outer` and the existence argument. They give (t, u) ∈ (0.97, 1.19) × (0.5, 2.4).
The longer proof does not require those estimates.

## With the N1 stress tensor and gap

**Computer-assisted (certified).** Start with (x, y) ∈ [0.5, 1.1] × [0.5, 3] as the range to check, including endpoints. There are 354 row uses.

| Step | File | Uses | Orders | Tests | Conclusion |
|---|---|---:|---|---|---|
| 1 | [from_free](certificates/from_free.json) | 3 | 9, 15 | exclude | (x, y) ∈ [0.5005, 1.1] × [0.5, 3] |
| 2 | [outer](certificates/outer.json) | 61 | 13 | exclude | (x, y) ∈ [0.5095, 0.526] × [1.26, 1.48] |
| 3 | Top edge | 0 |  | cover | An even scalar occurs in σ × σ |
| 4 | [frame1](certificates/frame1.json) | 14 | 19 | exclude | (x, y) ∈ [0.516, 0.51825] × [1.37, 1.415] |
| 5 | [strips](certificates/strips.json) | 3 | 23 | exclude | (x, y) ∈ [0.5165, 0.518225] × [1.37, 1.415] |
| 6 | [base_s](certificates/base_s.json) and [base_e](certificates/base_e.json) | 4 | 11, 17 | slo sup elo eup | (t, u) ∈ (1.05, 1.064) × (1.4, 1.58) |
| 7 | [reduce3](certificates/reduce3.json) | 29 | 15, 23 | exclude discard | (x, y) ∈ [0.5174, 0.518225] × [1.3987, 1.415] |
| 8 | [r3opes](certificates/r3opes.json) | 4 | 13, 23 | slo sup elo eup | (t, u) ∈ (1.0514, 1.057) × (1.49, 1.545) |
| 9 | [reduce4](certificates/reduce4.json) | 44 | 15, 17, 19, 23 | exclude discard | (x, y) ∈ [0.518, 0.518225] × [1.40945, 1.4139] |
| 10 | [op4](certificates/op4.json) | 4 | 17, 23 | slo sup elo eup | (t, u) ∈ (1.0515, 1.053) × (1.525, 1.535) |
| 11 | [reduce4b](certificates/reduce4b.json) | 17 | 19, 23 | exclude discard | (x, y) ∈ [0.51805, 0.518225] × [1.4105, 1.41351] |
| 12 | [op4b](certificates/op4b.json) | 4 | 19, 23 | slo sup elo eup | (t, u) ∈ (1.0515, 1.0528) × (1.529, 1.534) |
| 13 | [reduce5](certificates/reduce5.json) | 28 | 19, 21, 23 | exclude discard | (x, y) ∈ [0.5181, 0.51819] × [1.41175, 1.4133] |
| 14 | [op5](certificates/op5.json) | 4 | 21 | slo sup elo eup | (t, u) ∈ (1.05165, 1.0521) × (1.5305, 1.5335) |
| 15 | [op5C](certificates/op5C.json) | 4 | 25 | slo sup elo eup | (t, u) ∈ (1.0517, 1.05205) × (1.531, 1.533) |
| 16 | [reduce6](certificates/reduce6.json) | 29 | 23, 25 | exclude discard | (x, y) ∈ [0.51812, 0.518175] × [1.4121, 1.41308] |
| 17 | [op6b](certificates/op6b.json) | 4 | 25, 27 | slo sup elo eup | (t, u) ∈ (1.05175, 1.052) × (1.5315, 1.533) |
| 18 | [reduce7t](certificates/reduce7t.json) | 38 | 23, 27, 29, 31, 35 | exclude discard | (x, y) ∈ [0.518135, 0.5181675] × [1.41237, 1.41289] |
| 19 | [ope7u](certificates/ope7u.json) | 4 | 35 | slo sup elo eup | (t, u) ∈ (1.05179, 1.05192) × (1.532, 1.53272) |
| 20 | [reduce7u](certificates/reduce7u.json) | 6 | 27, 31, 35 | discard | (x, y) ∈ [0.518135, 0.518165] × [1.41237, 1.41289] |
| 21 | [planes7v](certificates/planes7v.json) | 4 | 33, 35 | affine | 4 affine inequalities |
| 22 | [angle8b](certificates/angle8b.json) | 1 | 37 | affine | 1 affine inequality |
| 23 | [lines8a](certificates/lines8a.json) | 2 | 37 | affine | (x, y) ∈ [0.518138, 0.518165] × [1.41243, 1.41289] |
| 24 | [reduce8a](certificates/reduce8a.json) | 1 | 37 | box | (x, y) ∈ [0.518138, 0.518165] × [1.41243, 1.4128] |
| 25 | [narrow8a](certificates/narrow8a.json) | 4 | 35, 37 | box | (t, u) ∈ (1.0518, 1.0519) × (1.5321, 1.5327) |
| 26 | [reduce8b](certificates/reduce8b.json) | 1 | 37 | box | (x, y) ∈ [0.518138, 0.518165] × [1.41247, 1.4128] |
| 27 | [ward8b](certificates/ward8b.json) | 2 | 35 | clo cup | c ∈ (0.94651, 0.94656) |
| 28 | [lines9a](certificates/lines9a.json) | 2 | 39 | affine | (x, y) ∈ [0.518141, 0.518165] × [1.412515, 1.4128] |
| 29 | [right8b](certificates/right8b.json) | 7 | 37 | box | (x, y) ∈ [0.518141, 0.518162] × [1.412515, 1.4128] |
| 30 | [narrow9a](certificates/narrow9a.json) | 3 | 39 | box | (t, u) ∈ (1.0518, 1.05189) × (1.53217, 1.53265) |
| 31 | [lines9b](certificates/lines9b.json) | 2 | 39 | affine | (x, y) ∈ [0.518143, 0.518162] × [1.412515, 1.41276] |
| 32 | [narrow10a](certificates/narrow10a.json) | 2 | 41 | box | (t, u) ∈ (1.0518, 1.051885) × (1.53223, 1.53265) |
| 33 | [lines10a](certificates/lines10a.json) | 1 | 41 | affine | (x, y) ∈ [0.518143, 0.518162] × [1.41255, 1.41276] |
| 34 | [narrow10b](certificates/narrow10b.json) | 3 | 41 | box | (t, u) ∈ (1.0518, 1.051884) × (1.532245, 1.53263) |
| 35 | [narrow10c](certificates/narrow10c.json) | 1 | 41 | box | (t, u) ∈ (1.051811, 1.051884) × (1.532245, 1.53263) |
| 36 | [narrow11a](certificates/narrow11a.json) | 1 | 43 | box | (t, u) ∈ (1.051811, 1.051884) × (1.532257, 1.53263) |
| 37 | [narrow11b](certificates/narrow11b.json) | 2 | 43 | box | (t, u) ∈ (1.051811, 1.05188) × (1.532257, 1.532613) |
| 38 | [narrow11c](certificates/narrow11c.json) | 1 | 43 | box | (t, u) ∈ (1.0518148, 1.05188) × (1.532257, 1.532613) |
| 39 | [right11](certificates/right11.json) | 4 | 41, 43 | box | (x, y) ∈ [0.518143, 0.5181591] × [1.41255, 1.41276] |
| 40 | [left11](certificates/left11.json) | 1 | 43 | affine | (x, y) ∈ [0.518144, 0.5181591] × [1.41255, 1.41276] |
| 41 | [bottom11](certificates/bottom11.json) | 1 | 43 | affine | (x, y) ∈ [0.518144, 0.5181591] × [1.412564, 1.41276] |
| 42 | [floor11](certificates/floor11.json) | 1 | 43 | affine | (x, y) ∈ [0.518144, 0.5181591] × [1.41257, 1.41276] |
| 43 | [narrow12a](certificates/narrow12a.json) | 1 | 47 | box | (t, u) ∈ (1.05182199, 1.05188) × (1.532257, 1.532613) |
| 44 | [narrow12b](certificates/narrow12b.json) | 1 | 47 | box | (t, u) ∈ (1.05182199, 1.05187502) × (1.532257, 1.532613) |
| 45 | [narrow12c](certificates/narrow12c.json) | 1 | 47 | box | (t, u) ∈ (1.05182199, 1.05187502) × (1.53228886, 1.532613) |
| 46 | [chart12.json](chart12.json) | 0 | | joint | (x, y) ∈ [0.518144, 0.5181591] × [1.41257, 1.4127355] and (t, u) ∈ (1.05182199, 1.051875) × (1.53228886, 1.5326117), c ∈ (0.9465178, 0.9465509) |

The last step reuses 14 earlier rows to prove 5 strict coordinate bounds and 10 additional affine bounds.

## Without stress-tensor input

**Computer-assisted (certified).** Start with (x, y) ∈ [0.5, 0.58] × [0.5, 3] as the range to check, including endpoints. There are 507 row uses.

| Step | File | Uses | Orders | Tests | Conclusion |
|---|---|---:|---|---|---|
| 1 | [expandng](certificates/expandng.json) | 146 | 13, 15, 17, 19, 21 | exclude | (x, y) ∈ [0.5, 0.5405] × [0.5, 3] |
| 2 | [from_free](certificates/from_free.json) | 3 | 9, 15 | exclude | (x, y) ∈ [0.5005, 0.5405] × [0.5, 3] |
| 3 | [ngframe](certificates/ngframe.json) | 151 | 9, 13, 15, 17, 19 | exclude | (x, y) ∈ [0.517, 0.52] × [1.39, 1.427] |
| 4 | Top edge | 0 |  | cover | An even scalar occurs in σ × σ |
| 5 | [ngopes](certificates/ngopes.json) | 4 | 13, 19 | slo sup elo eup | (t, u) ∈ (1.047, 1.07) × (1.45, 1.58) |
| 6 | [ngreduce](certificates/ngreduce.json) | 43 | 13, 17, 19 | exclude discard | (x, y) ∈ [0.5178, 0.5188] × [1.409, 1.418] |
| 7 | [ngope4](certificates/ngope4.json) | 4 | 17, 23 | slo sup elo eup | (t, u) ∈ (1.0505, 1.055) × (1.52, 1.545) |
| 8 | [ngreduce5](certificates/ngreduce5.json) | 34 | 17, 19, 21 | exclude discard | (x, y) ∈ [0.518, 0.5185] × [1.4106, 1.41608] |
| 9 | [ngope5](certificates/ngope5.json) | 4 | 19 | slo sup elo eup | (t, u) ∈ (1.0508, 1.053) × (1.527, 1.538) |
| 10 | [ngreduce6](certificates/ngreduce6.json) | 32 | 17, 19, 21, 25 | discard | (x, y) ∈ [0.51807, 0.518325] × [1.4113, 1.41418] |
| 11 | [ngope6](certificates/ngope6.json) | 4 | 25 | slo sup elo eup | (t, u) ∈ (1.0515, 1.0523) × (1.5305, 1.534) |
| 12 | [ngreduce7](certificates/ngreduce7.json) | 47 | 19, 21, 25, 29, 31, 33 | discard | (x, y) ∈ [0.518102, 0.5182] × [1.41175, 1.41348] |
| 13 | [ngope7v](certificates/ngope7v.json) | 4 | 33 | slo sup elo eup | (t, u) ∈ (1.05165, 1.052) × (1.53175, 1.533) |
| 14 | [ngnarrow8a](certificates/ngnarrow8a.json) | 4 | 35 | box | (t, u) ∈ (1.05172, 1.05197) × (1.53186, 1.53293) |
| 15 | [nglines9a](certificates/nglines9a.json) | 4 | 37 | affine | (x, y) ∈ [0.518115, 0.51819] × [1.41218, 1.41328] |
| 16 | [ngnarrow9a](certificates/ngnarrow9a.json) | 4 | 37 | box | (t, u) ∈ (1.05175, 1.05194) × (1.53197, 1.53285) |
| 17 | [ngnarrow9b](certificates/ngnarrow9b.json) | 4 | 39 | box | (t, u) ∈ (1.05178, 1.05193) × (1.53204, 1.53281) |
| 18 | [nglines10a](certificates/nglines10a.json) | 4 | 39 | affine | (x, y) ∈ [0.518121, 0.51818] × [1.41222, 1.41317] |
| 19 | [ngnarrow11a](certificates/ngnarrow11a.json) | 4 | 43 | box | (t, u) ∈ (1.051795, 1.05191) × (1.53214, 1.532727) |
| 20 | [nglines11a](certificates/nglines11a.json) | 4 | 43 | affine | (x, y) ∈ [0.518127, 0.518172] × [1.41232, 1.41305] |
| 21 | [ngnarrow12a](certificates/ngnarrow12a.json) | 1 | 47 | box | (t, u) ∈ (1.051795, 1.05189904) × (1.53214, 1.532727) |
| 22 | [ngnarrow12b](certificates/ngnarrow12b.json) | 1 | 47 | box | (t, u) ∈ (1.051795, 1.05189904) × (1.53214, 1.53267021) |
| 23 | [ngnarrow12c](certificates/ngnarrow12c.json) | 1 | 47 | box | (t, u) ∈ (1.051795, 1.05189904) × (1.53219689, 1.53267021) |
| 24 | [ngchart12.json](ngchart12.json) | 0 | | joint | (x, y) ∈ [0.51813092, 0.51817193] × [1.4123796, 1.413017] and (t, u) ∈ (1.0517952, 1.05189903) × (1.5321969, 1.53267021) |

The last step reuses 9 earlier rows to prove 7 strict coordinate bounds.

