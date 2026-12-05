# Can sparse tables recover the difficult MaxCut terms?

2026-12-05 · Follow-up to the [temporal parity basis](../temporal/README.md). The [support probe](../support.py) counts assignments before substituting angles. A rotation may choose its sine branch only when its axis anticommutes with the current Pauli label. For each factor we mark exactly those assignments allowed by this rule. Joining factors takes Boolean AND. Eliminating a bit takes Boolean OR over its two values. Inductively an output entry is marked if some choice of the eliminated bits satisfies every rule encountered within its subtree. This is support before interference. Opposite phases may still cancel, and factors outside the subtree can further constrain the result.

For each of the eight neighborhoods the probe replays the lowest cumulative output cost among the same eight greedy schedules as the [earlier profile](../temporal/scopes.csv). It enumerates Boolean arrays in the diagnostic process, omitting phase factors. It cross-checks dense output counts against the planner estimate. The peak joint count below is before summing over the eliminated bit. If multiple steps have the largest scope, the table gives the largest live count among them. The output column is the maximum after elimination, over all steps.

| Graph seed | Term | Largest joint scope | Allowed at largest scope | Fraction | Largest allowed output |
|---:|---:|---:|---:|---:|---:|
| 809 | 273 | 24 | 5,010,892 | 29.9% | 3,106,540 |
| 809 | 335 | 22 | 1,309,913 | 31.2% | 799,312 |
| 1259 | 253 | 24 | 3,700,656 | 22.1% | 2,704,059 |
| 1259 | 255 | 25 | 16,665,853 | 49.7% | 9,868,800 |
| 1259 | 257 | 23 | 2,595,657 | 30.9% | 1,626,309 |
| 1259 | 262 | 24 | 10,710,992 | 63.8% | 5,758,160 |
| 1259 | 263 | 25 | 8,770,118 | 26.1% | 4,670,284 |
| 1259 | 264 | 24 | 4,075,635 | 24.3% | 2,395,177 |

Even the smallest peak has over 1.30 million allowed joint assignments. The smallest maximum output has 799,312 entries. The Pauli planner allows a 14-bit joint scope (16,384 assignments) and a cumulative budget of 524,288 weighted visits. Storing only entries allowed by commutation is insufficient for these schedules. No sparse kernel was added. This test leaves open reductions based on interference, alternative schedules and different representations.

The [companion experiment](../../maxcut/allowance/README.md) uses the original parity network with more sequential assignments under an explicit work allowance. It recovers the terms while preserving the numerical arena bound. For [raw support counts](support.csv), run `python maxcut.py /tmp/parity/worker support` from the parent directory with the [parity worker](../README.md) built and PARITY_VISITS and PARITY_PROFILE unset.
