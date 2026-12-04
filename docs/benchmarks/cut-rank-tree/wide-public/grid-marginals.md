# Whole-register seeded measurements from grid amplitudes

December 4, 2026. Each 160-wire fixture has a 6 × 10 grid core or its graph complement joined to 100 exterior wires. We sampled every output bit in logical order from the unconditional Born distribution using Quantsim's public indexed-amplitude API. All 2,560 decisions agreed with independent exact integer comparisons. Physical relabeling preserved all four logical shot strings on both graphs. The benchmark implements sequential sampling from marginals. The ordinary public sampler has a separate preparation path. [Shot strings and numerical checks](grid-marginals.csv) · [Ordinary sampler checks](grid-public-shots.md)

| Graph | Physical order | Complete shots | Largest absolute conditional probability error | Peak public worker MiB |
|---|---|---:|---:|---:|
| Grid | Logical | 4 | 2.22 × 10⁻¹⁶ | 8.03 |
| Grid | Shuffled | 4 | 2.22 × 10⁻¹⁶ | 8.05 |
| Grid complement | Logical | 4 | 2.22 × 10⁻¹⁶ | 8.22 |
| Grid complement | Shuffled | 4 | 2.22 × 10⁻¹⁶ | 8.23 |

The pre-change public worker hit the 256 MiB allocation guard at the 32nd measured bit on the logical grid with seed 137. A second run of all four updated cases reproduced every shot string and numerical error.

## Computing an unconditional shot

After the first h final Hadamards, write A(y,z) for the public amplitude of the h measured bits y and the remaining computational bits z. The remaining Hadamards act only on z, so the final marginal probability of y is the sum over z of |A(y,z)|². For fixed y the crossing CZs supply a linear sign character that depends on z. All other phases on z have unit magnitude. If the crossing binary adjacency matrix has rank r, there are 2ʳ distinct characters, each repeated 2⁽ⁿ⁻ʰ⁻ʳ⁾ times. Binary elimination selects one representative address for each character. The public calculation sums the squared magnitudes at those addresses and multiplies by the multiplicity.

For each next bit the harness requests both candidate child masses and draws from their conditional probabilities. This sums over **every** unmeasured configuration. The known logical grid-column order, followed by the exterior wires, bounds the crossing rank at seven in both physical layouts. Across the four seeds one fixture calls the public API at 160 successive prefixes and requests 52,760 amplitude positions. Each fresh worker is subject to the same 256 MiB prospective allocation guard and measured peak RSS check as the public lookup benchmark.

The independent oracle propagates path contributions Cₖ grouped by their pending binary CZ sign k on future wires. Character orthogonality gives the prefix mass as 4⁻ʰ Σₖ |Cₖ|². It keeps four signed integer coefficients for each Cₖ, two integers for the squared mass in ℤ[√2], and verifies the two child masses sum to the parent. A seeded 64-bit integer is compared with the exact conditional threshold by integer arithmetic. The public path uses the same draw and the probabilities computed from binary64 amplitudes. Seeds 137, 311, 9084 and 2718 each define a separate shot. The largest relative error in a nonzero child mass was 6.66 × 10⁻¹⁶. [Oracle, grouping and draws](grid_marginals.py)

From this directory, reuse the guarded public worker built by the wide benchmark.

```sh
python3 grid_marginals.py /tmp/wide-after/worker /tmp/grid-marginals.csv
```
