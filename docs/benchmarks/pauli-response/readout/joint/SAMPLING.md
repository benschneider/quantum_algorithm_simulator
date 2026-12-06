# Sample shared readout errors without merging ideal factors

5 December 2026 · experimental Quantsim core on a451a74 · macOS arm64

The [encoded circuit](README.md) has 64 independent pairs of ideal readings on 128 qubits. With 1% independent physical readout flips, the measured parities overlap so extensively that the noisy table planner groups all 128 readings together. A sample still needs only the ideal tables and the list of output parities each physical error affects. For one shot, draw the ideal outputs, then toggle all affected outputs together for each flipped bit. This gives the same joint law as sampling the physical state and applying noise before computing the parities. It avoids expanding the noisy distribution.

## Sampling performance

[Measurements](sampling.csv) use 65,536 shots per fresh process, medians over seven alternating pairs. Both methods use the same ideal plan. The scalar version draws from the individual ideal tables and tests each distinct flip pattern. The lookup version packs several independent draws into one table with at most 256 entries. Each entry stores the resulting packed mask of output changes. One random word selects an entry using [the alias method](https://doi.org/10.1109/32.92917). The caller allowed up to 1 MiB of additional lookup payload. The 128-wire noisy case used 200 KiB. Per-shot timings include writing a reused packed output buffer and updating a digest. The process does not store all shots.

| Wires | Flip rate | Scalar shots | Lookup shots | Scalar total | Lookup total | Median peak RSS, scalar / lookup |
|---:|---:|---:|---:|---:|---:|---:|
| 32 | 1% | 37.76 ms | 6.33 ms | 38.17 ms | 6.77 ms | 2.63 / 2.72 MiB |
| 128 | 0% | 89.65 ms | 14.68 ms | 106.67 ms | 31.90 ms | 3.69 / 3.84 MiB |
| 128 | 1% | 160.05 ms | 25.80 ms | 177.11 ms | 43.05 ms | 3.67 / 3.97 MiB |
| 128 | 50% | 213.32 ms | 25.83 ms | 230.36 ms | 43.12 ms | 3.69 / 3.92 MiB |

At 128 wires and 1% noise, sampling is 6.20× faster. Total time including plan construction and sampler setup improves by 4.11×. Setup of the lookup sampler takes 0.212 ms after the common plan build of about 17 ms. Totals are medians of per-process sums and exclude parsing, startup and output formatting. RSS is the maximum resident size of each child process from wait4, including parsing and a final diagnostic partition check. The table compares two Quantsim implementations. A noisy probability table over all readings is unnecessary for either sampler. Correlated output samples and individual probabilities of a full noisy outcome are distinct computational tasks.

## Correlation checks

In the [128-wire check](wide_noise.csv), XORing 33–76 logical readings recovers a single physical bit. We choose small rotation angles so the recovered physical signals have a strong bias. Independent two-qubit Qulacs calculations on the original logical pairs give expected signed means of 0.924–0.954 after 1% physical readout noise. An incorrect model that independently flips each logical parity at its correctly attenuated marginal rate predicts magnitudes below 8.1 × 10⁻¹⁹ for these same combinations. The samples recover all 128 physical signals, with maximum absolute discrepancy 0.00327 over both samplers at 65,536 shots each. This checks high-order correlations across both packed words. It uses a known logical reference to verify the wide case. No full physical state was constructed at 128 qubits.

[Scalar checks](check_0.csv) and [lookup checks](check_1048576.csv) cover 15 small circuits at six noise rates from 0 to 1. Each compares the ideal tables convolved with the exported flip patterns against all physical outcomes from Qulacs after noise and parity projection. Maximum probability discrepancy is 8.44 × 10⁻¹⁵. Separately, every bin of the 65,536-shot histograms falls inside a conservative Bernstein band. The largest empirical total variation distance is 0.0278, over distributions with up to 256 bins. Rust checks include duplicate parity rows, a shared error affecting 130 readings, deterministic rates, partial lookup budgets, large factors, invalid buffers and zero-width outputs. Native and WebAssembly match fixed seeded fixtures for each sampler separately. The lookup changes how random words are consumed, so its shot sequence can differ from the scalar sequence. No existing backend's seed sequence changes.

## Scope and interface

For parity matrix M, physical bit string b and independent error string e, the noisy readings are M(b XOR e) = Mb XOR Me over GF(2). If m physical wires have the same column of M, only the parity of their flips matters. Its probability is (1 − (1 − 2p)ᵐ)/2. We combine these repeated patterns, handling rates above 1/2 by complementing the errors and applying the deterministic mask separately. No small-noise approximation is used. The implementation covers independent flips with a common rate, with no claim for state-dependent readout faults. The ideal partition and its limits still govern tractability. The lookup combines independent latent draws, whose contributions to the output may overlap.

ParitySamplingPlan::new takes the circuit, output rows and an ideal moment limit. sampler(params, rate, seed) evaluates the ideal tables once, clips tiny negative rounding errors and normalizes each table. It rejects negative mass or normalization error above 10⁻¹⁰ per table. draw() overwrites a caller-owned slice with the measured parity bits in original order. The optional with_lookup(max_bytes) packs ideal factors and noise patterns up to the specified additional payload budget. Allocation headers, temporary buffers, the original plans and remaining scalar factors are outside this budget. Unpacked factors remain available for scalar sampling. Both routes use binary64 arithmetic and the existing StdRng. There is no change to automatic dispatch.

## Reproduce

Use the worker from the [reference setup](../reference/README.md#reproduce). QPY uses Qulacs 0.6.14 and NumPy 2.4.6.

```sh
"$QPY" "$p/joint_sampling.py" check "$d/worker" 0
"$QPY" "$p/joint_sampling.py" check "$d/worker" 1048576
"$QPY" "$p/joint_sampling.py" bench "$d/worker"
"$QPY" "$p/joint_wide_noise.py" "$d/worker"
```

The [shared frame builder](BUILD.md) reduces the setup cost reported here without changing the draw sequence.
