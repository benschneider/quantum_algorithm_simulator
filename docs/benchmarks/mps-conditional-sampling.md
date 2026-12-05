# Four conditional outcomes per MPS tensor column

On December 3, 2026, preparing and sampling sixteen 256-shot batches from the four-round, 64-qubit chain took **83.41 ms**, down from **104.51 ms** at `c61d834`. Including state evolution, the medians were **87.19 ms** and **108.30 ms** respectively. All 4,096 ordered outcomes on this circuit matched.

## Where reuse occurs

In each batch, the 256 shots share their initial prefix. After three paired sites they had an average of 57.2 distinct prefixes, after five sites 211.2, after seven sites 252.1, and after ten all 256 were distinct. These counts come from grouping full outcomes by their low `2 × sites` bits separately for each of the 16 seeds. The physical wire swap within alternate pairs preserves these counts. Most of the 32-site sweep therefore offers little exact prefix reuse across shots.

Within a shot, all four possible outcomes at a site need the same left-bond vector. The sampler now reads one tensor column, advances four dot products together, and stores the four candidates next to one another. The complex sums within each candidate and the weight sums across right bonds retain their original order. Scratch still stores four complex values per right-bond entry and the sampler retains the same canonical tensors. [Kernel and scalar reference test](../../crates/quantsim_core/src/core/paired_site/sampling.rs)

## Matched measurements

Both executables use the prepared public sampler. Each cell gives **baseline / updated** medians of seven fresh processes on native arm64 macOS, release profile, one Rayon worker. Cold includes preparation and the first batch. Readout includes preparation and all 16 batches. Peak RSS covers the whole process.

| Circuit | Qubits | Shots/batch | Cold (ms) | Readout (ms) | Evolution + readout (ms) | Peak RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| Forward chain | 64 | 1 | 1.315 / 1.307 | 1.696 / 1.611 | 5.494 / 5.392 | 4.08 / 4.34 |
| Forward chain | 64 | 16 | 1.661 / 1.615 | 7.739 / 6.447 | 11.525 / 10.219 | 4.09 / 4.36 |
| Forward chain | 64 | 256 | 7.718 / 6.428 | 104.509 / 83.411 | 108.298 / 87.186 | 4.05 / 4.38 |
| Reverse chain | 64 | 16 | 0.414 / 0.329 | 6.473 / 5.156 | 11.650 / 10.311 | 3.59 / 3.52 |
| One-layer chain | 65 | 16 | 0.049 / 0.048 | 0.466 / 0.415 | 0.564 / 0.513 | 2.52 / 2.50 |
| Bell pairs | 64 | 16 | 0.009 / 0.008 | 0.090 / 0.090 | 0.168 / 0.163 | 2.44 / 2.42 |
| Alternating chain | 64 | 16 | 0.011 / 0.012 | 0.144 / 0.145 | 0.224 / 0.221 | 2.47 / 2.42 |

The 64-qubit forward sampler retained 467,456 tensor bytes in both builds. Its measured median process RSS rose by 0.33 MiB for 256 shots per batch. The Bell and alternating fixtures use their specialized readouts. The seven fixtures produced 5,392 full-register outcomes across 16 seeds per fixture. Every ordered outcome matched byte for byte. [98 trial records](mps-conditional-trials.csv) · [Verification counts and hashes](mps-conditional-verification.csv)

For replay, build the `mps_sampling_probe` example in release mode at `c61d834` and in the updated checkout. Run the comparison with a fresh output directory. The baseline executable used here had SHA-256 `30df39b37baa73db2f9e3f5ed9061ec7ff93c7289394749897caa1dcf15842a0`. Trace verification runs outside timed trials. [Probe](../../crates/quantsim_core/examples/mps_sampling_probe.rs) · [Runner](run-mps-repeated-sampling.py)

```sh
python3 docs/benchmarks/run-mps-repeated-sampling.py --compare-prepared \
  "$BASELINE_PROBE" "$UPDATED_PROBE" target/mps-conditional-replay
```
