# Reusing the MPS sampling sweep

On December 3, 2026, sixteen repeated one-shot measurements on the same 64-qubit general MPS took **1.66 ms** through a prepared sampler and **19.81 ms** on the frozen baseline. The first batch cost about 1.3 ms either way. The saving comes from keeping the tensor prefix produced by that first right-canonical QR sweep. On larger batches each new shot still evaluates its own conditional Born probabilities.

## Sixteen batches on one state

Times are medians of seven fresh single-worker release processes per method, in ms. Every batch starts from a new seed. Cold includes sampler preparation and the first batch. Total includes all sixteen batches and sampler preparation. Evolution is separate. Direct uses the current state method for each batch. Frozen uses that method before the change.

| Fixture | Wires | Max bond | Shots per batch | Evolution, prepared | Cold, frozen / prepared | Total, frozen / direct / prepared | Extra retained tensor bytes, prepared |
|---|---:|---:|---:|---:|---:|---:|---:|
| Forward chain | 64 | 16 | 1 | 3.788 | 1.319 / 1.277 | 19.810 / 19.737 / 1.659 | 467,456 |
| Forward chain | 64 | 16 | 16 | 3.775 | 1.697 / 1.650 | 25.857 / 25.821 / 7.724 | 467,456 |
| Forward chain | 64 | 16 | 256 | 3.787 | 7.732 / 7.725 | 122.649 / 122.658 / 104.610 | 467,456 |
| Reverse chain | 64 | 16 | 16 | 5.205 | 0.455 / 0.415 | 6.752 / 6.537 / 6.489 | 4,352 |
| One-layer chain | 65 | 2 | 16 | 0.100 | 0.051 / 0.049 | 0.671 / 0.671 / 0.468 | 8,192 |
| Bell-pair path | 64 | 2 | 16 | 0.076 | 0.011 / 0.008 | 0.092 / 0.090 / 0.089 | 0 |
| Alternating chain | 64 | 2 | 16 | 0.081 | 0.011 / 0.010 | 0.144 / 0.144 / 0.143 | 0 |

The next 15 one-shot batches of the forward chain took **18.493 ms** frozen and **0.383 ms** prepared. At 256 shots per batch the same fifteen batches took 114.864 and 96.884 ms. The reverse gate order leaves the orthogonality center near the start, so preparing it costs less and repeated calls save less. The 64-wire forward fixture retains an additional 467,456 bytes of tensor entries while the sampler is held, equal to the original tensor payload. The reverse fixture retains 4,352 bytes. Dropping the sampler releases the extra storage. Peak process RSS on the 16-shot forward case was 4.60 MB frozen and 4.28 MB prepared. These are separate executable/process readings and include runtime memory. [147 timing and memory trials](mps-repeated-trials.csv)

## Use

```rust
let sampler = state.prepare_sampler();
let first = sampler.sample_wide(16, 42);
let second = sampler.sample_wide(16, 159);
```

The sampler borrows one immutable paired-site state. Its retained prefix plus the state's existing suffix form a right-canonical MPS. Each site draws a four-way conditional outcome, normalizes the selected prefix, and advances to the next site. This keeps the historical floating-point operation order and random stream. Bell-pair and alternating-chain paths borrow their existing specialized readouts and allocate zero canonical tensor entries. Direct one-shot calls use a temporary sampler; a zero-shot direct call skips preparation. A different evolved state, including a new VQE parameter setting, needs its own sampler. [Sampling implementation](../../crates/quantsim_core/src/core/paired_site/sampling.rs)

## Verification and replay

All 5,392 full-register outcomes matched the frozen executable byte for byte on both current paths. The trace checks use the same 16 seeds per case and verify every ordered shot, including odd-width wire padding. A focused regression also compares the borrowed suffix and canonicalized prefix with a full-clone QR sweep for three different center positions. [Trace counts and SHA-256](mps-repeated-verification.csv)

The probe generates deterministic Ry/Rz/CX brick layers, a Bell-pair phase path, and an alternating controlled-phase chain. It asserts that automatic execution selected paired-site MPS and checks the alternating readout flag. Process launch, circuit authoring, and trace I/O are outside the timers. Verification runs precede timing. Trials rotate method order, use one Rayon worker, and measure peak RSS with wait4 on native Arm macOS. [Worker](../../crates/quantsim_core/examples/mps_sampling_probe.rs) · [Runner](run-mps-repeated-sampling.py)

The frozen worker used core commit `0605f94` and the same probe calling only `state.sample_wide`; its SHA-256 is `5eb10f08c84ddb530759f7181799880239b65691540edbace5bbd5cd1d94f38b`. To replay with that worker, set `BEFORE` to its executable and choose a fresh output directory:

```sh
cargo build --release --offline --locked --manifest-path crates/quantsim_core/Cargo.toml \
  --target-dir target --example mps_sampling_probe
python3 docs/benchmarks/run-mps-repeated-sampling.py "$BEFORE" \
  target/release/examples/mps_sampling_probe target/mps-sampling-replay
```

The current worker alone can also reproduce the direct and prepared timings and write a full ordered trace. Each command starts one process:

```sh
target/release/examples/mps_sampling_probe chain 64 16 16 direct
target/release/examples/mps_sampling_probe chain 64 16 16 prepared
```
