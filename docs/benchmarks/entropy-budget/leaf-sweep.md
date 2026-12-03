# Terminal Hadamards on every leaf of a 100-qubit star

## Production replay

The automatic selector completed every terminal layer from five through 99 leaf Hadamards on the 100-qubit signed star. All **285** runs across the three saved sign masks fit under the 5 GB guard. Peak RSS reached **2,654,208 bytes (2.65 MB)**, including the exact readout checks. These native release measurements used a fresh process per case and one Rayon worker on an Apple M1 Max. [Production trials](leaf-sweep-production.csv)

| Leaf H gates | Evolution | 768 seeded shots | Peak RSS |
|---:|---:|---:|---:|
| 5 | 0.069 ms | 0.917 ms | 2.59 MB |
| 6 | 0.055 ms | 0.676 ms | 2.57 MB |
| 16 | 0.056 ms | 0.677 ms | 2.61 MB |
| 32 | 0.055 ms | 0.619 ms | 2.59 MB |
| 64 | 0.051 ms | 0.537 ms | 2.61 MB |
| 99 | 0.058 ms | 0.462 ms | 2.62 MB |

Each row is the median across three sign masks. Evolution measures the automatic-prefix call. Sampling measures three batches of 256 outcomes. The reference runs outside both timers.

All **218,880 ordered 100-bit shots** matched the exact seeded reference. Of **5,052 amplitude probes**, all **1,671 forbidden addresses** returned exactly zero. The maximum relative complex error on occupied addresses was **1.57 × 10⁻¹⁶**. A separate test covered the one-draw ordered sampler at 17, 32 and 53 qubits, with six transformed leaves and then all leaves. All 4,608 draws landed in the output word’s exact probability interval and all 30 amplitude comparisons passed. [Reference](src/leaf_reference.rs) · [Production worker and ordered-sampling test](src/bin/leaf_sweep.rs)

Run from the repository root on macOS to repeat the production checks.

```sh
bench=docs/benchmarks/entropy-budget
cargo test --release --locked --offline --manifest-path "$bench/Cargo.toml" --target-dir target --bin leaf_sweep
cargo build --release --locked --offline --manifest-path "$bench/Cargo.toml" --target-dir target --bin leaf_sweep
python3 "$bench/run-leaf-sweep.py" --worker target/release/leaf_sweep --output "$bench/leaf-sweep-production.csv"
```

## Earlier experiment

At commit `0dfe215`, the five-H hub split completed with all three sign masks. Every count from six through 99 triggered the 5 GB live-heap guard on the first mask. The largest observed RSS before refusal was 4.298 GB. The dense join needs a 4.295 GB output while its 2.147 GB input is still live.

The [experimental leaf-product patch](leaf-sweep.patch) completed **285 of 285** runs under the same guard. RSS through evolution, amplitude lookup, seeded sampling and exact reference checks peaked at **2.62 MB**. Each circuit uses all 99 star edges. Its terminal column applies H to wires 1 through k and leaves the hub on wire 0 in the computational basis. The first three saved masks each supply 100 input signs and 99 signs for the controlled quarter turns. [Committed trials](leaf-sweep-committed.csv) · [Experimental trials](leaf-sweep.csv)

| Leaf H gates | Committed solver | Experimental evolution | Experimental 768 shots | Experimental peak RSS |
|---:|---|---:|---:|---:|
| 5 | Completed | 0.075 ms | 0.972 ms | 2.54 MB |
| 6 | Guard stopped run | 0.066 ms | 0.736 ms | 2.54 MB |
| 16 | Guard stopped run | 0.056 ms | 0.627 ms | 2.57 MB |
| 32 | Guard stopped run | 0.055 ms | 0.589 ms | 2.56 MB |
| 64 | Guard stopped run | 0.056 ms | 0.505 ms | 2.56 MB |
| 99 | Guard stopped run | 0.061 ms | 0.438 ms | 2.59 MB |

Entries are medians across three masks, each run in a fresh native release process with one Rayon worker on an Apple M1 Max. Memory uses decimal MB and GB. The timer for evolution spans the public automatic-prefix call. The sampling timer covers its three public calls of 256 draws, excluding the reference. The CSV also records lookup time, probe counts and retained and peak evolution heap. At 99 targets, the median retained evolution heap was 3,868 bytes.

### Experimental readout checks

All **218,880** full 100-bit shots matched in draw order for seeds 42, 53 and 314159. Across **5,052** complex-amplitude probes, all 1,671 forbidden addresses produced exactly zero. Maximum relative error on occupied addresses was **1.57 × 10⁻¹⁶**. The probes deliberately include both values of the hub, an occupied hub-zero address and a forbidden address obtained by flipping one transformed leaf. The three completed committed runs likewise passed all 54 probes and 2,304 shots. [Worker](src/bin/leaf_sweep.rs) · [Independent reference](src/leaf_reference.rs)

The amplitude reference sums the two input contributions for each transformed leaf, multiplies the resulting Gaussian integers with the fixed-wire phases, and applies the normalization once. For the signed ±i edges in this sweep, a measured zero hub fixes every transformed leaf to its input sign. A measured one hub makes all leaf outcomes fair. The seeded reference follows these exact probabilities in the specified draw order. Five targets use the committed sampler’s single ten-bit threshold. Above five, the experimental sampler draws one bit per fair transformed leaf. The seven-wire reference test checks both amplitudes and probabilities against 3,072 explicit input sums.

### Experimental replay

Run from the repository root on macOS with the locked dependencies available. The commands build both workers from an isolated copy of the five-H commit. The guard driver launches one process at a time. Its RSS reading uses macOS byte units.

```sh
bench="$PWD/docs/benchmarks/entropy-budget"
trial="$(mktemp -d)"
git archive 0dfe215 crates/quantsim_core docs/benchmarks/entropy-budget docs/benchmarks/gate-dominance/src/heap.rs | tar -x -C "$trial"
trial_bench="$trial/docs/benchmarks/entropy-budget"
mkdir -p "$trial_bench/src/bin"
cp "$bench/src/bin/leaf_sweep.rs" "$trial_bench/src/bin/"
cp "$bench/src/leaf_reference.rs" "$trial_bench/src/"
cargo build --release --locked --offline --manifest-path "$trial_bench/Cargo.toml" --target-dir "$trial/base" --bin entropy-budget --bin leaf_sweep
python3 "$bench/run-leaf-sweep.py" --worker "$trial/base/release/leaf_sweep" --committed-guard-worker "$trial/base/release/entropy-budget" --output "$trial/committed.csv"

git -C "$trial" apply "$bench/leaf-sweep.patch"
cargo test --release --locked --offline --manifest-path "$trial_bench/Cargo.toml" --target-dir "$trial/experiment" --bin leaf_sweep analytic_phases_and_shot_probabilities_match_direct_walsh_sums
cargo build --release --locked --offline --manifest-path "$trial_bench/Cargo.toml" --target-dir "$trial/experiment" --bin leaf_sweep
python3 "$bench/run-leaf-sweep.py" --worker "$trial/experiment/release/leaf_sweep" --output "$trial/experimental.csv"
```
