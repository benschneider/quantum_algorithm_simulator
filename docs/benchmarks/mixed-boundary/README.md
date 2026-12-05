# Mixed circuits across the diagonal-suffix boundary

Each circuit starts with Bell pairs across the middle wire cut. A seeded CNOT chain on the left half connects the pairs, then Hadamards on the right half spread the amplitudes across the computational basis. The terminal case applies T gates to alternate wires in the shuffled left-half order. The interference case adds one H on a T target. The mixed case adds five rounds of independently seeded Ry and Rz gates on every wire and CNOTs on shuffled pairs. All gates use the same serialized wire labels and the same f32 input angles in both engines.

Quantsim uses the public automatic compact-prefix API. The editor uses this API for evolution from 22 wires. At 16 and 18 wires these figures describe the compact API; the editor generally uses its dense path. Qulacs 0.6.14 uses its complex128 CPU statevector from Python. Both engines start in the all-zero state, use one worker and return the same 256 complex basis amplitudes.

## Choosing between local dense blocks and a full state vector

The [block selector experiment](block-selection.md) runs the chosen route, compares it with both forced alternatives, and checks physical amplitudes against Qulacs. It includes clustered and scattered batches, a held-out circuit seed, and a connected 100-wire control.

The [terminal permutation benchmark](terminal-remap.md) repeats the three 22-qubit fixtures after moving the last eleven CNOTs into the address lookup. It compares native grouped readout, the block selector and eight-worker dense evolution.

The [native Rust block benchmark](native-block.md) runs the same 256 queries through automatic batch selection and verifies the amplitudes and ordered shots.

The [native worker sweep](native-block-workers/README.md) compares blocks and dense at 1, 2, 4 and 8 workers and counts the contractions shared across each batch.

## Sharing contractions across 256 amplitude queries

The circuit tensor network answered the same 256 basis-address queries in one batch. The native comparison converts the Clifford+T preparation with the [affine exporter](bulk-handoff.md) and evolves the remaining gates densely. Times include constructing the representation, planning, evolution or contraction, and reading the requested amplitudes. Entries are medians of three fresh single-worker processes per method on arm64 macOS. [Raw trials](shared-trials.csv)

| Qubits | Mixed rounds | Circuit seed | Independent contractions (ms) | Shared contractions (ms) | Planning within shared (ms) | Affine → dense (ms) | Peak RSS, shared / affine (MiB) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 18 | 5 | 53 | 625 | 178 | 125 | 68 | 59.6 / 8.1 |
| 22 | 1 | 53 | 93 | 43 | 38 | 288 | 28.8 / 82.9 |
| 22 | 5 | 53 | 944 | 787 | 190 | 1,330 | 51.2 / 83.1 |
| 22 | 5 | 197 | 951 | 688 | 195 | 1,342 | 70.9 / 83.1 |

The Python/NumPy prototype folds local gates into neighboring tensors and tries 24 greedy contraction orders. Each subtree records which output bits affect it. Addresses that agree on those bits reuse the same complex128 intermediate. The planner ranks candidates using estimated arithmetic and a fixed cost per contraction and allows up to 32 MiB of cached tensor payload. Independent runs use the identical plan with caching disabled. Peak RSS also includes the interpreter, libraries, working tensors and allocation overhead. The native dense handoff uses two f32 components per amplitude.

At 22 qubits and five rounds, sharing reduced 24,832 contractions to 2,161 on seed 53 and 2,045 on seed 197. The caches retained 10.1 and 31.9 MiB respectively. On the 18-qubit fixture, planning alone took longer than the dense handoff and its evolution combined. These measurements cover a specified batch of addresses on one host. Full export, sampling and automatic selection would require separate evidence.

Across 1,024 fixture/address pairs, the largest absolute complex-amplitude error against Qulacs was 8.48e-18 for the tensor methods and 2.65e-9 or less for the dense handoff. Shared and independent results agreed bit for bit, including the sign of zero. The trials rotate method order, use both endpoint addresses and the same 254 seeded random addresses per width, and check physical phase. Timing excludes process startup, imports, file I/O and independent verification. Replay with `python docs/benchmarks/mixed-boundary/shared_trials.py` in the Qulacs environment. [Contraction code](shared_tensor.py) · [Benchmark driver](shared_trials.py)

## Can a moving Clifford frame carry the mixed suffix?

We tested a fixed choice of Clifford frame inspired by the [stabilizer tensor network of Masot-Llima and Garcia-Saez](https://doi.org/10.1103/PhysRevLett.133.230601). For each checkpoint of the seed-53 mixed fixture, Qulacs evolves the complete state. Applying the inverse of the checkpoint's H/CX subsequence gives its coefficients in that Clifford basis. A full singular-value decomposition across the middle wire cut measures the bond this representation would require there. The preparation includes the T layer.

| Mixed rounds after preparation | Frame rank, 18 wires | Squared norm beyond bond 64 | Frame rank, 22 wires | Squared norm beyond bond 64 |
|---:|---:|---:|---:|---:|
| 0 | 1 | 0% | 1 | 0% |
| 1 | 512 | 24.8% | 2,048 | 70.7% |
| 2 | 512 | 38.7% | 2,048 | 79.1% |
| 5 | 512 | 62.3% | 2,048 | 88.8% |

The physical state has full middle-cut rank at all eight checkpoints. The frame compresses this cut through preparation and loses that advantage in the first mixed round. Numerical rank counts singular values above 1e-10. Reapplying the frame recovered each complex amplitude within 5.6e-17. This diagnostic covers one seed, wire order, cut and choice of frame. It measures neither search over frames nor end-to-end runtime of a stabilizer tensor network. Replay with `python docs/benchmarks/mixed-boundary/frame_rank.py` in the Qulacs environment. [Raw spectra statistics](frame-rank.csv) · [Diagnostic](frame_rank.py)

## Current replay with deferred normalization on one native worker

On December 3, 2026 the single-H fixture used the compact Clifford and diagonal representation at all three widths. The five-round fixture used grouped evolution at every width. At 22 wires the mixed circuit took 1.14× the Qulacs time. The preceding Quantsim build took 1,745.76 ms on that fixture. [Previous trials](before-sequential-normalization/trials.csv) · [Previous verification](before-sequential-normalization/checks.csv). Entries are medians of five fresh processes per seed, including 256 amplitude queries. [Current timing and memory trials](current/trials.csv)

| Wires | Circuit | Quantsim solver | Quantsim ms | Qulacs ms | Peak RSS MiB, Quantsim / Qulacs |
| ---: | --- | --- | ---: | ---: | ---: |
| 16 | Terminal T layer | CliffordDiagonal | 0.104 | 0.813 | 2.39 / 30.18 |
| 16 | One H after T | CliffordDiagonal | 0.185 | 0.829 | 2.45 / 30.20 |
| 16 | Five mixed rounds | Grouped | 21.32 | 14.36 | 4.08 / 30.23 |
| 18 | Terminal T layer | CliffordDiagonal | 0.111 | 3.55 | 2.39 / 33.23 |
| 18 | One H after T | CliffordDiagonal | 0.192 | 3.62 | 2.45 / 33.20 |
| 18 | Five mixed rounds | Grouped | 78.42 | 66.52 | 8.11 / 33.29 |
| 22 | Terminal T layer | CliffordDiagonal | 0.128 | 84.36 | 2.39 / 93.20 |
| 22 | One H after T | CliffordDiagonal | 0.213 | 85.73 | 2.47 / 93.19 |
| 22 | Five mixed rounds | Grouped | 1,540.28 | 1,356.87 | 88.17 / 93.27 |

All 15 fixtures passed the route assertions and the Qulacs comparison. The largest absolute difference across 395,520 complex amplitudes was 3.13 × 10⁻⁹ overall and 8.18 × 10⁻¹⁸ on the single-H fixtures. All six fully exported 16-wire states had middle-cut Schmidt rank 256. The replay used the native single-worker grouped kernel with deferred normalization and default grouped buffer limits. [Current amplitude and rank checks](current/checks.csv) · [Where the time went and ordered-shot comparisons](grouped-deferred.md)

## Earlier measurements before terminal one-wire readout

| Wires | Circuit | Gates | Quantsim solver | Quantsim ms | Qulacs ms | Peak RSS MiB, Quantsim / Qulacs |
| ---: | --- | ---: | --- | ---: | ---: | ---: |
| 16 | Terminal T layer | 35 | CliffordDiagonal | 0.105 | 0.833 | 2.33 / 30.12 |
| 16 | One H after T | 36 | Grouped | 1.89 | 0.839 | 3.95 / 30.24 |
| 16 | Five mixed rounds | 235 | Grouped | 26.02 | 14.75 | 4.05 / 30.27 |
| 18 | Terminal T layer | 40 | CliffordDiagonal | 0.109 | 3.66 | 2.34 / 33.32 |
| 18 | One H after T | 41 | Grouped | 6.73 | 3.74 | 7.97 / 33.20 |
| 18 | Five mixed rounds | 265 | Grouped | 94.96 | 69.54 | 8.09 / 33.29 |
| 22 | Terminal T layer | 49 | CliffordDiagonal | 0.126 | 93.24 | 2.34 / 93.19 |
| 22 | One H after T | 50 | Grouped | 137.1 | 93.38 | 88.02 / 93.16 |
| 22 | Five mixed rounds | 324 | Grouped | 2,080.3 | 1,415.0 | 88.19 / 93.31 |

The measurements were taken on an Apple M1 Max with 32 GB RAM, Rust 1.99.1 and Python 3.11.9. Each engine ran in five fresh native processes per seed. Within each trial the runner shuffles the cases and alternates engine order. Seeds are 53 and 197 at 16 and 18 wires, and 53 at 22 wires. The summary pools the trials for each row. Timing starts after circuit construction and includes state initialization, planning (Quantsim), gate evolution and the 256 lookups. Qulacs executes the compiled circuit through one Python call and retrieves the amplitudes through 256 API calls. Process launch, imports, binary output and drawing are outside the timer. Peak RSS includes the process runtime, imported libraries, circuit and readout. [Individual process timings and memory](trials.csv)

The mixed rows include the native grouped Rz kernel. A separate paired comparison measures its effect and checks bit-identical amplitudes and ordered shots against the preceding kernel. [Isolated Rz comparison](grouped-rz.md)

### Earlier verification

The reference check reads the two engines' complex outputs in the same basis order, with no adjustment for global phase. At 16 wires it compares the entire vector and measures its middle-cut Schmidt rank on the Qulacs output, counting singular values above 1e-10. At 18 and 22 wires it checks 256 fixed addresses per circuit. The full-vector and singular-value computations run outside the timing trials. [Complex-amplitude and rank checks](checks.csv)

All 395,520 compared complex entries passed. Full middle-cut Schmidt rank was 256 on all six 16-wire vectors, including the generic mixed circuits. The largest absolute differences were 6.17 × 10⁻¹⁸ on the terminal T layers, 2.19 × 10⁻¹⁴ on the single-H controls, and 3.14 × 10⁻⁹ on the mixed circuits. The final H makes the stored phase observable through interference. On these circuits that switch returned Quantsim to grouped evolution, where Qulacs finished sooner. This comparison used indexed amplitude requests. Other readouts, thread counts and circuit families have different costs.

## Replay

The solver CI job runs `python3 docs/benchmarks/mixed-boundary/run.py --check-routes` on the three 16-wire fixtures. It checks which solver actually returned the state. The full comparison below also checks complex amplitudes against Qulacs.

From the repository root with Python, NumPy, Qulacs 0.6.14 and the locked Rust dependencies available locally:

```sh
python docs/benchmarks/mixed-boundary/run.py /tmp/quantsim-mixed-check
```

The runner builds the release library with the quadratic stabilizer index. Its output directory receives both CSVs after verification succeeds. Omitting the output path writes to `current/`. [Runner and Qulacs reference](run.py) · [Quantsim worker](worker.rs)
