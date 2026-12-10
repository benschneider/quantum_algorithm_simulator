# Sycamore sampling depth reference

At step 1 the 53 ideal measurement bits are independent fair coins. Their joint Shannon entropy is already **53 bits**, the maximum possible. The state is a product over wires and the entanglement entropy across any cut is zero. At step 8 the measured joint entropy has fallen to **45.40 bits**, while the entanglement entropy between q0–25 and q26–52 has risen to **12.37 bits**. These quantities describe different features of the same noiseless circuit. [Depth sweep](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/sycamore-sampling/depth.csv)

| Editor step | Largest connected group | Wires in one output’s history, min–max | Wire probabilities computed¹ | Joint measurement entropy (bits) | Entanglement across the cut (bits) |
|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 1–1 | 53/53 | 53.00 | 0.00 |
| 4 | 2 | 1–2 | 53/53 | 52.94 | 3.78 |
| 8 | 9 | 1–4 | 53/53 | 45.40 | 12.37 |
| 10 | 9 | 1–4 | 53/53 | 48.74 | 12.37 |
| 11 | 53 | 2–8 | 53/53 | — | — |
| 16 | 53 | 2–16 | 53/53 | — | — |
| 24 | 53 | 2–30 | 21/53 | — | — |
| 81 | 53 | 52–53 | 0/53 | — | — |

¹Independent double-precision Cirq reference with a 16-wire cap per state vector. A dash marks a skipped calculation. At step 11 the third layer of couplers joins every wire into a single connected group, but each output probability still depends on at most eight input wires. The change between steps 8 and 10 comes from single-wire rotations. They can change measurement probabilities while preserving entanglement across a fixed cut.

**Method.** For entropy, simulate each disconnected group of the prefix, sum its measurement entropy, and separately sum its cut entropy from the squared singular values at the specified bipartition. The calculation stops before allocating a state for a group exceeding the cap. For a wire probability, start at the requested output and walk the circuit backwards. Keep each gate that touches the output’s growing set of inputs. Other unitary gates cancel when tracing out the unmeasured wires. Simulate only the retained gates, in forward order, from the product input. These probabilities are individual marginals; generating a complete joint sample requires additional information. At steps 1, 4, 8 and 10 all 212 local results agreed with full-component simulations within 5.6 × 10⁻¹⁶.

Run the script with Cirq Core 1.7.0, NumPy and NetworkX. It reads the pinned 53-wire seed-0 data file, checks its SHA-256 and extracts the gate specifications without executing the downloaded Python. Each entry in the optional JSON is a list in q0 through q52 order. A null means the wire exceeded the cap. [Published data](https://doi.org/10.5061/dryad.k6t1rj8) · [Pinned source file](https://github.com/Fanerst/simulate_sycamore/blob/6100f5c0b506c6677417dfd0535f9e3072de40e4/data/circuit_n53_m20_s0_e0_pABCDCDAB.py)

```sh
python3 docs/benchmarks/sycamore-sampling/depth_reference.py \
  circuit_n53_m20_s0_e0_pABCDCDAB.py --marginals /tmp/sycamore-marginals.json
```

## What the editor can read at 1 MiB

[Run through all 81 steps in the editor](editor-walkthrough.md) to see when the gate history of a wire exceeds the walkthrough budget. Separate research runs recover [single-wire probabilities through step 58](observable_contraction.md) and [two-wire distributions through step 58](shared-readouts.md). The [all-zero amplitude](restore-cuts.md) has been evaluated through step 52. The [output-pair survey](manuscript-leads.md) compares physical wire distance with the cost of computing four amplitudes together. The native measurements compare [shared output contractions](native-sliced-outputs.md) with separate calls and [four ordering rules](native-query-orders.md) across clustered and scattered outputs. [Sparse-query measurements](sparse-query-batches.md) cover small batches spread across all 53 address bits. At step 53, [extending the earlier order](cross-slice-reuse.md) reduced the modeled work; individual slice contributions have been checked against Cirq. The [placement and worker sweep](placement-sweep.md) compares the next mixing layer and provides a resumable step-53 calculation.

The calibrated fSim and phased-X gates now carry their rotation parameters. For a single-wire probability, the editor can cancel known unitary gates outside that wire’s backward history. This applies to any circuit using those gates. Custom matrices still go through the general validation and evolution paths.

| Editor step | Wire probabilities available | Native readout time |
|---:|---:|---:|
| 8 | 53 of 53 | 0.31 ms |
| 11 | 53 of 53 | 0.71 ms |
| 14 | 53 of 53 | 1.47 ms |
| 16 | 22 of 53 | 8.02 ms |
| 24 | 12 of 53 | 7.48 ms |
| 42 | 1 of 53 | 0.93 ms |
| 43–81 | 0 of 53 | — |

Native release build on Apple silicon with one Rayon worker. Each time is the median of three selections of the same step, including computing and installing the readout, excluding template loading and drawing. All **998** displayed probabilities in the 81-step sweep agreed with the double-precision reference within **3.85 × 10⁻⁶** absolute error. The 1 MiB limit is per-group estimated solver workspace. The work allowance also limits how many overlapping cones are evaluated at any one step. The archived byte column on a partial or skipped step can contain a fallback estimate. [All editor steps](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/sycamore-sampling/editor-depth.csv)

For joint readout, a separate call to the native compact solver produced 256 seeded, full-register samples at steps 1, 8 and 10. At step 11, its grouped evolution requested a 2 MiB allocation to join a 17-wire factor, exceeding the 1 MiB grouped-buffer allowance. The individual wire results in the table cannot be used as independent coin flips to reconstruct those joint samples.

To repeat the editor timing, run `RAYON_NUM_THREADS=1 cargo test --release --locked -p quantsim_ui --lib sycamore_sampling_depth_sweep -- --ignored --nocapture`. For comparison at all 81 depths, pass `--depths $(seq 1 81)` to the independent reference script.

## One amplitude at step 44 under 1 GiB

The target is the ideal **complex amplitude of the all-zero 53-bit string** after the first 44 editor steps. The experiment reads the editor JSON, uses the published gate phases, and contracts in complex128. It evaluates one number. A wire probability sums over other outputs, and a joint sampler has to preserve correlations among outputs. Those are separate workloads.

With the final output fixed, a trailing fSim on a pair projected onto 00 contributes a factor of one. A trailing Rz on a wire projected onto 0 contributes its complex phase. The benchmark applies these identities wire by wire, folds neighboring single-wire gates together, and searches for an order to combine the remaining tensors. For slicing it fixes selected internal binary indices, evaluates every assignment using the same tree, and adds the complex results **before** squaring. No bonds or amplitudes are truncated.

The two paths share the gate simplifications, contraction order, precision, output and 1,024 MiB worker RSS budget. Unsliced plans whose predicted live tensors alone exceed the cap are declined before allocation. RSS includes NumPy, tensor copies and BLAS workspace. The runner checks RSS every 10 ms and verifies the OS peak on completion. Each worker has a 180 s wall-time limit. The sliced planner reserves 96 MiB for the runtime and targets one third of the remaining budget for live tensors. The shallow sliced controls use at least two pieces. The saved paths let subsequent queries reuse the search.

### Results

| Editor step | Unsliced time | Unsliced peak RSS | Slices | Sliced time | Sliced peak RSS |
|---:|---:|---:|---:|---:|---:|
| 8 | 1.08 ms | 41.6 MiB | 2 | 1.65 ms | 41.8 MiB |
| 16 | 2.54 ms | 41.9 MiB | 2 | 3.42 ms | 42.0 MiB |
| 24 | 3.97 ms | 42.4 MiB | 2 | 5.62 ms | 42.5 MiB |
| 32 | 21.7 ms | 55.4 MiB | 2 | 24.6 ms | 51.7 MiB |
| 36 | 1.14 s | 825.3 MiB | 2 | 1.07 s | 435.6 MiB |
| 40 | Declined | 1.50 GiB live estimate | 16 | 12.50 s | 433.1 MiB |
| 44 | Declined | 2.00 GiB live estimate | 8 | 11.91 s | 814.5 MiB |

Times are the median contraction time of three fresh workers with a saved plan. Peak RSS is the largest OS-reported peak of those workers. Declined rows have no measured unsliced time or RSS. The CSV also records worker wall time including startup. These are local benchmark timings. Other processes can affect them. [Individual runs](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/sycamore-sampling/amplitude-slicing.csv)

The step-44 path search took 33.55 s and choosing its eight slices took 0.014 s. Counting the search and median worker wall time gives about 46 s for the first answer. Searching explicitly for small intermediates found a second order. At 128 slices it used **280.1 MiB** and took **31.87 s** to contract (one run, 79.53 s to find the tree). Choosing an order and choosing the cuts both matter. The earlier 544 GiB unsliced estimate used a different graph and greedy ordering.

The eight-slice amplitude was **7.3621676465316 × 10⁻⁹ + 4.8203468525198 × 10⁻⁹ i**. An independent calculation loaded the original hash-checked Cirq gate list, built the untrimmed network with Cirq–Quimb, then simplified and sliced it separately. Its step-44 result was **7.362167646531572 × 10⁻⁹ + 4.820346852519894 × 10⁻⁹ i**. The absolute complex difference for the eight-slice result was 1.27 × 10⁻²² (relative error 1.44 × 10⁻¹⁴). Across the seven benchmark depths, all 37 completed contractions agreed with the independent reference within 5.33 × 10⁻²² absolute error and 4.30 × 10⁻¹⁴ relative error. Each comparison includes the complex phase. The experiment lives in the benchmark directory. The editor's existing Rust readout paths still determine which probabilities are shown.

### Reproduction

The contraction uses Python 3.13, NumPy 2.5.5, cotengra 0.8.4, KaHyPar 1.3.7, autoray 0.11.0 and psutil 7.2.2. The measured machine used Apple silicon and Accelerate with a single BLAS worker. Run the following in this directory. A new search can select a different tree. The saved plans reproduce the measured order and cuts.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python amplitude_slicing.py run step44-flops-plan.json --variant unsliced
python amplitude_slicing.py run step44-flops-plan.json --variant sliced
python amplitude_slicing.py run step44-low-memory-plan.json --variant sliced
python amplitude_slicing.py plan /tmp/step44.json --depth 44 --cap-mib 1024 --trials 24
```

For the separate Cirq check, run `python amplitude_reference.py SOURCE.py 44 --partition` with the pinned source file described above, Cirq Core 1.7.0 and Quimb 1.16.0. The reference uses an independent circuit loader and tensor construction. Both benchmark and reference use cotengra for contraction orders. [Reference values](amplitude_reference.csv)

## Native indexed-amplitude lookup

The first table records the unsliced baseline. The native sliced fallback is measured below.

The Rust block planner can remove a gate when each requested row of its matrix selects one input. With calibrated fSim, the 00 and 11 rows qualify even though the 01 and 10 rows usually mix inputs. The remap retains the forward complex coefficient, tests the current address after each remap, and keeps a gate if any query needs a mixing row. The same rule handles the inactive-control rows of fractional controlled rotations. If the original network has no admissible contraction order, the planner can retry a smaller network after this reduction.

| Editor step | Original → reduced tensors | Original order available | Native block result | Relative amplitude error vs published Cirq gates |
|---:|---:|:---:|---:|---:|
| 16 | 139 → 119 | Yes | 0.99 ms | 4.56 × 10⁻⁷ |
| 24 | 182 → 162 | Yes | 1.87 ms | 1.03 × 10⁻⁶ |
| 32 | 225 → 206 | No | 31.29 ms | 6.81 × 10⁻⁷ |
| 36 | 249 → 225 | No | Declined | — |
| 40 | 268 → 249 | No | Declined | — |
| 44 | 291 → 268 | No | Declined | — |

Times include block compilation, search and contraction for one all-zero query, with one native worker, median of five fresh processes. The release probe measures the bounded block route in isolation. The public `amplitudes_prefix` integration test also checks that step 32 dispatches to blocks and returns the physical amplitude. Steps 36, 40 and 44 declined with the unsliced planner. The sliced step-44 experiment above has its own planner and budget.

The editor stores gate parameters as f32. Evaluating the new gate coefficients directly in f64 reduced the step-32 relative error against the published circuit from 2.79 × 10⁻⁵ to 6.81 × 10⁻⁷. Against a complex128 contraction with parameters rounded to the editor's input precision, the step-32 integration test requires a relative error below 10⁻¹¹.

From the repository root, reproduce the probe with `RAYON_NUM_THREADS=1 cargo test --manifest-path crates/quantsim_core/Cargo.toml --release --locked --all-features --lib sycamore_indexed_prefix -- --ignored --nocapture`.


### Native sliced fallback

On 2026-12-09 the public Rust `Circuit::amplitudes_prefix` returned the all-zero amplitude at steps 36, 40 and 44 using one native worker. Each measurement starts a fresh release-mode process. Runtime includes solver selection, graph partitioning, choosing the cuts, contraction and summation. Peak RSS includes the process and template loading. Times are the medians of three runs and RSS is the maximum OS high-water mark. The unsliced column reports the earlier planner's decision on the same query. [All 18 runs](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/sycamore-sampling/native-slicing.csv)

| Step | Unsliced route | Slices executed | Native time | Peak process RSS | Relative error at stored angles |
|---:|---|---:|---:|---:|---:|
| 16 | Accepted | 1 | 0.95 ms | 8.8 MiB | 8.6 × 10⁻¹⁵ |
| 24 | Accepted | 1 | 1.99 ms | 9.4 MiB | 1.6 × 10⁻¹⁴ |
| 32 | Accepted after boundary reduction | 1 | 29.75 ms | 28.8 MiB | 1.6 × 10⁻¹⁴ |
| 36 | Declined | 8 | 0.99 s | 116.8 MiB | 1.8 × 10⁻¹⁴ |
| 40 | Declined | 32 | 4.88 s | 105.8 MiB | 2.9 × 10⁻¹⁴ |
| 44 | Declined | 64 | 7.16 s | 113.7 MiB | 2.1 × 10⁻¹⁴ |

The planner projects the queried output, contracts neighboring tensors when the result is no larger than the larger input, and divides the resulting graph into two parts recursively. It then tries changing the parentheses around three neighboring subtrees. This changes which intermediate tensors are large while preserving their combined complex amplitude. On a fixed candidate tree, the planner can remove an index from intermediate storage by evaluating every assignment to that index in turn. It prices all slices together and accumulates their complex contributions with compensation.

The existing 64 MiB limit applies to the estimated live contraction buffers, including operand packing. Allocator overhead, kernel scratch buffers and the rest of the process contribute to RSS. The native step-44 plan estimates 48.0 MiB for its live contraction buffers. The benchmark compares with separate complex128 contractions at the f32 parameters stored by the editor. Relative error against the published double-precision angles was 5.63 × 10⁻⁷ at step 44. Each output requires its own scalar evaluation. Whole-register sampling and the editor's budgeted wire probabilities use different readouts.

As a second output check, the 53-bit all-ones amplitude at step 36 took 1.03 s in a single native run. Quantsim returned −6.790552709235977 × 10⁻⁹ + 1.1660752610530884 × 10⁻⁸ i. An independent eight-slice Cirq–Quimb contraction agreed to 1.65 × 10⁻¹⁴ relative error at the editor's stored angles. Using the original published angles shifts this amplitude by 6.78 × 10⁻⁷ in relative terms.

Reproduce one measured call from the repository root:

```sh
QUANTSIM_BENCH_STEP=44 RAYON_NUM_THREADS=1 cargo test --release --locked \
  --manifest-path crates/quantsim_core/Cargo.toml --all-features \
  --test block_amplitude_batch native_sliced_sycamore_amplitude -- --ignored --nocapture
```

### Reusing contractions across slices

At a fixed output, two slices can give a whole branch of the contraction tree identical inputs. Quantsim tracks the cut bits that reach each branch, estimates how much work it can skip, and retains one branch result at a time if it fits alongside the contraction buffers. It evaluates related slices together and sums their complex contributions in the original assignment order.

| Editor step | Slices | Independent slices | With reuse | Peak process RSS, independent / reuse |
|---:|---:|---:|---:|---:|
| 36 | 8 | 0.987 s | 0.984 s | 109.6 / 109.5 MiB |
| 40 | 32 | 4.864 s | 4.582 s | 97.6 / 93.7 MiB |
| 44 | 64 | 7.158 s | 6.534 s | 109.3 / 117.7 MiB |

Each result includes planning and contraction for the all-zero amplitude. Both release binaries ran with one native worker on the same host, in fresh processes, alternating their order across three trials per step. Times are medians and RSS is the highest OS-reported value per variant. The real and imaginary outputs matched across both binaries in every trial. The largest relative error against the independent Cirq–Quimb references at the editor’s stored angles was 2.90 × 10⁻¹⁴. [All 18 runs](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/sycamore-sampling/native-slice-reuse.csv)

At step 44, the retained branch depends on three of the six cut bits. It needs eight evaluations for the 64 slices and holds one 8 MiB result at a time. The planner prices 48.01 MiB for the contraction tree plus 8 MiB for that result, within the same 64 MiB workspace limit. Step 36 saves four branch evaluations, which had little effect on the measured runtime. As a separate four-worker check, the all-ones output at step 36 agreed with Cirq–Quimb to 1.65 × 10⁻¹⁴ relative error.

### Ranking contraction orders after slicing

The native planner now compares candidate trees using the work they can actually reuse. Once it picks a tree, it tries reordering its contractions at the smaller tensor dimensions produced by the cuts. The original order remains available if the revised order exceeds the workspace or has a higher modeled cost.

| Step | Previous runtime | Revised runtime | Peak process RSS, previous / revised |
|---:|---:|---:|---:|
| 36 | 0.977 s | 0.971 s | 117.8 / 110.3 MiB |
| 40 | 4.574 s | 4.621 s | 94.7 / 96.9 MiB |
| 44 | 6.510 s | 6.185 s | 118.7 / 110.7 MiB |
| 45 | Declined in 0.308 s | Declined in 0.308 s | 10.0 / 10.2 MiB |

Measurements use the bounded block path, one all-zero amplitude, one native worker and three fresh processes per variant and step, alternating execution order. Runtime includes planning. RSS is the highest OS reading per row and variant. Step 44 still has 64 slices, but its retained tensor shrank from 8 MiB to 4 MiB, bringing estimated live contraction storage to 52.01 MiB. Step 40 ran 1.0% slower. Relative error against the independent Cirq–Quimb values at stored angles stayed below 2.9 × 10⁻¹⁴ for every completed depth. [All 24 runs](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/sycamore-sampling/native-slice-order.csv)

### First decline after step 44

For the all-zero amplitude, the 53 single-wire mixing rotations at step 45 change how far the output projection can simplify the preceding gates. After local reductions the step-44 network has 164 tensors and step 45 has 189. The bounded native block probe declined at steps 45, 46, 47 and 48. For this output the intervening terminal calibration and coupling gates leave the same reduced topology at step 48.

| Step | Reduced tensors | Best plan found with up to 8 cuts | Best plan found with up to 16 cuts | Estimated work of the latter |
|---:|---:|---:|---:|---:|
| 44 | 164 | 64 slices | 64 slices | 14.1 billion |
| 45 | 189 | Declined | 4,096 slices | 2,033 billion |
| 48 | 189 | Declined | 4,096 slices | 2,033 billion |
| 49 | 211 | Declined | Declined | — |

The table reports planning only, using 48 deterministic partition candidates per depth and a 64 MiB contraction workspace. Production allows eight cuts and up to 20 billion modeled work units. A separate experiment reordering the tree after each cut found a step-45 plan with 2,048 slices and 694 billion work units. That establishes a way to fit the tensors in memory. Repeating the contractions would still cost about 35 times the production work allowance. These estimates describe the orders searched and do not establish a lower bound for the circuit.

An independent Cirq–Quimb search at the editor’s stored angles found a 32,768-slice plan at step 45, with 3.15 trillion estimated complex multiplications. The reference runner skipped execution at its 180-billion multiplication limit. Neither run produced a step-45 amplitude. The native estimate also counts data movement and call overhead, so the two work counts use different units.

To reproduce the native planning sweep, run `cargo test --manifest-path crates/quantsim_core/Cargo.toml --release --locked --all-features --lib sycamore_plan_only -- --ignored --nocapture`. To test the normal block decision in isolation, set `QUANTSIM_BENCH_STEP` and run `sycamore_bounded_prefix` with the same flags.

### Summing cut indices inside the tree

A cut index has two endpoints. Once both appear in a subtree, later contractions can use their sum. We tested an exact prototype that sums each such index at that point, using elementwise compensated summation. Both solvers used the same contraction tree, cut indices and compiled complex-matrix kernels. The current solver retains one expensive branch across global slice assignments.

| Step | Current sum | Early sum | Peak process RSS, current / early | Early sum relative error |
|---:|---:|---:|---:|---:|
| 36 | 0.952 s | 0.960 s | 110.0 / 117.9 MiB | 1.60 × 10⁻¹⁴ |
| 40 | 4.602 s | 4.826 s | 102.2 / 98.2 MiB | 2.77 × 10⁻¹⁴ |
| 44 | 6.170 s | 6.547 s | 110.2 / 109.8 MiB | 1.96 × 10⁻¹⁴ |

Times include partition search, the diagnostic work count and contraction of the reduced network. RSS also includes circuit loading and reduction. The table shows median time and maximum peak RSS for three fresh processes per cell, alternating the methods on one native worker. Errors use the saved independent Cirq–Quimb all-zero reference at the editor’s stored angles. The experiment stays in the test harness. [All 18 runs](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/sycamore-sampling/native-local-sums.csv)

For a fixed dense binary contraction, every cut bit present in its operands halves the local multiply-accumulate count and doubles the number of distinct assignments needed for that merge. With perfect reuse, multiplying these two counts recovers the uncut arithmetic count exactly. We checked the identity at every merge by independently reconstructing its original axes. Early sums can still save work on *unrelated* branches. A positive control with three independent dot products needs only eight complex multiplications when each dot product is summed locally.

On the 4,096-slice step-45 tree in the preceding table, all twelve cuts can close below the root. Even with perfect reuse, the dense kernels require 1,395,246,805,648 complex multiply-accumulates on that tree. A single merge accounts for 1,099,511,627,776 of them (78.8%). The early-sum schedule fits an estimated 62.0 MiB of workspace, but its modeled work exceeds the automatic allowance. Step 45 was priced only.

We also counted the multiplication cost of all 48 initial, locally refined partition trees before choosing cuts. At step 44, 15 trees fell within 20 billion multiplications and the cheapest required 9.71 billion. At step 45, the cheapest already required 398.06 billion. This comparison isolates the cost of these tree shapes with conventional dense kernels. A different tree or an algebraic factorization can change that count. Run the ignored test `sycamore_candidate_macs` with the same Cargo flags to reproduce the survey.

Reproduce either schedule with `RAYON_NUM_THREADS=1 cargo test --manifest-path crates/quantsim_core/Cargo.toml --release --locked --all-features --lib sycamore_local_cut_sums -- --ignored --nocapture`. Set `QUANTSIM_GLOBAL_SUM=1` for the current schedule and `QUANTSIM_BENCH_STEP` for a single depth.

### Reordering expensive contractions and checking gate structure

The native planner now tries more ways to combine the tensors surrounding an expensive multiplication. It restricts this search to the winning sliced tree. In each of up to four passes it considers four local regions, finds the lowest modeled local cost over all binary orders for up to ten subtrees, and reprices the complete tree with its existing cuts and reuse allowance.

| Step | Previous sliced time | Reordered sliced time | Peak process RSS, previous / reordered |
|---:|---:|---:|---:|
| 36 | 0.975 s | 0.966 s | 110.6 / 110.5 MiB |
| 40 | 4.615 s | 4.532 s | 98.5 / 101.1 MiB |
| 44 | 6.176 s | 5.973 s | 102.7 / 110.8 MiB |
| 45 | Declined in 0.308 s | Declined in 0.308 s | 10.1 / 9.8 MiB |

The query was the 53-bit all-zero amplitude. Times include native planning and evaluation on one worker. Each cell reports the median runtime and highest process RSS from three fresh processes, alternating the two binaries. Both had a 64 MiB live contraction workspace. At step 44 the new order used 64 slices and agreed with the independent Cirq–Quimb reference at the stored editor angles to 1.90 × 10⁻¹⁴ relative error. The largest relative difference across the completed depths was 2.96 × 10⁻¹⁴. [All 24 runs](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/sycamore-sampling/native-merge-window.csv)

As a separate planning experiment, we also applied the local search to all 48 *uncut* candidate trees. At step 44 the number within 20 billion complex multiply-accumulates rose from 15 to 31. At step 45 the cheapest tree fell from 398.06 billion to 314.80 billion. These counts cover arithmetic alone for the sampled trees. The later [single-amplitude search](next_amplitude_search.md) evaluates the step-45 all-zero amplitude under a 4 GiB process limit.

**Which earlier compression techniques fit here?** At the all-zero output, the last 23 couplers at layer 43 each reduce to a product of two single-wire factors at step 44. Adding the 53 single-wire rotations at step 45 makes every one of those pairs rank two when contracting backward. The smaller singular values range from 0.574 to 0.646, so discarding them would substantially change the local tensors. This identifies the boundary that stopped factorizing even though step 45 added no couplers.

The 238 calibrated fSim gates through step 45 all have four operator Schmidt components across the two wires. Exchanging the output labels makes some components smaller, but even the smallest singular value in that split is 0.00413. There is a different exact structure to test. Each fSim preserves the pair’s excitation count and has only six nonzero entries out of sixteen. In the benchmark network, fusing the neighboring single-wire rotations makes 208 of the 209 four-leg tensors at step 45 numerically dense. An exact sparse or symmetry-aware contraction would have to exploit the six transitions before that fusion and offset the cost of carrying the rotations separately. This is a candidate for a benchmark. [Reproduce the gate and boundary checks](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/sycamore-sampling/gate_structure.py)

### Preserving sparse couplers on the same tree

A single-wire rotation between two gates can be absorbed at either end of the wire. The prototype assigns rotations to the upstream gates when this can preserve a bare fSim. It keeps the same number of tensors, index dimensions, cuts and contraction order. The sparse kernel uses a compressed row matrix for an operand with at most 64 entries and at least half exact zeros. It packs the other operand in tiles. Packing the whole operand at once exceeded the 1 GiB process cap at step 44.

| Step | Ordinary fusion | Relocated rotations, dense kernel | Relocated rotations, sparse kernel | Peak process RSS, ordinary / sparse |
|---:|---:|---:|---:|---:|
| 32 | 29.1 ms | 29.8 ms | 29.6 ms | 57.0 / 57.0 MiB |
| 44 | 10.514 s | 10.477 s | 8.550 s | 817.7 / 802.0 MiB |

The benchmark evaluates the all-zero amplitude at the published angles. Times include building the network, loading the saved order, and contracting all slices with one CPU worker, excluding Python imports and order search. The table gives the median of three fresh processes per cell, with mode order rotated each trial. RSS is the largest process peak. The largest relative error against the saved Cirq–Quimb reference was 2.33 × 10⁻¹⁴. These measurements are for the Python/SciPy research kernels. [All 18 runs](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/sycamore-sampling/sparse-couplers.csv)

At step 44, 84 four-leg tensors retain their six transitions. The sparse kernel skipped 1.531 billion of 18.056 billion complex multiply-accumulates. Boolean propagation through every merge identified a total of 2.108 billion skippable from structural zeros. The most expensive individual merge still had both operands fully supported. Counting structural zeros assumes any path through nonzero entries can contribute and excludes additional zeros from destructive interference.

To reproduce either depth, run the following commands from this directory using the reference environment plus SciPy. Select each of `fused`, `relocated` and `sparse` in a fresh process. The probe checks the final amplitude and observed peak RSS. The timed comparison additionally monitored worker RSS externally.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python sparse_couplers.py step44-flops-plan.json sparse
python structural_support.py 44 --plan step44-flops-plan.json
python -m unittest test_sparse_couplers.py
```

### Full-circuit sampling target

The target is one million independent 53-bit draws for the seed-0, unelided 20-cycle circuit (81 editor steps), generated locally using at most 4 GiB working memory, with linear XEB of at least 0.002 against the ideal circuit. Report the sampler distribution, shot count and seed, observed process memory, runtime, reference coverage and statistical uncertainty. Sample generation and scoring have separate costs. Published experimental shots are reference data. [Original data and circuits](https://doi.org/10.5061/dryad.k6t1rj8)

The first local sampler used a bond-32 MPS on every source gate, then drew each shot from that fixed approximate state. It produced one million shots in 17.17 s including startup with 241.6 MiB peak process RSS. A fresh process reproduced all 54,000,000 bytes. The ideal full-depth XEB for this file remains unknown. The published table of 2²¹ amplitudes fixes 32 specific output wires to zero. None of the million generated strings meets that restriction. [Sampler and controls](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/sycamore-sampling/approx_sample.md) · [Streaming XEB validation](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/sycamore-sampling/xeb_validation.md) · [Published table and wire labels](https://github.com/Fanerst/simulate_sycamore#explanation-of-data)

For scale, Kalachev and colleagues reported one million samples with a 0.2% fidelity bound using 32 V100 GPUs for about 14.5 days. Their controlled path contraction and sampling method provides a reference for the approximation strategy. A bound on state fidelity and a measured XEB estimate are distinct evidence. [Classical Sampling of Random Quantum Circuits with Bounded Fidelity](https://arxiv.org/abs/2112.15083)

We searched eight contraction orders each for **one all-zero amplitude** at steps 45 and 81, pricing cuts with the 4 GiB process target. At step 45 the saved tree used 11 cuts (2,048 slices) and estimated 6.49 trillion multiply-accumulates. At step 81 its 75 cuts gave about 3.78 × 10²² slices and 3.28 × 10³² multiply-accumulates. Its estimated live tensors per slice occupied 768 MiB. Only planning and structural support counting ran at these depths. These are costs of the saved trees; they do not bound a better tree, an approximate sampler or the actual RSS of a numerical contraction.

Across eight evenly spaced slice assignments from each saved tree, relocating rotations made 18.7% of the structural products skippable at step 45 and 9.84% at step 81. These are deterministic probes. In the full-depth probe the most expensive merge in each inspected slice still had dense support. A second check considered a free-fermion representation. All 430 calibrated fSim gates violate the standard matchgate condition in the circuit basis. The magnitude of the difference between the even- and odd-parity block determinants ranged from 0.416 to 0.711. Neither result rules out a different global representation.

```sh
python structural_support.py 45 --plan step45-4g-plan.json --slice-count 8
python structural_support.py 81 --plan step81-4g-plan.json --slice-count 8
python gate_structure.py
```

A grouped-column MPS experiment varied the bond dimension during evolution while fixing the final sampling capacity. Its central 20-wire control compares every complex amplitude against Cirq, and its 53-wire runs use a published reference slice. [Evolution versus readout capacity](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/sycamore-sampling/strip_mps.md)

A row/column selector made all 3,263 gates local on the original circuit. The benchmark checks how much accuracy the layout changes cost and includes a reproducible unrestricted million-shot run. [Moving cuts and sampling](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/sycamore-sampling/strip_moving.md)
