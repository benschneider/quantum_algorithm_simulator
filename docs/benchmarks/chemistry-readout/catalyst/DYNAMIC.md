# Grow the state when a gate introduces a new flip

2026-12-05 · Follow-up to the [static affine sector](SECTORS.md). The public [PauliSectorState](../../../../crates/quantsim_core/src/core/pauli_sector.rs) starts with one amplitude at a specified basis address and accepts Hermitian Pauli rotations one at a time. There is no dispatch change for ordinary circuits. This is exact sector arithmetic up to floating-point rounding. The rank bounds the support and can overestimate it after cancellations.

## Why a late gate needs no replay

Let B contain the current generators. Elimination writes the next flip x as Bu XOR d, where d is zero on every previous pivot. If d = 0, the gate acts entirely inside the existing vector. Otherwise append d as a generator. All old compact indices keep their meaning. The old vector forms the lower half of the enlarged state and the upper half starts at zero. Under exp(−iθP/2), the new amplitude in upper slot j is the old amplitude in lower slot j XOR u multiplied by −i sin(θ/2) and the phase of P on the source address. Fill that half directly, then multiply the old half by cos(θ/2). The sign and phase follow the same restriction rule as the static plan. Every independent flip adds one bit. There is no need to permute the old half, rebuild its basis or rerun earlier gates.

Exactly zero angles do nothing. An angle of 1e−80 still triggers growth. A user limit counts logical complex amplitudes, excluding allocator overhead and planning data. Returned errors leave the state and address map unchanged. Growth never shrinks the state. An inverse gate can remove support through interference while the plan retains its previous rank. An optional reservation allocates capacity without changing the rank or initializing the future entries. It requires enough address space for the requested maximum. Actual residency depends on the allocator and OS.

## Seeded readout across different compact bases

Static and incremental bases can order identical physical probabilities differently. To preserve the draw sequence, use elimination with highest-bit pivots solely for traversal. Clear each pivot from the other generators and from the affine origin, tracking their labels in the original compact coordinates. The highest differing pivot determines the ordering of the corresponding physical addresses. Advancing a binary counter flips a prefix of the labels. Precomputing these prefix XORs costs one compact word per pivot. Each next address index costs one trailing-zero count and one XOR. Two ordered scans give the total probability and locate sorted draws. Only sampled addresses are lifted. This avoids sorting every supported address and avoids storing a CDF. The sampler uses seeded StdRng and the ascending physical CDF. Other Quantsim backends may have different draw conventions.

## Matched 18-wire circuits

Each circuit has 222 mixed Pauli rotations with arbitrary real angles and a nonzero basis origin. Begin with independent masks establishing an initial rank. Place the remaining independent masks before, midway through or after 192 rotations drawn from the initial span. End with 12 rotations drawn from the full span. The gate multiset is shared across placements, and the different orders can yield different states. Every mode at a given placement receives exactly the same circuit. Initial rank 18 is a control with no later expansion. The workloads use random linear combinations and a shuffled physical wire order.

| Initial rank | Rotations before growth | Static ms | Incremental ms | Incremental with reservation ms |
|---|---:|---:|---:|---:|
| 12 | 0 | 72.60 | 66.88 | 66.92 |
| 12 | 96 | 72.61 | 36.41 | 36.33 |
| 12 | 192 | 72.46 | 6.03 | 5.89 |
| 17 | 0 | 72.42 | 67.37 | 67.27 |
| 17 | 96 | 72.52 | 51.77 | 51.67 |
| 17 | 192 | 72.47 | 36.17 | 36.00 |
| 18 | 0 | 72.78 | 67.37 | 67.28 |

Static plans and initializes the full final rank at the start. Incremental sees each mask only during evolution. Reserved computes the final rank up front, reserves capacity and runs incrementally. All perform the same restriction work per gate. The rank-18 control still benefits during its first 18 independent rotations. The three positions for this control describe identical circuits. Timing includes planning and evolution, excluding input parsing, startup and sampling. Static and dynamic basis order can differ, which can affect locality. The maximum late-growth gain in the table is 12.3× with reservation. Adding 4,096 shots costs about 1.3 ms in all modes.

| Late rank 12 → 18 | Prefix peak MiB | Final peak MiB |
|---|---:|---:|
| Static | 6.14 | 6.14 |
| Incremental | 2.25 | 8.20 |
| Incremental with reservation | 2.20 | 6.14 |

The final vector is 4 MiB. The 2 MiB difference in measured peak is consistent with simultaneous old and new buffers during the last doubling. The reserved run avoids that peak on this platform. Its prefix resident memory remains low despite reserving virtual space. Linux or a different allocator may behave differently. Measurements use native macOS arm64 fresh workers, one thread, three seeds and three randomized repeats, medians over nine workers per cell. Peak is process high-water RSS through the indicated checkpoint, with sampling measured separately. The [raw panel](dynamic.csv) contains 243 runs.

## Checks

[Qulacs 0.6.14 comparison](dynamic_checks.csv) covers 36 small traces with every state checked and 27 final 18-wire states. Each of three modes has 1,827 checked states. Maximum Euclidean error is 1.18e−15 without phase adjustment. All 63 paired cases agree on 4,096 native seeded draws, also checked against a full physical-order CDF from Qulacs probabilities with the same uniforms. The Qulacs RNG is outside the comparison. Rust tests cover old-coordinate stability, dependent and independent flips, allocation limits, invalid angles and masks, and ordering on wide addresses. A repetition embedding of 12 logical wires into 20,508 physical wires preserves all compact amplitudes at each of 96 rotations and all 512 seeded outputs. Each wire appears 1,709 times, preserving the phase of a repeated Y because 1709 = 1 mod 4. This is a structured encoding with 4,096 amplitudes.

## Predicting the amount of work

Let rₜ be the rank after gate t. The quantity W = Σₜ 2^rₜ counts the total number of output entries across updates. For this family it is exactly the sum of a geometric series for independent flips, plus the lengths of the two constant-rank portions times their gate counts. All measured counts agree with the independent formula. W captures when the state grows as well as its final size. It is a work estimate, distinct from Shannon entropy, which depends on the probabilities.

A linear fit on reserved-mode medians for seeds 311 and 312 gives 0.313 ms overhead plus 1.240 ns per entry. On held-out seed 313 at the same width, worst relative errors were 1.07% for reserved, 2.94% for incremental and 0.41% for static. Several placements share a work count, and the fit covers only one gate family and one machine. The estimate is exploratory. We froze these coefficients before testing a fresh seed and widths.

| Physical and final rank | Middle growth, predicted / measured ms | Late growth, predicted / measured ms |
|---|---:|---:|
| 16 | 2.77 / 2.55 | 1.49 / 1.27 |
| 18 | 36.56 / 36.14 | 5.84 / 5.80 |
| 20 | 145.30 / 157.83 | 22.42 / 23.98 |
| 22 | 580.28 / 733.39 | 88.74 / 108.63 |

The [transfer test](dynamic_transfer.csv) uses seed 911, initial rank six below the final rank, and three fresh workers per cell. Width 16 uses a shorter 32-rotation body. The estimate predicts the direction of the change throughout. It underestimates elapsed time by up to 21% at 22 wires, where the final vector occupies 64 MiB. Memory traffic and locality are plausible contributors. No counters were collected. A selector could use the exact count to compare workloads while keeping the conversion to time dependent on working-set size and platform. There is no production threshold from this fit. The [fresh final-state checks](dynamic_transfer_checks.csv) use the reserved mode and the Qulacs comparison described above.

## Reproduction

Use the environment in [WATER.md](WATER.md) to build the native worker and a separate NumPy and Qulacs environment for the experiments. Run from this directory. The worker's text input is for these benchmark fixtures. Its binary trace format is limited to 64 physical bits. The public Rust API handles wide addresses. The native timing worker uses Unix getrusage.

```sh
tmp=$(mktemp -d)
python -c 'from water_cycle import build,Path,HERE,sys; build(Path(sys.argv[1]),HERE/"dynamic_worker.rs",extra_crates=("libc","rand"))' "$tmp"
q=../../../../target/qulacs-venv/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
$q dynamic.py "$tmp/worker" check > dynamic_checks.csv
$q dynamic.py "$tmp/worker" time > dynamic.csv
$q dynamic_transfer.py "$tmp/worker" > dynamic_transfer.csv
$q dynamic_transfer.py "$tmp/worker" check > dynamic_transfer_checks.csv
python summarize_dynamic.py
python predict_dynamic.py
```

The [ordinary circuit extension](CIRCUIT.md) updates the physical address map for reversible gates and measures where compact evolution helps public amplitude queries.
