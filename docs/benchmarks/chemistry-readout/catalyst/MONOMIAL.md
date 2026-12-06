# When one output address has one predecessor

2026-12-05 · General simulator experiment following the [circuit sector sweep](CIRCUIT.md). The timing fixtures are synthetic circuits. No chemistry speedup was measured in this panel.

A [monomial unitary](https://arxiv.org/abs/1108.0531) sends each basis address x to a unique address f(x) with a phase p(x). For a requested output y, the amplitude is p(x) times the input amplitude at x = f⁻¹(y). Walk the gates backward to recover x and accumulate the original forward phase. If the preceding state is a product, its amplitude is a product of single-wire entries. This works even when every address is occupied.

The public batch selector tries this after earlier specialized routes decline, for eligible grouped plans with a local product prefix, an affine terminal permutation with controlled operations, at most 64 wires and at most one register's worth of requests. The explicit method can walk nonlinear controlled flips and wider addresses individually. Sampling and snapshots retain their previous routes. A late Hadamard can give an output two predecessors and break eligibility.

For affine permutations each intermediate bit is a parity of output bits plus a constant. For batches of at least 64 we pack small sets of parity masks into tables with up to 256 complex entries each, consuming one table at a time. At 1,024 requests we also tabulate the projection of each address byte. Regrouping multiplies changes rounding. No amplitudes are truncated.

## Why batch size matters

Median milliseconds at 18 wires with independent initial rotations followed by 192 affine and phase operations. Seeds 311–313, three fresh processes each. Versions were measured in separate panels. The walk saves work on a small request but repeats the gate traversal for each address.

| Addresses | Previous auto | Explicit walk | Explicit with tables | New auto |
|---:|---:|---:|---:|---:|
| 1 | 22.917 | 0.027 | 0.029 | 0.050 |
| 256 | 22.904 | 0.277 | 0.085 | 0.107 |
| 4,096 | 23.032 | 3.216 | 0.218 | 0.259 |
| 65,536 | 24.358 | 48.171 | 2.569 | 2.578 |

[Initial panel](monomial_first.csv) · [Explicit tables](monomial_tables.csv) · [Automatic selection](monomial_auto.csv). In the late mixing control, 256 requests took 40.63 and 39.34 ms on the unchanged route. Earlier specialized routes retain priority even where explicit lookup is faster.

## Fresh seeds and interleaved versions

[All 216 observations](monomial_transfer.csv) cover 12, 16 and 20 wires with seeds 921–922 and three repetitions in randomized order. At 12 and 16 wires the larger request visits every address. Partial batches draw half the addresses by probability and half uniformly. Every returned complex value was checked against Qulacs 0.6.14. Maximum absolute error on the new route was 3.38 × 10⁻¹⁶. The table gives medians for 20 wires. The mixed control retains its previous route.

| Preparation | Addresses | Previous ms | New ms | Previous / new | Peak RSS MiB, previous / new |
|---|---:|---:|---:|---:|---:|
| Rotations with fanout | 256 | 144.277 | 0.117 | 1,228× | 21.34 / 2.83 |
| Independent rotations | 256 | 91.246 | 0.113 | 805× | 23.13 / 2.81 |
| Mixed gates | 256 | 102.951 | 102.950 | 1.00× | 21.40 / 21.36 |
| Rotations with fanout | 65,536 | 147.583 | 2.632 | 56.1× | 26.05 / 8.25 |
| Independent rotations | 65,536 | 95.302 | 2.590 | 36.8× | 26.24 / 8.23 |
| Mixed gates | 65,536 | 106.223 | 105.132 | 1.01× | 25.25 / 25.21 |

Timing includes planning, evolution and batch retrieval including the worker's output copy. It excludes startup, fixture parsing and serialization. Peak RSS covers the worker process. Ratios use unrounded medians. These compare two Quantsim builds. Qulacs supplies the numerical reference. Two seeds per width give limited coverage.

## Reproduction

Use the environments in [the circuit experiment](CIRCUIT.md) with OMP_NUM_THREADS, OPENBLAS_NUM_THREADS and VECLIB_MAXIMUM_THREADS set to 1. Make three disposable copies of the same sources. From the root of the previous-auto copy apply disable_monomial_auto.patch with git apply. For the walk copy apply that patch and disable_monomial_tables.patch. Leave the current copy unchanged. From this directory in each copy run python build_circuit.py with a distinct absolute output directory. Set WALK, OLD and NEW to the respective worker executable paths. With the Qulacs environment run the following in a disposable copy.

```sh
python monomial.py "$WALK" > monomial_first.csv
python monomial.py "$OLD" mono > monomial_tables.csv
python monomial.py "$NEW" auto > monomial_auto.csv
python monomial_transfer.py "$OLD" "$NEW" > monomial_transfer.csv
python summarize_monomial_transfer.py
```

The [bounded path-sum follow-up](PATHS.md) extends lookup through mixing gates. To reproduce the older panels from newer sources, first apply disable_paths.patch to every disposable copy.
