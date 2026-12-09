# Scoring a held-out Sycamore shot stream

For a circuit on `n` qubits, each observed string `x` contributes `2**n * p_ideal(x) - 1`. Linear XEB is the average contribution over **all shots**, including repeated strings. The ideal probability is the squared magnitude of the amplitude of that entire output. [Arute et al., equation 1](https://www.nature.com/articles/s41586-019-1666-5)

## Full-depth input

Freeze the generator and commit to the held-out shot file by SHA-256 before consulting its reference scores. Keep every shot in generation order. Use the published seed-0 circuit, all 81 editor steps (20 cycles and final rotations), and its original gate angles for the reference. The pinned Cirq source has SHA-256 `560a0bfb071a7299f69d220e3a28f29f6a98480d91bcd1fc0cb7d99e78866359`. [Pinned circuit reader](depth_reference.py)

The shot file contains one 53-character binary string per line. Its **leftmost** character is q0, the first entry in the source's `QUBIT_ORDER`. If the sampler packs q0 into integer bit 0, write bit 0 first. The reference file contains two whitespace-separated columns without a header, in exactly the same order as the shots. Each row contains the bitstring and its independent ideal probability. Reference calculations may reuse a repeated string's probability. Write that probability once for each occurrence. Keep the reference file's checksum, circuit identity, qubit mapping, numerical precision, and reference calculation method with the result.

```sh
python3 docs/benchmarks/sycamore-sampling/xeb_score.py shots.txt ideal.tsv \
  --qubits 53 --expected-shots 1000000
```

The scorer rejects an incomplete stream, mismatched strings and nonfinite or out-of-range probabilities. It reports the checksum of the canonical shot text (ASCII, one LF per record). Its output includes the sample standard deviation of the per-shot contributions divided by the square root of the shot count, and a two-sided 95% normal interval. This uncertainty assumes iid shots for the fixed circuit. Correlation, tuning on these shots, errors in the reference, and circuit-to-circuit variation fall outside that interval. Meeting a point target of 0.002 and placing the interval's lower limit above 0.002 are different levels of evidence. For example, a per-shot standard deviation near one gives a standard error near 0.001 at one million shots.

The scorer streams one row from each file and retains only running statistics and a checksum. Exact probability generation is a separate workload. Report its peak memory and runtime separately from those of the sampler and scorer, identifying any offline reference work. This scorer checks file alignment and arithmetic. Establishing the source of the probabilities and independent shot generation requires separate evidence. The archived all-zero amplitudes through step 44 and per-wire marginals cannot score this full-depth stream. [Archived amplitudes](amplitude_reference.csv) · [Depth references](README.md)

## Reproducing the controls

```sh
PYTHONDONTWRITEBYTECODE=1 python3 docs/benchmarks/sycamore-sampling/xeb_test.py -v
```

The two-qubit circuit applies Ry(π/3) to q0, CX from q0 to q1, and X to q1. A dense four-entry statevector gives q0-first probabilities 3/4 for `01` and 1/4 for `10`. The test generates draws independently from that calculation, using the analytic preparation rule for ideal shots or two uniform bits for null shots. With 16,384 draws per control and Python RNG seed 17, the CLI produced the following results.

| Sampling law | Expected linear XEB | Measured linear XEB | Estimated standard error |
|---|---:|---:|---:|
| Uniform | 0 | 0.00787354 | 0.00960165 |
| Ideal | 1.5 | 1.50451660 | 0.00674553 |

The ideal expectation is `4 * ((3/4)**2 + (1/4)**2) - 1 = 1.5` for this circuit. The largest scorer-process peak RSS across the two control runs was 20,381,696 bytes on macOS with Python 3.13.2. Additional tests check duplicate weighting, the standard error and interval against direct formulas, and rejection of missing, reordered and malformed records. These measurements cover the scorer on two qubits. A 53-qubit score requires ideal probabilities for the frozen full-depth sample.
