# Fourier circuits with a piecewise-constant phase window

## Research note, December 3, 2026

A pair of full-register forward QFTs surrounding a diagonal gate sequence supplies a concrete quantum circuit with a Cauchy-like transfer matrix. The input is an explicitly supplied state vector. Quantsim's authored gate generator supplies both transforms, including the wire swaps. The middle gates are either a Z on the highest wire or the same Z plus T on the third-highest wire. These give two and eight constant frequency intervals. The comparison uses the existing public batch readout on commit `18104c6` and an independent experimental readout. [Quantsim QFT generator and FFT](../../../crates/quantsim_core/src/core/circuit/fourier.rs) · [Native experiment](probe.rs)

### Where the matrix structure comes from

Let N = 2ⁿ, ω = exp(2πi/N) and dₖ be the diagonal, in ordinary basis-index order. With Quantsim's positive-exponent forward transform on both sides, the amplitude from input x to output y is

```
K(y,x) = (1/N) Σₖ dₖ ωᵏ⁽ˣ⁺ʸ⁾ .
```

Write t = (x+y) mod N. For t ≠ 0, multiplying the sum by (1−ωᵗ) replaces dₖ by its cyclic differences Δₖ = dₖ−dₖ₋₁. At t = 0 the answer is the mean of the diagonal. The displacement (ω⁻ˣ−ωʸ)K(y,x) is consequently a sum of one separable outer product per nonzero Δₖ. The Fourier columns are independent, so the displacement rank is exactly the number of jumps. In the two-interval Z case the even indices are zero; each odd t has K = (2/N)(1+i cot(πt/N)). The division uses a signed angle near the coincident node.

For equal intervals the Fourier sum of the jumps is periodic in t. The probe builds its small table once. Then each requested input/output pair needs constant work. With s occupied inputs, m requested outputs and J equal intervals, this version uses O(N + J² + sm) work after matching the gates, plus the cost to evaluate the middle gates on J intervals. The O(N) scan of explicit input amplitudes is included. The experiment admits at most 32 intervals, even if a more elaborate simplification might reduce the jump count. The same principle generalizes to arbitrary piecewise-constant diagonals with a different generator cost. The matched fixtures need neither repeated-node derivative data nor a general Hermite interpolation routine. [Confluent Cauchy-like multiplication research](https://www2.math.uconn.edu/~olshevsky/papers/Olshevsky_f.pdf)

### Measurement

The release worker alternates the order of both methods, discards one warm-up and records seven trials on the same circuit and requested outputs. The public time covers the Rust amplitude batch, including both transforms and dense readout preparation. The direct time includes exact gate-template matching, reading all input coefficients, building the jump table and returning the amplitudes in caller order. Dense or sparse input construction and requested-address construction are outside both times. The third control measures two normalized complex128 NumPy FFTs, the diagonal product and output gather with the diagonal already built. This isolates a plausible optimized full-vector alternative. The bare FFT control and the public Rust readout have different precision and setup. This local M1 Max run used one worker; it supplies neither a cross-machine crossover nor a total process memory comparison. [Native trials](trials.csv) · [Bare FFT trials](fft-trials.csv)

| Wires | Frequency intervals | Occupied inputs | Requested outputs | Public batch ms | Jump table, setup included ms | Bare two-FFT ms |
|---:|---:|---:|---:|---:|---:|---:|
| 12 | 8 | 4 | 16 | 2.880 | 0.015 | 0.104 |
| 12 | 8 | 4,096 | 256 | 3.010 | 11.685 | 0.069 |
| 16 | 8 | 64 | 256 | 65.417 | 0.213 | 1.292 |
| 16 | 8 | 4 | 65,536 | 66.745 | 2.422 | 1.353 |
| 20 | 2 | 4 | 16 | 1,266.664 | 0.701 | 30.063 |
| 20 | 8 | 64 | 256 | 1,301.278 | 0.842 | 30.175 |

At 20 wires with eight intervals, 64 occupied inputs and 256 outputs, the 0.842 ms includes 0.714 ms for recognition and preparation. The bare FFT also won two meaningful controls: full export at 16 wires and dense input at 12 wires. Planning should price support discovery and the product s×m against a full FFT. Charge the readout the caller needs. This suggests an amplitude-only optimization, with a simple closed form, for a validated Fourier sandwich. A general confluent-Cauchy dependency has no demonstrated benefit here.

### Accuracy and near misses

- Every entry of both actual 64×64 circuit matrices was compared against the analytic kernel by separately evolving each computational basis input. Maximum absolute errors were 1.68 × 10⁻⁷ (two intervals) and 1.53 × 10⁻⁷ (eight). Both coincident and near-coincident nodes were covered. Across all timed batches, the maximum public-versus-direct difference was 3.78 × 10⁻⁷. Quantsim's dense transforms use complex32.
- Replacing the final Hadamard in the last QFT with an X made the matcher decline. Using the stale kernel anyway gave a maximum absolute error of 0.449 or 0.415, respectively, over the 64 outputs. Validation of both complete transforms matters.
- The independent complex128 FFT and geometric-sum check agreed to 1.45 × 10⁻¹⁶ absolute over the first 64 requested entries (or all entries if fewer) in each case. The shortened batches explicitly include t = 0 and t = ±1 from one occupied input.

Replay the probes from the repository root. Python with NumPy is required only for the bare FFT control. Each writes its raw trials to the specified file.

```sh
python3 docs/benchmarks/structured-contractions/run.py /tmp/native-window.csv
python3 docs/benchmarks/structured-contractions/fft_reference.py /tmp/native-window.csv /tmp/fft-window.csv
```

### Public amplitude lookup · 2026-12-03

The previous public call moved the final wire reversal into address remapping, which split a complete QFT. The dense executor then replayed the remaining gates of that transform. Retaining the reversal restores the existing FFT. The fused dense column below runs the original circuit through dense readout and gathers the requested amplitudes. Comparing the new public call with that column isolates the additional benefit available from the phase window.

| Qubits | Circuit | Occupied inputs | Outputs | Previous public ms | Fused dense ms | New public ms | New route | Peak RSS MiB, previous / fused / new |
|---:|---|---:|---:|---:|---:|---:|---|---|
| 12 | Eight intervals | 4,096 | 256 | 2.028 | 0.314 | 0.226 | Two FFTs | 3.03 / 2.94 / 2.69 |
| 16 | Eight intervals | 64 | 256 | 49.522 | 3.371 | 0.327 | Sparse window | 4.27 / 4.19 / 3.16 |
| 16 | Eight intervals | 4 | 65,536 | 55.293 | 3.517 | 2.404 | Sparse window | 10.09 / 9.20 / 9.17 |
| 16 | Eight intervals | 16 | 65,536 | 55.337 | 3.523 | 3.483 | Two FFTs | 10.09 / 9.20 / 9.66 |
| 16 | Non-diagonal middle | 64 | 256 | 51.162 | 3.591 | 3.604 | Dense | 4.28 / 4.20 / 4.25 |
| 20 | Eight intervals | 64 | 256 | 1,233.366 | 65.310 | 2.494 | Sparse window | 23.20 / 23.11 / 10.69 |

Each cell reports the median of five fresh single-worker processes on an Apple M1 Max. Elapsed time covers the public call. Peak RSS covers the process, including the explicit input. The crossover experiment forced both implementations in 312 additional trials. With vector length N, the selector prices occupied inputs times requested outputs against N log₂(N)/2 and caps the temporary support list at the byte size of the input. The same rule applies to full export. At 16 qubits and 256 outputs, crossing from 2,048 to 2,049 occupied inputs changed time from 2.792 to 3.081 ms. Machine and worker count can change the crossover. [All 225 matched trials](public-trials.csv) · [Indexed crossover](public-crossover.csv) · [Full export crossover](public-full-crossover.csv) · [Build identities](public-builds.csv)

All outputs were checked against complex128 NumPy FFTs or a Qulacs gate reference for edited and partial transforms. Maximum absolute errors were 2.96 × 10⁻⁹ for the sparse window, 3.26 × 10⁻⁸ for the selected two-FFT path and 1.16 × 10⁻⁷ for dense fallback. Edited and partial fixtures also returned the previous public result byte for byte. This change targets amplitude queries. [Public API worker and independent references](public_trials.py)

To replay, build workers from the previous and new source trees with the same Python driver, then supply their paths. The forced-route sweep script describes the two selector overrides needed for calibration. Python requires NumPy and Qulacs for the independent checks. [Crossover driver](public_crossover.py)

```sh
python3 docs/benchmarks/structured-contractions/public_trials.py --build /tmp/window-old --manifest /path/to/before/crates/quantsim_core/Cargo.toml
python3 docs/benchmarks/structured-contractions/public_trials.py --build /tmp/window-new
python3 docs/benchmarks/structured-contractions/public_trials.py --before /tmp/window-old/worker --after /tmp/window-new/worker --output /tmp/window-trials.csv
```
