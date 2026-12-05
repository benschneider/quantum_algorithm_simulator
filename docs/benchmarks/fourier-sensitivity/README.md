# Spectral-bin amplitudes and their phase derivatives

A phase-estimation register turns a linear phase ramp into a peak across Fourier bins. Its slope tells how a measured bin probability changes with detuning. At six qubits, a quarter-bin offset gave a central-bin probability of 0.81061016 and a slope of −1.39134189 per bin. The central-bin slope vanishes at the exact peak. [Phase-estimation circuit and measurement convention](https://quantum.cloud.ibm.com/learning/en/courses/fundamentals-of-quantum-algorithms/phase-estimation-and-factoring/phase-estimation-procedure) · [Measured nodes](nodes.csv)

## Exact formula

Use the normalized positive-sign Fourier transform F, register size N and diagonal D[k,k] = exp(2πiφk/N). Here φ is detuning in bins. For an explicit input state, the contribution from address x to output y of FDF has kernel

```
u = x + y + φ
K(u)  = (1/N) Σₖ exp(2πiku/N),  k = 0,…,N−1
K′(u) = (1/N) Σₖ (2πik/N) exp(2πiku/N).
```

The inverse output transform used in conventional phase estimation changes y to −y. For a phase parameter in cycles, θ = φ/N, the derivative with respect to θ is N times the reported derivative. For one initial basis address x=0, the first transform prepares the usual uniform superposition.

Writing z = exp(2πiu/N) gives K = (1−zᴺ)/(N(1−z)). Differentiating introduces a term with denominator (1−z)². This is a concrete first-derivative instance of a Cauchy kernel with a repeated node. At z=1 the finite sums give K=1 and K′=iπ(1−1/N).

For numerical evaluation, split u into its wrapped integer bin t and small residual f. Reuse sin(πf) and cos(πf) for all input/output pairs. At t ≠ 0, differentiate the following expression, holding t fixed locally.

```
K = exp(iπ(f−u/N)) sin(πf) / (N sin(πu/N)).
```

This keeps the numerator exactly zero at integer off-peak nodes. There the amplitude derivative generally remains finite and nonzero. At t=0 use K=exp(iπ(1−1/N)f) sinc(πf)/sinc(πf/N), with sinc(s)=sin(s)/s. The derivative of sinc uses its series near zero. Both the original kernel and its derivative are continuous across the integer wrapping and half-bin convention. For a superposition, sum the complex amplitudes and derivatives with the **input coefficients**, then compute the probability slope as 2 Re(conj(A) A′). [Trigonometric series](https://dlmf.nist.gov/4.19) · [Probe](probe.py)

## Measured costs · 2026-12-03

Python 3.13, NumPy 2.3.5, complex128, Apple M1 Max, one worker. Both methods receive the same normalized explicit array and output addresses. Sparse timing includes discovering its occupied entries, evaluating kernels in tiles, and combining the coefficients. FFT timing includes forming the phase ramp, the first transform, separate transforms of the phased state and its analytically weighted derivative, and gathering each requested result. Input construction, a common norm check and circuit recognition are outside these kernels. Five measured alternating-order trials follow one warm-up with both methods. Values are medians. [All runs and errors](timings.csv)

| Qubits | Occupied inputs | Queried outputs | Sparse value and tangent ms | FFT value and tangent ms |
|---:|---:|---:|---:|---:|
| 12 | 1 | 32 | 0.047 | 0.151 |
| 12 | 4,096 | 256 | 27.77 | 0.162 |
| 16 | 64 | 256 | 0.718 | 2.68 |
| 16 | 4 | 65,536 | 10.09 | 2.86 |
| 20 | 4 | 16 | 4.02 | 56.81 |
| 20 | 64 | 256 | 4.45 | 56.20 |
| 20 | 1,024 | 1,024 | 31.10 | 56.89 |

The 11 small checks used direct 75-decimal-digit sums of both the complex amplitude and its frequency moment. They include an exact peak, exact neighboring null, periodic wrap, detunings of 10⁻¹⁴ bin, both half-bin boundaries and an off-grid cancellation constructed from two input amplitudes. At the latter, the residual amplitude magnitude was below 10⁻¹⁸ with tangent magnitude 0.003004. Across all timed outputs, the maximum absolute differences against the independent FFT path were 2.29 × 10⁻¹⁶ in amplitude and 4.97 × 10⁻¹⁶ in its derivative. These are absolute comparison errors in the analytical complex128 model. [Node tests](nodes.csv)

**Decision.** A parameterized spectroscopy or phase-estimation interface could use this formula for sparse inputs and limited spectral-bin queries. The directly measured negative controls favor full transforms on dense inputs and broad exports. The existing piecewise-constant phase-window matcher has different eligibility. A public derivative would also need a shared continuous parameter tying the per-wire phase angles together, including the gate's global-phase convention. The prototype supplies that parameter explicitly and does not differentiate rounded authored gate parameters. It provides evidence for a specialized confluent primitive, while general Hermite interpolation and a public derivative API remain open.

Replay with NumPy and mpmath installed.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  python3 docs/benchmarks/fourier-sensitivity/probe.py --out /tmp/fourier-sensitivity
```

### Fresh-process memory check · December 4, 2026

With 20 qubits, 64 occupied inputs and 256 queried bins, the analytical value-and-derivative kernel took 5.28 ms at 55.73 MiB peak RSS versus 69.66 ms at 142.59 MiB for the FFT route. On dense 12-qubit input, the FFT used 38.55 MiB against 50.23 MiB for the sparse kernel. On 16-qubit full export, it used 46.52 against 58.36 MiB. These are medians of three fresh single-worker Python processes for each method and fixture. RSS includes the interpreter and common input. Each worker recorded its peak before running the competing method to verify both values and tangents. Replay the previous command with `--rss`. [Per-process measurements](derivative-rss.csv)

## Periodic diagonals in authored circuits · December 4, 2026

Two complete forward Fourier transforms around diagonal one-wire gates define a public amplitude workload without requiring shared parameters. A gate on bit h repeats every 2^(h+1) frequency bins. Let P be that period for the highest target, N the vector length, and t = x+y for input x and output y. Summing the N/P identical periods gives zero unless t is a multiple of N/P. At those multiples, the original jump kernel only needs one period of length P. A gate band spanning at most five consecutive bit positions has at most 32 constant intervals per period, wherever it occurs in the register.

Quantsim now prices three ways to answer the same batch. It can iterate the occupied inputs, gather the P possible inputs per output, or perform two full FFTs. The gather builds its kernel once per call. The sparse pair-work ceiling remains N log₂(N)/2 and the scratch-list byte ceiling is the explicit input size. A period of at most 32 can bypass counting the occupied inputs when the gather fits both limits. When both lists are larger, counting stops as soon as the alternative wins. Input normalization and complete gate-template validation are included. This generalizes the public value kernel. A derivative with respect to a continuous ramp still needs an explicitly supplied parameter direction.

| Wires | Highest phase bit | Occupied inputs | Outputs | Public route | Before ms | After ms | Peak MiB before / after |
|---:|---:|---:|---:|---|---:|---:|---:|
| 16 | 2 | 65,536 | 65,536 | Periodic gather | 4.399 | 0.987 | 10.03 / 9.20 |
| 16 | 7 | 65,536 | 65,536 | Two FFTs | 4.173 | 3.719 | 10.06 / 9.62 |
| 20 | 2 | 1,048,576 | 256 | Periodic gather | 72.615 | 1.223 | 23.14 / 10.73 |
| 20 | 12 | 64 | 256 | Occupied inputs | 70.110 | 2.575 | 23.17 / 10.75 |
| 20 | 12 | 1,048,576 | 256 | Periodic gather | 66.505 | 2.885 | 23.17 / 10.86 |
| 20 | 19 | 64 | 256 | Existing top band | 2.648 | 2.569 | 10.75 / 10.73 |
| 16 | 7 | 64 | 256 | Mixed H fallback | 3.660 | 3.714 | 4.22 / 4.22 |

Each row gives medians from five fresh processes per build on Apple M1 Max, one native worker, alternating build order. Public time includes circuit recognition, input validation and the requested readout. Process peak RSS includes the authored vector. Across all 11 cases and 110 trials, the largest absolute difference from independent complex128 FFTs was 7.38 × 10⁻¹⁰ on admitted Fourier reads and 4.01 × 10⁻⁹ on the mixed fallback. A middle H retained byte-identical output across builds. The focused Rust suite compares translated bands, continuous rotations and impossible residues against individual-gate evolution and checks 128 seeded shots. [All trials and output digests](periodic.csv) · [Case generator and independent references](periodic.py) · [Rust integration tests](../../../crates/quantsim_core/tests/fourier_window_readout.rs)

Build the same public worker with its optional highest-wire argument against the pre-change and current core. The benchmark driver requires NumPy.

```sh
python3 docs/benchmarks/structured-contractions/public_trials.py --build /tmp/period-before --manifest /path/to/before/crates/quantsim_core/Cargo.toml
python3 docs/benchmarks/structured-contractions/public_trials.py --build /tmp/period-after
python3 docs/benchmarks/fourier-sensitivity/periodic.py /tmp/period-before/worker /tmp/period-after/worker /tmp/periodic.csv
```
