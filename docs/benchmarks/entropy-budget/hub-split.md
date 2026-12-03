# Five connected Hadamards on a signed star

Splitting the input hub into its zero and one contributions let all twelve 100-qubit circuits with 26 or 27 edges finish under the 5,000,000,000-byte limit. With the hub fixed, each mixed leaf contributes a single two-term factor. A final H on the hub combines both contributions with the output sign. When all five H gates act on leaves, the output hub bit selects the contribution directly.

| Edges | Five H targets | Previous evolution | Hub split evolution | Previous peak RSS | Hub split peak RSS |
|---:|---|---:|---:|---:|---:|
| 26 | Hub and four leaves | 4.137 s | 0.050 ms | 4,297.82 MB | 2.54 MB |
| 26 | Five leaves | 3.805 s | 0.054 ms | 4,297.79 MB | 2.54 MB |
| 27 | Hub and four leaves | Guard refused | 0.054 ms | Guard refused | 2.52 MB |
| 27 | Five leaves | Guard refused | 0.044 ms | Guard refused | 2.52 MB |

Each cell is the median of the first three saved sign masks. Both workers ran on an Apple M1 Max, in native release mode with one Rayon worker and a fresh process per case. Evolution was timed from the public automatic-prefix call until it returned. Peak process RSS includes eight full-register amplitude probes. A separate run sampled three batches of 256 shots and compared them with the reference. All twelve of these workers peaked at or below 2.64 MB. Median time for the three sampling calls ranged from 1.055 to 1.075 ms across the four rows. [Before trials](hub-split-before.csv) · [Hub-split trials](hub-split.csv)

## Exact readout checks

For each probe, the reference sums the 32 signed input terms as Gaussian integers and applies the common real scale once. The largest complex deviation in 96 comparisons was 6.28 × 10⁻¹⁶ in units of the initial amplitude, 2⁻⁵⁰. The shot reference obtains exact weights by squaring the integer coefficients and walks the cumulative weights in grouped basis order. A block includes the low five physical wires when the hub is mixed, or six when the hub is outside the H targets. The exterior bits label equal-mass blocks. [Amplitude reference](src/main.rs) · [Ordered-shot reference](src/star_shots.rs)

| Edges | Five H targets | Previous matches to exact | Hub split matches to exact |
|---:|---|---:|---:|
| 26 | Hub and four leaves | 2,292 / 2,304 | 2,304 / 2,304 |
| 26 | Five leaves | 2,298 / 2,304 | 2,304 / 2,304 |
| 27 | Hub and four leaves | Guard refused | 2,304 / 2,304 |
| 27 | Five leaves | Guard refused | 2,304 / 2,304 |

The three seeds were 42, 53 and 314159. Comparisons use complete 100-bit outcomes in draw order. Both representations also matched all 4,608 reference shots across the two placements at 18 edges. The replay includes the previous four-H and spectator placement controls. [Spectator baseline](star-outliers.md)

## Replay

Run from the repository root on macOS.

```sh
cargo build --release --locked --offline --manifest-path docs/benchmarks/entropy-budget/Cargo.toml --target-dir target
python3 docs/benchmarks/entropy-budget/run-star-outliers.py
```

For the matched baseline, build the same benchmark sources against the core crate from spectator commit `97685c0`. Pass the saved executable to the driver.

```sh
python3 docs/benchmarks/entropy-budget/run-star-outliers.py --before-hub-split --worker /path/to/baseline/entropy-budget
```
