# Exact normalization between successive grouped gates

December 3, 2026, Apple M1 Max. For a large dense factor the native grouped path can divide each input by the previous gate's measured norm as it loads the amplitude pair for the next gate. Each gate still computes its own norm. A different factor, a gate outside the paired kernel, a required split or a public prefix boundary completes the division first. Counts below come from an untimed build. [Decision counts by gate and factor width](successive-counts.csv)

| Circuit seed | Previous Quantsim | Updated Quantsim | Aer | Quantsim / Aer | Peak MiB, Quantsim / Aer | Deferred divisions, consumed / flushed |
|---:|---:|---:|---:|---:|---:|---:|
| 53 | 352.54 ms | 258.73 ms | 190.48 ms | 1.36× | 83.67 / 140.36 | 164 / 1 |
| 103 | 354.81 ms | 268.36 ms | 199.67 ms | 1.34× | 87.47 / 140.31 | 152 / 0 |
| 197 | 400.79 ms | 292.57 ms | 192.04 ms | 1.52× | 84.55 / 140.36 | 189 / 2 |

Each cell is a median from five fresh processes with eight workers, interleaving methods on the same 22-qubit long-range Rx/Ry/CX circuits. The timer includes state preparation, eight rounds of evolution, 256 complex amplitude queries and three wire probabilities. Circuit construction precedes the timer. RSS covers the entire process, including Python for Aer. Aer 0.18.4 reported eight state-update workers and applied gate fusion. The comparison uses the preceding exact tile rounding implementation as its Quantsim baseline. [Final trials, memory and Aer metadata](successive-final-trials.csv)

The one-worker seed-53 control took 1,130.36 ms before and 1,020.18 ms after. Division deferral requires four native workers. The shared gate-loop implementation also changed in the one-worker path, and its timing was measured separately. [One-worker trials](successive-final-serial.csv)

## Where to apply the division

Three implementations processed the same inputs in a separate five-trial comparison. The intermediate version divided each cache tile before running the gate loop. The second experiment divided each amplitude as the next gate loaded it. The pair-load version won all 15 paired comparisons against the tile version. The final implementation shares its operand check between eligibility and execution. The table above measures that final build. [Variant trials](successive-inline-trials.csv) · [Variant one-worker control](successive-inline-serial.csv)

| Seed | Previous | Divide tile before gate | Divide on pair load |
|---:|---:|---:|---:|
| 53 | 352.21 ms | 282.39 ms | 259.25 ms |
| 103 | 354.53 ms | 288.69 ms | 266.62 ms |
| 197 | 403.27 ms | 319.86 ms | 293.60 ms |

Every tested Quantsim variant reproduced all 12,582,912 complex amplitudes, 66 wire probabilities and their factor wire orders, and 9,216 ordered shots byte for byte across the three circuits. Sampling seeds were 42, 53 and 314159. The full-state hashes also matched the 0.4.5 references. Across the independent Aer checks, the largest sampled amplitude difference was 3.3e-10 and the largest wire-probability difference was 1.9e-08. [Final state and shot checks](successive-final-checks.csv)

## Replay

Use a fresh macOS checkout with tag v0.4.5, a populated offline Cargo cache, Python 3.12 or later, and the Aer environment at `target/qedc-env`. The archives contain the earlier fixtures and the source patches and drivers for these runs. The replay writes fresh evidence under `target/grouped-successive`. [Fixture archive](replay.tar.gz) · [Benchmark source and drivers](successive-replay.tar.gz)

```sh
tar -xzf docs/benchmarks/grouped-norm-split/replay.tar.gz
tar -xzf docs/benchmarks/grouped-norm-split/successive-replay.tar.gz
bench=target/grouped-successive
python3 "$bench/prepare.py"
for method in baseline candidate inline final; do
  python3 "$bench/build.py" "$method"
  python3 "$bench/verification.py" "$method"
done
python3 "$bench/inline-trials.py"
python3 "$bench/inline-serial.py"
python3 "$bench/final-trials.py"
python3 "$bench/final-serial.py"
python3 "$bench/counts.py"
```
