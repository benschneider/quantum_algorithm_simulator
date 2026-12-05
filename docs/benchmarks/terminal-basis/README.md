# Terminal one-wire basis changes

A final H after T used to send the 24-wire GHZ fanout back to grouped evolution. The updated editor evaluates the two amplitudes joined by the one-wire gate directly. The shuffled circuits below also have two populated inputs feeding the same output. Their final H or Ry must add interfering amplitudes.

| Native editor action | Wires | Realized solver before → after | Median time before / after (ms) | Median peak RSS before / after (MiB) |
|---|---:|---|---:|---:|
| Fanout GHZ, T | 24 | Tableau + phases, both | 0.063 / 0.069 | 8.16 / 8.12 |
| Fanout GHZ, T then H | 24 | Grouped → tableau + phases + local gate | 872.059 / 0.202 | 520.72 / 8.20 |
| Six timeline selections across T and H | 22 | Two H selections switch from grouped to the local gate | 403.372 / 0.566 | 138.78 / 8.33 |
| Shuffled, mixed phases then H | 22 | Grouped → tableau + phases + local gate | 460.218 / 0.705 | 136.72 / 8.27 |
| Shuffled, mixed phases then Ry(0.4375) | 22 | Grouped → tableau + phases + local gate | 459.384 / 0.627 | 136.72 / 8.25 |
| Shuffled, mixed phases then H then CX on the same wire | 22 | Grouped, both | 477.823 / 474.735 | 136.73 / 136.75 |

Each entry is the median of five fresh native macOS arm64 release processes per revision on December 3, 2026 (rustc 1.99.1, one Rayon worker, alternating build order). The timer spans the public editor Run action or six timestep selections, including its usual marginals, amplitude and shot readouts. Circuit creation, estimate retrieval and painting are outside the timer. RSS covers the full process. On the 24-wire GHZ T/H run, the peak additional Rust allocation fell from 384.01 MiB to 0.063 MiB. [Individual editor trials](editor.csv)

## Correctness and fallback

The same readout composes successive gates on one output wire. Separate regression tests check H, X/Y rotations and powers, same-wire composition, and exact cancellation after eight T gates. They also check that a 1-radian rotation survives between opposite rotations of 2⁸⁰ radians and that the scaled phase and probability remain readable on a near-cancelled 2,160-wire state. The eight-control routing limit counts only other wires in phases that touch the output wire. [Independent core tests](../../../crates/quantsim_core/tests/terminal_basis.rs)

The GHZ T/H amplitudes matched the analytic four-branch solution within 5.56 × 10⁻¹⁷. For the shuffled H and Ry circuits we checked all 65,536 complex amplitudes at 16 wires for three seeds per gate. The maximum absolute difference from independent f32 dense evolution was 1.22 × 10⁻⁸. At 22 wires we checked 512 fixed addresses and the 128 observed shot addresses for each circuit against dense evolution. The maximum difference was 3.64 × 10⁻⁹.

Across 2,560 shot positions per revision, every 128-shot batch repeated exactly with the same seed and every draw had support in the reference. Routes that stayed the same preserved the ordered trace. The 24-wire GHZ H circuit switched sampling algorithms and agreed with the prior grouped sequence in 31/128 positions. At 22 wires the six selections were Clifford prefix, T, H, T, Clifford prefix, H. The four unchanged routes preserved all 512 ordered shots, and each H visit agreed with grouped in 31/128 positions. The later CX control kept all 128 shots at each tested width and seed. [Per-circuit routes, amplitude errors and trace comparisons](verify.csv)

## Reproducing the comparison

The baseline was a source snapshot of the working tree immediately before the terminal one-wire change. It includes the preceding terminal diagonal optimization. Its core diagonal source had SHA-256 `a56a0d58967a4494380b934409fd606651be79627b2be7c4160572ed70eb0aa0`. Git commit `c61d834` predates both optimizations. The measured candidate used SHA-256 `b553cd0bd859887118b1638e9e171fb90e14b3c0f82f7d3a4d72c4a1e13c8fed` for the new `diagonal/local.rs`.

The shared [build script](../solver-boundaries/build.py) accepts `--source-root` for a saved checkout with the terminal diagonal API. Build each revision separately and give the runner their two editor and core executables.

```sh
B=docs/benchmarks/solver-boundaries
OUT=/tmp/terminal-basis-replay
for KIND in core editor; do
    python3 "$B/build.py" updated "$KIND" "$OUT/before" --source-root "$BEFORE_CHECKOUT"
    python3 "$B/build.py" updated "$KIND" "$OUT"
    cp "$OUT/before/updated-$KIND" "$OUT/baseline-$KIND"
done
python3 "$B/run.py" "$OUT" "$OUT/results" verify --suite terminal-basis
python3 "$B/run.py" "$OUT" "$OUT/results" editor --suite terminal-basis --trials 5
```
