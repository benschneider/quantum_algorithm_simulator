# Gate order and compact solver selection

Starting in the all-zero state, H on wire 0 and a fanout of CX gates prepare GHZ. The readout applies T and H to wire 0. A CX from wire 1 to the last wire acts on a separate pair of wires and can be placed before or after the readout, even though the state is entangled. In the overlap control, the final CX is controlled by wire 0.

| Qubits | Circuit | Realized solver before → after | Plan only, µs before / after | Plan + execute + readout, ms before / after |
|---:|---|---|---:|---:|
| 18 | Leaf CX before T/H | tableau-phase both | 2.30 / 2.30 | 0.060 / 0.062 |
| 18 | Leaf CX after T/H | grouped → tableau-phase | 0.71 / 2.47 | 5.232 / 0.057 |
| 18 | Root-controlled CX after T/H | grouped both | 0.71 / 2.43 | 4.813 / 4.846 |
| 22 | Leaf CX before T/H | tableau-phase both | 2.34 / 2.39 | 0.054 / 0.057 |
| 22 | Leaf CX after T/H | grouped → tableau-phase | 0.80 / 2.53 | 77.576 / 0.058 |
| 22 | Root-controlled CX after T/H | grouped both | 0.79 / 2.57 | 72.434 / 72.230 |

On native arm64 macOS, rustc 1.99.1, seven fresh optimized processes per revision and circuit used one Rayon worker with alternating revision order. Each total measures one public compact run, the four analytic occupied addresses and four adjacent zero addresses, and 128 joint shots with seed 42. Circuit construction, destruction, and verification run outside this timer. The separate planning timer averages 256 calls on the same authored circuit in each process, without retaining the plans. Peak memory and editor painting were outside this comparison.

The probe checks complex amplitudes with their physical phases. The four analytic amplitudes in corresponding output branches are ½, ½, exp(iπ/4)/2 and −exp(iπ/4)/2. The maximum absolute amplitude error was 5.56 × 10⁻¹⁷. All 128 shots in every process landed on those branches. At both widths, the early and late orders produced identical ordered 128-shot sequences on the updated build. The prior grouped sampler for the late order agreed in 28 of those 128 positions. The early and overlapping control circuits preserved every shot across revisions. [Individual timing trials](commuting_order.csv) · [Native probe](commuting_order.rs)

## Grouped memory limit at the handoff

On the 22-wire fixture, the public compact API completed the late disjoint CX with a zero-byte grouped limit. The conflicting CX selects grouped evolution and replays the fanout. With a 64 MiB limit the replay stopped at CX(0,21). The 21-wire input factor occupied 32 MiB and the 22-wire output needed another 64 MiB. A 96 MiB limit admitted the join. The bounded and unrestricted runs agreed on the amplitude at zero and the four ordered shots probed with seed 42. These limits apply to the dense factor buffers during evolution. The full process also holds the circuit and readout.

## Replay

Build this probe once per revision, using its own core library. The before build used the working checkout with the terminal-basis method, before adding disjoint-Clifford routing (core library SHA-256 `bc2f41735a0a9994dc146c96449f7e6f1e472f4ecb3e0cf0c0bc0e733a895168`). The probe prints width, order, realized route, planning microseconds, total milliseconds, maximum amplitude error and the ordered shot trace encoded as branch numbers.

```sh
cargo build --locked --release --features quadratic-stabilizer-index --manifest-path crates/quantsim_core/Cargo.toml
rustc --edition=2021 -C opt-level=3 docs/benchmarks/terminal-basis/commuting_order.rs \
  --extern quantsim_core=crates/quantsim_core/target/release/libquantsim_core.rlib \
  -L dependency=crates/quantsim_core/target/release/deps -o /tmp/quantsim-order
for n in 18 22; do
  for order in early late conflict; do RAYON_NUM_THREADS=1 /tmp/quantsim-order "$n" "$order"; done
done
```
