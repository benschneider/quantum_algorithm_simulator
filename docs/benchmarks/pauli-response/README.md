# Scrambled spin echoes beyond full-state storage

2026-12-05 · Local 0.4.5 development tree based on d845f84, macOS arm64, Rust 1.99.1, one native worker. The [opt-in Rust API](../../../crates/quantsim_core/src/core/pauli_response.rs) computes one Pauli expectation and its derivatives for a Clifford circuit with rotations about arbitrary Pauli strings. It starts in the all-zero state. The plan can be reused at different angles. The editor, sampling and amplitude APIs retain their existing behavior.

## What makes the echo difficult

Prepare Bell pairs between the two halves of the register. Scramble each half with 28 rounds of local H and S gates and random CNOT matchings. Apply a connected chain of Pauli rotations to randomly chosen sites in the first half, repeat some interactions, undo the scramble and Bell preparation, and measure Z on wire zero. The eight parameters are shared across pulses with signed scales. The axes were deliberately chosen to anticommute with the scrambled observable and with their immediate neighbors. The shuffled variant draws pulse parameters after shuffling the edge list, keeping the same connectivity and multiplicities. Each variant is checked against its own reference.

At 8,192 wires the midpoint has 4,096 ebits across the two halves. An exact MPS in this wire order needs bond dimension 2^4096 there. A state vector has 2^8192 amplitudes. Even direct Pauli expansion has a difficulty here. For one ordered pass, selecting a sine branch prevents selecting the adjacent edge. For generic angles there are F(m+2) distinct terms on m edges before input filtering, by the recurrence for binary strings without consecutive ones. The labels are distinct because the edge generators are independent, as seen by stripping off the endpoints. These are representation costs. An algorithm exploiting the echo geometry can also solve the observable efficiently, as the independent reference demonstrates.

## What the planner does

1. Propagate the measured Pauli and rotation axes backward through Clifford gates using packed bits. Conjugating Q by a rotation about P leaves Q unchanged if they commute. Otherwise the two branches are cos(θ) Q and sin(θ) iPQ.
2. The input expectation vanishes for any term with an X or Y on any wire. The X bits of the final label are affine in the binary sine choices. Solve those linear equations over GF(2). An inconsistent system gives an identically zero response. A unique solution needs just one path check.
3. A repeated interaction can leave a free bit. Enumerating all free bits hit the work budget at 16 repeats on the 128-edge chain. Instead, substitute the affine solution into each rotation. Two parities decide its weight (zero, one, sine or cosine). In normal order i^p X^x Z^z, selecting a generator adds 1+p(generator)+2 z(generator)·x(current) to the phase exponent. The phase remains quadratic modulo four under affine substitution because parity equals the sum of its bits minus twice the sum of pair products modulo four. Collect equal coefficients before building factors so canceled couplings cost no storage.
4. Sum out each free bit from the factors that depend on it. Save the resulting arithmetic operations and differentiate by a reverse pass at each binding. No division by a sine or cosine is required. On the ordered 192-repeat case this gives 1,923 nodes including constants and trigonometric inputs. There is no echo recognizer.

Bounds are 65,536 wires and parameter slots, 2^20 gates, 2^22 Pauli axes and 511 active rotations. From four free bits the planner tries elimination in basis order, with a 14-bit scope and 2^19 weighted table visits. Enumeration is available up to 16 free bits and 2^22 rotation visits. The cutoff of four is a provisional heuristic. Failed plans return an error without truncation. The algebra is exact, with binary64 arithmetic in evaluation. Cancellation and underflow remain possible. The work limits do not specify a process RSS ceiling.

## Measurements

Median of three fresh processes per case. Each evaluates three bindings ten times including a zero binding. Reuse is the median after the first cycle and includes all eight derivatives and evaluation scratch allocation. Wall time includes process startup, reading and parsing the circuit, planning, all 30 evaluations and returning results. RSS is the native worker peak including circuit storage. Generation and the Python reference are outside these measurements. The baseline is explicit constrained enumeration in the same executable. No external engine timing is implied.

| Wires | Distinct edges | Repeats | Enumeration µs | Planned µs | Shuffled µs | Ordered plan ms | Ordered wall ms | Ordered RSS MiB |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 256 | 48 | 8 | 12.54 | 2.00 | 2.54 | 0.18 | 7.86 | 3.20 |
| 1024 | 128 | 8 | 30.88 | 4.21 | 6.17 | 0.83 | 10.77 | 7.53 |
| 4096 | 128 | 0 | 1.17 | 1.17 | 1.17 | 3.32 | 23.54 | 19.64 |
| 4096 | 128 | 4 | 5.17 | 4.21 | 4.33 | 3.53 | 24.87 | 19.81 |
| 4096 | 128 | 8 | 30.88 | 4.25 | 4.54 | 3.39 | 23.07 | 19.78 |
| 4096 | 128 | 12 | 207.75 | 4.38 | 4.83 | 3.41 | 23.27 | 19.83 |
| 4096 | 128 | 14 | 549.75 | 4.42 | 6.12 | 3.41 | 23.56 | 19.81 |
| 4096 | 128 | 16 | declined | 4.46 | 5.83 | 3.36 | 22.98 | 19.81 |
| 4096 | 128 | 32 | declined | 4.92 | 7.04 | 3.45 | 23.14 | 19.86 |
| 4096 | 128 | 64 | declined | 6.04 | 16.58 | 3.57 | 23.26 | 19.84 |
| 4096 | 128 | 128 | declined | 7.71 | 22.00 | 3.99 | 25.82 | 19.89 |
| 8192 | 192 | 8 | 44.25 | 6.04 | 7.71 | 7.77 | 40.62 | 36.20 |
| 8192 | 192 | 192 | declined | 11.96 | 34.38 | 9.41 | 42.57 | 36.47 |

At 14 repeats the reusable calculation improves by 124×, and the 30-binding wall time improves from 40.58 to 23.56 ms (1.72×). At zero repeats both plans take the same path. For the largest shuffled case, the plan has 3,486 nodes, with 9.43 ms planning and 36.42 MiB peak RSS. See [ordered](trials.csv), [enumerated](enumeration.csv) and [shuffled](shuffled.csv) trials. In the paths column −1 means refusal and −2 means contraction.

## Independent checks and the next limit

The first half of the scrambled Bell state is maximally mixed. The scrambled observable O stabilizes that state. Inserting O on the right reduces the expectation to the normalized trace of E† O_A E O_A on the first half, where E denotes the pulses and O_A is the first-half Pauli factor. The [reference](echo.py) contracts this trace across physical sites using local 2×2 matrices on the ket and bra, with transfer dimension at most 16. PyTorch differentiates the trace. Over 13 sizes in two orders and three bindings, the largest absolute discrepancies were 3.75e−16 for the observable and 1.78e−15 for a derivative. The [ordered](reference.csv) and [shuffled](shuffled-reference.csv) values include every component. A separate full-state and tangent calculation on serialized 12-wire circuits validates the trace at 18 bindings across three seeds and two orders, within 6.07e−14. The wide sweep uses one scramble seed.

The [MaxCut probe](maxcut.csv) retested all eight local terms refused by the [five-layer parity planner](../maxcut/fusion/README.md) on two 4,096-wire graphs. Each leaves 202–222 free bits. In every case at least one initial rotation factor exceeds the 14-bit scope after substitution. Changing only the elimination order downstream cannot fix that initial allocation. A useful next test is to preserve intermediate parity bits or change the free basis and measure initial scopes and subsequent elimination costs before allocating tables. None of these eight terms has a validated numerical result here.

## Replay

From this directory with NumPy, PyTorch, cached Cargo dependencies, and the sibling benchmark scripts in the checkout run the following commands. The WASM check requires Node and the wasm32-unknown-unknown Rust target.

```sh
python echo.py build /tmp/response
python echo.py trials /tmp/response/worker /tmp/ordered-ref.csv
ENUMERATE=1 python echo.py trials /tmp/response/worker /tmp/enum-ref.csv
SHUFFLE=1 python echo.py trials /tmp/response/worker /tmp/shuffled-ref.csv
python check_reference.py
python ../maxcut/batch_sweep.py build /tmp/parity
python maxcut.py /tmp/parity/worker /tmp/response/worker
python ../maxcut/check_wasm.py pauli_response
```

The [follow-up on intermediate parities](temporal/README.md) tests a second basis on deeper echoes and profiles the remaining MaxCut limit. To replay the original planner timings above, use the baseline build described there.

The [controlled rewiring experiment](boundary/README.md) tests a third basis that minimizes the number of binary choices crossing each cut in a fixed factor order. It also tests when the widest cut leaves runtime unexplained.

The [arithmetic plan comparison](tape/README.md) follows the output dependencies backward and shares identical expressions across branches.

The [phase experiment](hermitian/README.md) derives a real arithmetic plan for every contributing Pauli path and tests its limits on random mixed circuits.

The [reachable assignment sweep](reachable/README.md) tests a sparse fallback after table planning and recovers interleaved circuits with shared controls.

The [bounded batch experiment](batches/README.md) splits overflowing layers and rejoins the results when all live binary choices have expired.

The [intermediate join experiment](joins/README.md) rejoins batches when their remaining coordinate combinations fit one layer, preserving shared controls.
The [lifetime experiment](slots/README.md) counts the choices needed across a cut and reuses their bit positions after last use.
The [factor scheduling experiment](legality/README.md) checks legality as soon as the inputs are available and transfers signs across reordered factors.
The [product sharing experiment](products/README.md) reduces saved gradient arithmetic and compares 128 updates with Qulacs.
The [measurement design experiment](readout/README.md) derives a fixed basis for distinguishing signed coherent offsets and checks its Fisher information.
