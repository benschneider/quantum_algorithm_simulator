# H₆ preparation screen

For CAS(6,6) on a straight 1 Å H₆ chain and on the rounded planar H₆ geometry, the fastest preparation tested used nine qubits and 455 gates. The complete-tree editor baseline used nine qubits and 1,021 gates. Both reconstruct the same 400 signed determinant coefficients up to floating-point precision.

## Design

We ran all eight combinations of three two-level factors, a full factorial that also serves as an orthogonal L8 screen. Each geometry received every combination. A ninth candidate tested spin-exchange symmetry separately.

| Factor | First level | Second level |
| --- | --- | --- |
| Address encoding | 9 bits for a packed determinant index | Separate 5-bit alpha and beta indices |
| Rotation synthesis | Complete Ry/CX tree using Quantsim's RyPreparation | Leave exactly empty branches unconstrained during Walsh synthesis |
| Ordering of the 20 occupation masks per spin | Increasing mask value | Excitation count from Hartree–Fock, then mask value |

The ninth candidate checks that exchanging alpha and beta preserves the signed coefficients. It prepares the amplitudes of 20 diagonal and 190 unordered off-diagonal pairs on eight wires. A ninth wire splits each off-diagonal amplitude equally between its two orientations. The encoding reserves a gap after the diagonal pairs so this split needs only 8 Ry and 8 CX gates. It rejects a normalized asymmetric control state and requires the L2 norm of the discarded antisymmetric component to be at most 1e-9. Its classical address map must also be used for observables and readout. Conversion back to the editor's packed encoding by a quantum circuit is outside these counts.

## Results

| Natural order unless indicated | Qubits | Ry | CX | Gates | Scheduled depth | Chain, µs | Planar, µs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Packed, complete | 9 | 511 | 510 | 1,021 | 1,013 | 1,149 | 1,150 |
| Packed, pruned | 9 | 402 | 410 | 812 | 804 | 893 | 893 |
| Split, complete | 10 | 1,023 | 1,022 | 2,045 | 2,036 | 3,727 | 3,710 |
| Split, pruned | 10 | 441 | 534 | 975 | 966 | 1,731 | 1,734 |
| Exchange-symmetric, pruned | 9 | 221 | 234 | **455** | **441** | **506** | **512** |

Pruning saved 209 gates in the packed encoding and 1,070 gates in the split encoding. Reordering by excitation count changed no gate counts and did not give a consistent timing improvement. Spin exchange worked on the irregular planar geometry as well as the straight chain. All 400 input coefficients were numerically nonzero on both fixtures. The general pruning pass uses only exact empty branches.

Times are median native circuit construction plus one replay through Quantsim's public run_readout_prefix. Each cell ran 21 times in shuffled order after warm-up on arm64 macOS, with RAYON_NUM_THREADS=1. A second 21-repeat run reproduced the gate counts and numerical checks in every cell. The exchange candidate again had the lowest median (505 µs chain, 507 µs planar). The shared molecular eigensolve, fixture loading, observable evaluation, rendering, and circuit-layout annotations are outside the timing. Depth is a dependency schedule allowing disjoint gates to overlap with unrestricted qubit connectivity. Replay uses the emitted sequence. The 9- and 10-qubit dense statevectors have 512 and 1,024 complex entries respectively. Process RSS was not measured.

Each replay was decoded to the same determinant order before comparison to the independently calculated PySCF wavefunction and Hamiltonian. Across all 18 cells, maximum component error was at most 2.02e-6, probability in unused addresses at most 1.44e-14, and total energy error at most 3.93e-13 Eh. The exchange candidate's maximum component error was 5.27e-7 on the chain and 1.92e-7 on the planar geometry. These checks cover the final state. Alternative encodings have distinct intermediate gate sequences.

[All cells with separate construction, replay, timing quartiles and numerical checks](h6_preparation_screen.csv) · [Geometries and reference energies](H6_ACTIVE_SPACE.md)

## Editor selection

The molecule builder now tries the pruned packed circuit for larger active spaces. When the normalized coefficients pass the spin-exchange test, it also considers the pair encoding at the same or smaller width. It counts the emitted gates and keeps the shorter preparation, using packed order on a tie. The matrix inspector shows how each row and column maps to the circuit. The screen timings above measure each candidate in isolation.

On the linear fixture, the complete-tree baseline took 92.71 µs to compile and 1,050.67 µs to replay. The automatic builder took 108.29 µs to choose and compile the circuit and 465.38 µs to replay it. Median combined time fell from 1,144.17 to 574.00 µs on the chain and from 1,143.62 to 574.29 µs on the planar fixture. These are medians of 31 shuffled, single-thread native release runs after four warmups, including circuit annotations and excluding the molecular eigensolve.

## Reproduce

From the repository root, with NumPy and PySCF 2.10.0 installed for the reference calculation:

```sh
dir=docs/benchmarks/chemistry-readout
out=$(mktemp -d)
python3 "$dir/h6_screen_inputs.py" "$out"
cargo build --release --locked -p quantsim_core
rustc --edition 2021 -O "$dir/h6_preparation_screen.rs" \
  --extern quantsim_core=target/release/libquantsim_core.rlib \
  -L dependency=target/release/deps -o "$out/screen"
RAYON_NUM_THREADS=1 "$out/screen" "$out/chain.txt" "$out/planar.txt"
```
