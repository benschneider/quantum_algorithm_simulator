# Electronic activation barrier for a ruthenium CO₂ hydrogenation step

**Question.** How much higher is the electronic ground energy of transition state II–III than that of intermediate II at the two published geometries? The challenge is to determine **ΔE = E(II–III) − E(II) within 0.001 hartree** for the largest published pair below. The 1 millihartree (mHa) tolerance is our benchmark choice. A solution would establish a reference for an elementary step in the Ru–Triphos catalytic cycle and show which electronic-structure approximations resolve its barrier. Predicting turnover or ranking catalyst designs would also require the rest of the cycle, solvation, thermal effects and experimental validation. [Study and supporting information](https://arxiv.org/pdf/2007.14460) · [Original molecular integrals](https://doi.org/10.5281/zenodo.4769113)

Each instance uses the entire named **highCD** FCIDUMP in the authors’ active orbital space. Use chemists’ spatial integrals, restore their eightfold symmetry, and include the file’s scalar constant exactly once in each total energy. Both structures are monocations modeled as singlets. Their active electron counts can differ because the construction freezes different orbitals. The complete molecular compositions match and the external reference species cancel in the electronic barrier. Compare partners within the same tier. [Supplement, Tables II and XV–XVI](https://arxiv.org/pdf/2007.14460)

| Pair | II, electrons / orbitals | II–III, electrons / orbitals | Determinants in the two fixed-spin-projection spaces |
|---|---:|---:|---:|
| Small | 8 / 6 | 8 / 6 | 225 and 225 |
| Intermediate | 34 / 26 | 38 / 29 | 9.76 × 10¹² and 4.01 × 10¹⁴ |
| Full challenge | 70 / 62 | 74 / 65 | 7.82 × 10³⁴ and 3.86 × 10³⁶ |

The archive name for II ends in `70e64o.txt`. Its header specifies **NORB=62**, consistent with the paper’s resource table. The fetcher verifies every member’s SHA-256. The two small inputs ship with the example. The other four download into the local build directory.

## In the editor

Open **File → Load Template → Chemistry → Ru catalyst · complete barrier circuit**. The Circuit grid puts intermediate II on q0–q151 and transition state II–III on q152–q309. The 254 occupation wires describe the electrons. The other 56 wires (q0–27 and q152–179) are the two phase clocks. The editor labels them **Ancilla** for register readout. They store the energy measurement bits. This ideal logical circuit allocates zero error-correction or scratch wires, and expanding a gate preserves the register width. Read the circuit from preparation through the 28 controlled evolution powers and inverse Fourier transform. Click a grouped column range to reveal its gates. Columns 3–50 contain the first 48 primitive gates of each geometry’s first power. The operation in column 51 resumes at gate 49. Press **Run** to expand both geometries together and check each column. **Stop** pauses the run. Click **More…** to open the next gates manually. Expanding replaces that part of the recipe with ordinary editable gates and advances the remaining operation by exactly that many gates. On hardware the two registers can run independently, with at most 158 wires per job. Decode the two ground peaks and subtract the intermediate energy from the transition-state energy to obtain the electronic barrier.

The same Chemistry menu contains each geometry as a separate circuit. Choose **first 150 gates** to inspect the primitive gates inside the beginning of that calculation. For an end-to-end six-orbital experiment, choose each geometry’s **spectrum** template and press **Run**. The eight low wires count phase, and the upper eight encode the 225 determinants. Each clock wire controls a successively doubled evolution time. The final inverse Fourier transform converts that phase to a peak under **Results → Ancilla register probabilities**. The full small-sector propagator is compiled by exponentiating its Hamiltonian on the classical computer. You can inspect each controlled matrix. This compilation scales with the determinant space.

Repeat with the **fine phase** templates. Use the broad peak to choose the branch of the refined spectrum, which wraps every 0.128 Ha. The refined 0.5 mHa bins give II at **−7318.0375 Ha** and II–III at **−7318.0020 Ha**, or **35.5 mHa** difference. The independent full configuration interaction (FCI) reference is **35.3970194 mHa**. A single quantum shot samples a bin. The simulator displays the probability distribution.

## Where native quantsim stops

Columns 1 and 2 prepare occupied orbitals and clocks. In columns 9–11 of intermediate II, CX computes the parity of q28 and q90 onto q90. A clock-controlled CZPow applies the integral’s phase, then the second CX restores the orbital occupations. You can inspect each gate’s wires and exponent in the editor.

Under **Budgeted walkthrough**, set **Workspace per group** to **256 B**. At column 26 the two CNOT targets, q91 and q246, are the first wires with missing probabilities. The other 308 wires remain readable. Set the budget to **512 B** to read every wire through column 50. With the default budget of 1 MiB per group, **Run** expands the remaining evolution at column 51 and continues. Each generated evolution gate is a native H, CX, ZPow or CZPow. The editor carries the numerical state forward while a dense factor for each connected group fits the budget, and can use the saved factors to evaluate individual wire probabilities when the next dense group would exceed the budget. A missing wire probability stops the run on its actual gate. The native editor writes earlier gates and wire probabilities to a temporary, indexed history on disk. Use **Recorded column** to jump back, open a group and click a gate, **Return to live** to revisit the frontier, or **Restore editable input** to close the recording and edit the starting circuit. The first complete power costs 1.023 × 10¹⁸ primitives for II and 1.587 × 10¹⁸ for II–III with this decomposition.

**Measured default Run.** With 1 MiB per group, the first dense join that exceeds budget is column 1,215,362. Its CNOTs (q90 → q97 and q245 → q252) each produce a 16-wire group. The dense representation budgets 2 MiB for that width. Quantsim still resolves all 310 single-wire probabilities by propagating the requested observables back to the saved state.

On native arm64 with one Rayon worker, storing each Pauli letter in one byte previously limited Run to column 1,222,335. Packing four letters per byte lets the observable solver read all 310 wires there, including P(1) = 1.0 after the Hadamards on q90 and q245. An independent 67-gate replay from the preceding completed fermionic term agreed within 2.3 × 10⁻¹⁵ on both wires.

With dense checkpoint storage, the packed run first lost a readout at **column 1,222,570**, another pair of Hadamards on q90 and q245. All 310 wires were readable through column 1,222,569. At the stop, 308 remained readable, and the observable solver estimated 1,088,806 bytes for the readout, 40,230 bytes over its per-group allowance. Run recorded 2,445,336 explicit gates in 261.0 s. The live grid peaked at 4,422 columns and the session archive used 147,042,767 bytes on disk. The energy measurement lies later in the circuit.

The native observable solver now uses the pair structure of Z and ZZ rotations. When expanding a rotation would exceed budget, it rotates the coefficients of existing Pauli partners together in place and allocates a new term only for a missing partner. At the dense checkpoint, it can also store a bitmap of occupied basis addresses and the corresponding complex amplitudes. It chooses this representation only when it saves memory and the conversion fits. Every nonzero amplitude is retained. The recorded circuit still contains each original primitive gate.

At column 1,222,570, q90 and q245 are the first beta-spin orbitals of their respective geometries. Each Hadamard undoes a basis change after parity uncomputation. A separate replay of the 30 gates since the preceding completed fermionic term gives P(1) = 0.5 before each Hadamard and P(1) = 1 afterward to within 10⁻¹⁵.

With paired rotations and sparse checkpoints, the previous native release build resolved all 310 wires through **column 1,222,606**. It records the original Hadamards at column 1,222,570 with P(1) = 1.0 on both wires. Its first incomplete readout was **column 1,222,607**, 37 columns later, again after Hadamards on q90 and q245. The solver estimated 1,103,670 bytes, 55,094 bytes over budget, and returned 308/310 probabilities. The run recorded 2,445,410 primitive gates. The editor groups the columns for display. Click a range to reveal its gates, then click an individual gate to inspect its operands and recorded readout.

The current catalyst planner saves orbital probabilities at a boundary in each connected group. For a later readout, it propagates the measured Z observable backward through the intervening gates. If it remains a single Pauli word throughout and returns to +Z on a saved wire, the planner can reuse that wire’s probability directly. A sign change gives its complement. For a sum of several Pauli words, the planner can reuse expectations for matching words at that same boundary and calculate the remaining contributions. The bounded cache shares the per-group workspace budget. The original gates and intermediate probabilities still go into the clickable archive.

At the previous limit, column **1,222,607**, the Hadamards on q90 and q245 each changed the recorded P(1) from 0.5 to 1.0 at simulator precision. Each query reused four Pauli expectations at column 1,222,529, including ⟨X90 X97⟩ and ⟨X245 X252⟩ respectively. Their targeted query peaks were 598,732 and 598,700 bytes. A controlled phase inside the intervening gates makes a copy of the previous occupation alone insufficient.

The preceding 1 MiB Run with a single cached prefix returned **310/310** probabilities through **column 1,222,657**. Its first incomplete readout was **column 1,222,658**, 51 columns beyond the previous stop. CNOTs q32 → q92 and q184 → q247 left the target probabilities unavailable. The checkpointed solver estimated **1,092,557 bytes**, 43,981 over budget. On arm64 with one Rayon thread, recording 2,445,512 original gates took 432.8 s, versus 281.8 s to the earlier stop. The live grid peaked at 4,422 columns and the archive used 147,057,912 bytes on disk. In **Recorded column**, open a group and click a gate to see that column’s result.

A CNOT target measures the XOR of its two input bits. Quantsim traces that parity backward through recent gates. If it reaches a recorded wire with the same signed Z observable, it can reuse the recorded probability or its complement. For example, at column 1,222,559 the second CNOT q91 → q92 restores the q92 probability from column 1,222,556. The intervening controlled phase preserves this parity.

At **1,222,658**, the planner instead evaluates the forward parity using the preceding cached boundary when the most recent one exceeds budget. At column 1,222,529 it finds four previously evaluated Pauli expectations per geometry. Targeted replay used **586,524** bytes for q92 and **586,444** for q247. Both CNOT targets read P(1) = 0.5, consistent with an independent 118-gate replay. Both caches count toward the same per-group allowance.

The current native Run resolves every wire through **column 1,238,759**. At **1,238,760**, the CNOT q28 → q97 leaves q97 unknown. The simultaneous CNOT q180 → q252 still has a target readout. The planner reports 1,049,076 bytes, **500 bytes over** its per-group budget. Run took 43.836 s on arm64 with one Rayon worker, recorded 2,477,716 original gates, and kept at most 4,422 editor columns live. The clickable history occupied 148,953,679 bytes on disk.

When the controlled phases in a group share a control whose Z value is conserved, the streaming solver follows both control values separately. Inside each sector it tracks Clifford changes of basis and stores amplitudes over the affine span of the occupied addresses. This lets it advance between consecutive readouts without replaying thousands of gates. At column 1,222,952 the 17-wire group for intermediate II needed 793,908 bytes including its forward cache and retained data. At the later limit, the gate history had grown while the group still had 17 wires. If the control is mixed or the compressed representation exceeds budget, the original checkpoint is available for an observable calculation. The reported stop concerns a single-wire marginal in this implementation. The phase register has yet to be measured.

The ordinary budgeted walkthrough can also trace a CNOT target's parity through edited circuits, evaluating any remaining correlated inputs together. On an unrelated eight-wire echo circuit, it recovered all eight probabilities at 256 bytes and tracked the change when the final CNOT was removed. [Cirq reference and fixture](../parity-readout/README.md)

At 512 B the first incomplete readout is column 70. After the CNOTs q28 → q29 and q180 → q181, the walkthrough still reads 308 of the 310 marginals. Only the targets q29 and q181 exceed the budget.

Each geometry includes the first 240 evolution gates locally. In a native source checkout, expansion can continue from the verified FCIDUMP inputs under `target/catalyst-energy` using Python. A clock power repeats the same sweep on a different clock wire. To reproduce a segment directly, pass `--power-window CONTROL START COUNT` to `full_circuit.py` with an individual recipe and `--input-dir`. Both the clock index and starting offset are zero-based.

On the 152-wire II circuit, the release editor could import a million gates, run them, and return a reference-determinant amplitude. The table measures the usual JSON import and Full Run handlers without drawing the grid. The replay measurements used quantsim revision `73ca587` on Darwin arm64, one Rayon worker, a 128 MiB grouped-solver buffer limit, and a separate 512 MiB process RSS budget. The automatic core plan selected ProductOrGrouped, with grouped evolution confirmed on the 65,536-gate checkpoint. Times exclude generating JSON from the verified input. Peak RSS includes the editor process, parsed circuit and readout.

| First primitive gates | Full Run after import | Peak RSS |
|---:|---:|---:|
| 65,536 | 0.052 s | 39 MiB |
| 131,072 | 0.156 s | 69 MiB |
| 262,144 | 0.648 s | 125 MiB |
| 524,288 | 1.92 s | 238 MiB |
| 1,048,576 | 11.32 s | 463 MiB |
| 2,097,152 | Stopped before Full Run | Crossed 512 MiB (531 MiB observed) |

The final clock register has received **no energy measurement** at any of these depths. One II product sweep contains **37,667,140,612** primitive gates in this decomposition, and the full program repeats that sweep about **7.29 × 10¹⁵** times. This gate order begins with integrals involving initially occupied orbitals. It takes roughly 2.41 billion gates to reach the first integral involving an initially empty orbital. Increasing replay depth alone is therefore a poor proxy for progress on the barrier.

The small exact-matrix circuit hits a separate dispatch boundary. For the same refined six-orbital II experiment, adding five idle wires moved the editor from 16 to 21 wires and increased Full Run from 66 ms to 2.07 s. At both widths the dominant bin was 197 with probability 0.91865313. Adding just one more idle wire, at 22 total, selected a compact backend which rejected the explicit molecular matrix at column 2. A different representation or solver can change this boundary without changing the physical problem.

## Independent Cirq comparison

Cirq Core 1.7.0 starts with the same 310 logical wires at zero and applies the same X and H preparation gates. It builds each geometry's gates from its hash-verified FCIDUMP, converts every exponent to binary32 as the Quantsim editor does, and evolves the amplitudes in complex128. Cirq’s `SimulationProductState` keeps disjoint wire groups separate and joins their dense statevectors when gates connect them. The comparison uses single-wire probabilities, so recording a value never measures or collapses a wire.

| Direct run from the original preparation | Compared output |
|---|---|
| First 4,096 columns, all 8,388 gates | All 1,269,760 wire probabilities agreed with Quantsim within 3.34 × 10⁻¹⁶. Every gate ID, wire and exponent matched the editor archive. |
| First 1,224,000 columns, all 2,448,196 gates | All 42,160 wire probabilities at 136 sampled columns agreed within 3.34 × 10⁻¹⁶. Cirq reached a 17-wire factor. |
| First 1,238,760 columns, all 2,477,716 gates | Every primitive matched through the last archived page at 1,238,656. All 43,090 sampled wire probabilities on those pages agreed within 3.34 × 10⁻¹⁶. |

The 1,224,000-column and 1,238,760-column runs took 216.6 s and 230.8 s respectively on native arm64 with one numerical worker and no 1 MiB factor limit. Both executed every primitive and sampled at intervals plus selected boundaries. Quantsim also archived intermediate operations and requested marginals at every column, so the wall times cover different work. At the former limit, column 1,222,658, Cirq and the current Quantsim solver both returned P(1) = 0.5 on q92 and q247 to displayed precision.

At column **1,238,760**, the two CNOTs are q28 → q97 and q180 → q252. Cirq returned P(1) = 0.5 to displayed precision on all four wires. Quantsim returned 0.5 on q28, q180 and q252. Its default observable budget left **q97** unresolved. Both simulators had returned 0.5 on q97 and q252 immediately after the preceding Hadamards. These three final columns were checked against a repeat Quantsim Run in the editor.

For a memory comparison, `--factor-budget-bytes 1048576` tests each proposed Cirq factor before applying its gate. Cirq allocates a complex128 target tensor and a separate work buffer of the same shape. A 15-wire factor uses 524,288 bytes for each array. At column **1,215,362**, the CNOTs q90 → q97 and q245 → q252 each join 15 wires with one additional wire. Their two arrays alone would total 2,097,152 bytes per factor. The capped Cirq run completed 2,430,918 gates through column **1,215,361** in 234.8 s, including archive comparison. Across the 123 sampled columns, all 38,130 wire probabilities agreed within 3.34 × 10⁻¹⁶. The threshold covers these arrays only. Other factors, temporary allocations, Python objects and process RSS are outside it. Quantsim also declines dense evolution here and continues by solving the requested observables.

A separate check starts each geometry in its occupied determinant at the end of the fermionic term in column 1,222,540, then replays the next 118 gates in Cirq. The completed occupied-orbital terms change only a clock phase, so conditioning separately on clock 0 and 1 and averaging with equal weights preserves the orbital readouts. This check compared 36 values at six columns within 2.23 × 10⁻¹⁶. The direct runs above start at the original circuit input. [Machine-readable comparison](cirq-reference.json)

From the repository root with the full inputs downloaded, run:

```sh
python3 -m venv target/cirq-check
target/cirq-check/bin/python -m pip install cirq-core==1.7.0
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
py=target/cirq-check/bin/python
check=examples/catalyst-energy/cirq_compare.py
"$py" "$check" --columns 4096 --npz target/catalyst-energy/cirq-4096.npz
"$py" "$check" --columns 1224000 --stride 10000 \
    --sample 1222335 1222570 1222606 1222607 1222656 1222657 1222658 1222659 \
             1222800 1222900 1222990 1223000 \
    --npz target/catalyst-energy/cirq-long.npz
"$py" "$check" --columns 1224000 --stride 10000 --factor-budget-bytes 1048576
"$py" "$check" --columns 1238760 --stride 10000 \
    --sample 1215361 1215362 1222335 1222570 1222606 1222607 1222656 1222657 \
             1222658 1222659 1222800 1222900 1222990 1223000 1224000 \
             1238758 1238759 1238760 --npz target/catalyst-energy/cirq-stop.npz
```

The NPZ provides one-based column numbers and probabilities in q0 through q309 order. `--archive DATA INDEX` additionally checks every gate and sampled known marginal shared with committed native session-history pages. Quantsim keeps its current incomplete 128-column page in memory.

## Simplifying the occupied-orbital prefix

For the published reference determinant, the earliest integrals involve only fully occupied orbitals. After a complete term, the data register returns to that determinant. The controlled evolution leaves a phase on its clock. Adding those phases gives one ordinary ZPow gate per geometry at the end of this prefix.

| Geometry | Primitive gates represented | Equivalent ZPow exponent on the clock |
|---|---:|---:|
| II | 2,413,533,402 | 6.79790576237 × 10⁻¹⁰ |
| II–III | 3,146,640,210 | 4.98750087389 × 10⁻¹⁰ |

This offline calculation uses the original trial state and ideal rotation angles. It preserves the state at the end of the prefix. Intermediate states still require the individual gates, which the editor retains during Run. The shortcut ends before the first integral involving an initially unoccupied orbital. It yields no final energy.

## Classical reach

Measured electronic barriers in mHa. Coupled-cluster and MP2 runs used all active orbitals in each input, starting from an RHF calculation initialized with the file’s first occupied orbitals. CCSD includes single and double excitations. CCSD(T) adds perturbative triples.

| Active orbital pair | RHF | MP2 | CCSD | CCSD(T) | Full configuration interaction |
|---|---:|---:|---:|---:|---:|
| 6 / 6 | 24.4828 | 33.1188 | 30.2001 | 34.8759 | **35.3970** |
| 26 / 29 | 24.3491 | 31.4027 | 27.9887 | 32.5261 | Unresolved here |
| 62 / 65 | 24.3576 | 24.7969 | 19.3654 | **23.9013** | **Unresolved here** |

For the full pair CCSD(T) gave **−7318.1290146387 Ha** and **−7318.1051133305 Ha** in approximately 8 and 16 seconds respectively in one Darwin arm64 run (Python 3.13, PySCF 2.15.0, single-thread BLAS, wheel without OpenMP). CCSD(T) reproduced the small exact barrier within 0.522 mHa. Its change from CCSD on the full pair was 4.536 mHa. Neither observation bounds the full-space error.

A second calculation allowed occupations to vary in a nested window of frontier orbitals while retaining the remaining occupied orbitals’ Coulomb, exchange and scalar contributions. At 12 frontier orbitals this diagonalized 853,776 determinants per geometry and gave **35.4825 mHa** on the large inputs. Each total energy is variational. The difference of two upper bounds has no corresponding upper or lower bound. The 12-orbital result and all-orbital CCSD(T) differ by **11.5812 mHa**. This identifies a precision question for a better classical calculation or a fault-tolerant one. Establishing quantum advantage would also require a competitive classical comparison at matched error and cost. [Measured frontier sweep](../../crates/quantsim_ui/assets/benchmarks/catalyst-frontier.csv)

## Reproduce from the repository root

Use Python 3.11 or later. Input retrieval and the full circuit generator use the standard library. The independent determinant calculation uses NumPy. PySCF supplies the second implementation and the correlated approximations.

```sh
python3 examples/catalyst-energy/fetch.py target/catalyst-energy
bench=examples/catalyst-energy
inputs=target/catalyst-energy
ii="$inputs/II-highCD-cas6-fb-70e64o.txt"
ts="$inputs/II-III-highCD-cas6-fb-74e65o.txt"

python3 -m venv target/ru-python
target/ru-python/bin/python -m pip install numpy pyscf==2.15.0
py=target/ru-python/bin/python
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
"$py" "$bench/sector_sweep.py" "$inputs/II-highCD-cas6-fb-8e6o.txt" --verify-pyscf
"$py" "$bench/sector_sweep.py" "$inputs/II-III-highCD-cas6-fb-8e6o.txt" --verify-pyscf
"$py" "$bench/coupled_cluster.py" "$ii" "$ts"
"$py" "$bench/selected_space.py" "$ii" "$ts" --widths 2 4 6 8 10 12
"$py" "$bench/full_circuit_test.py"
recipe=crates/quantsim_core/src/circuits/catalyst_data/ruthenium_ii_full.qpe.json
python3 "$bench/full_circuit.py" "$recipe" --input-dir "$inputs"
python3 "$bench/count_gates.py" "$recipe" --input-dir "$inputs" --check
python3 "$bench/occupied_prefix.py" "$recipe" --input-dir "$inputs"
RAYON_NUM_THREADS=1 cargo run --release -p quantsim_ui --example catalyst_run -- until-stop 1048576 --inspect
python3 "$bench/full_circuit.py" "$recipe" --input-dir "$inputs" --editor-prefix 65536 > target/ru-ii-prefix.json
RAYON_NUM_THREADS=1 cargo run --release -p quantsim_ui --example catalyst_prefix -- target/ru-ii-prefix.json
python3 "$bench/full_circuit.py" "$ts" --precision 0.0005 --editor-prefix 150 > target/ru-ts-prefix.json
```

`sector_sweep.py --matrix PATH` regenerates a row-major, little-endian binary64 small-sector Hamiltonian, including the scalar, for the Rust templates. The `--verify-pyscf` option checks the operator matrix against PySCF and independently solves its ground energy. The transition-state energy also reproduces the paper’s −7318.002150 Ha DMRG reference to the reported six decimals. The frontier sweep was originally measured with PySCF 2.10.0. [Published reference, supplementary Table IX](https://arxiv.org/pdf/2007.14460)

## What the full circuit does

The same generator accepts all six source files. It prepares a closed-shell determinant on two occupation wires per spatial orbital, then puts the counting register into superposition. For each power of two, that clock bit controls molecular evolution. The generator expands the actual one- and two-electron integrals into Jordan–Wigner Pauli strings and splits evolution into first-order time slices. Basis changes, CNOT parity chains and controlled phases implement each Pauli rotation. An inverse Fourier transform reads out the energy. The scalar constant is restored in the decoder. For clock outcome k, interpret k as a signed integer in the counting width and use **E = Ecore + 2πk / (t × 2ᵇ)**, where b is the counting width and t is the base evolution time printed by the generator.

For a 0.5 mHa per-energy target, the conservative generator chooses 28 counting bits in each case, uses 124 or 130 occupation wires, and schedules about 7.29 × 10¹⁵ or 9.00 × 10¹⁵ product sweeps respectively. Counting the primitive gates in each sweep gives 2.745 × 10²⁶ gates for II and 4.261 × 10²⁶ for II–III over the complete circuits. Only the prefixes were executed. The generator can stream the complete mathematical schedule with `--emit-json`; these full configurations are far too long to materialize. The error calculation covers ideal product-formula evolution and phase resolution. Ground-state overlap, identifying the correct peak with adequate confidence, rotation synthesis and physical error correction also matter. The large inputs have no verified ground-state overlap here.

The paper uses a much more efficient double-factorized qubitization circuit. At the published 0.001 Ha factorization threshold, its Table XIX estimates 4,232 logical qubits and 3.64 × 10¹⁰ Toffolis for II, and 4,436 logical qubits and 4.45 × 10¹⁰ Toffolis for II–III. Those figures have the authors’ error and architecture assumptions. They are separate from our teaching generator’s estimates. [Resource analysis and logical circuits](https://arxiv.org/pdf/2007.14460)

### Data attribution

Vera von Burg, Guang Hao Low, Thomas Häner, Damian S. Steiger, Markus Reiher, Martin Roetteler and Matthias Troyer, *Quantum computing enhanced computational catalysis (Molecular integrals)*, Zenodo v1, 2021. The two bundled FCIDUMPs are unchanged. The sector matrices, circuit prefixes and numerical benchmarks are derived from the dataset. Data and derivatives carry its CC BY 4.0 attribution. [Dataset](https://doi.org/10.5281/zenodo.4769113) · [License](https://creativecommons.org/licenses/by/4.0/)
