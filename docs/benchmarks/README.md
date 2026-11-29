# Quantum Algorithm Simulator benchmark and technical audit

## What the qubit counts mean

Measuring a qubit gives one bit, either 0 or 1. With two qubits there are four possible results (`00`, `01`, `10`, `11`). A third qubit doubles that list to eight. To predict what happens after *any* gate, one approach is to keep a number called an **amplitude** for every result. Its size determines how likely that result is. Its phase lets different paths to the same result reinforce or cancel each other.

Try **File → Load Template → Entanglement → ghz**. When you run it, the three qubits give either `000` or `111`, each half the time. The same pattern extends to 256 qubits. They all read zero together or all read one together. The simulator can track that relationship and the phase between the two possibilities in very little memory. We tested this pattern through 1,024 qubits on a Mac with 32 GB of memory. [Explore the circuit templates](../../crates/quantsim_ui/assets/docs/tutorials/template_guide.md#find-a-correlation)

A different circuit on the same machine used a full table of amplitudes for just 24 qubits. Each extra qubit doubles the table. At 32 qubits, storing the amplitudes and their probabilities in that test would take 48 GiB. The browser editor uses the full table through 21 qubits and tries compact descriptions for wider circuits. How far you can go depends on the gates and the state they create. [Compare the measured circuits](#selected-results)

You can also ask how much accuracy a smaller description costs. Open **Settings → MPS ladder experiment**. A *matrix product state* (MPS) stores the state in linked pieces, one per column of the ladder. Imagine dividing the ladder between two columns. The **bond cap** limits how much detail the model can keep about correlations between everything to the left and everything to the right.

In the experiment, 256 qubits start at zero. The simulator applies a sequence of gates, then undoes them. How often does it recover all zeros with a smaller cap? The browser shows the recorded results, and the desktop app can repeat the experiment. [Compare return probabilities](#choosing-a-bond-cap)

[Raw benchmark data](benchmark.csv) · [Machine and build details](metadata.json) · [Correctness checks](correctness-probes.json) · [Release summary](release-summary.md)

## Reproduce

Run from the repository root with Rust and Python 3 on macOS or Linux. Plotting additionally requires Matplotlib (3.10.1 for the checked-in figures).

```sh
python3 docs/benchmarks/run.py --out target/benchmark-replay
python3 docs/benchmarks/plot.py --csv target/benchmark-replay/benchmark.csv --out target/benchmark-replay
```

The runner builds the core example in native Cargo release mode (`--locked`, `opt-level = 3`), runs a fixed serial matrix with three fresh measurement processes per case, and runs a fourth process for correctness. It sets `RAYON_NUM_THREADS=1`. Add `--offline` when dependencies are already cached, or `--workload qft` to run one family. Plotting supports repeated `--format png`, `--format svg` or `--format pdf` arguments. A run writes its own data, source patch, build information and SHA-256 hashes to the requested output directory.

The checked-in data came from an **Apple M1 Max** (10 cores, 32 GB unified memory, MacBookPro18,2), macOS 27.2.1 (26B131), with `rustc 1.99.1` (`58cf8f9c3`, aarch64-apple-darwin, LLVM 23.1.1) and Cargo 1.99.1. The base Git commit is `64b5c5a2a3ab54703013e5e999c51c3326d4a546`. The baseline includes working-tree changes to dense readout normalization and an experimental MPS chain. To reproduce the original dataset, start with a clean tree at that commit, copy the four Rust modules in `crates/quantsim_core/examples/audit_benchmark/` to the same paths, then apply `audited-source.patch` with `git apply`. The patch restores the original dense kernel, MPS chain, benchmark entry point and Python runner. All 36 input hashes were checked against this reconstruction. The commands above on the current checkout build the updated experiment. [Baseline patch](audited-source.patch) · [Original input hashes](metadata.json)

### Packed tableau and amplitude readout replay

The runner writes `tableau-readout.csv` for each completed tableau case in
addition to the original evolution-only `benchmark.csv`. Each readout
process measures one evolution, one amplitude-index build, and 2,048 basis
amplitude lookups on that index. It prepares the existing correctness probe
addresses before timing and cycles through them in the same order on both
builds. The lookup time is for the whole batch. The end-to-end timer starts
with tableau evolution and ends after the final lookup. Sampling and editor
rendering are outside the measurement. Readout runs have their own process
peaks so the original evolution-only memory metric remains comparable.

To record a contemporaneous readout baseline, export the pre-packed source
(`bd7dce3`) to a scratch directory, copy in the current
`examples/audit_benchmark.rs`, and restore the old tableau payload estimate
in that scratch copy. The original archive already contains evolution times.
It did not time readout, so the old readout phases require a fresh build.

```sh
replay_dir="$PWD/target/audit-packed-replay"
before_core="$replay_dir/before-source/crates/quantsim_core"
mkdir -p "$replay_dir/before-source"
git archive bd7dce3 crates/quantsim_core | tar -x -C "$replay_dir/before-source"
printf '\n[workspace]\n' >> "$before_core/Cargo.toml"
sed 's/StabilizerState::packed_payload_bytes(n)/2 * n * (2 * 8 * n.div_ceil(64) + 1)/' \
  crates/quantsim_core/examples/audit_benchmark.rs > "$before_core/examples/audit_benchmark.rs"
CARGO_TARGET_DIR="$replay_dir/before-target" cargo build --release --locked --offline \
  --manifest-path "$before_core/Cargo.toml" --example audit_benchmark
CARGO_TARGET_DIR="$replay_dir/current-target" \
  python3 docs/benchmarks/run.py --offline --out "$replay_dir" \
  --before-binary "$replay_dir/before-target/release/examples/audit_benchmark"
python3 docs/benchmarks/compare-audit.py "$replay_dir"
```

The comparison writes side-by-side medians in `evolution-comparison.csv`
(archived audit and replay) and `readout-comparison.csv` (fresh pre-packed
and packed runs). Use a different replay directory to retain earlier output.

The November 27, 2026 gate-packing replay used the same Apple M1 Max as
the archived audit and still built the amplitude index from unpacked rows. Selected tableau cases below show the median of three fresh native
release processes per implementation. All times are in microseconds.

| Circuit | Evolution, before → packed | Index build, before → packed | 2,048 lookups, before → packed | End to end, before → packed |
| --- | ---: | ---: | ---: | ---: |
| GHZ 128 forward | 54.4 → 14.0 | 45.9 → 47.8 | 11.4 → 11.5 | 111.7 → 74.5 |
| GHZ 512 forward | 493.4 → 46.0 | 765.8 → 776.0 | 10.7 → 11.3 | 1,270.0 → 833.7 |
| GHZ 1,024 forward | 2,728.4 → 111.0 | 3,060.5 → 3,111.5 | 11.0 → 10.3 | 5,874.8 → 3,237.9 |
| GHZ 1,024 forward and reverse | 5,093.8 → 158.0 | 650.5 → 674.0 | 8.3 → 7.7 | 5,752.9 → 832.4 |
| Sycamore-layout phase echo 53 | 27.0 → 7.7 | 4.2 → 4.8 | 50.5 → 49.4 | 82.3 → 63.9 |

For the 1,024-qubit forward GHZ, constructing the index took about 96% of
the packed run. The reversal restores the zero state and yields a cheaper
index on this circuit, so more of the evolution improvement carries through
to the end-to-end result. The forward GHZ peak requested heap
above the prepared workload and probe addresses rose from 436 to 643 KiB.

### Direct packed amplitude indexing

A follow-up reran all 32 tableau readout cases with the same 2,048 probe
lookups. Both builds used packed gate evolution. The earlier build unpacked
stabilizers before elimination. The direct index eliminated on packed columns
and materialized only the rows used to translate between supported outcomes.
If zero satisfies all diagonal constraints, it can skip diagonal elimination.

For the 1,024-qubit forward GHZ, index construction fell from **3,185 to
43.7 µs**, and end-to-end time fell from **3,314 to 167 µs**. The same
1,024-qubit circuit followed by its inverse went from **846 to 201 µs** end
to end. Peak requested heap for forward GHZ rose from **643 to 770 KiB**
above the prepared workload and probe addresses.

A separate nine-circuit replay used the same input files as the Stim
comparison. Scrambled H/S/CX cases with 128–1,024 qubits took 5–9% longer
end to end with the direct packed index. The 2,048-qubit case was nearly
flat. The two Quantsim builds agreed bit for bit on the checked amplitudes
and in order on 64 seeded shots from each circuit. Stim time in that
comparison covers tableau evolution.

### Packed row elimination for crowded columns

The column implementation applies each dense pivot across many qubit
columns, repeatedly reading target mask words and updating the phase
planes. The tuned implementation checks the density of three X columns
at widths of 64 or more. When any sampled column is at least one-eighth
full, it transposes the packed stabilizer half in 64×64 tiles and
eliminates on contiguous packed rows. For each target row one loop updates
its X and Z words and accumulates the phase parity. Sparse GHZ states
continue through the column implementation.

In a fresh run of the same nine circuits, the tuned index lowered
end-to-end time by **8–21%** across the four scrambled cases relative to
the column-only implementation. At 1,024 qubits the index build fell from
**11.15 to 6.14 ms**, and the run fell from **25.42 to 20.18 ms**.
The 1,024- and 4,096-qubit GHZ runs retained approximately **18× and 43×**
speedups over the unpacked-index baseline. All three builds produced the
same inspected amplitudes and ordered seeded shots.

### Packed amplitude lookup

Dense readout retains the packed translation rows from elimination and
indexes them by their highest X bit. Each lookup jumps to its highest
unmatched bit and updates the packed outcome and phase together. Registers
through 4,096 wires use a stack workspace. Wider registers use a heap
workspace. Sparse states keep the earlier lookup path. Seeded sampling
continues to draw in ascending physical-pivot order using the X masks.

In the matched nine-circuit suite, the 2,048-qubit scrambled lookup batch
fell from **40.86 to 19.74 ms** and the full run fell from **92.58 to
71.43 ms**. The four scrambled cases improved **1.30–1.76×** end to end.
GHZ medians stayed within about 5% of the previous build. The two builds
matched all checked amplitude components bit for bit and all checked
seeded shots in order. Stim timings in this suite cover evolution only.

### Blocked elimination for wide dense indexes

Dense X elimination at widths of 256 or more processes up to six pivots
per block. It selects the pivots using byte-sized residuals, then
precomputes the packed row product for each pivot pattern. A remaining
row needs at most one full-width multiplication per block. Each product
carries the exact modulo-four phase. The final rows and diagonal
constraints use scalar elimination. Sparse circuits stay on the existing
packed column path.

In the nine-circuit replay, the 2,048-qubit scrambled index build fell
from **38.54 to 19.78 ms** and end-to-end time fell from **59.76 to
41.41 ms**. The 1,024-qubit scrambled run fell from **13.25 to 11.26
ms** end to end. The GHZ medians stayed within 4% of their matched
baseline. Checked amplitude values and seeded shot order matched.

### Experimental quadratic phase index

The opt-in Cargo feature `quadratic-stabilizer-index` reduces the X pivots
above their rows for dense states with at most eight nonpivot wires. It
uses those wires as parity constraints on the support and evaluates the
relative phase as linear and quadratic terms in the chosen pivot bits.
Sparse states use their existing index.

A separate replay measures index construction and lookup for batches of
1, 64, and 2,048 queries. The two address sequences use the audit's sparse
probes and a seed-fixed stream of dense addresses, respectively. For
2,048-qubit scrambled states and 2,048 lookups, total readout fell from
**36.30 to 22.40 ms** on sparse addresses and **53.21 to 28.81 ms** on
dense addresses. The additional construction took roughly 2.5 ms on
this state, making the experimental path slower at batches of 1 and
64. Both builds returned the same checked amplitude bits and seeded
sample sequence.

### Batched quadratic lookup over GF(2)

`StabilizerAmplitudes::amplitudes_wide` returns amplitudes in input order.
With `quadratic-stabilizer-index` enabled, large, mostly dense batches use
Four Russians tables to multiply packed address panels by the quadratic
phase matrix. Each lookup needs only the rowwise parity of that product
against its address. The kernel accumulates those parities without storing
an entire intermediate matrix. Small or mostly sparse batches use the
scalar lookup. The dispatch tests at least 256 addresses and requires a
majority of eight sampled addresses to have at least one quarter of the
register bits set.

On the 2,048-qubit scrambled circuit, 2,048 dense lookups fell from
**6.23 to 1.48 ms**. Including index construction, the total fell from
**28.19 to 23.53 ms**. The comparison materializes the same ordered
output vector for both methods and excludes circuit evolution and address
generation. Every checked amplitude and seeded sample matched.

### Fused panel products and singleton readout

A sweep of four- through eight-bit elimination panels kept the six-bit
width for both passes. Panel entries now write the X and Z words and
accumulate the phase parity directly from the inputs in place of copying
the previous entry before updating it. In the November 28, 2026 replay,
this lowered the four scrambled end-to-end medians by **1.7–5.3%**. On
the 2,048-qubit dense batch it cut index construction from **22.24 to
21.66 ms**. Lookup stayed near **1.5 ms**.

A state with no translation rows has one supported address. The scalar
lookup compares the requested address directly with that reference after
checking bounds. On the 53-qubit Sycamore-layout phase echo, this cut
2,048 amplitude reads from **70.5 to 10.8 µs** and the full run from
**79.6 to 21.6 µs**. GHZ medians stayed within **1.8%** and scrambled
medians within **0.2%** of their matched baselines.

### Matched Clifford results after the singleton fast path

The November 28, 2026 replay used the same nine circuits on the Apple
M1 Max, Stim 1.16.0 (`e2fc1ec`), and a Quantsim release build with
`quadratic-stabilizer-index` enabled. The figures are medians of 21 fresh
processes per engine and circuit, in milliseconds. Quantsim includes
tableau evolution, index construction, and 2,048 scalar amplitude reads.
Stim measures tableau evolution. The ratio divides the Quantsim time
by the Stim time.

| Circuit | Qubits | Gates | Quantsim before singleton path | Quantsim with singleton path | Stim | Runtime ratio |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Sycamore phase echo | 53 | 107 | 0.0796 | 0.0216 | 0.0060 | 3.57× |
| GHZ | 128 | 128 | 0.0324 | 0.0327 | 0.0070 | 4.70× |
| GHZ | 512 | 512 | 0.0771 | 0.0758 | 0.0365 | 2.08× |
| GHZ | 1,024 | 1,024 | 0.1879 | 0.1905 | 0.1176 | 1.62× |
| GHZ | 4,096 | 4,096 | 1.8647 | 1.8430 | 1.5483 | 1.19× |
| Scrambled | 128 | 4,608 | 0.2888 | 0.2891 | 0.1053 | 2.75× |
| Scrambled | 512 | 18,432 | 1.7658 | 1.7675 | 0.6295 | 2.81× |
| Scrambled | 1,024 | 36,864 | 6.5949 | 6.5977 | 1.8816 | 3.51× |
| Scrambled | 2,048 | 73,728 | 30.5121 | 30.4940 | 5.9359 | 5.14× |

The before and after Quantsim builds matched **25,701 amplitudes bit for
bit** and **832 seeded shots in order** across the matched circuits,
scrambled adjoint controls, and dense batches.

### Matched Clifford evolution and amplitude readout (2026-11-28)

This replay used the same circuit files, Stim 1.16.0 binary and release harness as the singleton comparison, with 21 fresh processes per engine and circuit in rotating order. Validation now checks occupied wires with a bounded bitmap and a sparse overflow set. Dense elimination panels precompute the parity of each pair of pivots so every subset product can recover its crossing phase from a small mask.

All times are medians in milliseconds. Evolution includes construction and validation after parsing. Quantsim’s full run also builds the amplitude index and returns 2,048 scalar probes. Both Quantsim builds enabled the quadratic index.

| Circuit | Wires | Prior Quantsim evolution | New Quantsim evolution | Stim evolution | Prior Quantsim full | New Quantsim full |
|---|---:|---:|---:|---:|---:|---:|
| sycamore-echo | 53 | 0.00617 | 0.00350 | 0.00521 | 0.01825 | 0.01550 |
| ghz | 128 | 0.01079 | 0.00517 | 0.00592 | 0.02858 | 0.02287 |
| ghz | 512 | 0.04133 | 0.02183 | 0.03146 | 0.06429 | 0.04492 |
| ghz | 1024 | 0.11388 | 0.07042 | 0.09888 | 0.16696 | 0.12112 |
| ghz | 4096 | 1.07975 | 0.91733 | 1.31321 | 1.62475 | 1.45154 |
| scrambled | 128 | 0.12012 | 0.08008 | 0.08771 | 0.24067 | 0.20071 |
| scrambled | 512 | 0.55521 | 0.36854 | 0.52321 | 1.46754 | 1.27904 |
| scrambled | 1024 | 1.45767 | 1.07675 | 1.57662 | 5.50579 | 5.12517 |
| scrambled | 2048 | 4.20162 | 3.43583 | 4.92425 | 25.45079 | 24.78892 |

The 2,048-wire scrambled index took 21.13 ms, versus 21.08 ms before both changes. The final readout replay compared 33,893 amplitudes bit for bit and 832 seeded shots in order against the prior Quantsim build. These figures describe noiseless tableau evolution and amplitude queries. Repeated noisy shots and detector sampling are separate benchmarks.

### Direct quadratic evolution and fixed-width row multiplication (2026-11-28)

An experimental runner maintained affine support constraints and a quadratic phase polynomial on the physical output bits through each Clifford gate. In seven fresh processes, the median time to construct this representation on the 2,048-wire scrambled circuit was **280.27 ms**, even before amplitude queries. It reproduced every phase-aligned amplitude on both 10-wire controls, and all 96 probes per benchmark circuit. The prototype used the tableau reference to fix global phase and draw supported probe addresses. Its timings exclude both operations. Repeated Hadamards can require updating many pairwise phase coefficients. This implementation stays experimental.

The retained change specializes dense panel multiplication when each bit plane of a row occupies 32 words (1,985–2,048 wires). A replay of 21 fresh processes per circuit and engine measured **21.06 → 19.20 ms** for index construction and **24.58 → 22.73 ms** including evolution and 2,048 scalar reads at 2,048 wires. The other eight circuits saw small increases in full-run medians, ranging from 0.3% to 4.3%. The attempted 8- and 16-word specializations also slowed index construction and were dropped. The suite matched 33,893 amplitude probes and 832 ordered seeded samples against the prior build. Four extra scrambled controls at 1,984, 1,985, 2,047 and 2,049 wires matched across the dispatch boundaries.

### Paired elimination panels (2026-11-28)

For dense indexes spanning 32 packed words per bit plane (1,985–2,048 wires), forward elimination selects up to twelve pivots, builds two six-pivot product tables and updates each target row once. A high-panel product can change which low-panel product the row needs. The lookup accounts for that change and carries the intermediate Z bits into the second phase calculation. The quadratic index uses the same paired update during backward elimination. The second table stores 32 KiB of packed products. The 512- and 1,024-wire experiments favored the previous single-panel loop.

Median milliseconds from 21 fresh processes per engine and circuit, rotating engine order, on the same M1 Max. Full Quantsim time includes tableau evolution, index construction and 2,048 scalar amplitude reads. Stim 1.16.0 measures tableau evolution. Both Quantsim builds enabled the quadratic index.

| Circuit | Wires | Quantsim full before | Quantsim full after | Quantsim evolution after | Stim evolution |
|---|---:|---:|---:|---:|---:|
| sycamore-echo | 53 | 0.01596 | 0.01583 | 0.00363 | 0.00529 |
| ghz | 128 | 0.02417 | 0.02125 | 0.00508 | 0.00596 |
| ghz | 512 | 0.04596 | 0.04471 | 0.02208 | 0.03104 |
| ghz | 1024 | 0.12492 | 0.12404 | 0.07121 | 0.10167 |
| ghz | 4096 | 1.41792 | 1.42321 | 0.88475 | 1.30787 |
| scrambled | 128 | 0.20225 | 0.20062 | 0.08092 | 0.08783 |
| scrambled | 512 | 1.27988 | 1.28408 | 0.36804 | 0.52242 |
| scrambled | 1024 | 5.13854 | 5.16892 | 1.06283 | 1.56675 |
| scrambled | 2048 | 22.78633 | 21.03142 | 3.38533 | 4.92067 |

The 2,048-wire scrambled index build fell from 19.20 to 17.50 ms. The replay matched 33,893 amplitude probes bit for bit and 832 seeded shots in order. Additional controls at 1,984, 1,985, 2,047 and 2,049 wires matched on 10,379 amplitude probes and 256 seeded shots.

### Selecting panel pivots with parity masks (2026-11-28)

During forward elimination each panel column keeps a small mask. The parity of that mask against a candidate row’s original bits gives the bit that would remain after applying the pivots already selected. Choosing a pivot updates at most eleven masks. The old implementation updated the residual bits in every remaining row after each pivot. Empty panels can be skipped as soon as all their remaining X patterns are known to be zero.

In a panel width sweep (4–8 bits per table), the original six-bit choice gave the lowest median index time at 2,048 wires. The parity-mask experiment retained that choice. The following replay uses the same nine circuits, 21 fresh processes per engine and circuit in rotating order and the quadratic index feature on the M1 Max. Quantsim totals include evolution, index construction and 2,048 scalar amplitude queries. Values are medians in milliseconds.

| Circuit | Wires | Prior Quantsim total | New Quantsim total | Prior index | New index | New evolution | Stim evolution |
|---|---:|---:|---:|---:|---:|---:|---:|
| sycamore-echo | 53 | 0.01575 | 0.01467 | 0.00292 | 0.00287 | 0.00263 | 0.00529 |
| ghz | 128 | 0.02154 | 0.02187 | 0.00313 | 0.00442 | 0.00433 | 0.00613 |
| ghz | 512 | 0.04450 | 0.04462 | 0.01071 | 0.01167 | 0.02113 | 0.03129 |
| ghz | 1024 | 0.12246 | 0.12275 | 0.03942 | 0.04017 | 0.06975 | 0.09871 |
| ghz | 4096 | 1.42342 | 1.42879 | 0.51283 | 0.52400 | 0.88921 | 1.31129 |
| scrambled | 128 | 0.20054 | 0.20363 | 0.06579 | 0.06621 | 0.08021 | 0.08817 |
| scrambled | 512 | 1.28167 | 0.85404 | 0.84362 | 0.41642 | 0.36696 | 0.52296 |
| scrambled | 1024 | 5.16962 | 3.34542 | 3.97833 | 2.16575 | 1.06183 | 1.56567 |
| scrambled | 2048 | 21.06167 | 13.45146 | 17.52454 | 9.90233 | 3.39217 | 4.92312 |

At 2,048 wires, additional rank-64 and rank-1,024 controls used CX layers around Hadamards on the indicated number of wires. Index medians across seven runs fell from 3.59 to 1.71 ms and 10.21 to 4.33 ms, respectively. All nine benchmark circuits, scrambled adjoint controls and dense query batches matched the previous build on 33,893 amplitude probes and 832 ordered seeded shots.

### Matched Clifford benchmarks above 10,000 qubits (2026-11-28)

Apple M1 Max, Stim 1.16.0 (64-bit backend, commit `e2fc1ec`) and the working-tree Quantsim release build with the quadratic stabilizer index. Both engines consumed identical Stim-format inputs. GHZ used the doubling tree. Scrambled used the existing seed-53 generator with 24 rounds of H/S gates and shuffled disjoint CX pairs. Seven fresh processes per circuit and mode ran sequentially in rotating order. Each engine's evolution timer starts after parsing and includes initialization and execution. A separate Quantsim run includes evolution, index construction and 2,048 scalar amplitude probes. The measured totals are medians of whole runs. [Raw measurements](stim-10k.csv)

| Circuit | Qubits | Gates | Quantsim evolution (ms) | Stim evolution (ms) | Quantsim index (ms) | 2,048 queries (ms) | Quantsim full (ms) | Evolution peak RSS, Quantsim / Stim (MiB) | Quantsim full peak RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| ghz | 10,240 | 10,240 | 6.10 | 8.84 | 4.68 | 0.022 | 10.82 | 54.0 / 52.1 | 88.6 |
| ghz | 12,288 | 12,288 | 9.12 | 15.90 | 7.02 | 0.026 | 15.96 | 76.4 / 74.1 | 126.0 |
| scrambled | 10,240 | 368,640 | 100.57 | 136.01 | 1,555.46 | 0.603 | 1,656.27 | 123.2 / 66.2 | 158.0 |
| scrambled | 12,288 | 442,368 | 154.24 | 228.64 | 2,699.88 | 0.692 | 2,854.92 | 153.3 / 96.6 | 203.3 |

Peak RSS is the median process high-water mark measured by macOS `wait4` and includes parsing, circuit storage, simulator and runtime. Every single-wire Z marginal matched across engines on all four cases. The GHZ endpoint amplitudes, one off-support address and 64 seeded samples per width also passed analytical checks in Quantsim. An independent GF(2) rank calculation on the inputs gave X ranks 10,239 and 12,287 for the scrambled states. Their supported magnitudes are therefore 2^(-5119.5) and 2^(-6143.5). Both underflow in binary64, confirmed at the supported reference addresses. The query timings above measure the API work even when the returned numerical value is zero.

The exact stabilizer readout was checked on the same scrambled input files. Scalar and batched lookups returned support ranks 10,239 and 12,287 at the reference addresses with zero quarter turns of phase. At each width, 256 propagated Pauli generators supplied relative phase checks and a dependent X column supplied single-wire flips across the support boundary. Both APIs passed all 515 address checks per width, including an out-of-register address. These correctness checks ran outside the benchmark timers. Use `StabilizerAmplitudes::exact_amplitude_wide` or `exact_amplitudes_wide` to obtain these values.

### Matched Clifford benchmarks at 20,480 qubits (2026-11-28)

The M1 Max replay used Stim 1.16.0 (64-bit backend, `e2fc1ec`) and the Quantsim release build with `quadratic-stabilizer-index`. Both engines read the same doubling-tree GHZ and seed-53, 24-round scrambled inputs. Seven fresh processes per mode ran sequentially in rotating order. Evolution timings start after parsing and include tableau initialization. The separate full Quantsim run builds the index and queries 2,048 basis addresses via `exact_amplitude_wide`. The 10k replay used floating-point lookups. Peak RSS includes parsing, circuit storage and runtime. Values are medians. [Raw measurements](stim-20k.csv)

| Circuit | Gates | Quantsim evolution (ms) | Stim evolution (ms) | Quantsim index (ms) | 2,048 exact queries (ms) | Quantsim full (ms) | Evolution peak RSS, Quantsim / Stim (MiB) | Quantsim full peak RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ghz | 20,480 | 24.81 | 37.64 | 19.81 | 0.041 | 43.56 | 205.8 / 202.2 | 343.2 |
| scrambled | 737,280 | 425.09 | 546.83 | 11,992.49 | 2.925 | 12,419.03 | 322.7 / 231.5 | 459.5 |

All 40,960 single-wire Z marginals matched across engines. GHZ checks included both endpoint amplitudes, one impossible address and 64 seeded shots. Independent propagation of binary stabilizer generators on the scrambled input gave support rank 20,478. Scalar and batched exact readouts passed 515 address checks, including relative phases from 256 propagated generators. The supported reference amplitude is 2^(-10239), which rounds to zero in binary64.

### Compact read-only stabilizer index at 20,480 wires

On the seed-53, rank-20,478 scrambled circuit, the quadratic index now stores the affine support constraints, linear phases and a word-aligned upper triangle of pair coefficients. Construction compacts the triangle in the reducer’s own allocation. The consuming API also reuses the tableau’s X buffer during transposition and releases its Z buffer before elimination. The borrowed API keeps the caller’s tableau available.

Five alternating release-process runs per version on the M1 Max used the same saved circuit, 2,048 scalar probes from the original suite and a seed-fixed batch of 2,048 dense addresses. Both use exact amplitudes. Retained memory is the live requested heap attributable to the finished index after releasing the tableau. Peak build heap includes the input tableau and construction scratch. The circuit was dropped before the build. Process RSS includes the earlier parsing and evolution. Timings exclude parsing, evolution and address generation. [Individual measurements](stabilizer-compact-index.csv)

| 20,480-wire scrambled circuit | Previous index | Compact index, consuming tableau |
|---|---:|---:|
| Retained index (MiB) | 100.342 | 25.571 |
| Peak build heap (MiB) | 300.500 | 200.029 |
| Process peak RSS (MiB) | 466.562 | 364.766 |
| Index construction (s) | 12.023 | 12.064 |
| 2,048 scalar probes (ms) | 2.919 | 0.983 |
| 2,048 dense batch probes (ms) | 76.567 | 67.080 |

A second five-run comparison measured 25.571 MiB retained and 300.508 MiB peak build heap with the borrowed constructor. The consuming index is 2.3% above the 25.004 MiB information benchmark for the family of pure stabilizer states at this width. The excess includes row offsets, pivot metadata and word alignment. The stored representation was checked on 515 independent support, phase and bounds probes. Another 2,048 dense exact batch results and 64 seeded samples in sequence matched the previous build.

### Adaptive panels for stabilizer index construction (2026-11-28)

The packed reducer groups adjacent pivot columns into panels. The initial implementation used a crossover of 4,096 remaining rows to select eight pivots per panel and reuse up to 256 precomputed row products. Below that threshold it uses six pivots and up to 64 products. The existing paired kernel for 32-word rows keeps its two six-pivot tables. Dispatch uses the matrix dimensions during elimination. The finished index supports the same exact scalar and batched amplitudes and sampling.

Release builds on the M1 Max consumed identical evolved tableaus in alternating fresh processes. Values are medians. Construction excludes circuit parsing, evolution and lookup. The final column measures a separate batch of 2,048 dense exact queries. [Individual measurements](stabilizer-adaptive-panels.csv)

| Circuit | Qubits | Runs per build | Previous construction | Adaptive construction | Dense lookup, previous / adaptive |
|---|---:|---:|---:|---:|---:|
| GHZ | 20,480 | 3 | 21.43 ms | 21.90 ms | 0.332 / 0.303 ms |
| Scrambled | 2,048 | 7 | 10.28 ms | 10.31 ms | 1.480 / 1.463 ms |
| Scrambled | 10,240 | 5 | 1.498 s | 1.253 s | 32.72 / 32.65 ms |
| Scrambled | 20,480 | 5 | 12.289 s | 9.595 s | 68.62 / 67.90 ms |

The 20,480-qubit scrambled index retained 25.571 MiB and construction peaked at 200.029 MiB of requested heap in both versions.

A control build kept single panels at eight pivots throughout elimination. At 512 qubits the adaptive and fixed-eight builds took 0.416 and 0.429 ms respectively. At 1,024 qubits fixed-eight was quicker (2.035 vs 2.135 ms), as it was at 10,240 (1.230 vs 1.275 s). At 20,480 the builds were within 0.1% of each other. The wider panels account for the large-circuit gain. The following sweep revisits that initial 4,096-row crossover. [Control measurements](stabilizer-panel-controls.csv)

On a 10,240-qubit circuit with support rank 64, construction fell from 59.62 to 49.14 ms. On this circuit and the 20,480-qubit scrambled circuit, 2,048 exact amplitudes and 64 ordered shots (seed 53) per circuit matched the previous index. The large scrambled circuit also passed 515 independent support, phase and bounds checks.

### Allocation profile of the 20,480-qubit scrambled loader (2026-11-28)

The loader expands 737,280 gates into 48 step buffers with a total capacity of 1,179,648 operation slots. On the M1 Max the original operation occupied 160 bytes. Every target list fit inline. For seven rotating parse-only trials, a separate global allocator meter counted successful allocations (excluding reallocations) and tracked requested live and peak bytes. Replacing the temporary target vector with direct inline construction reduced allocation calls from 983,066 to 245,786. Post-load requested bytes stayed at 188,792,491, while median process peak RSS moved from 124.0 to 122.6 MiB. Enabling SmallVec’s union feature also left the record size at 160 bytes. Reserved heap capacity includes pages the process may never touch. [Allocation controls](loader-allocation-controls.csv)

An isolated prototype moved the optional explicit gate matrix behind a box. Built-in Clifford operations carry an empty matrix field, so these circuits incurred no additional matrix allocations. The record shrank to 88 bytes, step capacity to 99 MiB from 180 MiB, and total post-load requested heap to 103,857,835 bytes. The uninstrumented parse-only high-water mark fell from 124.1 to 83.7 MiB relative to the preceding matched replay. The public Rust matrix field changes type and custom matrices acquire a separate allocation, so adoption needs an API decision and measurements on matrix-heavy circuits. [Prototype patch](boxed-operation-matrix.patch)

The same saved circuits, Stim binary and release timing boundaries as the preceding replay were used below. Medians cover 21 processes per engine for the original nine fixtures and seven per engine above 10,000 qubits. Runtime is tableau initialization and evolution after parsing. RSS includes parsing. All 95,541 timed-circuit Z marginals matched Stim, and the two 10-qubit control state vectors agreed to within 1.73e-8 in phase-aligned L2 norm. [Individual timings, RSS and circuit hashes](stim-boxed-operation.csv)

| Circuit | Qubits | Gates | Quantsim prototype (ms) | Stim (ms) | Runtime ratio (Q/S) | Peak RSS, Quantsim / Stim (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| Sycamore phase echo | 53 | 107 | 0.0037 | 0.0057 | 0.64× | 2.0 / 2.0 |
| GHZ | 128 | 128 | 0.0056 | 0.0066 | 0.85× | 2.1 / 2.0 |
| GHZ | 512 | 512 | 0.0231 | 0.0333 | 0.69× | 2.3 / 2.1 |
| GHZ | 1,024 | 1,024 | 0.0751 | 0.1095 | 0.69× | 2.8 / 2.5 |
| GHZ | 4,096 | 4,096 | 0.9855 | 1.3920 | 0.71× | 10.7 / 10.0 |
| GHZ | 10,240 | 10,240 | 6.1103 | 9.2712 | 0.66× | 53.3 / 52.1 |
| GHZ | 12,288 | 12,288 | 9.3291 | 16.1380 | 0.58× | 75.5 / 74.1 |
| GHZ | 20,480 | 20,480 | 26.3039 | 40.1969 | 0.65× | 204.4 / 202.2 |
| Scrambled | 128 | 4,608 | 0.0811 | 0.0935 | 0.87× | 2.7 / 2.2 |
| Scrambled | 512 | 18,432 | 0.3337 | 0.5548 | 0.60× | 4.2 / 3.0 |
| Scrambled | 1,024 | 36,864 | 0.9930 | 1.6162 | 0.61× | 6.4 / 3.6 |
| Scrambled | 2,048 | 73,728 | 3.2120 | 5.0889 | 0.63× | 11.3 / 5.8 |
| Scrambled | 10,240 | 368,640 | 121.8189 | 165.1601 | 0.74× | 88.4 / 66.2 |
| Scrambled | 12,288 | 442,368 | 170.3227 | 255.1340 | 0.67× | 116.6 / 96.8 |
| Scrambled | 20,480 | 737,280 | 442.2022 | 570.6592 | 0.77× | 284.3 / 231.5 |

### Matched evolution replay after panel tuning (2026-11-28)

Apple M1 Max, working-tree Quantsim release with the quadratic index feature and Stim 1.16.0 (64-bit backend). Both engines read the same saved circuit. Each time is the median for tableau initialization and gate evolution after parsing. The timer excludes index construction and amplitude queries. Peak RSS includes parsing and circuit storage. Engine order alternated across fresh processes, with 21 trials per engine on the original nine cases and seven at the larger widths. Five parse-only trials per engine and circuit measured the process high-water mark before initialization. [Individual trials and input hashes](stim-matched-evolution.csv)

| Circuit | Qubits | Gates | Quantsim (ms) | Stim (ms) | Runtime ratio (Q/S) | Peak RSS, Quantsim / Stim (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| Sycamore phase echo | 53 | 107 | 0.0043 | 0.0062 | 0.70× | 2.1 / 2.0 |
| GHZ | 128 | 128 | 0.0058 | 0.0068 | 0.85× | 2.1 / 2.0 |
| GHZ | 512 | 512 | 0.0230 | 0.0333 | 0.69× | 2.4 / 2.1 |
| GHZ | 1,024 | 1,024 | 0.0750 | 0.1051 | 0.71× | 2.8 / 2.5 |
| GHZ | 4,096 | 4,096 | 0.9504 | 1.4151 | 0.67× | 10.9 / 10.0 |
| GHZ | 10,240 | 10,240 | 6.5840 | 9.2358 | 0.71× | 54.0 / 52.1 |
| GHZ | 12,288 | 12,288 | 12.5578 | 16.1252 | 0.78× | 76.4 / 74.1 |
| GHZ | 20,480 | 20,480 | 28.1702 | 40.1044 | 0.70× | 205.8 / 202.2 |
| Scrambled | 128 | 4,608 | 0.0854 | 0.0943 | 0.91× | 3.0 / 2.2 |
| Scrambled | 512 | 18,432 | 0.4039 | 0.5583 | 0.72× | 5.5 / 3.0 |
| Scrambled | 1,024 | 36,864 | 1.1870 | 1.6964 | 0.70× | 8.7 / 3.6 |
| Scrambled | 2,048 | 73,728 | 3.9228 | 5.3091 | 0.74× | 16.3 / 6.5 |
| Scrambled | 10,240 | 368,640 | 117.3803 | 153.6356 | 0.76× | 123.2 / 66.2 |
| Scrambled | 12,288 | 442,368 | 175.0932 | 256.7051 | 0.68× | 154.3 / 96.6 |
| Scrambled | 20,480 | 737,280 | 450.3635 | 576.6934 | 0.78× | 324.1 / 231.5 |

The 20,480-qubit scrambled parse-only peaks were 124.1 MiB for Quantsim and 31.5 MiB for Stim. The 92.6 MiB difference was already visible at parsing. Quantsim’s harness expands grouped targets into individual operations with owned target vectors. Allocation attribution within that representation remains unmeasured. A separate 15-trial interleaved GHZ replay gave 9.45 / 16.01 ms at 12,288 qubits versus 12.56 / 16.13 ms in the primary run. All 95,541 single-wire Z marginals matched across the timed circuits. The two additional 10-qubit controls reproduced the phase-aligned state vectors within 1.73e-8 in L2 norm.

### Contiguous native workers during forward elimination (2026-11-28)

All configurations include the integrated native four-worker backward pass for eligible panels. Its pool is initialized on first use, shared across index builds and falls back to calling-thread execution if thread creation fails. WebAssembly stays sequential. Production uses the measured four-worker configuration in both passes. Forward elimination partitions the independent applications of a finished product table to the remaining rows. Pivot selection, row swaps, pivot elimination, product construction and the scalar tail run on the calling thread. Workers update disjoint rows and their matching phase bytes, then join before pivot selection resumes. [Four-worker forward prototype against the integrated backward pass](stabilizer-forward-workers.patch)

| Circuit | Qubits | Gates | Serial forward (ms) | 1 forward worker (ms) | 2 forward workers (ms) | 4 forward workers (ms) |
|---|---:|---:|---:|---:|---:|---:|
| GHZ | 20,480 | 20,480 | 22.846 | 23.710 | 23.760 | 23.514 |
| Scrambled | 512 | 18,432 | 0.491 | 0.504 | 0.504 | 0.509 |
| Scrambled | 2,048 | 73,728 | 12.103 | 12.354 | 12.322 | 12.318 |
| Scrambled | 10,240 | 368,640 | 964.526 | 973.097 | 683.986 | 575.012 |
| Scrambled | 20,480 | 737,280 | 6,653.805 | 6,942.076 | 4,763.891 | 4,079.268 |

Each number is the median wall time to consume the evolved tableau and build its amplitude index on the M1 Max. Fresh processes include first-use pool initialization and all panel joins. Only the two wide scrambled cases use worker ranges, with more than 32 packed words and at least 512 target rows per dispatched panel. The serial forward baseline runs on the caller. The one- and two-worker forward variants use a separate explicitly sized forward pool, while the four-worker variant shares the four-thread pool with the backward pass. Variants ran in balanced groups of four, with 5, 17, 13, 8 and 4 trials per variant respectively. [Individual build and readout trials](stabilizer-forward-workers.csv)

| Pass at 20,480 scrambled qubits | Serial forward (s) | 1 forward worker (s) | 2 forward workers (s) | 4 forward workers (s) |
|---|---:|---:|---:|---:|
| Forward | 4.497 | 4.726 | 2.555 | 2.110 |
| Backward | 2.040 | 2.037 | 2.029 | 2.037 |

The pass timers use four additional fresh-process rounds per variant. In the shared-pool variant the first initialization cost falls in the forward timer; in the serial forward baseline it falls in backward. Four forward workers changed the largest circuit's forward time by -53.1% and the uninstrumented full index time by -38.7%. [Pass timings](stabilizer-forward-workers-stages.csv)

All four configurations agreed with the previous fully sequential implementation on 10,240 exact amplitudes and 320 ordered seed-53 shots. Scalar and batched lookups agreed at every address, and the largest circuit's complete output matched its archived reference byte for byte. The four-forward-worker prototype also passed 515 independently derived support and phase checks and matched scalar elimination for every packed row and phase on a 2,113-qubit input with missing pivots. Both core feature configurations passed their tests, and the integrated implementation passed its WebAssembly compile check.

### Native workers over contiguous backward target rows (2026-11-28)

The experiment partitions eligible panels into up to one contiguous range per worker. Each range updates its own target rows and phases with the production sparse X and dense Z kernel. Workers share an immutable product table and finish before the next panel begins. The prototype creates one dedicated Rayon pool per eligible index build, with its size set by `RAYON_NUM_THREADS`. The cutoff of at least 512 target rows and more than 32 packed words was chosen for this experiment. Smaller panels and WebAssembly use the sequential path. [Experimental patch](stabilizer-backward-workers.patch)

| Circuit | Qubits | Gates | Production (ms) | 1 worker (ms) | 2 workers (ms) | 4 workers (ms) |
|---|---:|---:|---:|---:|---:|---:|
| GHZ | 20,480 | 20,480 | 20.711 | 21.059 | 21.009 | 21.989 |
| Scrambled | 512 | 18,432 | 0.416 | 0.420 | 0.407 | 0.409 |
| Scrambled | 2,048 | 73,728 | 10.326 | 10.171 | 10.133 | 10.113 |
| Scrambled | 10,240 | 368,640 | 1,043.373 | 1,023.768 | 883.045 | 844.197 |
| Scrambled | 20,480 | 737,280 | 9,379.350 | 9,121.857 | 6,947.932 | 6,682.848 |

Fresh release processes on the M1 Max read identical saved circuits. Times cover the consuming index build after evolution, including pool startup, dispatch, panel joins and teardown. Production runs directly on the calling thread. The one-worker candidate uses the same pool dispatch as the two- and four-worker runs. Each group of four trials per variant balances all four positions in the execution order. The five circuits had 5, 17, 13, 8 and 4 trials per variant, respectively. Only the two wide scrambled cases enter the worker path. [Individual index-build and lookup trials](stabilizer-backward-workers.csv)

| 20,480-qubit scrambled | Production (s) | 1 worker (s) | 2 workers (s) | 4 workers (s) |
|---|---:|---:|---:|---:|
| Forward | 4.952 | 4.493 | 4.493 | 4.531 |
| Backward | 4.386 | 4.579 | 2.366 | 2.048 |

Four additional fresh-process rounds per variant used timers around the complete forward and backward passes and checked the configured pool sizes. Compared with the sequential production kernel, the four-worker build changed median backward time by -53.3% and uninstrumented total index time by -28.7% on the largest circuit. Within the identical worker binary, four workers reduced backward time by 55.3% and total index time by 26.7% versus one worker. The separate production and prototype binaries also showed a forward-pass timing difference even though forward reduction remained serial. [Individual pass timings](stabilizer-backward-workers-stages.csv)

All four configurations returned identical results for 10,240 exact amplitude probes and 320 ordered seed-53 shots across the five cases. Scalar and batched lookups agreed at every address, and the largest case reproduced the archived output byte for byte. The four-worker build passed 515 independent support and phase checks at 20,480 qubits and all 89 core library tests. The sequential WebAssembly configuration also passed its compile check.

### Grouping backward target rows by product (2026-11-28)

The prototype splits each wide backward panel's target rows into blocks, buckets their indices by the selected nonidentity product, and processes each bucket in ascending row order. Targets remain in place. Each target uses its original Z bits for its phase crossing and receives the same sparse X and full Z updates. Production keeps its sequential target walk inside each worker’s contiguous range. [Prototype for 1024-row blocks](stabilizer-backward-groups.patch)

On the saved 20,480-qubit scrambled circuit, two screening runs per version in opposite orders gave total index medians of 8.771 s in production and 9.918, 9.823, and 9.738 s at block sizes 64, 256, and 1,024. The fastest grouped size (1,024) advanced to a separate comparison with production. [Block-size sweep](stabilizer-backward-groups-sweep.csv)

| Circuit | Qubits | Gates | Production (ms) | Grouped (ms) | Change |
|---|---:|---:|---:|---:|---:|
| GHZ | 20,480 | 20,480 | 20.388 | 20.200 | -0.9% |
| Scrambled | 512 | 18,432 | 0.412 | 0.415 | +0.7% |
| Scrambled | 2,048 | 73,728 | 10.149 | 10.116 | -0.3% |
| Scrambled | 10,240 | 368,640 | 1,038.546 | 1,089.671 | +4.9% |
| Scrambled | 20,480 | 737,280 | 8,775.799 | 9,728.048 | +10.9% |

Times cover consuming index construction after gate evolution in alternating fresh processes (5, 17, 13, 7 and 3 pairs, respectively). Only the two wide scrambled cases exercise the new loop. [All trials and readout timings](stabilizer-backward-groups.csv)

Three additional alternating pairs on the largest case timed whole passes. Backward reduction took 3.855 s in production and 4.846 s grouped (+25.7%), including 0.204 s spent initializing bucket heads, selecting products and linking row indices. Subtracting the grouping interval on each grouped trial leaves a median of 4.641 s for the remaining backward work, including bucket traversal and row updates. A separate counted replay found 26,107,138 selected rows across 26,884 blocks and 6,570,314 occupied buckets. That gives 3.97 rows per occupied bucket, with 74.8% of applications following another use of the same product in the same bucket. 596,176 buckets contained a single row. These counts describe reuse opportunities. Cache misses were not measured. [Pass and grouping timings](stabilizer-backward-groups-stages.csv)

Across the five cases, both versions agreed on 10,240 exact amplitude queries and all 320 ordered seed-53 shots. Scalar and batch results agreed at each address, and the largest case matched the archived reference byte for byte.

### Compact forward product tables (2026-11-28)

The prototype builds each subset product as the active X prefix followed immediately by the full Z plane. It packs the input pivots once per panel, then uses the shorter stride for both table construction and lookup. The target tableau retains its original row layout. Comparing to the full-stride suffix-skip experiment isolates the change in product layout. [Prototype patch against production](stabilizer-compact-forward.patch)

| Circuit | Qubits | Gates | Production (ms) | Suffix skip (ms) | Compact table (ms) | Compact vs. production |
|---|---:|---:|---:|---:|---:|---:|
| GHZ | 20,480 | 20,480 | 21.483 | 20.267 | 20.568 | -4.3% |
| Scrambled | 512 | 18,432 | 0.428 | 0.442 | 0.452 | +5.6% |
| Scrambled | 2,048 | 73,728 | 10.494 | 10.537 | 10.644 | +1.4% |
| Scrambled | 10,240 | 368,640 | 1,044.654 | 1,210.648 | 1,187.319 | +13.7% |
| Scrambled | 20,480 | 737,280 | 9,345.738 | 10,775.482 | 10,494.594 | +12.3% |

Medians time consuming index construction after gate evolution on the same saved circuits. The three release builds ran in rotating order in fresh processes, with 5, 17, 13, 7 and 3 trials per build respectively. Only the two wide scrambled cases use the compact table. At 20,480 scrambled qubits, compaction changed the suffix-skip time by -2.6% and the production time by +12.3%. Production keeps the full-width forward kernel. [Individual trials, heap and query timings](stabilizer-compact-forward.csv)

| Pass at 20,480 scrambled qubits | Production (s) | Suffix skip (s) | Compact table (s) |
|---|---:|---:|---:|
| Forward | 5.033 | 6.336 | 6.106 |
| Backward | 4.277 | 4.276 | 4.304 |

Three additional rotating trials per build used whole-pass wall clocks. On the 20,480-qubit scrambled input the average stored length of a selected product fell from 5,120 bytes to 4,271 bytes (−16.6%), calculated from the measured selection frequencies. Each version reserved the full workspace for the initial full-width panel. The allocator reported the same 209,745,920-byte peak during index construction in all three versions. The byte counts describe product layout and live heap; hardware cache traffic was not measured. [Pass timings](stabilizer-compact-forward-stages.csv) · [Suffix length frequencies](stabilizer-forward-x-runs.csv)

All three builds matched on 10,240 exact amplitudes and 320 ordered seed-53 shots. The compact build also passed 515 independent support and phase checks on the largest circuit and the core library tests with all features, including agreement with scalar reduction for missing pivots at 2,113 and 2,304 qubits.

### Skipping the zero X suffix during forward reduction (2026-11-28)

On the saved 20,480-qubit seed-53 scrambled circuit, a diagnostic counted each actual product selection in the forward panels and scanned each selected product's X plane, weighted by that count. All 2,771,921,725 zero X words occurred strictly above the panel's pivot word. There were zero interior holes and zero exceptions to the pivot cutoff across 26,105,393 nonidentity applications. The mean suffix occupied 106.18 of 320 words (33.18%); 64.0% of applications could skip at least 64 words. [Application counts by suffix length](stabilizer-forward-x-runs.csv)

The release prototype uses the panel pivot to bound the fused X, Z and phase loop, then XORs Z alone through the suffix. A zero product X word contributes zero to the phase crossing and leaves the target X unchanged. This experiment keeps the existing sparse X backward pass. Production retains the faster full-width forward loop. [Prototype diff](stabilizer-forward-x-prefix.patch)

| Circuit | Qubits | Gates | Previous index build (ms) | Forward suffix skip (ms) | Change |
|---|---:|---:|---:|---:|---:|
| GHZ | 20,480 | 20,480 | 22.041 | 20.816 | −5.6% |
| Scrambled | 512 | 18,432 | 0.428 | 0.446 | +4.1% |
| Scrambled | 2,048 | 73,728 | 10.390 | 10.631 | +2.3% |
| Scrambled | 10,240 | 368,640 | 1,045.267 | 1,206.142 | +15.4% |
| Scrambled | 20,480 | 737,280 | 9,465.998 | 10,849.839 | +14.6% |

Fresh-process release runs alternated order, with 5, 17, 13, 7 and 3 pairs respectively. Each median covers index construction after gate evolution. Only the two wide scrambled cases exercise the suffix skip. Across the five circuits all 10,240 exact amplitude probes matched between builds and between scalar and batch lookup. All 320 seed-53 shots matched in order. An independent support-and-phase check passed on 515 addresses at 20,480 qubits. The packed-versus-scalar row and phase test also passed with missing pivots on a 2,113-qubit input. [Individual trials and readout timings](stabilizer-forward-x-prefix.csv)

In three additional alternating pairs with whole-pass timers, median forward reduction rose from 4.958 s to 6.357 s (+28.2%), while backward reduction measured 4.431 s and 4.413 s. The 1.399 s forward regression accounts for the 1.384 s uninstrumented end-to-end difference within run variation. These timings isolate the pass; they do not establish which instructions or cache events caused the slowdown. [Per-pass trials](stabilizer-forward-x-stages.csv)

For the nested dense Z measurement, two additional stack samples per build attributed 93.4% and 94.0% of backward time to the dense Z loop in the baseline and prototype, respectively. Scaling those shares to each unsampled backward median gives approximately 4.14 s and 4.15 s. The sampling method matches the sparse X profile below. [Sample counts and enclosing timers](stabilizer-forward-x-z-samples.csv)

### Index profile after sparse X updates (2026-11-28)

The saved seed-53 scrambled circuit has 20,480 qubits, 737,280 gates and support rank 20,478. On the M1 Max, three alternating fresh-process pairs gave median consuming-index times of 10.810 s in production and 10.749 s in the diagnostic build. The diagnostic brackets the passes with wall clocks and makes the unchanged dense Z XOR loop a separate function for stack sampling. Parsing, gate evolution and amplitude queries fall outside the index timer. [Per-trial timers and sample counts](stabilizer-sparse-x-profile-20480.csv)

| Index component | Time | Share of diagnostic index |
|---|---:|---:|
| Forward reduction, including the scalar tail | 5.92 s | 55% |
| Backward reduction, including pivot collection | 4.70 s | 44% |
| Dense Z update within backward reduction (sample estimate) | ~4.36 s | ~41% |

Two additional recordings at a requested 1 ms sampling interval placed 3,072 of 7,974 and 3,098 of 7,972 index stacks in the dense Z loop. For each recording, multiplying its sample fraction by its measured index duration and dividing by its backward duration estimates the fraction of backward time spent in that loop. The estimates were 92.4% and 92.9%. Applying their mean to the 4.70 s unsampled backward median gives 4.36 s. This includes the loads, XORs and stores performed by the loop. The diagnostic reproduced all 2,048 archived exact amplitude results and 64 ordered seed-53 shots.

### Sparse X updates in backward panels (2026-11-28)

On the 20,480-qubit scrambled circuit, 6,674,417 backward product applications (25.57%) had a nonzero X word only at the panel pivot. The other 19,432,721 (74.43%) had nonzero X at the pivot and at word 0. No application touched a third X word. These counts weight each product by its actual selection frequency. Every selected Z plane needed all 320 words. [Counts by pivot and active word positions](stabilizer-backward-x-positions.csv)

The wide backward reducer computes the union of nonzero X word positions across each panel's pivot rows. An XOR product cannot introduce X bits outside that union. The reducer reads the old target Z at those positions for the phase parity, updates X there, then XORs the full Z plane. The positions come from the current tableau, so free columns elsewhere in the circuit are covered too.

| Circuit | Qubits | Gates | Previous build (ms) | Sparse X build (ms) | Trials per version |
|---|---:|---:|---:|---:|---:|
| GHZ | 20,480 | 20,480 | 22.873 | 23.321 | 5 |
| Scrambled | 512 | 18,432 | 0.502 | 0.500 | 17 |
| Scrambled | 2,048 | 73,728 | 12.303 | 12.304 | 13 |
| Scrambled | 10,240 | 368,640 | 1,460.921 | 1,252.088 | 7 |
| Scrambled | 20,480 | 737,280 | 11,152.060 | 10,254.162 | 3 |

Release builds alternated in fresh processes on the same saved inputs. The medians time conversion from the evolved tableau into the amplitude index. At 10,240 and 20,480 scrambled qubits, construction time fell by 14.3% and 8.1%, respectively. GHZ and both smaller scrambled cases exercise the existing paths. [Individual trials, lookup timings and heap measurements](stabilizer-backward-sparse-x.csv)

Across the five cases, scalar and batched lookups agreed on every one of 10,240 exact amplitude queries, and the results matched the previous build byte for byte. All 320 seed-53 shots matched in order. A separate regression compares complete packed rows and phases against scalar multiplication when the nonzero X words occupy three separated positions.

### Jointly zero X/Z word runs in selected products (2026-11-28)

On the saved 20,480-qubit scrambled circuit, a diagnostic copy of the production reducer counted the actual product indices used in each panel. After the panel finished, it scanned each used product and weighted every maximal contiguous run by the number of times that product was applied. Each row has 320 word positions, each holding a 64-bit X word and a 64-bit Z word. The count excludes targets that already skip an update because the pivot pattern is zero. [Per-pass counts](stabilizer-zero-runs-20480.csv)

| Pass | Nonidentity applications | Word positions examined, weighted | Positions with X = Z = 0 | Longest joint run |
|---|---:|---:|---:|---:|
| Forward | 26,105,393 | 8,353,725,760 | 0 | 0 |
| Backward | 26,107,138 | 8,354,284,160 | 0 | 0 |

Every selected Z word was nonzero. X words alone were zero in 33.18% of forward positions and 99.45% of backward positions. A zero X word removes the product’s X update and crossing contribution at that position; the target Z update is still required. Joint run skipping has zero opportunities on this circuit. The total count matched the previous 52,212,531 bulk applications, and 2,048 exact amplitudes and 64 ordered seed-53 shots matched the archived reference.

### Hardware counters on the production packed-row loop (2026-11-28)

On the M1 Max, Instruments recorded the existing production binary building the consuming quadratic index for the saved 20,480-qubit seed-53 scrambled circuit. Two separate hardware counter groups measured CPU bottlenecks and L1 data-cache metrics. Attribution used only performance-core main-thread intervals bracketed by sampled PCs in the same inner loop on the same core, with a maximum bracketing span of 3.2 ms. The forward and backward loops in this binary (UUID 714B0A09-D68A-32D8-A7C0-9C2962265F37) span image offsets 0x14644–0x146d4 and 0x163b0–0x16424. The processing and instruction-delivery columns are time-weighted shares of sustainable instruction bandwidth. The miss ratios divide speculative L1D load or store miss events by their respective load or store micro-operations. [Counter totals and sample durations](stabilizer-row-counters-20480.csv)

| Row loop | L1D counter coverage | Processing bottleneck | Instruction delivery bottleneck | Load misses / 100 load µops | Store misses / 100 store µops |
|---|---:|---:|---:|---:|---:|
| Forward | 3.96 s | 55.7% | 0.10% | 22.4 | 40.1 |
| Backward | 3.57 s | 58.8% | 0.12% | 29.4 | 38.0 |

In five alternating fresh-process pairs, dropping the phase crossing calculation from the row multiply changed median diagnostic index time from 9.505 to 9.371 s. The phase-ablated result is invalid for amplitude queries and was discarded. A separate fixed-trace microbenchmark used the production Rust row function, 320-word bit planes, a 1.25 MiB product table, 1,048,576 uniformly pseudorandom table lookups and cyclic target rows. Increasing the target footprint from 320 KiB through 5 MiB to 100 MiB gave seven-run medians of 167.09, 169.64 and 173.55 ms. A second control compiled the row function separately and removed the vector loop’s four ANDs and twelve XORs from assembly, retaining its load/store instructions, address stream and loop control. With 100 MiB of targets, nine-run medians were 173.59 ms for the matched assembly and 171.98 ms for the diagnostic. These measurements support targeting data movement first. Apple's detailed critical-miss stall mode is unavailable for this CPU family; the recordings do not assign a share of cycles to DRAM or separate load/store execution throughput from cache-level latency. [Individual control runs](stabilizer-row-counter-controls.csv) · [Apple’s counter interpretation](https://developer.apple.com/documentation/xcode/addressing-cpu-bottlenecks)

### Production index profile at 20,480 qubits (2026-11-28)

The seed-53 scrambled circuit (737,280 gates, support rank 20,478) used the release production reducer and consuming amplitude view on the M1 Max. Five fresh uninstrumented runs alternated with five timed copies of the same code. Index construction starts after parsing and evolution, with the circuit dropped; readout is timed separately. The production median was 9.577 s (9.506–9.731 s), versus 9.557 s for the instrumented copy. [Per-trial timings](stabilizer-index-profile-20480.csv)

| Disjoint component | Median seconds |
|---|---:|
| Apply products to remaining rows, forward | 4.895 |
| Apply products to higher rows, backward | 4.382 |
| Build product tables, both directions | 0.147 |
| Prepare packed workspace, including transpose | 0.103 |
| Translation metadata and compact quadratic form | 0.016 |
| Other work, including pivot selection, scalar tail and reference solve | 0.026 |

Component medians can sum differently from the median total. The raw CSV includes enclosing timers: forward and backward include their respective table and application timers; backward includes pivot collection. A separate 2 ms sampling run captured 4,133 main-thread stacks in the consuming constructor. The most frequent two stack groups mapped to inlined packed-row code, with representative sampled addresses in SIMD load/XOR/AND/store loops. The sampled process was excluded from timing medians. The [earlier access count](formal-fusion/traffic.csv) recorded 52,212,531 nonidentity bulk applications on this input. These measurements localize the work but do not resolve cache misses, memory stalls or phase-arithmetic throughput.

### Fused wide row updates (2026-11-28)

Two six-pivot updates can share a target pass while preserving phase. The wider fused kernel reduced target passes but regressed on wide scrambled index construction. [Rust checks, source audit, three-way replay and access counts](formal-fusion/README.md)

### Proof-guided packed row multiplication (2026-11-28)

Rust checks compare two alternating parity accumulators against the bitwise reference across varied row lengths and all phase combinations. The Rust prototype regressed on wide scrambled index builds. [Rust replay, prototype patch and measurements](formal-row/README.md)

### Six- to eight-pivot crossover sweep (2026-11-28)

Release processes on the M1 Max timed the consuming index constructor after circuit evolution. Six otherwise identical builds entered eight-pivot mode at different remaining-row counts. Threshold 1 keeps eight pivots wherever the single-panel kernel runs. Each sweep row used rotating candidate order and 18 trials per threshold at 512–1,024 qubits or six trials at 10,240. Both rank-64 circuits use 24 layers of disjoint CNOTs, Hadamards on 64 wires, then the CNOT layers in reverse. Values are median milliseconds. [Raw sweep and validation trials](stabilizer-panel-crossover.csv)

| Circuit | Qubits | 1 row | 256 | 512 | 1,024 | 2,048 | 4,096 |
|---|---:|---:|---:|---:|---:|---:|---:|
| scrambled | 512 | 0.435 | 0.424 | 0.421 | 0.413 | 0.416 | 0.424 |
| scrambled | 1,024 | 2.035 | 2.002 | 1.974 | 2.115 | 2.115 | 2.123 |
| rank64 | 1,024 | 0.483 | 0.476 | 0.471 | 0.566 | 0.558 | 0.561 |
| rank64 | 10,240 | 48.367 | 48.579 | 48.663 | 48.736 | 48.707 | 48.897 |
| scrambled | 10,240 | 1,226.555 | 1,225.837 | 1,226.565 | 1,228.909 | 1,232.701 | 1,266.923 |

A separate alternating replay compared the selected 512-row threshold with 4,096. Each configuration used 15 fresh runs at 512–1,024 qubits, seven for 2,048–10,240 and five at 20,480. GHZ uses the sparse-column path. The 2,048-wire scrambled circuit uses paired six-pivot panels at either threshold. The selected build also sizes each paired product table for its six pivots. During forward elimination on the 10,240-wire rank-64 circuit, at least 10,176 rows remain, so all six thresholds select eight-pivot panels throughout that pass.

| Circuit | Qubits | 4,096 rows (ms) | 512 rows (ms) | Change in build time |
|---|---:|---:|---:|---:|
| scrambled | 512 | 0.429 | 0.431 | +0.7% |
| rank64 | 1,024 | 0.586 | 0.483 | -17.5% |
| scrambled | 1,024 | 2.177 | 2.031 | -6.7% |
| ghz | 20,480 | 21.571 | 21.793 | +1.0% |
| scrambled | 2,048 | 10.594 | 10.539 | -0.5% |
| rank64 | 10,240 | 49.514 | 49.485 | -0.1% |
| scrambled | 10,240 | 1,265.573 | 1,225.160 | -3.2% |
| scrambled | 20,480 | 9,623.351 | 9,595.010 | -0.3% |

At 1,024 qubits, independent binary propagation gave X-column weights 530, 497 and 507 at the three sampled wires on the scrambled circuit, versus 513, 532 and 513 on the rank-64 circuit. Their X ranks were 1,024 and 64 respectively. Sampled bit density and independent pivot count measure different properties.

Across all eight validation circuits, the two configurations returned identical results for 2,048 dense exact amplitudes and 64 ordered shots (seed 53) per circuit. Exact scalar and batch reads agreed. Additional checks covered supported sampled addresses on the rank-64 circuits and both GHZ endpoints.

### Remaining cost on wide scrambled circuits

A separate 21-run replay on the 2,048-qubit scrambled circuit measured
**26.52 ms** end to end, including **21.68 ms** of index construction,
**4.61 ms** of evolution, and **0.16 ms** of scalar lookup. The separate
dense batch took **1.48 ms** for lookup. A five-second CPU sample of
repeated index builds attributed **66.5%** of build samples to forward
elimination and **30.2%** to backward elimination. The hottest
instructions in both passes mapped to the [packed row multiplication
loop](../../crates/quantsim_core/src/core/stabilizer/tableau/index/rows.rs#L160).

Skipping cleared X words slowed the wide cases in the panel sweep.
A separate forward-echelon prototype formed the quadratic coefficients
directly and solved query coordinates in batches. On the 2,048-qubit
dense case, index construction went from **21.47 to 21.71 ms** and
lookup from **1.48 to 5.46 ms**. The coordinate solve alone took
**4.18 ms** in an instrumented run. The current index retains the
backward pass and reads the resulting coordinates directly from the
requested address.

### Interaction-derived MPS ordering on the 24-qubit non-Clifford circuit

The benchmark identifies disjoint CX pairs, treats each pair as one four-dimensional MPS site, and orders the sites by traversing the path of controlled-phase interactions. Each cut crosses one controlled phase in forward evolution. Its operator Schmidt rank is at most two, so the initial rank-one bond can grow to at most two. Both layouts reached two using the existing uncapped MPS factorization with its numerical roundoff threshold.

November 28, 2026 results on the Apple M1 Max are medians of five fresh single-thread release processes per case. Timing includes ordering for MPS, gate evolution, and the same 40 logical amplitude reads for both engines. Peak requested live heap is measured above the prepared circuit and probe baseline. Retained bytes count only complex entries in the final tensors or grouped factor.

| Wire labels | MPS time | Grouped time | MPS peak heap | Grouped peak heap | MPS retained | Grouped retained |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original | 0.0738 ms | 265.07 ms | 7,528 B | 285,214,824 B | 2,816 B | 256 MiB |
| Shuffled (seed 53) | 0.0740 ms | 250.55 ms | 7,528 B | 268,568,424 B | 2,816 B | 256 MiB |

After timing, both engines checked all 4,096 supported addresses and one single-bit miss per supported address against the analytic reference, in addition to the timed probes. The largest absolute complex-amplitude error was below 1.4e-16 (acceptance tolerance 2e-7). The wide editor now uses the core compact selector, which tries this paired-site family after stabilizer and product simulation and before grouped evolution. A second five-process replay included dispatch, circuit validation, ordering, evolution, and the same 40 amplitude reads. Automatic MPS took 0.0753 ms on original labels and 0.0829 ms on shuffled labels, with 9,025 bytes of peak additional live heap for either layout. Grouped medians were 268.55 and 252.26 ms respectively. Both layouts reached bond rank two and matched the same analytic probes within 1.4e-16. UI histogram and waveform generation are outside these timers.

Replay from the repository root with either engine and either layout:

```sh
RAYON_NUM_THREADS=1 cargo run --release --locked --manifest-path crates/quantsim_core/Cargo.toml --example paired_site_benchmark -- mps shuffled
```

## What the backends implement

| Path | Implemented algorithm and scope | Literature relationship |
|---|---|---|
| Stabilizer tableau | [`Circuit::run_stabilizer_prefix`](../../crates/quantsim_core/src/core/stabilizer.rs#L43) admits H, S, X, Y, Z and CX with per-wire preparations. The [current tableau](../../crates/quantsim_core/src/core/stabilizer/tableau.rs#L29) packs the X, Z and modulo-four phase bits across rows in 64-bit words, using the convention $i^p X^x Z^z$. For [amplitude and sample readout](../../crates/quantsim_core/src/core/stabilizer/tableau/amplitudes.rs#L22), it eliminates over GF(2) through the [packed column path](../../crates/quantsim_core/src/core/stabilizer/tableau/index.rs) for sparse inputs and [packed row path](../../crates/quantsim_core/src/core/stabilizer/tableau/index/rows.rs) when the sampled X columns are crowded. It materializes Pauli masks for the X pivots that translate between supported outcomes. Diagonal constraints fix the reference outcome and the X pivots provide relative phases and the sample support. The amplitude view fixes a global phase. The archived timings below used variable-width BigUint masks per row. | Aaronson–Gottesman forward tableau and Clifford conjugation. The non-destructive amplitude index and sampling implementation are repository-specific. Dehaene–De Moor describes related affine support and phase structure. |
| Independent product | [`Wire::apply_single`, `ProductState::apply`, `amplitude_from_bits`](../../crates/quantsim_core/src/core/product_state.rs#L84) store two complex f64 amplitudes per wire. Single-wire matrices generally come from the f32 registry, are widened, and the output pair is normalized. SWAP reorders wires. Selected CX and controlled phase operations reduce by certified basis controls or an X-eigenstate target. Product amplitudes are products of local entries and joint samples use independent wire draws. State storage is $O(n)$. | Direct tensor-product evolution for a restricted admission set. Jozsa–Linden and Vidal provide related theory about restricted entanglement. |
| Dynamic groups | [`GroupedState::join`, `apply_phase`, `apply`](../../crates/quantsim_core/src/core/grouped.rs#L173) keep disjoint factors and form a Kronecker product of the operand factors when required. Single wires are inline. A width-$k$ grouped factor stores $2^k$ complex f64 entries. Ordinary built-in gates use f32 coefficients widened to f64 and normalize the whole factor. Fixed controls, phase kickback and SWAP relabeling can avoid merges. [`Factor::apply_matrix`](../../crates/quantsim_core/src/core/grouped.rs#L62) gathers fixed-arity local inputs on the stack and writes back in place. | Direct tensor-product factorization and local state-vector updates. Jozsa–Linden is related bounded-block theory. The implementation follows the circuit order and searches only singleton cuts. |
| Separability and splitting | [`Factor::split_singleton`](../../crates/quantsim_core/src/core/grouped/split.rs#L15) tests the rank of a $2\times 2^{k-1}$ wire-versus-rest unfolding. It chooses a largest-amplitude pivot, computes a complex row ratio and requires exact floating-point equality for every paired entry. [`split_singletons`](../../crates/quantsim_core/src/core/grouped/split.rs#L6) repeats a successful peel after eligible multi-wire operations. The search is restricted to singleton cuts and exact stored equality. One failed sweep can cost $O(k2^k)$ complex comparisons for a $k$-wire factor. [`Wire::basis_bit`, `x_minus`, `from_factor`](../../crates/quantsim_core/src/core/product_state.rs#L20) add an exact amplitude predicate and a gate-history certificate for control simplification. Numerically recovered factors start uncertified. | Direct rank-one pure-state separability criterion, equivalent in exact arithmetic to Schmidt rank one at that cut. The pivot test and split policy are local implementation choices. |
| Dense state vector | [`Circuit::run_prefix`, `prepare_and_validate_steps`, `execute_steps`](../../crates/quantsim_core/src/core/circuit.rs#L318) clone and prepare the authored gates, evolve one `DVector<Complex<f32>>`, and materialize final f32 probabilities. [`apply_sparse_gate`, `apply_one_qubit_gate`, `GateSubspace::transform`](../../crates/quantsim_core/src/core/engine.rs#L237) update disjoint stride pairs for one wire and gather–multiply–scatter fixed-spectator blocks for larger local gates. CSR coefficients encode the gate, while the state itself is dense. A full-register gate uses a sparse matrix–vector product with a separate result vector. | Direct conventional Schrödinger state-vector simulation. qHiPSTER documents the same amplitude-pair decomposition, with separate HPC optimizations. |
| Workspace reuse | The dense pair kernel saves its two inputs on the stack, with debug logging disabled. The generic dense kernel reuses one gate-local offset vector and input/output buffers over the spectator assignments, then drops them after the gate. The grouped kernel uses fixed arrays of up to eight entries. Merge and split can temporarily hold both representations. Full-register dense multiplication and optional snapshots allocate whole vectors. The dense engine allocates generic buffers anew for each gate. | Source-level memory behavior of this implementation. |
| Experimental MPS | [`ColumnMps::move_center`, `apply_local`, `apply_leg`](../../crates/quantsim_core/examples/sycamore_mps/chain.rs) use a two-wire column as a physical site of dimension four, f64 complex tensors, and QR center moves. A horizontal gate contracts adjacent sites, acts on the two addressed bits and refactors by column-pivoted QR. [`truncate_schmidt`, `schmidt_basis`, `augmented_schmidt_basis`](../../crates/quantsim_core/examples/sycamore_mps/chain.rs) project onto the leading left Schmidt subspace using a Gram eigensolve or an augmented Hermitian eigenproblem, then renormalize. A vertical gate acts within one site. For bond dimension $\chi$ and fixed physical dimension, retained tensors use $O(n\chi^2)$ storage and saturated local factorizations can cost $O(\chi^3)$. Bond cap and topology constrain this example. | Direct MPS evolution and Schmidt truncation in the Vidal algorithm family. The circuit applies gates directly, with no time discretization of a Hamiltonian. The QR rank test and two eigensolver routes are specific to this experiment. Eckart–Young explains the underlying local low-rank approximation. |

### Selection and numerical policy

The library exposes the compact simulators as separate prefix methods, and `Circuit::run` uses the dense backend. The editor takes the dense path through 21 wires. Above that it tries tableau, product, then grouped, restarting each attempt from the prepared input. The benchmark calls each backend directly, including the native dense API at 24 wires. [Editor dispatcher](../../crates/quantsim_ui/src/handlers/simulation_handler.rs#L70)

The fixed MPS ladder has its own desktop **Run echo** control. Its all-zero return measures how well the circuit reverses. The original small-patch sweep contracts the full state to compare forward-state fidelity and Z/ZZ readouts against dense simulation. [Ladder implementation](../../crates/quantsim_core/src/mps_ladder.rs) · [Sweep](../../crates/quantsim_core/examples/sycamore_mps/sweep.rs#L33) · [Readouts](../../crates/quantsim_core/examples/sycamore_mps/readouts.rs#L12)

- The tableau gate updates are integer-exact. Amplitude magnitude and derived probabilities use floating-point readout. Compact backends reject explicit input vectors and explicit gate matrices. Use wide indices for outcomes beyond 128 wires.
- The dense local kernels suppress nonfinite outputs and amplitudes with squared magnitude at or below `1e-12`. That threshold is applied per output entry and can discard coherent signal. The full-register sparse multiplication branch bypasses that threshold. The audited dense import and evolved readout accept squared-norm deviations through `1e-6` and `1e-5`, respectively, using f64 accumulation and rejecting nonfinite norms. [Audited source patch](audited-source.patch)
- Grouped splitting uses exact equality in the stored complex arithmetic. Floating-point residue can prevent a split and grow future memory use. One-wire normalization and grouped normalization do not restore precision lost in f32 matrix coefficients.
- The MPS applies a QR residual cutoff of `max(pair_rows, pair_cols) × f64::EPSILON × ||R||_F`. At a binding cap it switches from the Gram problem to the augmented problem if the eigenvalue gap is at most `sqrt(EPSILON) × largest_eigenvalue`. The eigensolver receives `f64::EPSILON` and `200 × rank` as its iteration limit. Discarded squared residuals are summed over local updates. The sum has no direct interpretation as global infidelity.

## Benchmarked circuits

| Workload | Definition and correctness exercise | Widths |
|---|---|---|
| Independent product | H on every wire and independent diagonal phase gates. Analytic amplitude products and phase reversal followed by H. | 8–1,024 |
| GHZ | H and a doubling tree of disjoint CX layers. Both coherent branches and off-support amplitudes are tested, then the tree is reversed. | 8–1,024 tableau. Dense and grouped comparison at 8 and 16. |
| Independent entangled groups | Disjoint GHZ blocks of up to four wires, each tagged by a non-Clifford phase. Reverse phase and entangling gates, then inspect the resulting factors. | 8–1,024 |
| Basis-input QFT | Repository [`forward_qft_steps`](../../crates/quantsim_core/src/core/circuit/fourier.rs#L13), with input $x=2^{n-5}+1$. Tests the Fourier kernel $2^{-n/2}e^{2\pi ixy/2^n}$ using modular integer arithmetic. The large coherent decoder cancels the analytically known local phases and applies H on all wires. Dense small cases also run the full inverse QFT. | 8–1,024 |
| Sycamore echo | Actual [53-site template](../../crates/quantsim_core/circuits/sycamore_echo_53.json) and smaller subtrees of its authored CX schedule. A single Z at the midpoint reverses the GHZ relative sign. Undoing CX and H produces exactly one root bit with the phase flip, or all zeros without it. | 8, 16, 24, 32, 50, 53 |
| Increasing non-Clifford entanglement | Bell pairs straddle the half-register cut. ZPow phases and a chain of CZPow phases within one half connect all pair factors. The forward Schmidt rank on that cut is $2^{n/2}$ with equal Schmidt weights. The circuit and its inverse exercise exponential group growth and subsequent reversal. | 8, 16, 24. Wider dense and grouped cases skipped under the memory budget. |
| MPS bond-cap sweep | Seed 53, eight rounds of local H/√X/√Y and ideal SYC gates on alternating horizontal and vertical matchings of a two-row ladder. Exact 8/16-wire forward references and a full adjoint echo with analytic target on every tested width. | 8, 16, 24, 32, 50, 64, 128, 256. Caps 2, 4, 8, 16, 32, plus uncapped at 8/16 and 64/128 at 16 wires. |

The four 1,024-wire families use the grid of 8, 16, 24, 32, 50, 64, 128, 256, 512 and 1,024. The QFT generator omits distances above 149 because their exponents round to zero as f32. At widths up to 150 it generates the full conventional controlled-phase sequence. Large-width success relies on the basis-input factorization. The Sycamore echo uses Clifford gates on the chip geometry. Arute et al. use random-circuit sampling, which is a different workload. The separate MPS ladder uses the Sycamore gate.

## Measurement and interpretation

- **Requested live heap** is the concurrent sum of live requested Rust `GlobalAlloc` bytes. `peak_live_heap_bytes` includes the already-built circuit during the timed interval. `peak_live_heap_above_baseline_bytes` subtracts the live heap just before that interval. `process_peak_live_heap_bytes` also includes circuit construction up to the end of simulation. The allocator tracks a successful realloc as a logical replacement. Allocator-internal copies, size-class padding, stacks and non-Rust allocations fall outside this metric.
- **Process peak RSS** is the OS high-water mark from `wait4` for that measurement child. It includes resident code, runtime and the circuit, and is reported in bytes after platform conversion. Separate correctness processes keep full-vector reference checks and MPS contractions outside the heap, RSS and timing rows.
- **Estimated peak state bytes** models the largest persistent numerical payload during backend execution. Product uses `32 × n`. The archived tableau estimates use `2n × (16 × ceil(n/64) + 1)`. Current runs report the packed tableau payload, `32 × (n + 1) × ceil(n/64)`, excluding the amplitude index. Grouped uses `16 × Σ 2^k` at the schedule's maximum factor payload, excluding simultaneous old/new buffers. Dense includes the returned probability vector at peak, `12 × 2^n`. MPS scans the retained tensors after each gate and uses `16 × Σ 4χ_leftχ_right` at peak. These models omit descriptor and temporary workspace overhead. They differ from the UI's [major-buffer estimate](../../crates/quantsim_ui/src/state/memory_estimate.rs#L17), which includes UI buffers and previous-run state.
- **Theoretical dense storage** is exactly `8 × 2^n` bytes for `Complex<f32>` and `16 × 2^n` bytes for `Complex<f64>`. It means one vector only. At 24 qubits that is 128/256 MiB, at 32 it is 32/64 GiB, and at 256 it is $2^{259}/2^{260}$ bytes. The CSV stores these as exact decimal integers, including the 1,024-qubit entries.
- **Execution time** is wall time inside the process for backend initialization and execution. Dense includes preparation and final probabilities. The compact paths include native prefix validation. The MPS includes gate-matrix construction and the read-only post-gate storage scan. Input-circuit construction, process startup, oracle work and UI dispatch/rendering are out of scope. Plots show the median with observed min–max ranges where marks are large enough to see. The machine was used as a normal workstation, so the small timing ranges are descriptive.
- **Counts and sizes** use authored operations and nonempty scheduled columns. `authored_columns` retains empty columns and `input_prep_gates` records the two QFT basis preparations separately. `largest_dense_subsystem` is the largest state-vector width during execution. Grouped peaks follow the annotated workload schedule and are verified against the actual completed forward prefix. Zero means no dense subsystem vector. `final_largest_factor` and MPS `peak_bond` report the corresponding representation-specific quantities.
- **Accuracy** at 8 and 16 qubits uses every complex amplitude of an independent f64 dense evolution, with global phase aligned for amplitude error. Fidelity is the squared normalized overlap, evaluated through the orthogonal residual near one. Exact-path checks use L2, norm and probe tolerances of `3e-5` (dense f32), `2e-7` (grouped) and `2e-10` (other compact and MPS). Structured probes compare complex forward amplitudes relative to their analytical scale and check target probabilities after reversal. Full-state fidelity is populated only for the cases with full-vector comparisons. The MPS forward rows above 16 qubits check norm only. Their paired adjoint echo checks global return probability, which measures the full approximate forward-and-back procedure. All capped cases report the observed approximation without a minimum fidelity criterion.

### Selected results

Medians of three fresh processes. Process heap includes circuit construction. MiB is $2^{20}$ bytes.

| Workload and backend | Qubits | Gates / depth | Time (ms) | Process live heap (MiB) | Peak RSS (MiB) | Estimated state payload (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| Independent product | 1,024 | 2,048 / 2 | 0.160 | 0.375 | 2.69 | 0.031 |
| GHZ tableau | 1,024 | 1,024 / 11 | 2.67 | 0.470 | 3.03 | 0.502 |
| Independent groups | 1,024 | 1,280 / 4 | 2.08 | 0.343 | 2.88 | 0.063 |
| Basis-input QFT on product state | 1,024 | 142,937 / 2,048 | 5.10 | 36.84 | 38.41 | 0.031 |
| Sycamore-layout Clifford phase echo | 53 | 107 / 17 | 0.0259 | 0.051 | 2.50 | 0.0017 |
| Non-Clifford grouped forward | 24 | 47 / 5 | 258 | 272.02 | 275.42 | 256 |
| Non-Clifford grouped reverse | 24 | 94 / 10 | 3,136 | 384.02 | 514.42 | 256 |
| Non-Clifford dense forward | 24 | 47 / 5 | 3,855 | 192.01 | 194.39 | 192 |
| MPS ladder forward, cap 32 | 256 | 2,812 / 16 | 1,191 | 9.14 | 23.34 | 7.70 |

At 1,024 qubits the QFT adds about 55 KiB of requested heap over the prebuilt circuit. The authored schedule dominates process heap. The 1,024-wire independent-group reversal returns to all singleton factors with unit return probability. The 24-wire non-Clifford grouped reversal also reaches unit return probability to displayed precision, while its largest retained factor is still 12 wires.

On the 16-qubit MPS ladder, caps 32 and 128 used 1.20 and 4.65 MiB incremental live heap, respectively. The uncapped run agreed with the independent dense vector within the exact-path tolerance and used 4.39 MiB incremental heap. A binding cap can cost more workspace than the uncapped QR path because it runs an additional eigensolve. One 16-qubit dense vector needs 0.50 MiB (f32) or 1.00 MiB (f64). At 256 qubits and cap 32, the forward norm error was $4.44\times10^{-16}$.

The 16-qubit ladder also allows a check against the complete state. A whole-state fidelity of 1 means a perfect match. At cap 32 the fidelity was 0.299 after eight rounds and 0.032 after sixteen. Raising the cap to 128 gave 0.782 after eight rounds. On the 256-qubit ladder the cap-32 echo returned to the starting state with probability 1.6 × 10⁻¹³. A separate cap-256 run recovered it within 10⁻¹² of certainty. [Round-by-round fidelity](../../crates/quantsim_core/examples/sycamore_mps/bond_caps.csv) · [256-qubit echo and independent control](#recovering-the-256-qubit-input)

### Paired gates and a tensor budget

On the 16-qubit, eight-round ladder, **the middle cut accounted for most of the recoverable fidelity in this comparison**. The cap-32 pilot lost weight on three cuts. From left to right their cumulative losses were 0.250, 0.555 and 0.101. Giving only the middle cut more capacity raised dense-reference fidelity from 0.300 to 0.675 under the same paired schedule. The planner uses these local weights to rank cuts. Later truncations and renormalization also affect the final fidelity.

| 16-qubit policy | Forward fidelity | Forward time including pilot | Forward peak incremental heap | Peak retained tensors | Echo return |
|---|---:|---:|---:|---:|---:|
| Original, cap 32 | 0.2986 | 23.85 ms | 1.202 MiB | 0.196 MiB | 0.3389 |
| Paired, cap 32 | 0.3002 | 15.92 ms | 1.140 MiB | 0.196 MiB | 0.3291 |
| Paired, 585 KiB tensor budget | **0.6748** | **25.10 ms** | **1.140 MiB** | 0.571 MiB | **0.6769** |
| Paired, uncapped | 1.0000 | 38.47 ms | 4.201 MiB | 2.133 MiB | 1.0000 |

The budgeted run spent 15.91 ms profiling and 9.18 ms evolving with the selected caps. The 16-wire native example accepts the resulting profile `4,16,32,128,32,16,4` for a single-pass replay. At sixteen rounds on the same seed, a separate full-vector check selected the same caps and obtained 0.1732 fidelity, compared with 0.0324 for the original cap 32. Reproduce that depth check with `--adaptive 32 585 16`. The uncapped control matched all 65,536 dense amplitudes to phase-aligned L2 error of $8.61 \times 10^{-15}$ forward and $1.90 \times 10^{-14}$ after reversal. The editor’s dense f32 path achieved 0.9999999999994 forward fidelity on this fixture in the original audit. [Native CLI examples](../../crates/quantsim_core/README.md#paired-gates-and-per-cut-caps) · [Original dense control](benchmark.csv)

| 256-qubit policy | Forward time including pilot | Forward peak incremental heap | Echo return | Echo time including pilot | Echo peak incremental heap | Echo peak RSS |
|---|---:|---:|---:|---:|---:|---:|
| Original, cap 32 | 1.299 s | 8.71 MiB | 1.59 × 10⁻¹³ | 8.119 s | 8.71 MiB | 30.52 MiB |
| Paired, cap 32 | 0.810 s | 8.65 MiB | 1.81 × 10⁻¹³ | 3.757 s | 8.72 MiB | 22.28 MiB |
| Paired, 12 MiB tensor budget | 1.559 s | 12.96 MiB | 2.58 × 10⁻¹² | 5.564 s | 28.04 MiB | 49.31 MiB |

The 12 MiB plan raised 13 of 127 caps. The squared amplitude for recovering the initial state was approximately one chance in 390 billion, computed directly from the final MPS. Ideal coherent reversal returns it with certainty. The wide forward runs have a norm check only, so their full-state fidelity is unknown. Pairing alone lowered runtime at both widths. Its 16-qubit echo return fell slightly, illustrating that changing when truncation occurs can also worsen an observable.

**How the policy works.** For each layer of disjoint gates, `apply_layer` pairs horizontal gates that cross the same cut. `apply_leg_pair` applies both unitaries to one contracted tensor and refactors once. For budgeted runs, `calibrate` executes the forward circuit with the base cap, collects the squared residuals attributable to binding caps and drops the pilot tensors. `plan_caps` spends the available retained-tensor bytes greedily, highest-loss cut first, subject to the physical and neighboring bond ranks. Evolution restarts from the input. A reversal uses the same forward-derived caps in both directions. The budget bounds $64\sum_i \chi_{i-1}\chi_i$ bytes of persistent Complex64 entries with unit boundary ranks. Factorization workspace and process overhead are additional. The per-cut allocation rule is a repository-specific heuristic. [Layer scheduling](../../crates/quantsim_core/examples/sycamore_mps/layers.rs) · [Two-site factorization and loss accounting](../../crates/quantsim_core/examples/sycamore_mps/chain.rs) · [Calibration](../../crates/quantsim_core/examples/sycamore_mps/planning.rs) · [Budget calculation](../../crates/quantsim_core/examples/sycamore_mps/budget.rs)

On 2026-11-24, each configuration ran in three fresh native release processes on the M1 Max. The eight-round seed-53 circuit contained 172 gates at 16 qubits and 2,812 at 256, both at depth 16 forward. The tables give medians from 42 measurements, with accuracy from 14 separate correctness runs. The integrated core passed 114 native release tests across all targets and 12 doctests. CSV array fields give the selected caps, pilot cap loss and total evolution residuals by cut. `estimated_peak_state_bytes` counts the largest retained payload observed across the pilot and replay. The allocator and OS counters cover the whole timed policy and the whole measurement process, respectively. [Policy CSV](mps-policy.csv) · [Build, hardware, tolerances and source hashes](mps-policy-metadata.json)

```sh
python3 -B docs/benchmarks/compare-mps.py --offline --out target/mps-comparison
python3 docs/benchmarks/plot.py --mps-policy-csv target/mps-comparison/mps-policy.csv --out target/mps-comparison
```

[Compare memory and accuracy for the three MPS policies](mps-policy.png)

### Recovering the 256-qubit input

The same eight-round circuit gives a near-unit echo when every cut can retain up to 256 Schmidt terms. The simulator applied all 2,812 forward gates and all 2,812 adjoints. Before numerical contraction the ideal return probability is 1. The measured $|\langle 0^{256}|U^\dagger U|0^{256}\rangle|^2$ was **1.0000000000009321**. The excess of $9.32 \times 10^{-13}$ is floating-point error. The forward run recorded zero discarded weight. The total local squared residual over the entire echo was $1.69 \times 10^{-27}$. The uncapped paired run returned the same probability and norm. Each echo timing includes a fresh forward pass.

| Cap-256 execution | Gates / depth | Median time | Peak retained tensors | Peak live heap above baseline | Peak process RSS |
|---|---:|---:|---:|---:|---:|
| Forward | 2,812 / 16 | 2.18 s | 122.13 MiB | 124.21 MiB | 131.39 MiB |
| Forward and reverse | 5,624 / 32 | **5.14 s** | **122.13 MiB** | **125.16 MiB** | **133.67 MiB** |

**Why 256 suffices here.** Across any cut between neighboring columns, just four two-qubit gates cross during the eight forward rounds. A two-qubit gate across a cut is a sum of at most four product operators, so it increases the Schmidt rank by a factor of at most four. Starting from rank one gives a bound of $4^4=256$. Alternate cuts have a tighter bound. Their first pair of gates acts on two independent columns, each of physical dimension four, so that pair makes rank at most four. Their remaining pair raises it at most to $4 \times 16=64$. Applying the column dimensions near the ends gives a circuit-specific upper bound of 128,066,048 bytes for retained complex tensors, reached in this run. Ideal reversal retraces the forward states. More rounds or additional gates across the cuts can raise these bounds. [Ladder schedule](../../crates/quantsim_core/examples/audit_benchmark/workloads.rs) · [MPS and Schmidt-rank simulation](https://doi.org/10.1103/PhysRevLett.91.147902)

**Independent midpoint check.** Applying a Z gate to wire 0 after the forward circuit changes the exact all-zero return amplitude to $\langle 0|U^\dagger Z_0 U|0\rangle$. The gates that can affect this observable occupy eight wires and 44 gates. A dense f64 simulation of those gates predicted a *signed amplitude* of −0.016769541483928868. The full 256-wire MPS evolution gave −0.01676954148393657 with an imaginary component below $4 \times 10^{-17}$. The corresponding return probability was **0.00028121752158**. This checks a forward observable and the action of the adjoint. Full 256-wire forward fidelity remains unmeasured. [Control source](../../crates/quantsim_core/examples/mps_echo_control.rs) · [Control result](mps-echo-control.json)

Three fresh native release processes measured each timing on the same M1 Max with one Rayon thread, seed 53 and eight rounds. A separate process checked the return and norm at absolute tolerance $2 \times 10^{-10}$. The timing binary matched the earlier policy comparison's SHA-256. The generic cap-256 tensor estimate in the CSV uses only the physical dimensions and requested cap. The tighter bound above uses this circuit's gate schedule. [Cap-256 raw CSV](mps-256-echo.csv) · [Hardware, compiler, commit and benchmark input hashes](mps-policy-metadata.json)

```sh
export CARGO_TARGET_DIR="$PWD/target/audit" RAYON_NUM_THREADS=1
cargo build --release --locked --offline --manifest-path crates/quantsim_core/Cargo.toml \
  --example audit_benchmark --example mps_echo_control
target/audit/release/examples/audit_benchmark measure mps_ladder 256 mps-paired reverse 256
target/audit/release/examples/audit_benchmark verify mps_ladder 256 mps-paired reverse 256
target/audit/release/examples/mps_echo_control
```

### Choosing a bond cap

**Auto derives a sufficient cap from the gates.** For the open circuit, expand **Est. peak RAM → Estimate MPS cap**. The estimator starts each cut at rank one for product preparations. A gate inside one side of a cut leaves its rank unchanged. A crossing gate can multiply it by its operator Schmidt rank, with further limits from the ranks on either side of the two-site update. The ordering groups the corresponding wires of the top and bottom rows into one four-dimensional site. The result is a per-cut upper bound. A gate can use less rank on a particular input: a CX leaves `|00⟩` unchanged but can entangle a superposition with a second wire. [Estimator source](../../crates/quantsim_core/src/core/mps_bound.rs) · [Operator Schmidt decomposition](https://doi.org/10.1103/PhysRevA.67.052301)

In **Settings → MPS ladder experiment**, the default **Auto** mode applies this analysis to the eight-round forward circuit. The exact adjoint retraces its states. The first four rounds give a sufficient uniform cap of **16**. All eight give **256**, with a retained-payload bound of **122.13 MiB**. The normal editor estimate analyzes the actual authored schedule, including any reversal gates written into it.

**Target return** offers an empirical alternative for the fixed seed-53 ladder. It filters the completed measurements by the requested echo return, initially 99%. **Lowest memory** chooses the qualifying cap with the smallest measured peak RSS, breaking ties by smaller cap. **Smallest cap** chooses the lowest qualifying rank limit. A 100% target accepts a return within $2 \times 10^{-10}$ of one. **Manual** selects individual measured caps. **Run echo** on desktop executes the full ladder on a background thread.

Seven settings completed. The cap-128 run returned **0.06734%** and reached **214.62 MiB** peak RSS. Cap 256 returned **100% within roundoff** at **131.67 MiB** peak RSS. Six intermediate caps (192, 224, 240, 248, 252 and 255) exceeded the 400-second verification limit. Their observed memory use had already exceeded 460 MiB in each case. The graph leaves the interval between cap 128 and the sufficient-cap control open. Full forward-state fidelity at 256 qubits remains unmeasured.

For caps 1, 16, 32, 64 and 256, the CSV includes a separate serial timing and memory run. The cap-96 and cap-128 points come from verification processes with scalar readout and OS peak RSS. The metadata records CPU time, sampling configuration and timeouts. To reconstruct the measured source tree, unpack the source archive into a clean checkout of the recorded base commit. Its 14 files cover every measured input that differed from that commit. All 58 input SHA-256 hashes were verified. [Measured source archive](mps-cap-curve-sources.tar.gz) · [Measured points](../../crates/quantsim_ui/assets/benchmarks/mps-cap-curve.csv) · [Sweep configuration](mps-cap-curve.json) · [Runner](mps-cap-curve.py)

![Measured all-zero return probability against uniform bond cap on the 256-wire echo](mps-cap-curve.png)

```sh
python3 -B docs/benchmarks/mps-cap-curve.py --offline --timeout 400 --jobs 8 --out target/echo-cap-replay
python3 docs/benchmarks/plot.py --mps-cap-curve target/echo-cap-replay/mps-cap-curve.csv --out target/echo-cap-replay
```

### Plots

- How does memory use grow as qubits are added? [Measured memory and full-state storage](memory-scaling.png)
- How much time did each circuit take? [Native execution times](time-scaling.png)
- What accuracy did each memory budget buy on the ladder? [Memory, state fidelity and echo return](mps-memory-fidelity.png)

### Verification of the original audit

All 218 measured configurations completed three repetitions. There were 134 exact-path passes, 54 measured approximations and 30 norm-only MPS forward checks. The CSV also records 26 planned skips. The release core all-targets and doctest runs passed 94 and 12 tests, respectively. The native workspace run passed 127 tests and emitted existing f32 type-inference warnings in the UI.

```sh
cargo test --release --locked --offline --manifest-path crates/quantsim_core/Cargo.toml --all-targets
cargo test --release --locked --offline --manifest-path crates/quantsim_core/Cargo.toml --doc
cargo test --locked --offline --workspace
```

## Dense forward QFT with snapshots off (2026-11-28)

Median wall time for five release runs of `Circuit::run` per cell, alternating the original gate runner and the integrated FFT in fresh processes with one Rayon thread. Each pair used the same seeded, normalized complex input. Timing includes validation, evolution and final probabilities. Input generation and verification were outside the timed region. Errors are the largest absolute differences over every output index.

| Qubits | Gate runner | Automatic FFT | Speedup | Max complex amplitude difference | Max probability difference |
|---:|---:|---:|---:|---:|---:|
| 12 | 3.189 ms | 0.207 ms | 15.4× | 2.77e-8 | 1.63e-9 |
| 16 | 72.14 ms | 1.776 ms | 40.6× | 9.36e-9 | 1.82e-10 |
| 20 | 1,786.85 ms | 35.22 ms | 50.7× | 9.50e-7 | 5.73e-10 |

At 20 qubits the largest amplitude difference occurred at basis index 669228. The gate runner returned zero there. The FFT retained a probability of 9.03e-13, below the gate kernel’s 1e-12 pruning threshold. Dense runs with per-step snapshots still execute each gate.

## Findings and limitations

### Correctness issues reproduced separately

1. **Dense output pruning removes valid quantum amplitudes.** On two wires prepare $\sqrt{1-\epsilon^2}|00\rangle+\epsilon|01\rangle$, $\epsilon=5\times10^{-7}$. With the leading amplitude stored as f32, Z on q0 should return $-\epsilon$ at index 1. The local dense kernel returns zero. The threshold makes this evolution nonlinear and can affect later interference. [Probe output](correctness-probes.json)
2. **Grouped splitting retains joined states across a separable multi-wire cut.** Prepare independent Bell pairs on (0,1) and (2,3), then apply CZ(1,2) twice. All 16 amplitudes match the unbridged state exactly. The largest factor remains four wires because each Bell pair has an entangled singleton cut. This is a representation and memory limitation. [Probe output](correctness-probes.json)
3. **The product backend rejects a separable basis-input QFT reversal.** The 32-wire `QFT† QFT` experiment rejects column 71 at CZPow(2,3). Ideal reversal retraces an entirely separable forward path, but the product backend has no way to certify some wires after restoring their basis amplitudes. The large QFT validation uses the separate local phase decoder. [Probe output](correctness-probes.json)

The dense and grouped state allocators reject unaddressable layouts and reservation errors. The operating system can still overcommit an addressable allocation and fail when pages are touched. The runner stops the connected dense and grouped sweep after 24 qubits because at 32 the principal vectors alone require 48 GiB (dense API state plus probabilities) or 64 GiB (one grouped vector). These are benchmark budget decisions. The MPS ladder explores one ordering with nearest-neighbor horizontal gates and within-column vertical gates. General circuit routing, arbitrary input states, browser performance and hardware XEB are outside this experiment.

## References

1. S. Aaronson and D. Gottesman, “Improved Simulation of Stabilizer Circuits” (2004). [DOI](https://doi.org/10.1103/PhysRevA.70.052328) · [arXiv](https://arxiv.org/abs/quant-ph/0406196)
2. J. Dehaene and B. De Moor, “Clifford group, stabilizer states, and linear and quadratic operations over GF(2)” (2003). [DOI](https://doi.org/10.1103/PhysRevA.68.042318) · [arXiv](https://arxiv.org/abs/quant-ph/0304125)
3. R. Jozsa and N. Linden, “On the role of entanglement in quantum-computational speed-up” (2003). [arXiv](https://arxiv.org/abs/quant-ph/0201143)
4. G. Vidal, “Efficient Classical Simulation of Slightly Entangled Quantum Computations” (2003). [DOI](https://doi.org/10.1103/PhysRevLett.91.147902) · [arXiv](https://arxiv.org/abs/quant-ph/0301063)
5. C. Eckart and G. Young, “The approximation of one matrix by another of lower rank” (1936). [DOI](https://doi.org/10.1007/BF02288367)
6. P. Businger and G. H. Golub, “Linear least squares solutions by Householder transformations” (1965). Background for column-pivoted QR. [DOI](https://doi.org/10.1007/BF01436084)
7. D. Coppersmith, “An approximate Fourier transform useful in quantum factoring” (1994, arXiv 2002). Documents the circuit decomposition and a related controlled-phase omission strategy. This implementation uses the f32 representability limit. [arXiv](https://arxiv.org/abs/quant-ph/0201067)
8. M. Smelyanskiy, N. P. D. Sawaya and A. Aspuru-Guzik, “qHiPSTER: The Quantum High Performance Software Testing Environment” (2016). [arXiv](https://arxiv.org/abs/1601.07195)
9. I. L. Markov and Y. Shi, “Simulating Quantum Computation by Contracting Tensor Networks” (2008). Related general contraction theory. [DOI](https://doi.org/10.1137/050644756) · [arXiv](https://arxiv.org/abs/quant-ph/0511069)
10. F. Arute et al., “Quantum supremacy using a programmable superconducting processor” (2019). Chip and gate context. [Publisher and DOI](https://www.nature.com/articles/s41586-019-1666-5)
11. G. Vidal, “Efficient Simulation of One-Dimensional Quantum Many-Body Systems” (2004). Related time-evolving block decimation method. [DOI](https://doi.org/10.1103/PhysRevLett.93.040502) · [arXiv](https://arxiv.org/abs/quant-ph/0310089)
