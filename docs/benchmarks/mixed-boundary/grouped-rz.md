# Grouped physical Rz on dense factors

The five-round mixed fixture interleaves Ry and Rz on every wire with shuffled CX pairs. Its Rz gates previously evaluated all four entries of a 2×2 complex matrix on each amplitude pair. On native grouped factors of at least 16 wires the pair kernel now multiplies by the two stored diagonal coefficients and performs the same ordered normalization. The coefficients still come from the f32 gate registry. The positive-zero accumulator preserves the signs of zero components produced by the original matrix calculation.

| Qubits | Rz gates | Before (ms) | Diagonal update (ms) | Reduction | Peak RSS, before / after (MiB) |
|---:|---:|---:|---:|---:|---:|
| 16 | 80 | 32.83 | 25.44 | 22.5% | 4.05 / 4.05 |
| 22 | 110 | 2,518.12 | 1,838.27 | 27.0% | 88.13 / 88.17 |

On December 3, 2026, the two native release executables used identical source except for admitting Rz to the grouped pair kernel and its diagonal update. The table gives medians of five fresh processes per executable and width, alternating execution order. Both builds used one Rayon worker, seed 53, 256 identical addresses and the public compact planner. Times include state preparation, evolution and the address lookups. Peak RSS covers the whole process. [Raw trials](grouped-rz-trials.csv) · [Fixture and normal entry point](run.py)

Separate checks compared the real and imaginary f64 bits for every amplitude at 16 qubits and 256 addresses at 22. Both builds also returned the same 512 ordered shots for each of seeds 42, 159 and 1027 at both widths. A four-worker replay at 22 qubits reproduced the same amplitudes and ordered shots as the single-worker replay, including when the previous gate's normalization divides an amplitude as the next gate loads it. The regression test compares the kernel to general matrix execution in permuted wire order, including signed zero and subnormal components. [Kernel and test](../../../crates/quantsim_core/src/core/grouped/dense.rs)
