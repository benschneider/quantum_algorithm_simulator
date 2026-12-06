# How many paths remain after the input is fixed?

2026-12-05 · General amplitude lookup following the [monomial benchmark](MONOMIAL.md). These fixtures test simulator behavior. They contain no catalyst model. [Amy's path-sum framework](https://arxiv.org/abs/1805.06908) is relevant mathematical background. Here we evaluate weighted paths numerically for requested outputs.

A Hadamard or rotation can give an output two predecessors. Working backward, assign a binary variable to its input, multiply by the matrix entry indexed by output and input, and sum over both possibilities. For Toffoli introduce a bit equal to the AND of the controls, enforce that equality with a zero-or-one factor and XOR the bit into the target. This introduces exactly one valid assignment per control setting. Every wire can now be expressed as a parity of output and internal bits plus a constant. Controlled phases are factors on those parities.

For a product input, a wire with one exactly zero coefficient supplies a linear equation on the internal bits. An input prepared in the one state supplies an equation just as a zero does. Eliminate pivots over GF(2), substitute into every factor and reject outputs violating any residual parity check. Each surviving assignment of the free bits has exactly one completion at the pivots. For m introduced bits and equation rank r on their columns, at most 2^(m−r) terms remain per compatible output. Some terms vanish through other constraints or cancel through interference. No tiny coefficient is dropped. Floating-point summation and regrouping can change rounding.

The kernel uses the earlier parity tables. It takes factors independent of the free bits outside the sum. For the rest, the table index is the XOR of the output projection and the free-bit projection. Each projection can be computed once for its respective argument. Multiply complex weights along each path and sum the amplitudes before computing any probabilities.

## Scope and limits

The automatic batch API tries this only after the existing specialized attempts and terminal monomial lookup decline for a grouped or product-or-grouped plan. The prefix before the first multi-wire column must admit local product preparation. Later columns permit the supported affine and phase gates, H, Rx, Ry and Toffoli in any order. The planner caps introduced bits at 16, combined physical and internal bits at 64, and free bits at six. The requested batch must fit within one register's worth of addresses. The unfiltered batch times path count must be at most twice the vector length and at most 1,048,576. These are conservative engineering limits. They do not predict the fastest solver for arbitrary circuits. The table count is capped at 256, each with at most 256 complex entries. A chunk holds at most 16,384 path weights. Input, output, factors and tables are separate allocations. Sampling, snapshots and the reusable state representation are unchanged.

## What the first experiment missed

The [18-wire screen](paths_screen.csv) crossed preparation, insertion order, number of added gates and batch size, with three seeds and three fresh processes for each version. Across 1,242 observations the first implementation gained at least 2.35× in each newly routed seed and batch, using per-seed median times. The eight late gates left 0, 1 or 2 unresolved bits. With 256 requests, median time fell from 29.696 to 0.156 ms. In the [first transfer panel](paths_transfer.csv), four scattered gates on a fully occupied 20-wire input left four free bits. At 65,536 requests, the first implementation took 36.830 ms versus 30.328 ms previously. It repeated the same output projection and common factors for each of the 16 paths. This motivated the sharing changes described above. The first transfer panel became a development set.

## Confirmation after sharing

On the [reused development seeds](paths_shared_transfer.csv), the previously slower batch took 14.951 ms versus 30.916 ms for previous auto. On [three untouched seeds](paths_shared_confirm.csv), the narrowest advantage for any newly routed seed and batch was 1.05×, close enough to warrant treating that case as a tie. The table shows medians at 20 wires across seeds 971–973 and three fresh processes per seed. The largest absolute complex error against Qulacs on the new route across all confirmation widths was 3.02 × 10⁻¹⁶. Every requested value was checked, including complete vectors on the large 12- and 16-wire batches. Fully mixed controls retain the previous route.

| Circuit | Free bits | Queries | Previous auto ms | Current auto ms | Peak RSS MiB, previous / current |
|---|---:|---:|---:|---:|---:|
| Eight late gates, fanout | 1 or 3 | 256 | 83.025 | 0.142 | 20.22 / 3.02 |
| Eight scattered gates, fanout | 1 | 256 | 67.596 | 0.150 | 20.30 / 3.03 |
| Four scattered gates, independent rotations | 4 | 256 | 25.149 | 0.202 | 23.66 / 3.14 |
| Fully mixed | 41–45 | 256 | 28.300 | 27.222 | 22.02 / 22.00 |
| Eight late gates, fanout | 1 or 3 | 65,536 | 84.481 | 2.537 | 25.19 / 8.09 |
| Eight scattered gates, fanout | 1 | 65,536 | 69.991 | 2.283 | 25.17 / 8.11 |
| Four scattered gates, independent rotations | 4 | 65,536 | 28.573 | 17.515 | 27.20 / 8.03 |
| Fully mixed | 41–45 | 65,536 | 33.062 | 33.074 | 25.20 / 25.23 |

The [independent rank check](paths_rank.py) propagates only the coefficients of the internal variables and eliminates rows in a different order. It reproduces the decision for all 327 distinct width, seed, family and batch cells across screen, development and confirmation. This tests policy implementation on these generators. It does not prove optimality. Query count, output compatibility and how many factors actually vary across paths also affect runtime.

## Reproduction

Use the build and environment procedure from [the monomial panel](MONOMIAL.md). Make separate copies of the current sources. For OLD apply unshared_paths.patch followed by disable_paths.patch from the repository root. For FIRST apply only unshared_paths.patch. For NEW use current sources. Build each worker and set variables to their absolute paths. Timings include planning and batched retrieval, excluding process startup, loading and output serialization. RSS is the process high-water mark. Times are interleaved within each panel on macOS arm64 with numerical library thread limits set to one. Qulacs 0.6.14 supplies reference values. The partial batches split between draws from the output distribution and uniform draws, with the single request drawn from the distribution.

```sh
python paths_transfer.py "$OLD" "$FIRST" > paths_screen.csv
python paths_transfer.py "$OLD" "$FIRST" transfer > paths_transfer.csv
python paths_transfer.py "$OLD" "$NEW" transfer > paths_shared_transfer.csv
python paths_transfer.py "$OLD" "$NEW" confirm > paths_shared_confirm.csv
python paths_transfer.py "$NEW" "$NEW" sector > paths_sector_confirm.csv
python paths_rank.py paths_screen.csv paths_transfer.csv paths_shared_confirm.csv
python summarize_paths.py paths_shared_confirm.csv
```

## Comparison with an explicit sector state

The [sector comparison](paths_sector_confirm.csv) uses the same confirmation fixtures and current binary for both routes. The baseline constructs a full affine sector state and queries it. For 256 outputs at 20 wires the late case was nearly tied at 0.150 ms for sector and 0.138 ms for current auto. Sector used 2.80 MiB and auto 3.03 MiB. For 65,536 outputs the times were 7.961 and 2.588 ms, with 6.78 and 8.09 MiB respectively. At 16 wires on seed 972 the sector method was 1.56× faster for 256 late-case outputs. With independent rotations and four scattered gates at 20 wires, the sector spans the register and took 163.098 ms for 256 outputs versus 0.207 ms for auto. Output support dimension and conditional path dimension describe different computational costs. The sector state can also serve subsequent queries, which these one-shot timings do not measure.

The final native release suite passed 583 tests including documentation tests with quadratic-stabilizer-index enabled. The WebAssembly library passed a compile check. Focused tests include exhaustive seven-wire comparisons, a 48-wire example with 16 internal variables all determined by the input equations, tiny nonzero preparation coefficients, invalid operands, duplicates and a batch crossing chunk boundaries. No browser timing or dedicated sampling comparison was made for this amplitude-only change.

The [output compatibility experiment](COMPATIBILITY.md) refines the batch work estimate. To reproduce this earlier panel from the newer sources, first apply disable_compatibility.patch to all disposable copies.
