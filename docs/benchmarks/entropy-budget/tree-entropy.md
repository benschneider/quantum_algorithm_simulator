# Source entropy and working memory on the 500-qubit tree

The 500-qubit branching tree fits in both wire orders across the full input ensemble sweep. With 999 random bits and 256 shots, the median retained state used 32,512 bytes and median total runtime was under 1.90 ms. The previous automatic path stopped during state preparation even at zero source entropy. [Matched production benchmark](tree-readout.md)

| Source entropy | Packed input | Median retained state | Peak RSS, natural / shuffled | End to end, natural / shuffled |
|---:|---:|---:|---:|---:|
| 0 bits | 0 B | 30,464 B | 3.21 / 3.22 MB | 2.15 / 1.82 ms |
| 500 bits | 63 B | 32,512 B | 3.33 / 3.33 MB | 1.88 / 1.86 ms |
| 999 bits | 125 B | 32,512 B | 3.33 / 3.34 MB | 1.89 / 1.87 ms |

All rows include 64 wide amplitude queries and 256 shots. RSS entries are medians of per-process peaks. Retained state is the increase in live heap while preparing the simulator, with the authored circuit already resident. There are four runs per wire order at zero entropy and twelve at each nonzero level. The same saved input masks are used for both orders. [Raw trials](tree_trials.csv)

## What Shannon's bound measures here

The tree, target set, wire permutation and enabled-bit count are fixed and known to the encoder and decoder. The first 500 choices specify one input sign per wire. The next 499 specify an edge phase of +i or −i. With the first k choices independently fair and the rest fixed, the source has exactly 2ᵏ equiprobable settings. Its entropy is k bits. The sampled masks replay this defined ensemble. Storing the k bits consecutively attains the bound, with up to seven padding bits in the final byte. [Shannon, A Mathematical Theory of Communication](https://academicweb.nd.edu/~powers/ame.20231/shannon1948a.pdf)

Every setting also identifies a distinct ideal state, including after the fixed final Hadamards. Immediately before that reversible layer, the relative amplitude of each one-bit address gives its sign. At a two-bit address corresponding to an edge, dividing the relative amplitude by its two signs recovers the edge phase. An untimed check inverted this map using 1,000 public amplitude queries per fixture. It recovered the exact packed input on all 14 tree fixtures, including the fixed suffix in the 0- and 500-bit cases. [Source recovery](src/tree_source.rs)

At full source entropy, 32,512 retained bytes are about **260 times the 125-byte packed payload**. This measures the cost of retaining a queryable state for a known input family. The simulator stores general wire and edge data and indexes for readout. A source encoder can assume those fixed structures are already known. The 125-byte reference gives a target for a compact description. Comparing implementations also requires measuring the time and temporary space to answer the same queries. At 500 and 999 bits the median retained size is identical despite the extra 499 random choices. At 999 bits the authored circuit alone occupies a median 247,435 bytes of heap, about 7.6 times the retained readout state. That makes circuit storage the larger measured target for reducing end-to-end memory.

The [wide tree sweep](tree-capacity.md) increases the register width with every source choice enabled and measures the first refusals under 5 GB.

## Independent entropy-suite control

The existing four-phase graph generator draws a sign for each wire and one of four phases for every pair, giving n² bits. The before and after builds replayed the same three archived masks at each width under the same decimal 5 GB guard. Each build passed all 72 analytic amplitude probes and all 1,148 forced-outcome checks within 2,304 shots. The control uses a single terminal Hadamard and exercises the existing grouped path. [Four-phase source model](phase-capacity.md) · [Matched control trials](tree-entropy-controls.csv)

| Qubits | Source bits | Median peak RSS, before / after | Median evolution, before / after |
|---:|---:|---:|---:|
| 100 | 10,000 | 4.00 / 4.03 MB | 0.63 / 0.61 ms |
| 500 | 250,000 | 32.70 / 32.75 MB | 15.37 / 14.84 ms |
| 1,024 | 1,048,576 | 128.16 / 128.16 MB | 61.76 / 63.86 ms |

To replay this control, use the phase-capacity driver with widths 100, 500 and 1024 and masks 0, 1 and 2. Supply the corresponding worker via `--executable` and a fresh CSV via `--output`. To recover the tree's source bits, append `check-source` to the tree worker's normal invocation; it exits after validating the recovered bytes.
