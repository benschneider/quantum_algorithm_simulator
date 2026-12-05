# How Quantsim learned to do less work

Quantsim research note · 5 December 2026 · Selected development benchmarks

Imagine asking how many links in a network will connect points of different colors. In one quantum experiment, we wanted the average count over 6,144 links. Many links had identical surroundings, so just 411 different calculations covered them all. **Every link still counted.** That idea runs through much of our work on Quantsim.

| What we changed | What we measured | Why it helped |
|---|---|---|
| [Store only the filled entries](sparse-custom-gates/README.md) | Loading a custom gate took **165 → 3.31 MiB** of peak memory. | Each row had only four useful numbers among 4,096 positions. We saved those numbers and their locations. |
| [Keep one copy of each pair](stabilizer-compact-index.csv) | On 20,480 qubits, the finished lookup table shrank from **100.3 to 25.6 MiB**. | A pair of qubits needs one record even if we can name the pair in either order. We packed those records and kept only the information needed for lookup. |
| [Work backward to tune a circuit](vqe-adjoint.csv) | A complete 64-qubit energy search took **14.32 → 0.93 seconds**. | One backward pass tells us how the controls affect the energy. The search needed just 14 circuit preparations, down from 4,622. |
| [Solve matching neighborhoods once](maxcut/five/README.md) | **411 distinct calculations** covered all **6,144 links** in one 4,096-qubit network. | In five rounds, only nearby operations can affect a link. When two neighborhoods match, we reuse the answer and count it twice. |
| [Combine choices as soon as possible](pauli-response/README.md) | One repeat evaluation of a 4,096-qubit spin echo took **550 → 4.42 microseconds**. | Once a choice has affected its last interaction, we can add its contributions together. Later steps have fewer possibilities to track. |
| [Track changes between repeated pulses](pauli-response/temporal/README.md) | The solver finished **8 of 8 deep echoes**, up from **3 of 8**, including both 8,192-qubit cases. | Recording what changed between two pulses lets us finish that part of the calculation locally. One late step no longer has to remember every earlier choice. |
| [Split oversized calculations](maxcut/allowance/README.md) | **All 8 missing link contributions** were recovered, completing two more networks. | We added up smaller pieces in the same workspace. This took more work, which the caller explicitly allowed. |
| [Run jobs of different sizes together](maxcut/packing/README.md) | With eight workers and a 32 MiB workspace, the hardest repeat evaluation took **1,023 → 715 ms**. | Two long jobs had been waiting for each other. Their buffers fit side by side, so both could start together. |

Each row describes a separate experiment with its own starting point. Timings are medians on the tested machine. A repeat evaluation uses a plan already built for the circuit. MiB measures memory, and a microsecond is a millionth of a second. The gains across rows do not multiply.

## What changed in our thinking

**We learned to ask what has to stay in memory at the same time.** An echo tests how much of a signal returns after a sequence of operations is reversed. In our 8,192-qubit example the qubits were strongly linked, yet we could calculate the return signal and how it changed with each of eight controls. The complete list of possible outcomes would still be enormous. The practical opportunity is that many experiments need just a few such measurements, often at many settings.

**Finishing a calculation and making it faster are separate achievements.** On two networks, eight missing contributions prevented us from reporting either complete average. Splitting the work gave us both averages and all ten sensitivities, which tell us how each control changes the result. The default limits stayed in place. Once we had complete answers, scheduling the pieces together cut the hardest two-setting run from **2.83 to 2.15 seconds**, including setup. At the 32 MiB workspace limit the whole program peaked around 107 MiB.

**The exceptions taught us how to choose.** Skipping empty entries worked beautifully for a custom gate. In the network calculation, even the smallest of the eight peak tables still had over a million allowed combinations. We chose to split those sums. Likewise, running differently sized jobs together helped most when memory was tight. With 128 MiB available, the hardest repeat took **309 → 321 ms** while peak memory fell by about **21 MiB**. Two fresh networks both improved at 32 MiB. A useful rule needs a test where it helps and a test where it should stand aside.

**We checked that the shortcuts preserved the answer.** For the three complete five-round networks, we checked every link contribution and all ten sensitivities at two settings against an independent calculation. The largest difference in a sensitivity of the full sum was below **0.000000000056**. Changing the schedule preserved the results digit for digit, down to the last stored bit. These checks establish numerical agreement for the tested circuits. The wide echo and network methods are optional and compute specific measurements. Their results do not establish the cost of simulating arbitrary circuits of the same size.

**What we would try next.** Split a few of the largest jobs one more time. Smaller pieces could let more workers run together, but they also add arithmetic. We would keep the change only if the complete run improves under the same memory limit and the independent checks still pass.

## Benchmark records

The table links to the original studies. Additional records include the [energy search and compact lookup methods](README.md), [network reference values](maxcut/allowance/README.md), [counts of allowed combinations](pauli-response/support/README.md) and [scheduler validation on fresh graphs](maxcut/packing/validation.csv). These notes summarize existing measurements from several development builds. They cover selected tasks and exclude comparisons with other simulators.
