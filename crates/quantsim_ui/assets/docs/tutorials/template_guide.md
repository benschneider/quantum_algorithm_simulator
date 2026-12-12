# Explore the circuit templates

Open **File > Load Template** and expand a category. In the circuit grid, click a numbered column to read all wires after that step, or click a section heading to read its last step. Hover over a gate to see what it does in the example. In **Results**, q0 is the rightmost bit of each joint state. The probability beside a wire describes that wire alone.

Use the triangle beside a section name to collapse its steps into one column. Click the compressed column to reveal the gates. For a range of your choice, set **First step** and **Last step** under **Sections** and click **Collapse steps**. Folding changes the view only. Playback still visits every numbered step.

## Measure a catalyst barrier

Open **Chemistry → Ru catalyst · complete barrier circuit**. Both geometries appear in the Circuit grid. Click a grouped column range to see its primitive gates. Columns 3–50 contain the first 48 for each geometry. Follow q28 and q90 of intermediate II through columns 9–11. A CX stores their parity on q90, CZPow adds a phase when q0 and q90 are both 1, and the second CX restores q90. Press **Run** to continue automatically past column 50. Run checks the wire probabilities after every column. Long native runs keep the gate history on disk for the session. Use **Recorded column** to revisit a step, open the group and click a gate to inspect it. **Return to live** brings you back to the current run. To step manually, click **More…** to see the next gates and inspect the first one. To see how workspace affects the calculation, set **Workspace per group** to **256 B** and inspect column 26. Only the CNOT targets q91 and q246 show **?**. At **512 B**, all 310 wires stay readable through column 69. At column 70, q29 and q181 show **?**. For an end-to-end calculation, run both six-orbital **spectrum** templates and read the dominant peaks under **Results → Ancilla register probabilities**. Use those energies to unwrap the corresponding **fine phase** peaks. The resulting small-space barrier is 35.5 mHa.

## Find a repeating pattern with a quantum circuit

Open **Algorithms → Period finding (modulo 15)**. Keep doubling a number, starting at 1, and take the remainder after dividing by 15. The sequence starts 1, 2, 4, 8, 1. It repeats every four doublings. At step 1 the circuit prepares all 16 counting values at once. At step 3 each count is paired with the residue of 2 raised to that count. Each labeled multiplication gate permutes the entire work register, including residues the lesson never visits.

At step 11 the inverse Fourier transform turns that repetition into four peaks. Open **Results → Ancilla register probabilities** to read q0–q3 together, with q0 as the low bit. Counting outcomes 0, 4, 8 and 12 each occur 25% of the time. Dividing the 16 possible bins by their spacing gives the period, 4.

Try **Algorithms → Period finding (modulo 221)**. This time 2 returns to 1 after 24 doublings. At step 19 the six counting wires q0–q5 give 64 frequency bins. The spacing is 64/24, about 2.67 bins. Peaks between two bins spread into their neighbors. The extra wire q14 is an independent reference. It has a 25% chance of reading 1 from step 1 and a 75% chance after its last X gate. The modulo-15 circuit uses q8 for the same comparison.

Click a **×** gate and choose **Read this step**. Follow a count through that multiplication, then compare it with other counts in the same remainder row. Just before the inverse QFT, remainder 1 belongs to counts 0, 4, 8 and 12 modulo 15, or to 0, 24 and 48 modulo 221. The count lists come from the gates. The probability beside each list comes from simulation at the selected step.

In the modulo-15 lesson, open **×2** and choose **Expand into 9 gates**. Follow count 1 and use **Next gate** to watch the four work bits change. Their decimal value starts at 1, briefly reaches 3, and finishes at 2. The ×4 block expands into six gates. Use **Collapse 9 gates in grid** to tuck the expanded multiplication back into one column. Clicking **×2** in that column reveals the same nine gates again. Each group of three (CNOT, Toffoli, CNOT) swaps two work bits when its counting wire is 1. These reversible operations act on the whole superposition. Only the completed block gives the modular product. Reload the template to restore the compact circuit.

Open the RAM estimate menu, enable **Budgeted walkthrough**, set **Workspace per group** to **1 KiB** and run either lesson again. A question mark means that the displayed result depends on work the editor skipped. Compare the independent reference with your full run. Its last X can still be followed even when a modular multiplication was skipped.

## Build a gate from a truth table

Open **Circuit → Gates → Reversible function…**. Choose **In place** and two wires. For inputs `00, 01, 10, 11`, set the outputs to `01, 10, 11, 00`. This adds one and wraps around after three. Each output occurs once, so the mapping can run backwards.

Choose **Insert block**, then **Expand into gates**. With q0 as the low bit, a CNOT flips q1 when q0 is one, then X flips q0. Follow the row for input `01` through both gates to see `01 → 11 → 10`. The **Basis-state trace** shows what the gates do for each possible input. Choose **Check all inputs** to simulate the expanded block separately on every row and compare its output with your table. **Circuit probabilities** come from the circuit you actually prepared. You can fold the gates back into a single column.

For a function such as AND, use a circuit with three wires and choose **XOR into target**. Select three wires and tick just the row for input `11`. The two inputs pass through and the third wire flips when both are one. Starting that target at zero writes the AND result into it.

## Follow a chain of spins

Choose **File → Load Template → Scale experiments → 1,000-qubit Ising chain**. The editor opens at step 1 with every wire at 50%. Step 2 adds a phase on the odd wires. Steps 3–8 couple nearest neighbors. At step 9, compare an end spin (q0), an odd spin (q1) and an interior even spin (q2). Remove the step 2 rotation on q1 and run again. Switch from 180 KiB to 1 KiB and inspect step 9 again. At 180 KiB, one MPS represents the chain. At 1 KiB, the editor follows each wire’s gates back to at most four spins and simulates that small circuit. Compare the same three probabilities in both runs.

## Cross the workspace limit with one gate

Open **Scale experiments → GHZ bridge (workspace limit)**. Step 5 has two independent 14-wire registers. At step 6 a CZ joins them. A 28-wire dense group would take an estimated 8 GiB of numerical workspace. The Clifford tableau reads the same wire probabilities with 936 B, including its readout scratch.

Set **Workspace per group** to **256 B**. At steps 5–8 the walkthrough still reads 23 of the 29 wires. Follow q28 through its flip at step 7 and its CNOT at step 8. Its probability remains available at both steps.

Raise the budget to **896 B**. Parity and local gate histories together recover every wire through the final step, including after the CZ joins the trees.

## Try the 2019 Sycamore sampling experiment

Open **File → Load Template → Scale experiments → Sycamore random sampling (53 qubits)**. This is the published seed-0 circuit with all 20 cycles and no couplers removed. Its 81 editor columns include the calibrated rotations around each layer of fSim gates. The final column sets the measurement basis. [Experimental circuits and measured bit strings](https://doi.org/10.5061/dryad.k6t1rj8) · [Source gate list in wire order](https://github.com/Fanerst/simulate_sycamore/blob/6100f5c0b506c6677417dfd0535f9e3072de40e4/data/circuit_n53_m20_s0_e0_pABCDCDAB.py)

1. At step 1, each spin has a 50% chance of reading 1. Select q3. Its first coupler changes that probability to 48.10% at step 3. Can you predict step 4? A Z rotation changes the phase and leaves the probability at 48.10%.
2. At step 8, q3 reads 1 with probability 85.51%. The third coupler layer at step 11 connects all 53 wires. To read q3, the planner follows just the six wires that can affect its answer. It reads 1 with probability 53.30%.
3. With a **1 MiB** walkthrough budget, step through to **30**. Every wire has a probability. At **31**, 19 fSim gates couple pairs of wires and several probabilities show **?**. In **Results**, choose **Resolve missing wires**. The editor splits the larger calculations into pieces and fills in all 53 probabilities at the same budget.
4. The hardware experiment recorded strings of 53 measured bits. An individual string has no pass/fail answer. The researchers checked sampling statistically using ideal output probabilities and smaller verification circuits. [Original paper](https://doi.org/10.1038/s41586-019-1666-5)

## Find the first unreadable step in a scrambler

Open **File → Load Template → Scale experiments → 32-qubit butterfly scrambler**. At step 1, even wires read 25% and odd wires read 75%. Fractional controlled-X gates couple wires one, two, four and then eight places apart. Local X- and Y-axis rotations between these layers turn phase differences into visible probability changes.

Set **Workspace per group** to **1 MiB** and select step 7. Four independent eight-wire registers supply all 32 probabilities. Step 8 joins them into two 16-wire registers. Splitting their gate histories keeps all 32 probabilities readable. At step 9, q0 reads about 64.64% and q1 about 70.56%.

Step 10 couples the two halves. At 1 MiB you can still inspect every wire through step 13. Steps 14 and 15 each show four wire probabilities. At step 16 every wire shows **?**. Five different pairings and their intervening rotations spread the gate history of each final wire across all 32 wires. The walkthrough estimates **128 GiB** for its dense route through this group. Return to step 13 to see the last complete readout.

## Watch electrons hop between sites

Open **Scale experiments → Hubbard electron hopping (workspace limit)**. The two rows in the layout show opposite spins on 16 sites. Each two-site dimer starts with both electrons on its left site. At step 5 either electron has a 50% chance of being on either site. Step 6 pulses the on-site repulsion. At step 10 either spin reads 25% on the left and 75% on the right. Set both step 6 phases on the first dimer (q0–q16 and q1–q17) to zero. The second hopping pulse now transfers both electrons to the right site.

This is a pulsed Fermi–Hubbard model with hopping angle π/4 and on-site phase −π/3. Each four-gate hopping block temporarily stores occupation parity; interpret site occupations at the end of the block. At step 11 the first gates between dimers join all 32 wires. Evolving all 32 wires together would take an estimated 128 GiB of dense workspace. Each wire probability depends on a much smaller set of earlier gates. The largest such calculation uses eight wires and an estimated 8 KiB of dense workspace, well within the default 1 MiB. At step 14 either spin has 25% occupation on site 0, 75% on site 15 and 50% on every interior site. At **1 KiB**, the two end sites still have readouts for both spins. A **?** on an interior wire means its readout exceeded the budget. For physical context, see [two fermions in a double-well experiment](https://doi.org/10.1103/PhysRevLett.114.080402).

## Follow a ring or a tree

Under **Qubit layouts**, open **Ring interferometer (8 qubits)** and step through the 2D map. At step 4 the excitation is equally likely to be at q0 or q1. Three pairs of SWAPs carry those amplitudes around opposite sides of the ring. At step 11 they recombine and q4 reads 1 with certainty. To send the excitation to q5 instead, open **Circuit**, right-click the Z on q4 in step 8 to remove it, and press **Run**.

Open **Binary tree GHZ (7 qubits)** in the same category. Step through the CNOTs and watch each newly reached qubit turn the same color as the root. At the final step every qubit reads 1 half the time. In **Results**, the only joint outcomes are seven zeros and seven ones.

## Measure entanglement across a cut

Open **Entanglement > bell**, press **Run**, and choose **Entanglement cut** in **Results**. The cut separates q0 and q1. The CNOT crosses it at step 2. Its predicted rank bound is 2, the dense state has rank 2, and the entropy is 1 bit. Right-click the H gate at step 1 to remove it, then press **Run** again. The same CNOT still gives a bound of 2. Its input is now `00`, so the dense rank stays at 1 and the entropy is 0 bits.

Open **Qubit layouts > Sycamore 2×8 patch**. Choose **Entanglement cut** and use **Paired columns** with four columns on the left (q0–q3 and q8–q11). In **Circuit**, click a round heading to read its final coupling step. The two SYC gates that cross the middle cut act on q3–q4 and q11–q12 at steps 6, 14, 22 and 30.

| Round | Step | Rank bound | Dense rank | Entropy (bits) |
| --- | --- | --- | --- | --- |
| Input | 0 | 1 | 1 | 0 |
| 2 | 4 | 1 | 1 | 0 |
| 3 | 6 | 16 | 16 | 3.810 |
| 7 | 14 | 256 | 256 | 7.632 |
| 11 | 22 | 256 | 256 | 7.199 |
| 16 | 32 | 256 | 256 | 7.249 |

Compare rounds 7 and 11. Both states occupy all 256 Schmidt terms across the cut. The entropy drops at round 11 because their weights become less evenly distributed.

The **Simulated state** column also works on wide product states and on cuts that pass once through the retained MPS chain, either between sites or between the two wires of one site. It uses the actual site order chosen for the circuit. For interleaved cuts it tries both directions along the chain and uses the cheaper sweep that fits. If both exceed the cut readout limits, it marks the state result unavailable. The gate bound is reported separately.

## Find a correlation

- **Bell** — Click step 1. The two populated rows are `00` and `01`, so only q0 is uncertain. At step 2 the rows are `00` and `11`. Each wire now reads 1 half the time, and the two always agree.
- **GHZ** — Compare steps 2 and 3. The rows change from `000` and `011` to `000` and `111`. The second CNOT extends the correlation to q2. Only two of the eight possible outcomes occur.
- **ghz 50** — At step 6 the first 32 wires agree and q49 still reads zero. At step 7 all 50 agree. In **Joint samples**, each shot records either 50 zeros or 50 ones. Each wire's exact probability of reading one is 50%.
- **bell 256** pairs the two ends of a 256-wire register. At step 2, read the leftmost and rightmost bits in **Joint samples**. They always match. All 254 bits between them stay zero.
- **Bell test complex** — q0 and q1 share a Bell pair. Ancillas q2 and q3 control the rotations used to read it. At step 5, group the rows by their first two bits (q3 q2). Each setting has 25% total probability. Within setting `00`, the last two bits agree about 85% of the time. Within setting `11`, they agree about 15% of the time. To check a setting, add the probabilities of its two matching rows and divide by 0.25.

## Try a wider circuit

- **MPS ladder echo 256** opens a separate window for the benchmark’s 2×128 ladder. Eight rounds run forward and then in reverse. Under **Manual**, select cap 128 and read the measured chance of recovering all zeros (about 0.067%). Select cap 256 and it rises to about 100%. The browser shows the recorded measurements. On desktop, choose **Run echo** to repeat the run yourself.
- **phase echo 512** puts every wire into superposition, applies a 45° phase, undoes it and returns every wire to 0. In the circuit grid, right-click the q0 gate under **Undo phase** (step 3) and press **Run**. In **Wire readout**, q0 now has a 14.64% chance of reading 1. The other 511 wires return to 0.
- **grouped blocks 1024** prepares 256 independent four-wire groups. At **Rotate each block** (step 4), q4 and q5 always agree. At **Bridge two blocks** (step 5), the CNOT from q3 to q4 joins the first two groups into one eight-wire group. To measure how often q4 and q5 disagree, add a sixth step with a CNOT from q5 to q4. Run it and read q4. It shows 50%. Right-click the step 5 bridge to remove it and run again. Now q4 shows 0%.

## Turn a phase into an answer

- **Deutsch algorithm** — q0 asks the question and q1 is the helper. Compare steps 2 and 3. The oracle for the balanced function `f(x) = x` changes amplitude signs while every row stays at 25%. At step 4, the final Hadamard turns that difference into a definite 1 on q0, the answer for a balanced function.
- **Grover** — Of the four possible states, the oracle marks `11`. Compare its amplitude before and after step 2. Its sign flips while its probability stays at 25%. Click step 6 to see interference concentrate the entire probability on `11`.
- **Grover algorithm** — This version searches eight states. Follow the `100` row (q2 = 1). It starts at 12.5%, reaches 78.125% after the first amplification at step 7, and about 94.53% after the second at step 13.

## Read a Fourier transform

To try the transform on your own input, choose **Gates → Insert QFT…** and select the first wire, the width, and the step after input preparation. Click the new **QFT** section heading to see its output, or select individual columns to follow the gates.

- **fourier wave 50** — Choose **Next step** to read each caption above **Results → Amplitude waveform**. Steps 1–4 spread the flat real amplitudes across the first 2, 4, 32 and 64 positions. Step 5 spreads them over all 2^50 positions. The graph still shows 64 at a time. In steps 6–10, five phase gates turn progressively smaller blocks of amplitudes. At the last step, the imaginary trace peaks at index 8, crosses zero at 16 and reaches its trough at 24. The real trace follows a cosine. Together the 64 points show two periods of a single Fourier mode. In **Budgeted walkthrough**, each wire evolves independently with 64 B of estimated workspace. Try 63 B: the first four steps retain readouts for untouched wires, and steps 5–10 show **?**. At 64 B all ten steps fit.
- **QFT** — Step 1 prepares `01`. At step 3, the populated rows `01` and `11` have the same probability and their amplitudes differ by a quarter turn in phase. At step 5, read the four amplitudes in basis order. They are `0.5`, `0.5i`, `−0.5` and `−0.5i`. A probability chart alone would show four equal bars.
- **QFT4** — Step 1 prepares `1011`, or 11. At step 13, all 16 rows have probability 6.25%. Follow the first two amplitudes. The first is `0.25` and the next is about `−0.0957 − 0.2310i`. Each successive row advances by 11/16 of a turn. [Fourier transform definition](https://quantum.cloud.ibm.com/docs/en/api/qiskit/qiskit.circuit.library.QFTGate)
- **qft 50** — Select **Input** at step 1. An X gate on q45 prepares a single spike at basis index 2^45. Choose **Play** to follow the transform or **Run** to jump to step 101. The imaginary trace peaks at indices 8 and 40 and reaches its troughs at 24 and 56. Each wire reads one with 50% probability. To reveal a phase in the wire readout, add an H on q49 at step 100. The final swap carries that wire to q0, which now reads one about 0.96% of the time. At step 6, change the CZPow between q45 and q49 from `0.0625` to `0.3333333` and run again. Now q0 reads one with 25% probability. With the original input, the wires stay separable through the controlled phases. A 2 KiB walkthrough budget covers all 101 steps.

## Follow a state from sender to receiver

Step 2 of **quantum teleportation** creates a shared Bell pair on q1 and q2. At step 4, the sender's input on q0 has a 25% chance of reading 1 and a positive imaginary amplitude on its 1 component.

Click step 6. The receiver q2 still reads 1 half the time. The X correction at step 7 restores its 25% probability. To see why the Z correction at step 8 matters, follow the `101` row in **Joint state**. Its amplitude changes from `−0.25i` to `+0.25i`, restoring the message's relative phase in that branch. This circuit uses quantum controls for the two corrections. In a separated sender–receiver protocol, the sender measures and communicates two classical bits. [Teleportation protocol](https://quantum.cloud.ibm.com/learning/en/courses/basics-of-quantum-information/entanglement-in-action/quantum-teleportation)

## Follow a Sycamore coupler

Open **sycamore echo 53** and press **Play** to watch seven layers of CNOTs reach every site from q23. At step 8 the only joint outcomes are all zeros and all ones. At step 9 a Z gate on q33 changes their relative phase while the colors stay at 50%. The circuit then reverses the CNOT layers. The final Hadamard makes q23 read 1 every time. To compare, right-click the Z in step 9 of the circuit grid to remove it, then run again. Now q23 reads 0 every time. [Watch the 29-second demo](https://benschneider.github.io/quantum_algorithm_simulator/showcase/sycamore-echo-53.mp4) · [Looping GIF](https://benschneider.github.io/quantum_algorithm_simulator/showcase/sycamore-echo-53.gif)

Open **File > Load Template > Qubit layouts > sycamore 53**. The five-step circuit uses a 2×4 patch on the 53-site chip. [Watch the 3D walkthrough](https://benschneider.github.io/quantum_algorithm_simulator/showcase/sycamore-3d-walkthrough.mp4)

- In the **Layout** tab, drag inside the **3D stack** to orbit the chip. Time runs upward. Gold bonds show which couplers are active on each layer.
- Choose **Next step** to prepare q21 in 1 and seven neighbors in superposition. Advance twice more. Four outer row couplers light up at step 2, then two middle row couplers at step 3.
- At step 3, choose **q33** under **Inspect**. It belongs to a four-qubit group. Hover over q33 on the active layer to see its 50% probability of reading 1.
- Advance to step 4. Four couplers connect the rows. The inspector now shows **Independent** for q33, and its probability of reading 1 has reached 100%. The other seven patch sites share one group.

Step 5 turns the accumulated phases into measurable probabilities on those seven sites. To watch the circuit again, return to step 0 and press **Play** for one step every two seconds. The patch uses the ideal SYC gate on ten of the chip’s 86 couplers. [Chip layout and ideal gate](https://quantumai.google/hardware/datasheet/weber.pdf)

## Inspect a parity check

In **plaquette z check**, four data qubits surround one ancilla, q4. This is one local check from a surface-code-style layout. Under **Qubit layout**, choose **2D layout** and click the central square **A0 (q4)** to highlight its four neighbors.

Step 1 flips q3. Predict when q4 will first read 1. Switch to **3D stack** and click the central ancilla at **t4**, then **t5**. The dashed links show its physical neighbors. At t5 the gold connection shows the CNOT from q3 to q4. In **Results**, q4's probability of reading 1 rises from 0% to 100% as it records odd parity.

For the repetition-code templates and **Steane code (7 data qubits)**, open **Error correction** in this tutorial. In the Steane example, compare the two syndrome registers after **Z checks** and **X checks** to locate a bit flip, a phase flip, or both.

In **Lattice surgery (two logical qubits)**, follow the seam between the two patches. Inspect q10 at **Read logical ZZ** to see the parity they share, then step through the split to leave an encoded Bell pair.
