# Read a five-wire repetition circuit

Open **File**, expand **Error correction** under **Load Template**, and load **error correction phase flip**. Three data wires (q0, q1, q2) encode one logical qubit. Two separate ancillas (q3, q4) start in `|0>` and collect parity. The middle data wire, q1, holds the logical input before encoding and the output after decoding.

Click a numbered column to inspect the joint state of all five wires after that step. Click a section heading to inspect its last step. Step 0 shows the initial state. Read the basis rows in **q4 q3 q2 q1 q0** order, with the ancillas first. At step 2 the amplitudes are `0.8660` for `00000` and `0.5000i` for `00010`. Keep their relative phase in mind when you compare the decoded output. Inspecting a step leaves the state available for the next gate.

| End of section | Bit-flip template | Phase-flip template |
| --- | --- | --- |
| Prepare input | 2 | 2 |
| Encode data | 4 | 5 |
| 1 fault / 2 faults | 5 | 6 |
| Z coupling / X coupling | 7 | 10 |
| Correct X / Z errors | 11 | 14 |
| Decode output | 13 | 17 |

## Follow the parity checks

In **Qubit layout** below the circuit, read the sites from left to right as **q0 · A0 · q1 · A1 · q2**. Select A0 (wire q3) to highlight its two neighbors, q0 and q1. A1 (wire q4) neighbors q1 and q2.

In the two-fault bit-flip template, choose **3D stack** and look at step 5. The X gates act on the two outer data sites. Follow A0's vertical trail to see its CNOT with q0 at step 6 and with q1 at step 7. Select A0 on layer 7 and read q3 and q4 in **Results**. Both now hold 1.

The links in these examples show the four parity-check couplings. Other steps can use gates between distant sites. For example, the encoding CNOT from q1 to q0 acts directly in the simulator.

In **error correction bit flip**, the encoded data occupy `000` and `111`. During **Z coupling**, CNOTs from q0 and q1 write their parity into q3. CNOTs from q1 and q2 do the same for q4. A 1 flags a disagreement in that pair.

In **error correction phase flip**, the data are encoded in the X basis. Compare steps 5 and 6. All eight populated basis rows still have probability 12.5%, but the Z fault changes amplitude signs. In **X coupling**, each ancilla gets a Hadamard, controls one CNOT into each of its two data wires, then gets a final Hadamard. That last H makes the X parity readable as a 0 or 1 on the ancilla. At step 10 both checks are ready. For the default middle-wire fault, every populated row starts with `11`.

| Data fault | q4 q3 syndrome |
| --- | --- |
| None | `00` |
| q0 only | `01` |
| q1 only | `11` |
| q2 only | `10` |
| q0 and q2 together | `11` |

## Compare one fault with two

Run **error correction phase flip** and **error correction phase flip two faults** in turn. Check the syndrome at step 10 and the logical output at step 17. For the bit-flip pair, use steps 7 and 13. Both versions of each pair use the same encoder, parity checks and correction gates.

A fault on q1 changes both pair parities. Faults on q0 and q2 change one parity each, producing the same `11`. The correction circuit uses q3 and q4 directly as controls. Syndrome `01` corrects q0, `11` corrects q1 and `10` corrects q2. With one matching fault this restores the encoded state on all three data wires. With faults on both outer wires, the same correction acts on q1, leaving a logical flip. The final decoder returns q0 and q2 to zero and leaves the two syndrome bits on q3 and q4.

| Faults | Final amplitude of `11000` | Final amplitude of `11010` | Chance q1 is 0 |
| --- | --- | --- | --- |
| q1 only | `0.8660` | `0.5000i` | 75% |
| q0 and q2 | `0.5000i` | `0.8660` | 25% |

To try another syndrome, open a single-fault template and find the injection gate in the JSON tab. Change its `qubits` entry from `[1]` to `[0]` or `[2]`, choose **Apply Changes**, and inspect the end of the coupling section. For a clean run, replace the entire fault step with `[]`.

## Correct bit and phase flips with the Steane code

Open **File → Load Template → Error correction → Steane code (7 data qubits)**. The example encodes one logical qubit across q0–q6. At step 8 a Y gate on q4 introduces both a bit flip and a phase flip. Six ancillas record which parity checks changed. Together those bits are the *syndrome*.

Open **2D layout**. The template places q0 at the upper-left tip, q1 at the upper-right tip and q3 below. Each tip belongs to one check. Moving inward, q2, q4 and q5 each sit where two checks meet. The central site q6 belongs to all three. At step 12, follow q4 into the upper-left and lower regions to find the two ancillas that report the default fault. To try a different drawing, choose **Arrange by interactions**. Open **Check regions** to see exactly which four data wires belong to each check in either view.

In **Circuit → Inspector**, open **Read section** to jump to a checkpoint. **Next step** lets you watch each gate layer. The **Ancilla readout** shows the probability of reading 1 on each wire while a check is in progress. Read the bits at the end of the section.

To watch one check form, choose **Z checks** under **Read section**, then **Follow wire** with q7 selected. Click the four steps below the diagram. The solid line visits q0, q6, q4 and q2 in turn as each CNOT writes into q7. With the default fault, q7 reads 1 after the fourth gate.

| Checkpoint | What to look for with the default Y fault |
| --- | --- |
| **Z checks**, step 12 | q9 q8 q7 read `101`. Binary 101 is 5, the one-based address of q4. A bit flip occurred there. |
| **X checks**, step 18 | q12 q11 q10 also read `101`. The phase flip occurred on the same wire. |
| **Correct Z errors**, step 56 | Both corrections are complete. The six check bits keep their values and the temporary decoder wire q13 returns to 0. |
| **Decode output**, step 61 | q2 again holds √3/2 · &#124;0⟩ + i/2 · &#124;1⟩, up to a common phase. The other six data wires read 0. |

Try replacing the gate at step 8 with X on q0. The Z checks now read `001` and the X checks read `000`. Try Z on q6 and the two readings become `000` and `111`. The same recovery gates run for every choice. They use the ancilla bits as quantum controls, so you can step through the entire correction without measuring the logical state.

This lesson assumes ideal encoding, parity checks and recovery gates, with a single fault on the encoded data between encoding and extraction. [Steane code and stabilizer checks](https://errorcorrectionzoo.org/c/steane)

## Merge and split two logical qubits

Open **File → Load Template → Error correction → Lattice surgery (two logical qubits)**. The four data sites on the left (q0–q3) encode one logical qubit. The four on the right (q4–q7) encode another. Start with **Circuit → Inspector → Read section → Encode two patches**. Each patch holds its own logical |+⟩. The aim is to learn whether their logical Z values agree while preserving the superposition within each outcome.

In **2D layout** and on the active time slice in **3D stack**, a tinted region surrounds the data sites of a check. Red means X, green means Y and blue means Z. The letter on the outline also identifies the basis. Watch the two blue seam bands at step 5, the single red region at step 11, and the two separate red edges at step 17. The centre of each site still shows its probability of reading 1. Open **Check regions** for the exact wires when two outlines overlap.

| End of section | What to inspect |
| --- | --- |
| **Merge at the seam** · step 5 | Follow q8 across the upper pair and q9 across the lower pair. Each ancilla records whether its two neighboring bits differ. |
| **Check merged patch** · step 11 | The central ancilla q13 reads 0. The four boundary sites jointly pass their X check while the patches are joined. |
| **Read logical ZZ** · step 13 | q10 is 0 if the two seam records agree and 1 if they differ. This gives the parity of the two logical qubits. For these inputs each outcome has probability 50%. |
| **Split the patches** · step 17 | q11 and q12 now check the facing edges separately. Each reads 1 half the time, but they always agree in a joint readout. |
| **Restore patch checks** · step 19 | The two patches have their original checks again. An even q10 record leaves a superposition of logical 00 and 11. An odd record leaves a superposition of 01 and 10. |
| **Align Bell outcomes** · step 21 | An odd record flips the right logical qubit. Both branches now give the same encoded Bell pair. q10 still holds the parity from step 13. |

Try removing both H gates at step 1 and placing X on q4. That prepares logical 01. Jump back to **Read logical ZZ**. The individual seam bits are each still 50%, but q10 now reads 1 with certainty. Remove the X as well and q10 reads 0 with certainty.

This distance-two example runs one ideal merge and split. It stores check outcomes on ancillas and uses them as gate controls so you can step through both branches. A fault-tolerant implementation needs repeated syndrome measurements and decoding. [Horsman et al., *Surface code quantum computing by lattice surgery*](https://doi.org/10.1088/1367-2630/14/12/123011)

## Annotate your own circuit

Click a wire label to choose **Data**, **Ancilla** or **Unlabeled**. Open **Sections** beside the timestep slider, choose **New section**, enter its label and first and last steps, then save. Both endpoints are included. The wire roles and section ranges are saved with the circuit JSON.

Tag the participating wires **Data** and **Ancilla**. Quantsim recognises CNOTs that collect Z parity from distinct data sites into a fresh zero ancilla. It also recognises an ancilla Hadamard, a sequence of controlled X, Y or Z gates of one type, and a closing ancilla Hadamard. At least two data sites must participate and their checked observables must stay compatible throughout the extraction. Ordinary gates on unlabelled wires do not acquire a check overlay.

To illustrate a different operation, add a `check_regions` array inside `layout` in the JSON tab. For example, `{"basis":"Z","wires":[1,4],"start":4,"end":5}` draws a blue band around q1 and q4 during steps 4 and 5. Authored regions take precedence at the steps they cover. In the surgery example, steps 12–13 are annotated because q10 combines the earlier seam records after extraction has finished.

For the derivation of the two parity checks, see [IBM Quantum Learning on repetition codes](https://quantum.cloud.ibm.com/learning/en/courses/foundations-of-quantum-error-correction/correcting-quantum-errors/repetition-codes).
