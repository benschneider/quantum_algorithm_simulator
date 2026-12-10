# Searching the next all-zero Sycamore amplitude

A later [complete step-49 evaluation](restore-cuts.md) reselected the cuts and summed all 2,048 slices. The planning-only figures below record the earlier search.

The 53 single-qubit rotations at editor step 45 change the question that the contraction must answer. In step 44 the final all-zero projection absorbs each of the last couplers. In step 45 the output is a superposition on each wire before it reaches those couplers. We searched for an exact contraction under a 4 GiB per-worker RSS limit. The experiment reads the original JSON numbers at double precision.

KaHyPar partitions the tensor network, generating a binary tree of pairwise contractions. After fixing an internal binary index, we give cotengra another chance to order nearby contractions. Fixing an index halves the dimension of the affected tensors, but doubles the number of assignments to sum. Reordering after a cut can change which products are worth computing. We rank candidates by total complex multiplications across **all** assignments and require modeled live tensors at or below 1,280 MiB. Array permutations, NumPy temporaries and runtime memory count toward measured RSS. [Hyper-optimized contraction algorithms](https://doi.org/10.22331/q-2021-03-15-410)

| Step and tree | Slices | Modeled complex multiplications | Modeled live tensors |
|---|---:|---:|---:|
| 44 archived | 8 | 18.06 billion | 256 MiB |
| 44 refined control | 2 | 15.88 billion | 1,024 MiB |
| 45 archived 4 GiB plan | 2,048 | 6.49 trillion | 1,152 MiB |
| 45 exploratory pilot | 64 | 354.96 billion | 1,152 MiB |
| 45 independent partition A | 128 | 3.11 trillion | 1,024 MiB |
| 45 saved independent partition B | 64 | 434.70 billion | 1,024 MiB |
| 49 saved plan only | 32,768 | 113.33 trillion | 1,024 MiB |

The initial 120-second numerical test ran one slice in 4.89 s at 3,132 MiB RSS. The search time limit refers to planning. Its first-slice projection of 313 s exceeded the initial 120-second numerical allowance. Independent partition searches produced different orders. The saved 64-slice plan reduces modeled complex multiplications by 14.9× and modeled intermediate writes from 19.28 TB to 1.01 TB versus the archived 4 GiB plan. These write counts sum the logical sizes of all intermediate tensors over the contraction. On the archived tree, the first of 2,048 slices took 3.78 s at 3,093 MiB. Multiplying this one measurement by 2,048 gives 2 h 09 min. The archived tree’s full runtime was unmeasured.

At step 44 the control finished in 18.31 s with 2,732 MiB peak RSS. The complex amplitude agreed with the archived independent Cirq–Quimb result within 1.47 × 10⁻¹⁴ relative error. The archived eight-slice tree had a median contraction time of 11.91 s and a peak of 814 MiB in its original three runs. At this prefix, minimizing arithmetic alone favored a slower and larger numerical run. [Archived runs](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/sycamore-sampling/amplitude-slicing.csv)

All 128 slices of partition A completed in 577.50 s on one numerical worker, using 3,104 MiB peak RSS. This evaluates the amplitude of the single output string with 53 zeros through step 45. Its ideal probability is 6.71991818644 × 10⁻¹⁷. The calculation uses complex128 arithmetic and sums every slice. Rebuilding the gate tensors from the published Cirq source and evaluating all 64 slices on partition B took **377.31 s** with **3,165 MiB peak RSS**. The two complete contractions differ by 3.20 × 10⁻²² in absolute amplitude, or **3.91 × 10⁻¹⁴ relative**. Both runs share the tensor-network contraction library. They use different gate matrices, partitions, cuts and contraction orders. [Measured results and plans](next_amplitude_results.json)

| Step | All-zero amplitude, real | All-zero amplitude, imaginary | Evaluation |
|---:|---:|---:|---|
| 45 | −6.92478134214 × 10⁻⁹ | +4.38709302705 × 10⁻⁹ | Complete contraction |
| 46 | +6.03908686806 × 10⁻⁹ | +5.54333939647 × 10⁻⁹ | Step 45 times a phase |
| 47 | +6.03908686806 × 10⁻⁹ | +5.54333939647 × 10⁻⁹ | Same amplitude as step 46 |
| 48 | +3.77934747782 × 10⁻⁹ | −7.27431883452 × 10⁻⁹ | Step 47 times a phase |

The original circuit gives a further exact check. The step-46 and step-48 rotations are diagonal on the final all-zero bra. Each step-47 fSim preserves the two-qubit zero state. The reduced network at steps 46–48 has exactly the same tensor entries as at step 45 with a known unit-modulus prefactor. Step 49 mixes all wires again. The best candidate found for it in 90 seconds costs about 261 times the arithmetic of the saved 64-slice step-45 tree. This is a cost for one tree. We did not execute it. [Step-49 tree](next_amplitude_49_tree.json)

## Reproduction

Use Python 3.13, NumPy 2.5.5, cotengra 0.8.4, KaHyPar 1.3.7, Cirq Core 1.7.0, NetworkX and psutil. Run commands in this directory. The harness limits numerical libraries to one worker, sets the numerical timeout, and monitors process RSS at 20 ms intervals. The trial ordering and partition search may yield different trees. The saved tree bypasses the search.

```sh
python next_amplitude_search.py 44
python next_amplitude_search.py 45 --resume --timeout 720 --planfile next_amplitude_45_tree.json
python next_amplitude_search.py 45 --resume --timeout 720 --planfile next_amplitude_45_tree.json --source /path/to/circuit_n53_m20_s0_e0_pABCDCDAB.py
```

The source-based run reads the hash-checked Cirq gate list and uses Cirq to construct small operators on one or two qubits. Template wire indices provide the ordering convention. All 291 local tensors agreed entry by entry within 4.48 × 10⁻¹⁶ before numerical contraction. [Pinned circuit and archived Cirq control](README.md) · [Saved contraction tree](next_amplitude_45_tree.json)

## Which matrix products would a faster kernel need to handle?

The OpenAI math collection's Family 107 covers square and rectangular matrix-multiplication exponents in an arithmetic model. To assess its relevance here, we reconstructed each merge in the two saved 64-slice (step 45) and 32,768-slice (step 49) plans. For shared binary indices of total dimension K and surviving indices of dimensions M and N, the conventional multiplication takes M × K × N products per slice. The totals reproduce cotengra's counts exactly. [Family 107 statement and scope](https://github.com/openai/math/blob/main/lean/docs/107.md) · [Reproduce the shape profile](contraction_shapes.py)

| Saved plan | Arithmetic in 4 × 4 matrices applied to batches of four-component vectors | Arithmetic in fully square products |
|---|---:|---:|
| Step 45 | 47.4% | 0.00000294% |
| Step 49 | 60.8% | 0.00000370% |

At step 49 one shape, (4 × 4) times (4 × 4,194,304) up to transposition, accounts for 40.75% of the modeled multiplications. A materialized complex128 result of that shape occupies 256 MiB. This motivates profiling array packing, reusing slice-independent work, and fusing an adjacent operation before writing the result. The shape counts measure arithmetic. The [matched contraction experiment](contraction-traffic.md) measures the effect of changing the order of those operations.
