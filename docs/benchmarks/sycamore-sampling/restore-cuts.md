# One all-zero Sycamore amplitude through step 52

We evaluated every slice of the published, unelided 53-qubit seed-0 circuit through editor step 49. The calculation took **45.59 minutes including setup**, with a **3.29 GiB sampled peak across the controller and numerical worker**. The all-zero output has probability **4.70452870434e-17**. The next three steps multiply this amplitude by known phases. Step 53 mixes the wires again.

| Prefix | All-zero amplitude, real | Imaginary | Evaluation |
|---:|---:|---:|---|
| 49 | +5.34916822624e-10 | +6.83806632289e-09 | Sum of all 2,048 slices |
| 50 | +4.71166949137e-09 | -4.98452180731e-09 | Step 49 times the final rotation phase |
| 51 | +4.71166949137e-09 | -4.98452180731e-09 | fSim preserves the zero pair |
| 52 | +6.8573266593e-09 | +1.49526355602e-10 | Includes the next rotation phase |

This result is one complex amplitude of a circuit prefix. The full benchmark has 81 editor steps and asks for samples. [Circuit, sampling objective and source](README.md) · [Numeric results](restore-cuts.json) · [All slice contributions](step49-slices.jsonl.gz)

## Where the time went

Each cut fixes one internal binary index to 0 or 1. Cutting four indices produces sixteen assignments that have to be evaluated and added. When memory permits, putting some indices back lets a matrix multiplication handle these assignments together. All steps here use complex128 and preserve every assignment. The selector scores total complex multiplications plus 64 times the number of intermediate entries written across all slices, and admits trees with at most 1,050 MiB of modeled live tensors.

| Cuts retained by the first search | Slices in full sum | Median seconds for the **same** partial amplitude | Peak worker RSS |
|---:|---:|---:|---:|
| 15 | 32,768 | 4.280 | 576 MiB |
| 14 | 16,384 | 3.250 | 1,173 MiB |
| 13 | 8,192 | 2.738 | 1,225 MiB |
| 12 | 4,096 | 2.393 | 2,439 MiB |
| 11 | 2,048 | 2.207 | 2,615 MiB |

Each row ran in a fresh process with one BLAS thread. The three groups were the first, middle and last of the final 2,048 groups. In the first row, each group sums sixteen fine slices. Reordering nearby contractions after each restoration reduced the three-group median to 1.957 s and raised peak RSS to 2,875 MiB. On the same restored tree the median for BLAS thread limits 1, 2, 4 and 8 was 1.990, 1.578, 1.596 and 1.571 s. These are three-group pilots. The step-45 control kept all six cuts: putting back any one of them failed the joint work-and-memory criterion with the original order.

For the complete calculation we started from the **unsliced** saved tree, alternated local reordering with selecting cuts afresh, and kept the lowest-scoring admitted tree. Its eleven cuts define different partial sums from the previous table. The first, middle and last new slices took a median 1.331 s with two BLAS threads. The complete run accumulated 2,731.76 s of numerical evaluations, 1.328 s median per slice, with 3,355 MiB peak worker RSS. The plan predicted 1,024 MiB of live tensors and 512 MiB for the largest tensor. The sampled process peak includes array packing, temporary buffers, library memory and the controller. The controller polled combined RSS every 50 ms with a 4 GiB stop threshold. The archived run used one continuous invocation. [Saved final tree](reselected-step49-tree.json)

## Accuracy

Every slice from 0 through 2,047 appears once. We added real and imaginary contributions separately with `math.fsum`. Rebuilding the gate matrices from the hash-checked original Cirq source gave all 311 fused tensors within 4.48 × 10⁻¹⁶ entrywise. A separate contraction order using these Cirq tensors agreed with reselected slices 0, 1,023 and 2,047 to within 2.4e-14 relative amplitude error. The full step-49 scalar has one complete evaluation. Both implementations use cotengra for contractions.

For steps 50–52 we compared every retained tensor with step 49 and found identical entries. Applying the raw Cirq operators independently to the all-zero output bra reproduced every additional phase within 3.86 × 10⁻¹⁶ absolute error. These phases apply to this output string.

## Reproduction

The small archive check uses Python's standard library. The numerical runs use the [saved-tree benchmark environment and pinned Cirq input](next_amplitude_search.md). Run in this directory. The full driver flushes each completed slice to the journal; running it again with the same path resumes a contiguous journal after checking its source and tree identity. Use a fresh path for a new timing.

```sh
python verify_step49.py
python -m unittest test_restore_cuts
python restore_cuts.py 49
python restore_cuts.py 49 --reorder --threads 2
python reselected_amplitude.py 49 full.jsonl --plan reselected-step49-tree.json
python reselected_amplitude.py 49 control.jsonl --plan reselected-step49-tree.json --reference /path/to/circuit_n53_m20_s0_e0_pABCDCDAB.py --indices 0 1023 2047
```

Omit `--plan` to repeat cut selection from the original saved step-49 tree. The SHA-256 digest in the journal identifies the final contraction path and cuts.
