# Memory per H₂ geometry worker

The [pairwise squared magnitude comparison](../dense-crossover/pair-mass.md) measures the subsequent engine change on ARM and provides a baseline patch for replay.

December 5, 2026. This experiment changes the Python benchmark that supplies the Hamiltonian to the [trial sweep](trial-sweep.md). Quantsim performs the same public amplitude calls on the same reusable Ry/CX layout in every configuration. The engine and geometry queue are unchanged. The two electrons occupy the full alpha/beta configuration space of 28 or 60 spatial orbitals, padded to 10 or 12 circuit wires respectively.

## Where the memory went

PySCF produces two-electron integrals indexed by pairs of orbitals. The original driver expands all four indices, then makes a contiguous copy with the middle two indices exchanged. At 60 orbitals each full array needs 98.88 MiB. In a separate diagnostic run on the first geometry, Python worker RSS went from 250.8 MiB after the integral transform to 349.7 MiB after expansion and 448.6 MiB after the copy.

The new layout fills the destination one first-index slice at a time. The row for pair (i,j) is max(i,j) × (max(i,j)+1)/2 + min(i,j). For fixed i, gather the n packed rows indexed by j. PySCF unpacks the triangular (k,l) entries in each row. Transposing the resulting (j,k,l) slice into (k,j,l) gives the destination at i. This only copies values. The destination still takes O(n⁴) storage, with O(n³) temporary storage for unpacking. At 60 orbitals the scratch array needs 1.65 MiB and the gathered rows 0.84 MiB, in addition to the 25.55 MiB packed source and the destination. The arrays that hold the molecular integrals are separate from the circuit state.

The bounded version also requests 32 MB of transform workspace and 4 MB I/O blocks per worker from PySCF. These settings guide its buffer sizing. Actual process RSS includes other allocations and can exceed the hints. In preliminary one-worker runs the 32 MB and 64 MB settings had similar time, with lower RSS at 32 MB. We kept 32 MB and repeated the full comparison. An alternative using the Hartree–Fock object's cached integrals changed trial amplitude bits at 2.85 Å in cc-pVTZ and was discarded.

## Nine distances with a shared job queue

Cells give mean launch-to-result seconds / peak sampled aggregate RSS in MiB. Two runs reverse both the order of the three versions and the worker counts. Each worker runs one numerical thread and handles complete geometries. Assigned time is the fraction of available worker time after initialization spent holding a geometry, including waits. CPU utilization would require a separate measurement. Peak takes the larger of the two maxima, sampled every 10 ms across all processes. Short peaks may be missed and shared pages counted repeatedly. [Samples and worker assignments](operator-layout.csv) · [Driver](trial_sweep.py)

| Orbitals | Workers | Original | Slices | Slices + workspace hints | Assigned with hints |
|---:|---:|---:|---:|---:|---:|
| 28 | 1 | 0.840 / 138 | 0.843 / 135 | 0.837 / 133 | 99.9% |
| 28 | 5 | 0.564 / 605 | 0.579 / 586 | 0.574 / 583 | 89.1% |
| 28 | 9 | 0.589 / 1,058 | 0.598 / 1,018 | 0.609 / 1,018 | 95.0% |
| 60 | 1 | 4.339 / 481 | 4.285 / 382 | 4.151 / 316 | 100.0% |
| 60 | 5 | 1.524 / 2,310 | 1.513 / 1,818 | 1.499 / 1,486 | 89.3% |
| 60 | 9 | 1.323 / 4,133 | 1.303 / 3,240 | 1.244 / 2,641 | 93.9% |

At 60 orbitals and nine workers, slices alone saved 893 MiB. The workspace hints saved another 599 MiB, for a 36% total reduction. With five workers the combined saving was 824 MiB. Nine workers finished 255 ms earlier than five with the new driver, at an additional 1,155 MiB. At 28 orbitals the extra layout loop costs a few milliseconds and memory savings are modest. The two measurements per configuration limit timing precision. No worker-count default was changed.

## Single-worker stage timings

Mean seconds for original / bounded across the nine distances. Stage intervals partition the elapsed time. With multiple workers the CSV gives summed stage times that can overlap. Trial overhead includes waiting for the native process beyond its reported binding and amplitude intervals. Startup includes importing numerical libraries and preparing the worker. Cleanup here covers work up to receipt of the final result.

| Stage | 28 orbitals | 60 orbitals |
|---|---:|---:|
| Worker startup | 0.385 / 0.380 | 0.381 / 0.378 |
| Molecule, Hartree–Fock and one-electron terms | 0.174 / 0.174 | 0.828 / 0.829 |
| Two-electron integral transform | 0.110 / 0.110 | 1.045 / 0.906 |
| Operator layout | 0.004 / 0.007 | 0.143 / 0.098 |
| Apply the Hamiltonian | 0.012 / 0.012 | 0.521 / 0.522 |
| Remaining optimizer work | 0.005 / 0.005 | 0.015 / 0.015 |
| Generate and bind trial angles | 0.006 / 0.006 | 0.019 / 0.019 |
| Quantsim amplitude calls | 0.121 / 0.121 | 1.301 / 1.300 |
| Transfer, hashing and trial checks | 0.019 / 0.018 | 0.079 / 0.079 |
| Dispatch, cleanup and other time | 0.003 / 0.003 | 0.007 / 0.007 |

The 60-orbital single-worker savings come mostly from the integral transform and layout. The public amplitude calls remain at 1.30 s. For a separate native diagnostic, we saved the final branch angles at 0.75 Å in cc-pVQZ, constructed the Ry preparation once and repeatedly requested all 4,096 amplitudes via amplitudes_prefix. The control repeats run_grouped_prefix on the [12-wire mixed circuit](../dense-crossover/small_factors.rs) with seed 311. Both use one native worker. Three seconds of macOS stack sampling at a requested 1 ms interval placed [canonical_sum](../../../crates/quantsim_core/src/core/grouped/mass.rs) at the top of the stack in 1,022 of 2,220 samples for the final H₂ trial and 1,029 of 2,237 for the control, about 46% in each. This is a profile of two repeated inputs. The ordered normalization routine is a promising general target. Any replacement needs to preserve the original rounded sum and zero signs at every gate.

## Verification and replay

All 18 packed integral matrices obtained with the workspace hints matched the default transform bitwise. Every expanded operator entry matched the original full layout bitwise across all 18 geometries. Six synthetic pair matrices include asymmetric pair exchange, negative zeros and subnormals. The [operator check](check_operator_layout.py) verifies the contiguous output in the order used by the matrix-vector product. Every configuration and repetition reproduced all 371,712 complex amplitudes across 141 trials by digest and all 18 final energies exactly. The independent PySCF full-CI values in the [reference](trial-reference.csv) come from the earlier experiment. These checks are specific to the recorded versions and basis sets.

Apple M1 Max, macOS arm64, release worker. Use the [same environment and build](trial-sweep.md#verification-and-replay). The default integral mode is bounded. H2_INTEGRALS=original restores the earlier transform and layout, independently of the choice to rebuild or reuse the circuit. H2_PROFILE=1 includes the stage columns in the CSV. Repeat the three versions in reverse order with counts 9 5 1 for the second pass.

```sh
c=docs/benchmarks/chemistry-readout
python "$c/check_operator_layout.py"
for mode in original slab bounded; do
  H2_PROFILE=1 H2_INTEGRALS=$mode python "$c/trial_sweep.py" /tmp/h2-trial-workers 1 5 9
done
```
