# Products of small numbers of tables

December 5, 2026. The [workspace profile](../workspace/README.md) attributed 727 ms of a 1,106 ms evaluation to steps combining two or three inputs. The [new kernel](../../../../crates/quantsim_core/src/core/parity_network/product.rs) applies a common product rule to all steps. It changes execution inside the opt-in parity solver. Compilation, memory limits, admission, the automatic dispatcher and the caller API are unchanged.

## Method

Each joint assignment reads one complex value per input table. The product contributes to the output entry with the eliminated bit removed. In reverse, the derivative sent to an input is the output adjoint times the product of all other inputs. A running product from the left and a product starting with the adjoint from the right avoid division and preserve zero-angle derivatives. The forward product now starts with the first value. The reverse loop forms only the prefixes used in the update and adds the last contribution directly to the first input. It keeps the multiplication order among the non-identity factors and the accumulation order across assignments. The empty product still gives one.

For one through five input tables the compiler knows the loop length. Each group of four consecutive assignments uses the same four offsets relative to its starting indices. Compute those offsets once per traversal, advance the base at the carry between groups, and keep the small arrays on the stack. This requires at most 80 bytes for the four rows of relative indices. A scalar or two-assignment step uses only the relevant part of its first group. Larger input counts use the existing general traversal with the same product formula. The choice depends on the number of input tables in an elimination step and applies across circuit families.

A pilot compared block lengths 2, 4, 8, 16 and 32 on the two 128-wire cases and the 4,096-wire case at depth four. Lengths 4 and 8 were close. We chose 4 for the smaller temporary arrays. The pilot used standalone builds and informed the choice, with no claim of a universal best block length. The paired measurements use the library release build.

## Measured effect

Apple M1 Max, one native worker, local 0.4.5 development tree. Both builds use the packed maps, the same shared workspace and the same plans. Three fresh processes per build in alternating order, each with two different angle vectors. A separate reversed-binding pass checks every local output for the second binding and is excluded from the timing medians. First and next times cover evaluation and aggregation after planning. The first also includes workspace preparation. Two-binding wall time includes input serialization, process startup, extraction, compilation, both evaluations and reading the output. Peak RSS covers the native worker over both bindings. [Individual runs](trials.csv).

| Wires | Depth | Seed | First ms before / after | Next ms before / after | Next speedup | Two-binding wall ms before / after | Peak MiB before / after |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 128 | 4 | 311 | 1061.605 / 389.974 | 1055.650 / 388.711 | 2.72× | 2461.772 / 1122.001 | 45.406 / 45.422 |
| 128 | 4 | 809 | 1081.289 / 402.005 | 1079.497 / 400.531 | 2.70× | 2443.612 / 1084.729 | 45.391 / 45.547 |
| 4096 | 4 | 311 | 39.474 / 15.917 | 39.451 / 15.490 | 2.55× | 154.264 / 108.381 | 12.188 / 12.297 |
| 4096 | 3 | 311 | 1.113 / 0.536 | 1.116 / 0.539 | 2.07× | 16.381 / 14.635 | 3.859 / 3.875 |
| 4096 | 2 | 311 | 0.090 / 0.058 | 0.082 / 0.049 | 1.67× | 9.364 / 10.566 | 3.141 / 3.141 |

The second binding improves by 2.55–2.72× at depth four. Peak RSS changes by less than 0.2 MiB on all included graphs. Sizes of both numerical arenas and the number of plans are identical. At two layers the inner evaluation improves by 33 microseconds and the two-binding wall time increases by 1.20 ms. Launch and planning dominate this short case. At four layers and 4,096 wires, compilation alone takes about 44 ms for 54 plans, compared with about 15.5 ms for each new binding. At 128 wires, seed 311, compilation takes 329 ms for 192 plans. Repeated evaluation benefits more than a single request.

## Attribution and correctness

The [new profile](buckets.csv) and [previous profile](../workspace/buckets.csv) have identical call and assignment counts in every row. The time on two- and three-input steps drops from 727 to 260 ms on 128 wires, seed 311. All forward steps together drop from 375 to 123 ms, and all reverse steps from 699 to 261 ms. These are separate instrumented runs. The timing table above uses uninstrumented paired measurements.

Every case produced matching binary64 digests for all local cut values, derivatives and totals at both bindings, including the [stored digests](../workspace/previous-digests.txt) from the pre-workspace build. At depth four the comparison includes every original template, all eight derivatives, two seeds at 128 wires and one at 4,096 wires. The [independent PyTorch references](../depth-four/README.md) check the cut and every derivative at both bindings, with the [second seed-809 reference](../workspace/128-4-809-1.csv). Maximum local error was 5.31e-15, maximum total cut error 1.19e-11 and maximum total derivative error 3.05e-11. The wide reference shares the neighborhood definition. The shallow controls here use the previous binary as their reference.

All 472 core tests passed with all features. A new arithmetic regression checks every value and adjoint bit against the earlier formula with direct index projection. It covers eight input counts from zero to nine and seven widths from zero to ten, with permuted and conditioned axes, both signs of zero, subnormal values and mixed complex numbers. All five parity integration tests passed in WebAssembly under Node, and the workspace documentation example passed. Clippy still reports the existing 18 library warnings. Web timings and editor deployment are outside this check.

The next concrete target is planning. Seed 1209 still has one declined term. Inspecting that term can distinguish a poor elimination order from a genuine excess of stored entries or input visits. A more efficient search could also lower planning time on admitted terms.

## Replay

From the maxcut benchmark directory run `python workspace_sweep.py build /tmp/after`. In a disposable copy apply [the reverse patch](baseline.patch) from the repository root and build the same worker into /tmp/before. From the candidate directory run `python workspace_sweep.py products /tmp/before/worker /tmp/after/worker`. This sets shared buffers for both. The script checks paired digests and the stored local references. Run `python bucket_profile.py` for the separate instrumented measurements, and `python check_wasm.py` for the portable checks. Restore the previous kernel with this patch before applying the earlier workspace reverse patches.
