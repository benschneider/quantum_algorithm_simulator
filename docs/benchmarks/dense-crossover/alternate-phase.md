# Selected amplitudes after phase cancellation

December 5, 2026. A wire can stay entangled after undoing the gate that originally connected it to a group. The [initial projection](projected-phase.md) used that first connection to verify entanglement after each phase. When the check became inconclusive, the planner could expand the entire group even if another connection would establish the same property.

The [wire-local preparation experiment](local-phase.md) broadens admission further. Apply its baseline patch first to recover the candidate measured here.

## Reusing the verification addresses

The [implementation](../../../crates/quantsim_core/src/core/grouped/phase_batch.rs) keeps the original first check. On failure it looks for a different interaction involving the same wire up to the failing step. If there is one, it repacks the verification addresses within the existing 1 + 3n slots. It keeps zero, one point per single bit and every original pair of columns. Identical addresses share a slot. Spare slots hold alternatives from the phase operands in circuit order. A pair gate needs just one joint point beyond the singleton points. A triple can need additional pair points. The caller's addresses and their order are unchanged.

For a mask m containing wire q, the second column uses m with bit q cleared and m itself. These entries differ only at q, even after restriction to the current factor. Each successful check uses the [same determinant bound](split-minors.md#why-a-large-minor-rules-out-the-original-split) against the zero/singleton column. The retry evaluates the phases from the same prepared inputs in the original order and rechecks every affected wire after every multi-wire phase. A later reconnection cannot hide an intermediate separation. If the slots fill, some candidate columns can be omitted. If no retained column proves the required property, the ordinary solver takes over with its existing resource requirements.

There is at most one retry, after the first factor arrays have been freed. Both passes obey the original 8 MiB cap on projected complex slots. Index lists, phase metadata and the process itself are outside this cap. Searching the bounded point list during repacking costs O(gn) for g gates on n wires. Each joint point serves at most three wires, so there are O(n) retained column pairs in total. The worst-case order of arithmetic and storage stays the same as in the initial projection. This applies to known amplitude batches on 9–128 wires. Full-state evolution and sampling are unchanged.

## Native query timing

Same [measurement protocol](projected-phase.md) on Apple M1 Max, Rust 1.99.1, local tree based on d845f84. Both builds include the initial projection. Ry preparation, CZ star, fixture-specific gates, then 128 CZPow gates on seeded pairs. Reroute connects leaf 1 to leaf 2 and removes its hub edge. Third adds links to leaves 2 and 3 and removes the hub and leaf-2 links. Ring joins all leaves in a cycle and removes all hub edges except the last. Triple adds a CCZPow on leaves 1–3 before removing the hub edge of leaf 1. Detach removes both links of leaf 1 before the seeded phases. Tilted is the original Ry star, 128 is the H preparation, mix adds a final H, and cancel removes the first hub edge without an alternative. [Fixtures](schedule_prefix.rs)

Four paired rounds with alternating build and worker order. Milliseconds before / after, median of the four per-process warm medians. Every call includes fresh planning and evolution. Peak MiB is the maximum process RSS at four configured workers, including result serialization. The projected route uses one thread. [First calls, warm medians, peaks and output digests](alternate-phase-final.csv)

| Wires | Case | Queries | New method | 1 worker ms | 4 workers ms | 8 workers ms | Peak MiB |
|---:|---|---:|---|---:|---:|---:|---:|
| 16 | reroute | 64 | ProjectedPhase | 4.2635 / 0.0536 | 3.8373 / 0.0535 | 4.5218 / 0.0542 | 8.12 / 2.73 |
| 16 | third | 64 | ProjectedPhase | 4.3474 / 0.0548 | 3.8928 / 0.0559 | 4.5803 / 0.0554 | 6.14 / 2.73 |
| 16 | ring | 64 | ProjectedPhase | 5.0513 / 0.0687 | 4.5002 / 0.0685 | 5.2995 / 0.0682 | 6.14 / 2.73 |
| 16 | triple | 64 | ProjectedPhase | 1.2591 / 0.0536 | 0.7892 / 0.0528 | 1.4294 / 0.0533 | 5.36 / 2.73 |
| 16 | tilted | 64 | ProjectedPhase | 0.0330 / 0.0329 | 0.0331 / 0.0326 | 0.0327 / 0.0331 | 2.62 / 2.64 |
| 20 | reroute | 64 | ProjectedPhase | 27.6717 / 0.0661 | 13.8272 / 0.0669 | 12.2306 / 0.0652 | 38.20 / 2.77 |
| 20 | third | 64 | ProjectedPhase | 28.3815 / 0.0670 | 14.0744 / 0.0680 | 12.4581 / 0.0666 | 38.39 / 2.77 |
| 20 | ring | 64 | ProjectedPhase | 35.6070 / 0.0853 | 17.6941 / 0.0856 | 15.7800 / 0.0861 | 38.39 / 2.78 |
| 20 | triple | 64 | ProjectedPhase | 22.8981 / 0.0664 | 8.9772 / 0.0665 | 7.6667 / 0.0664 | 35.42 / 2.77 |
| 20 | tilted | 64 | ProjectedPhase | 0.0388 / 0.0382 | 0.0384 / 0.0383 | 0.0382 / 0.0383 | 2.67 / 2.66 |
| 22 | reroute | 64 | ProjectedPhase | 138.6947 / 0.0709 | 72.7686 / 0.0721 | 58.5275 / 0.0720 | 134.45 / 2.84 |
| 22 | third | 64 | ProjectedPhase | 143.1233 / 0.0728 | 77.7341 / 0.0733 | 59.7774 / 0.0730 | 134.30 / 2.84 |
| 22 | ring | 64 | ProjectedPhase | 179.7513 / 0.0943 | 91.2102 / 0.0963 | 76.8257 / 0.0954 | 134.45 / 2.84 |
| 22 | triple | 64 | ProjectedPhase | 119.5362 / 0.0714 | 45.9771 / 0.0719 | 39.2984 / 0.0720 | 133.41 / 2.84 |
| 22 | tilted | 64 | ProjectedPhase | 0.0404 / 0.0415 | 0.0405 / 0.0410 | 0.0408 / 0.0413 | 2.69 / 2.70 |
| 16 | 128 | 64 | Compact | 0.0680 / 0.0665 | 0.0679 / 0.0676 | 0.0681 / 0.0669 | 2.77 / 2.69 |
| 16 | mix | 64 | Compact | 4.3198 / 4.3490 | 3.8790 / 3.8866 | 4.5256 / 4.5985 | 8.05 / 6.05 |
| 16 | cancel | 64 | Compact | 5.0390 / 5.1060 | 4.0362 / 4.1069 | 4.8036 / 4.8048 | 8.14 / 8.20 |
| 16 | detach | 64 | Compact | 5.1647 / 5.1690 | 4.1087 / 4.1422 | 4.8833 / 4.8452 | 8.20 / 6.28 |
| 20 | ring | 1 | ProjectedPhase | 35.3745 / 0.0735 | 17.4060 / 0.0738 | 15.6085 / 0.0739 | 38.23 / 2.72 |
| 20 | ring | 4097 | ProjectedPhase | 29.9231 / 0.7777 | 11.9205 / 0.7851 | 10.1212 / 0.7814 | 36.84 / 5.64 |

The 22-wire ring improves by about 947× with four configured workers, from 91.21 ms to 96.3 µs. Its old eight-worker time was 76.83 ms. The gain comes from avoiding expansion and a planning attempt. The 22-wire tilted control stays near 41 µs. The 16-wire mixing and detachment cases remain on their previous route. Their four-worker timings are slightly higher in this sample. At 4,097 addresses the 20-wire ring still improves by about 15×.

## Wider rings

One configured worker, 64 selected amplitudes. The scalar check forms the original star by ordered multiplication and applies each ring, cancellation and seeded gate individually at each requested index. It shares preparation and gate coefficients with Quantsim. It checks the arithmetic of the projected joins independently. Dense execution was omitted at these widths. [Raw data](alternate-phase-wide.csv)

| Wires | Gates | Initial complex slots | First ms | Warm ms | Peak MiB |
|---:|---:|---:|---:|---:|---:|
| 32 | 252 | 5152 | 0.184 | 0.142 | 2.98 |
| 64 | 380 | 16448 | 0.426 | 0.362 | 3.62 |
| 100 | 524 | 36500 | 0.815 | 0.718 | 4.19 |
| 128 | 636 | 57472 | 1.200 | 1.048 | 4.95 |

## WebAssembly

Node 22.16.0, 64 addresses, median milliseconds before / after, eight alternating rounds after 24 warmups. Includes circuit construction and result serialization. Every output byte matched. [Raw data](alternate-phase-web.csv)

| Case | 16 wires | 20 wires |
|---|---:|---:|
| 128 | 0.1459 / 0.1482 | 0.1221 / 0.1245 |
| tilted | 0.0724 / 0.0767 | 0.0780 / 0.0829 |
| reroute | 5.7967 / 0.1110 | 36.2181 / 0.1289 |
| third | 5.7505 / 0.1052 | 37.0827 / 0.1349 |
| ring | 6.8049 / 0.1299 | 46.7578 / 0.1636 |
| triple | 1.8265 / 0.0948 | 30.1555 / 0.1175 |
| detach | 7.7517 / 7.8244 | 46.9464 / 46.9661 |

The 20-wire ring falls from 46.76 ms to 0.164 ms. The tilted control is 4–5 µs slower at both measured widths. These samples do not isolate code layout or runtime compilation effects.

## Verification and replay

391 native core tests passed. New checks cover all 16,384 addresses of a 14-wire repeated cancellation with a surviving triple interaction, duplicate and reversed queries, an intermediate detachment followed by reconnection, and a full probe budget. Wide scalar references cover both stars and rings at 32, 64, 100 and 128 wires. Every requested byte matched the previous native build across 21 fixtures at one, four and eight workers. A separate [grouped regression](alternate-phase-shots.csv) compares full exports and 128 ordered shots at seed 53 across 18 fixtures at one and four workers. This checks the unchanged full-state API independently of the selected-query measurements. Clippy retained 18 existing warnings. Browser interaction was outside the test.

Apply the [baseline patch](alternate-phase-baseline.patch) to a separate copy to restore the first projection. Build phase_query.rs, schedule_prefix.rs and wasm_phase_query.rs in each tree per the [replay instructions](projected-phase.md#verification-and-replay). Pass the two query binaries to compare_projected_phase.py with a trailing `--alternate`. For wide rings first run `wide_star_matches_independent_scalar_ordered_product` on the candidate, then use `--wide CANDIDATE --alternate`. The baseline can attempt exponential allocation there. Pass the two schedule binaries to check_alternate_shots.py. Pass the two Wasm modules to compare_phase_query_web.cjs with a trailing `--alternate`.
