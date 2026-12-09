# Native planning after edits to a 40-qubit grid

Each 136-gate circuit prepares the 5×8 phase-decorated grid with five vertical bridges per row boundary and ends with H on wire 19. The shuffled runs rename every wire by (17q + 3) mod 40, including the queried addresses. Each successful worker checked 128 deterministic physical complex amplitudes against a direct sum over the inputs to the final H and to the edited gate. The reference uses the authored f32 parameters widened to f64. [Fixture and reference](../../../crates/quantsim_core/examples/native_grid_routes.rs)

## Recognizing the diagonal section

Before the phase admission change, full compact evolution declined all twelve edit-and-order combinations under an 8 MiB grouped dense-buffer budget. Indexed lookup used Blocks in all twelve. The table gives indexed time in milliseconds, with logical and shuffled wire order in each cell. Timing includes planning and all 128 lookups.

| Edit | Full compact after | Indexed route after | Indexed time before | Indexed time after |
|---|---|---|---:|---:|
| Original | CliffordDiagonal | Compact | 2.21 / 1.36 | 0.44 / 0.37 |
| Change the phase angle on wire 19 | CliffordDiagonal | Compact | 1.29 / 1.36 | 0.34 / 0.30 |
| Last CZ → fractional CZ | CliffordDiagonal | Compact | 1.30 / 1.35 | 0.29 / 0.31 |
| Last CZ → fSim, exchange angle zero | CliffordDiagonal | Compact | 1.38 / 1.35 | 0.29 / 0.29 |
| Last CZ → fSim, exchange angle 0.31 | Budget refusal | Blocks | 1.26 / 1.36 | 1.39 / 1.32 |
| Interior CZ(18,19) → fSim(3,19), exchange angle 0.31 | Budget refusal | Blocks | 1.39 / 1.35 | 1.44 / 1.33 |

On the four admitted circuits, full compact evolution plus readout took 0.28–0.98 ms and peaked at 6.39–6.50 MiB process RSS. Across all successful routes after the change the maximum absolute amplitude error multiplied by 2²⁰ was below 6.5 × 10⁻¹⁵. Each timing is one release run in a fresh process with one Rayon thread. The fSim phase angle was −0.47 in all three fSim variants. [Matched results](native_grid_routes.json)

## Replaying in a certified strip layout

Once the strip search was enabled, the default full-state planner admitted both nonzero-exchange circuits in both wire orderings. It replayed from the product input, repacked the strips into the public paired-site MPS, and returned all 128 requested amplitudes. The bounded full-state call also completed at 256 MiB. At 8 MiB, both workspace estimates exceeded the caller's allowance and the subsequent grouped fallback reported its first over-budget gate. All four diagonal cases still used CliffordDiagonal. Indexed lookups on the nonzero-exchange cases still used Blocks.

| Edit | Ordinary full time, logical / shuffled | Peak process RSS, logical / shuffled | Estimated strip workspace | Largest scaled amplitude error across both orders |
|---|---:|---:|---:|---:|
| Last CZ → fSim, exchange angle 0.31 | 137.85 / 136.85 ms | 16.09 / 15.39 MiB | 17.28 MiB | 1.39 × 10⁻⁸ |
| Interior CZ(18,19) → fSim(3,19), exchange angle 0.31 | 138.41 / 133.14 ms | 15.44 / 16.94 MiB | 20.25 MiB | 1.26 × 10⁻⁸ |

The 256 MiB runs took 133.62–139.05 ms and peaked at 15.63–17.48 MiB. The ordinary full diagonal runs took 0.29–0.43 ms. This sweep covers 48 fresh workers. [All three stages](native_grid_routes.json) · [Process-guarded sweep](native_grid_routes.py)

From the repository root, choose an edit, a wire order and a query:

```sh
RAYON_NUM_THREADS=1 cargo run --release --locked --manifest-path crates/quantsim_core/Cargo.toml \
  --example native_grid_routes -- far-fsim shuffled batch
```

The edit names are `base`, `angle`, `czpow`, `diagonal-fsim`, `fsim` and `far-fsim`. The wire orders are `logical` and `shuffled`. Query `batch` evaluates known addresses. Full-state queries are `full` (automatic), `compact` (8 MiB) and `compact256` (256 MiB). The explicit byte limits gate strip workspace admission and grouped dense buffers. The experiments also imposed a 1 GiB process RSS guard. To repeat the complete sweep after building the example, run:

```sh
python docs/benchmarks/sycamore-sampling/native_grid_routes.py \
  crates/quantsim_core/target/release/examples/native_grid_routes
```
