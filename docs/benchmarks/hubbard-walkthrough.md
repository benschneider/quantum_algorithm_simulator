# Hubbard hopping under a memory budget

Measured on native macOS arm64 on December 8, 2026. The template applies 216 gates to 32 wires representing the two spins at each of 16 sites. At step 11 the final hopping pulse joins the entire circuit into one group. The editor's dense workspace estimate for that group is 128 GiB.

| Question | Method | Memory | Check |
|---|---|---:|---|
| What is the occupation of each spin at each site? | Editor, automatic backward light cones | Up to 8 KiB estimated numerical workspace | All 32 probabilities at all 15 circuit positions matched an independent reference within 2 × 10⁻⁶ |
| Which late-step occupations can I see at 1 KiB? | Same editor path | 1 KiB budget | Both spins on the two end sites remained readable. The other 28 readouts showed unknown at steps 11–14 |
| Can we evolve the joint state and sample it? | Core example, put the two wires for each site next to one another before automatic MPS selection | 17,216 bytes retained tensors, 7.03 MiB maximum process RSS in nine runs | All 1,024 seeded shots had eight electrons of each spin |

One spin occupation depends only on gates that can influence that wire before readout. At the final pulse the largest such calculation touches eight wires. The editor reuses workspace between calculations. The 8 KiB figure excludes circuit storage, planning data and the user interface. A fresh, headless debug editor test covering four budgets and a gate edit peaked at 17,367,040 bytes of process RSS.

For the joint state, the core example keeps every gate and remaps the wire addresses consistently. The selector chooses a paired-site MPS in the remapped ordering. Planning and evolution took 0.50 ms median in nine native release runs. The editor currently uses the authored wire order. In a separate validation run, 68 final amplitudes on 32 wires matched an independent hopping calculation within 2.54 × 10⁻⁹. All 65,536 final amplitudes of the 16-wire restriction matched dense evolution within 2.62 × 10⁻⁷.

## Reproduce

Run the editor probability checks and the joint-state example from the repository root.

```sh
cargo test --locked -p quantsim_ui --lib hubbard_
cargo run --release --locked --manifest-path crates/quantsim_core/Cargo.toml --example hubbard_site_order
```
