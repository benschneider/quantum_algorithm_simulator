# Correlated CNOT parity

The ordinary budgeted walkthrough propagates the measured Z observable backward through gates that preserve a signed product of Z operators. A CNOT adds its control to the parity when the target occurs in the product. Repetition cancels matching factors. When a basis-changing gate prevents further simplification, the planner can evaluate the remaining parity using its joint probability distribution on an affordable earlier cone.

The eight-wire fixture prepares q6 and q7 with rotations, CZ and H. A forward and reversed CNOT ladder is followed by one additional CNOT. The earlier planner left all eight marginals unavailable at 256 B. The parity route recovers all eight at that budget. Removing the last CNOT changes the target probability.

| Circuit | Quantsim P(q7 = 1) | Cirq P(q7 = 1) |
|---|---:|---:|
| Original | 0.1740831109 | 0.1740831226 |
| Final CNOT removed | 0.0455171280 | 0.0455171267 |

Cirq Core 1.7.0 simulates the same JSON fixture with a complex128 statevector. The script rounds the rotation arguments to the circuit format’s binary32 before passing them to Cirq. The q7 values differ by less than 1.2 × 10⁻⁸. Cirq constructs the dense state on all eight wires for this reference. Quantsim’s 256-byte limit applies to numerical workspace per group.

From the repository root, run the following checks in an environment with Cirq Core 1.7.0 and NumPy.

```sh
python3 examples/parity-readout/cirq_reference.py
cargo test --release --locked -p quantsim_ui --lib affine_echo_recovers_correlated_parity_below_the_dense_budget
```

[Shared fixture](../../crates/quantsim_ui/tests/data/affine-parity-echo.json) · [Cirq comparator](cirq_reference.py) · [Full catalyst comparison](../catalyst-energy/README.md)
