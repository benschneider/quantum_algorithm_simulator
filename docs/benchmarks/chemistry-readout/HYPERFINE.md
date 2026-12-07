# Atomic hydrogen and deuterium hyperfine spectra

In **Experiments → Hyperfine**, choose an isotope and a spin level. Sweep the field from −50 to +50 mT, click the spectrum, or enter a value in mT. **Edit in Circuit tab** prepares that eigenstate at the selected field. Each step applies an editable gate. The spin spectroscopy panel evaluates the energy and product-basis probabilities of the actual circuit state. The steps describe state preparation at a fixed field. The sweep solves each field independently.

## Comparison with measurements

| Observable | Quantsim | Measurement | Model minus measurement |
| --- | ---: | ---: | ---: |
| H 1s zero-field splitting (MHz) | 1418.840091 | 1420.405751768 | −1.565661 |
| D 1s zero-field splitting (MHz) | 326.967681 | 327.3843525222 | −0.416672 |
| H shift of the transition between the two mF = 0 levels at 0.037 mT (Hz) | +379.18 | +379 ± 102 | +0.18 |

The zero-field predictions use the leading Fermi contact interaction, the reduced electron–nucleus mass, the nuclear magnetic moment, and electron g = 2. Neither measured interval enters the calculation of a curve. QED, recoil beyond the reduced-mass term, and finite nuclear structure matter at this precision. [Fermi interaction and corrections, Eq. 2 and Table I](https://arxiv.org/pdf/2011.02779) · [CODATA constants](https://doi.org/10.1103/RevModPhys.97.025002) · [Measured intervals compiled by Kramida](https://doi.org/10.1016/j.adt.2010.05.001)

The third row compares the change relative to each zero-field frequency. The reported field was 0.037 ± 0.0042 mT. The ±102 Hz is the statistical uncertainty in Table 1. The small central residual is well below the experimental resolution. [Hydrogen beam measurement, Table 1](https://arxiv.org/pdf/1501.02635)

## Circuit check

The Hamiltonian in frequency units is H/h = A I·S + B (γe Sz − γn Iz). Spin projections are in units of ℏ. Each value of mF = mI + mS gives a one- or two-dimensional block. The two isotopes have four and six physical basis states and use two and three qubits. The deuterium encoding has two unused addresses. The editor withholds the energy if a gate edit puts appreciable probability there.

The core tests compare each energy branch with the Breit–Rabi expression. The UI tests replay all four hydrogen levels and all six deuterium levels at five fields, compare signed amplitudes up to global phase (tolerance 2 × 10⁻⁶), and check energies within 10⁻⁷ MHz. An editor test removes preparation gates and checks the energy returns to its starting value.

```sh
cargo test --manifest-path crates/quantsim_core/Cargo.toml --lib hyperfine
cargo test -p quantsim_ui --lib hyperfine
```
