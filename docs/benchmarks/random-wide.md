# Random circuit sweep through 30,000 qubits

Local CPU measurements on Apple M1 Max. Each cell reports **compute milliseconds / peak process RSS in MiB**. Timing starts with a constructed circuit and includes evolution and the requested readout. The public Python job call is inside Aer timings. RSS includes the runtime, circuit representation and scratch. Each random case ran in a fresh process. The 24-qubit Ising figures are medians of three fresh processes.

Versions used for the Python backends were Qiskit Aer 0.18.4, MQT DDSIM 2.7.0, and Qulacs 0.6.14.

## Rerun of the 24-qubit Ising comparison

258 gates, 256 identical complex-amplitude queries, checked against an analytical reference.

| Simulator and route | ms / MiB |
|---|---:|
| Quantsim automatic | 0.220 / 2.5 |
| Quantsim explicit MPS | 0.209 / 2.5 |
| MQT DDSIM | 1.44 / 79.2 |
| Aer MPS | 4.72 / 76.4 |
| Aer statevector, four threads | 667 / 332.4 |
| Aer statevector, one thread | 2,490 / 332.5 |
| Qulacs statevector | 3,247 / 271.4 |
| Qulacs fused, four threads requested | 3,423 / 271.6 |
| Quantsim dense | 13,482 / 194.6 |

[Ising circuit](ising-24.qasm) · [Raw attempts](ising-24-rerun.csv)

## Scrambled Clifford

Seed 53, 24 rounds of single-wire H or S followed by randomly shuffled CNOT pairs. Quantsim uses its automatic tableau route. Eight single-wire Z expectations are checked by propagating Pauli observables backward through each circuit. All eight are zero at these widths. A separate verification propagated the input stabilizer Z₀ forward and measured its signed parity after evolution. Quantsim and Stim matched the predicted sign at every width, including a parity on 21,609 wires at 30,000 qubits. [Signed checks](random-clifford-witness.csv) · [Witness generator](random-clifford-witness.py)

| Simulator and route | 24 | 256 | 2,048 | 10,240 | 30,000 |
|---|---:|---:|---:|---:|---:|
| Quantsim automatic | 0.076 / 2.4 | 0.211 / 4.3 | 3.84 / 16.3 | 116 / 114.7 | 892 / 609.4 |
| Stim | 0.061 / 2.0 | 0.224 / 2.5 | 5.05 / 7.3 | 158 / 66.2 | 1,088 / 481.2 |
| Aer stabilizer | 7.85 / 77.8 | 63.90 / 95.0 | 507 / 225.5 | 2,574 / 773.8 | 8,450 / 2,711.4† |
| Aer MPS | 45-second process limit | prior limit | prior limit | prior limit | prior limit |
| MQT DDSIM | 45-second process limit | prior limit | prior limit | prior limit | prior limit |
| Qulacs statevector | 6,568 / 271.2 | dense limit | dense limit | dense limit | dense limit |
| Aer statevector, one thread | 19,573 / 333.2 | dense limit | dense limit | dense limit | dense limit |
| Quantsim dense | 61,687 / 194.9† | dense limit | dense limit | dense limit | dense limit |
| Quantsim explicit MPS | unsupported | unsupported | unsupported | unsupported | unsupported |

† These two values come from a fresh run with a 120-second, 4 GiB budget. Aer reached the original memory limit. Quantsim dense reached the original time limit. [Original attempts](random-clifford-wide.csv) · [Extended runs](random-clifford-extended.csv)

## Random local non-Clifford

A seeded choice of H or Ry prepares each wire, followed by a random Rz on each wire and a random controlled phase on each neighboring pair. The circuit is connected and has a maximum MPS bond of two. The three X expectations probe the two endpoints and center against an analytical reference.

| Simulator and route | 24 | 256 | 2,048 | 10,240 | 30,000 |
|---|---:|---:|---:|---:|---:|
| Quantsim automatic | 0.179 / 2.3 | 0.383 / 2.6 | 2.83 / 4.4 | 13.63 / 11.0 | 39.95 / 28.0 |
| Quantsim explicit MPS | 0.063 / 2.3 | 0.325 / 2.6 | 2.34 / 4.2 | 11.17 / 10.6 | 32.52 / 27.0 |
| MQT DDSIM | 1.39 / 86.8 | 17.93 / 96.0 | 921 / 110.9 | 27,791 / 164.6 | 358,419 / 273.1‡ |
| Aer MPS | 2.62 / 76.5 | 14.08 / 78.6 | 97.41 / 94.4 | 487 / 162.3 | 1,443 / 340.8 |
| Qulacs statevector | 1,554 / 284.2 | dense limit | dense limit | dense limit | dense limit |
| Aer statevector, one thread | 1,694 / 332.4 | dense limit | dense limit | dense limit | dense limit |
| Quantsim dense | 4,922 / 194.3 | dense limit | dense limit | dense limit | dense limit |
| Stim | unsupported | unsupported | unsupported | unsupported | unsupported |

‡ DDSIM completed on a retry with a 360-second, 4 GiB budget. Its maximum absolute error on the three X expectations was 1.16 × 10⁻¹¹. DDSIM evolved the circuit once and transferred its compact decision diagram to MQT Core for the observable contractions. [Original attempts](random-nonclifford-wide.csv) · [Extended DDSIM run](random-local-extended.csv)

The initial sweep had a 45-second process budget and a 2 GiB RSS budget. The time limit includes circuit construction and process startup. A dense-state memory estimate can exclude a case before launch. A prior limit records a wider case skipped after a smaller attempt stopped. These limits apply to this sweep.

[Clifford generator](random-clifford/generate.py) · [Clifford runner](random-clifford/run.py) · [Local-circuit generator and runner](random-local-wide.py) · [Additional signed Pauli checks](random-clifford-witness.csv)
