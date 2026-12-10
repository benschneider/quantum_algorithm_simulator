# Electronic activation barrier for a ruthenium CO₂ hydrogenation step

**Question.** How much higher is the electronic ground energy of transition state II–III than that of intermediate II at the two published geometries? The challenge is to determine **ΔE = E(II–III) − E(II) within 0.001 hartree** for the largest published pair below. The 1 millihartree (mHa) tolerance is our benchmark choice. A solution would establish a reference for an elementary step in the Ru–Triphos catalytic cycle and show which electronic-structure approximations resolve its barrier. Predicting turnover or ranking catalyst designs would also require the rest of the cycle, solvation, thermal effects and experimental validation. [Study and supporting information](https://arxiv.org/pdf/2007.14460) · [Original molecular integrals](https://doi.org/10.5281/zenodo.4769113)

Each instance uses the entire named **highCD** FCIDUMP in the authors’ active orbital space. Use chemists’ spatial integrals, restore their eightfold symmetry, and include the file’s scalar constant exactly once in each total energy. Both structures are monocations modeled as singlets. Their active electron counts can differ because the construction freezes different orbitals. The complete molecular compositions match and the external reference species cancel in the electronic barrier. Compare partners within the same tier. [Supplement, Tables II and XV–XVI](https://arxiv.org/pdf/2007.14460)

| Pair | II, electrons / orbitals | II–III, electrons / orbitals | Determinants in the two fixed-spin-projection spaces |
|---|---:|---:|---:|
| Small | 8 / 6 | 8 / 6 | 225 and 225 |
| Intermediate | 34 / 26 | 38 / 29 | 9.76 × 10¹² and 4.01 × 10¹⁴ |
| Full challenge | 70 / 62 | 74 / 65 | 7.82 × 10³⁴ and 3.86 × 10³⁶ |

The archive name for II ends in `70e64o.txt`. Its header specifies **NORB=62**, consistent with the paper’s resource table. The fetcher verifies every member’s SHA-256. The two small inputs ship with the example. The other four download into the local build directory.

## In the editor

Open **File → Load Template → Chemistry → Ruthenium catalyst barrier…**. The largest tier opens first. Choose a geometry to open the first 150 primitive gates on its actual 152 or 158 wires. The editor groups the independent occupation flips and clock Hadamards into two columns. The following gates come from the published integrals. A prefix ends before energy measurement.

Select **6 / 6 orbitals** for an end-to-end energy experiment. Open the broad spectrum of each geometry and press **Run**. The eight low wires count phase, and the upper eight encode the 225 determinants. Each clock wire controls a successively doubled evolution time. The final inverse Fourier transform converts that phase to a peak under **Results → Ancilla register probabilities**. The full small-sector propagator is compiled by exponentiating its Hamiltonian on the classical computer. You can inspect each controlled matrix. This compilation scales with the determinant space.

Repeat with the refined templates. Use the broad peak to choose the branch of the refined spectrum, which wraps every 0.128 Ha. The refined 0.5 mHa bins give II at **−7318.0375 Ha** and II–III at **−7318.0020 Ha**, or **35.5 mHa** difference. The independent full configuration interaction (FCI) reference is **35.3970194 mHa**. A single quantum shot samples a bin. The simulator displays the probability distribution.

## Classical reach

Measured electronic barriers in mHa. Coupled-cluster and MP2 runs used all active orbitals in each input, starting from an RHF calculation initialized with the file’s first occupied orbitals. CCSD includes single and double excitations. CCSD(T) adds perturbative triples.

| Active orbital pair | RHF | MP2 | CCSD | CCSD(T) | Full configuration interaction |
|---|---:|---:|---:|---:|---:|
| 6 / 6 | 24.4828 | 33.1188 | 30.2001 | 34.8759 | **35.3970** |
| 26 / 29 | 24.3491 | 31.4027 | 27.9887 | 32.5261 | Unresolved here |
| 62 / 65 | 24.3576 | 24.7969 | 19.3654 | **23.9013** | **Unresolved here** |

For the full pair CCSD(T) gave **−7318.1290146387 Ha** and **−7318.1051133305 Ha** in approximately 8 and 16 seconds respectively in one Darwin arm64 run (Python 3.13, PySCF 2.15.0, single-thread BLAS, wheel without OpenMP). CCSD(T) reproduced the small exact barrier within 0.522 mHa. Its change from CCSD on the full pair was 4.536 mHa. Neither observation bounds the full-space error.

A second calculation allowed occupations to vary in a nested window of frontier orbitals while retaining the remaining occupied orbitals’ Coulomb, exchange and scalar contributions. At 12 frontier orbitals this diagonalized 853,776 determinants per geometry and gave **35.4825 mHa** on the large inputs. Each total energy is variational. The difference of two upper bounds has no corresponding upper or lower bound. The 12-orbital result and all-orbital CCSD(T) differ by **11.5812 mHa**. This identifies a precision question for a better classical calculation or a fault-tolerant one. Establishing quantum advantage would also require a competitive classical comparison at matched error and cost. [Measured frontier sweep](../../crates/quantsim_ui/assets/benchmarks/catalyst-frontier.csv)

## Reproduce from the repository root

Use Python 3.11 or later. Input retrieval and the full circuit generator use the standard library. The independent determinant calculation uses NumPy. PySCF supplies the second implementation and the correlated approximations.

```sh
python3 examples/catalyst-energy/fetch.py target/catalyst-energy
bench=examples/catalyst-energy
inputs=target/catalyst-energy
ii="$inputs/II-highCD-cas6-fb-70e64o.txt"
ts="$inputs/II-III-highCD-cas6-fb-74e65o.txt"

python3 -m venv target/ru-python
target/ru-python/bin/python -m pip install numpy pyscf==2.15.0
py=target/ru-python/bin/python
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
"$py" "$bench/sector_sweep.py" "$inputs/II-highCD-cas6-fb-8e6o.txt" --verify-pyscf
"$py" "$bench/sector_sweep.py" "$inputs/II-III-highCD-cas6-fb-8e6o.txt" --verify-pyscf
"$py" "$bench/coupled_cluster.py" "$ii" "$ts"
"$py" "$bench/selected_space.py" "$ii" "$ts" --widths 2 4 6 8 10 12
"$py" "$bench/full_circuit_test.py"
python3 "$bench/full_circuit.py" "$ii" --precision 0.0005 --preview 150
python3 "$bench/full_circuit.py" "$ts" --precision 0.0005 --editor-prefix 150 > target/ru-ts-prefix.json
```

`sector_sweep.py --matrix PATH` regenerates a row-major, little-endian binary64 small-sector Hamiltonian, including the scalar, for the Rust templates. The `--verify-pyscf` option checks the operator matrix against PySCF and independently solves its ground energy. The transition-state energy also reproduces the paper’s −7318.002150 Ha DMRG reference to the reported six decimals. The frontier sweep was originally measured with PySCF 2.10.0. [Published reference, supplementary Table IX](https://arxiv.org/pdf/2007.14460)

## What the full circuit does

The same generator accepts all six source files. It prepares a closed-shell determinant on two occupation wires per spatial orbital, then puts the counting register into superposition. For each power of two, that clock bit controls molecular evolution. The generator expands the actual one- and two-electron integrals into Jordan–Wigner Pauli strings and splits evolution into first-order time slices. Basis changes, CNOT parity chains and controlled phases implement each Pauli rotation. An inverse Fourier transform reads out the energy. The scalar constant is restored in the decoder. For clock outcome k, interpret k as a signed integer in the counting width and use **E = Ecore + 2πk / (t × 2ᵇ)**, where b is the counting width and t is the base evolution time printed by the generator.

For a 0.5 mHa per-energy target, the conservative generator chooses 28 counting bits in each case, uses 124 or 130 occupation wires, and schedules about 7.29 × 10¹⁵ or 9.00 × 10¹⁵ product sweeps respectively. A sweep contains many rotations. Only the prefixes were executed. The generator can stream the complete mathematical schedule with `--emit-json`; these full configurations are far too long to materialize. The error calculation covers ideal product-formula evolution and phase resolution. Ground-state overlap, identifying the correct peak with adequate confidence, rotation synthesis and physical error correction also matter. The large inputs have no verified ground-state overlap here.

The paper uses a much more efficient double-factorized qubitization circuit. At the published 0.001 Ha factorization threshold, its Table XIX estimates 4,232 logical qubits and 3.64 × 10¹⁰ Toffolis for II, and 4,436 logical qubits and 4.45 × 10¹⁰ Toffolis for II–III. Those figures have the authors’ error and architecture assumptions. They are separate from our teaching generator’s estimates. [Resource analysis and logical circuits](https://arxiv.org/pdf/2007.14460)

### Data attribution

Vera von Burg, Guang Hao Low, Thomas Häner, Damian S. Steiger, Markus Reiher, Martin Roetteler and Matthias Troyer, *Quantum computing enhanced computational catalysis (Molecular integrals)*, Zenodo v1, 2021. The two bundled FCIDUMPs are unchanged. The sector matrices, circuit prefixes and numerical benchmarks are derived from the dataset. Data and derivatives carry its CC BY 4.0 attribution. [Dataset](https://doi.org/10.5281/zenodo.4769113) · [License](https://creativecommons.org/licenses/by/4.0/)
