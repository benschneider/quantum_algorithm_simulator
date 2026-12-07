# H₆ active-space check

The first geometry is a straight chain of six hydrogen atoms at 1.0 Å intervals. The second uses the six planar positions printed in the editor, rounded to 0.01 Å. An editor circuit built from the original, higher-precision drag coordinates can give a different energy.

Both calculations use neutral H₆ in the STO-3G basis. The orbitals come from restricted Hartree–Fock. Each active space contains equal numbers of spin-up and spin-down electrons and the same number of occupied and empty spatial orbitals from around the Hartree–Fock frontier. For (2,2) and (4,4), the lower occupied orbitals remain doubly occupied and the higher virtual orbitals remain empty.

| Geometry | Nuclear repulsion (Eh) | RHF (Eh) | CAS(2,2) (Eh) | CAS(4,4) (Eh) | CAS(6,6) / full CI (Eh) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1.0 Å chain | 4.603841735004 | −3.135532213966 | −3.154244915934 | −3.191849271220 | −3.236066279892 |
| Rounded planar geometry | 10.330777030048 | −1.222007675715 | −1.234722904456 | −1.265214101861 | −1.283527908943 |

RHF and all CI energies include nuclear repulsion. All six PySCF solutions had ⟨S²⟩ below 10⁻⁸. Because six STO-3G hydrogen orbitals span the whole basis, CAS(6,6) includes every determinant in the chosen spin sector. The independently invoked PySCF full CI driver agreed within 10⁻¹⁰ Eh at both geometries. This is an energy comparison within a fixed basis and geometry.

To reproduce these values with PySCF 2.10.0, run `python h6_active_reference.py` from this directory. The [reference script](h6_active_reference.py) lists the coordinates in atom order.

## Editable circuit check

In **Experiments → Build a molecule**, place the atoms and set their coordinates in ångströms. Select the active space, generate the Hamiltonian and choose **Edit in Circuit tab**. **Next step** advances one gate. **Run** prepares the final state. The circuit prepares coefficients obtained by classical diagonalization. The editor evaluates the Hamiltonian again from the state actually produced by those gates.

| Active electrons / orbitals | Qubits | Previous gates | Automatic gates | Chain editor energy (Eh) | Rounded planar editor energy (Eh) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2 / 2 | 2 | 5 | 5 | −3.154244915935 | −1.234722904454 |
| 4 / 4 | 6 | 125 | 59 | −3.191849271221 | −1.265214101861 |
| 6 / 6 | 9 | 1,021 | 455 | −3.236066279892 | −1.283527908943 |

For both geometries the builder selected shared spin-exchange pairs at (4,4) and (6,6). It tests the signed coefficients of the solved state and chooses the lower gate count between eligible encodings. When spin exchange is unavailable, it uses a packed preparation that skips empty branches. The matrix inspector shows the binary addresses of its selected configurations. [Preparation screen and selection criterion](H6_PREPARATION_SCREEN.md)

For six active orbitals and three electrons of each spin, there are 20 choices of occupied orbitals per spin, giving 400 configurations. Nine qubits encode their indices. The other 112 indices have no molecular interpretation. If a preparation step or an edit places more than 1e-10 of the probability there, the editor reports that and withholds the molecular energy and occupations. The initial state encodes the Hartree–Fock configuration.

The six final orbital occupations on the chain differed from the diagonal of PySCF’s one-particle density matrix by at most 6.6e-8 electrons. Reproduce the gate-level energy check with `cargo test -p quantsim_ui --lib h6_editor_energies_match_pyscf -- --nocapture`.

## What changes when the atoms pair up?

The builder compares consecutive successful solves with the same composition, charge and active space. Move the atoms, generate the Hamiltonian again and read the signed energy change in eV. This includes nuclear repulsion. The example below keeps all six electrons and six orbitals active and uses the measured H₂ bond length of 0.7414 Å inside each pair. [NIST experimental geometry](https://cccbdb.nist.gov/expgeom2x.asp?casno=1333740)

| Distance inside each pair (Å) | Distance to the next pair¹ (Å) | Total energy (Eh) |
| ---: | ---: | ---: |
| 1.0000 | 1.0000 | −3.23606628 |
| 0.7414 | 1.3879 | −3.38204688 |
| 0.7414 | 2.0000 | −3.40839896 |
| 0.7414 | 4.0000 | −3.41180747 |
| 0.7414 | 8.0000 | −3.41181006 |
| 0.7414 | Three isolated pairs | −3.41181052 |

¹Distance between the nearest nuclei of adjacent pairs. The first two rows have identical outer endpoints, 5 Å apart. Forming three shorter bonds at that fixed span lowers the model energy by 3.97 eV in total. An isolated H₂ calculation at the same bond length gives −1.13727017 Eh. At an 8 Å gap the six-atom energy agrees with three isolated pairs within 0.0000005 Eh. This scan samples fixed geometries in a minimal basis. Predicting abundances at a given temperature and pressure requires free energies.

Run `python h6_active_reference.py --fragments` for the independent PySCF calculations.
