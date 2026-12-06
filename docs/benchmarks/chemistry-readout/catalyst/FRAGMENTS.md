# Separating direct and three-fragment interactions

2026-12-05 · Follow-up to the [fixed molecular model](WATER.md). This is a classical PySCF calculation. The [variational search](VARIATIONAL.md) tests the simulator separately.

For each fixed geometry, keep the basis functions on all atoms and remove selected fragments' charges and electrons using [ghost centers](https://github.com/pyscf/pyscf/blob/master/examples/gto/03-ghost_atom.py). Define P as the entire PtCl₃⁻ fragment, E as ethylene, and W as water. Each subset containing P has charge −1. All subsets use a restricted closed shell. The direct pair energy is EW − E − W. The change in ethylene binding due to water is PEW − PE − PW + P. Subtracting the direct term gives the nonadditive three-fragment energy. These are combinations of total energies, using [full trimer basis counterpoise](https://doi.org/10.1063/1.4927304). The three-fragment term contains effects involving the chlorides as well as Pt.

| Water H atoms point | Pt–O | Direct pair | Three fragments | Sum |
|---|---:|---:|---:|---:|
| Away from Pt plane | 2.8 Å | +6.020 | −5.886 | +0.134 |
| Away from Pt plane | 3.6 Å | −0.234 | −3.265 | −3.499 |
| Toward ethylene | 2.8 Å | +14.338 | −3.284 | +11.053 |
| Toward ethylene | 3.6 Å | +2.196 | −0.385 | +1.811 |

Units are kJ/mol, with positive totals indicating less favorable ethylene binding. Values are independently rounded. The table uses density-fitted second-order perturbation theory (MP2) in def2-TZVP. The water is rotated rigidly by 90° around its oxygen. The geometry is otherwise unchanged.

The original sign change survives in the outward orientation for both bases and both methods. Its interpretation is fragile. At 2.8 Å, the out-facing total changes from +8.302 with Hartree–Fock to +0.134 with MP2 in def2-TZVP. Changing the MP2 basis from def2-SVP to def2-TZVP moves that result by 0.635, exceeding the final value. At 3.6 Å the direct term changes sign with basis while the three-fragment contribution remains favorable. Rotating the water removes the sign change of the total across distances. This gives no basis for a universal distance threshold or a claim about humid catalyst activity. The earlier active-space cycle uses different reference conditions and correlation treatment.

## Reproduction

Use the Python environment and thread limits from [WATER.md](WATER.md). Run in this directory.

```sh
for b in def2-svp def2-tzvp; do
  for o in out toward; do
    python fragments.py "$b" "$o" > "$b-$o.csv"
  done
done
python summarize_fragments.py def2-*.csv
```

The four raw files give 56 subset calculations, each recording RHF and MP2. The [summary](fragments.csv) contains all 16 decompositions. Checks cover electron counts, nuclear charge masks, identical overlap matrices, equal orbital and auxiliary dimensions, converged SCF, positive orbital gap and closure of the energy decomposition. Pt has a 60-electron effective core only when present. The same def2-universal-jkfit auxiliary basis is used for both methods. MP2 correlates all explicitly treated occupied orbitals. The auxiliary fit, ground-state stability, higher-order correlation, diffuse basis functions and physical environment remain unchecked. Counterpoise addresses borrowing of basis functions across fragments. It does not establish convergence to the physical interaction.
