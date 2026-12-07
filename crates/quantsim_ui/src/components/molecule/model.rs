//! STO-3G restricted Hartree–Fock and frozen-core active-space Hamiltonians.
mod basis;
pub(super) use basis::{Atom, Element};
use nalgebra::{DMatrix, SMatrix, SVector};
use quantsim_core::{
    circuit::{Circuit, CircuitSection, QubitLayout, RunOptions},
    ry_preparation::RyPreparation,
};
type M = DMatrix<f64>;
/// Bound the synchronous integral build (its tensor grows as n⁴) on desktop and web.
pub(super) const MAX_ORBITALS: usize = 12;
/// The synchronous solver builds a dense square Hamiltonian in this basis.
pub(super) const MAX_DETERMINANTS: usize = 1_296;
pub type H = SMatrix<f64, 4, 4>;
type X = SVector<f64, 4>;
type Result<T> = std::result::Result<T, String>;
pub const LEFT: f64 = 0.958;
pub const MIN: f64 = 0.78;
pub const MAX: f64 = 1.38;
pub const ANGLE: f64 = 104.5;
const BOHR: f64 = 0.52917721092;
pub const EV: f64 = 27.211386246;
const DELTA: f64 = 0.001;

#[derive(Debug, Clone)]
pub(super) struct OrbitalGeometry {
    pub(super) atoms: Vec<Atom>,
    /// Explicit geometry guides for a lesson. Free placements infer proximity on screen.
    pub(super) links: Option<&'static [[usize; 2]]>,
    /// Löwdin weights of the two active spatial orbitals, grouped by atom.
    pub(super) weights: Vec<[f64; 2]>,
}

#[derive(Debug, Clone)]
pub struct Model {
    /// Distance from the first to the last nucleus (the scanned bond in the water lesson).
    pub r: f64,
    pub parts: [H; 4],
    pub h: H,
    pub(super) orbital_geometry: OrbitalGeometry,
}
#[derive(Debug, Clone)]
pub struct Point {
    pub model: Model,
    pub circuit: Circuit,
    pub energy: f64,
    pub force: f64,
}
fn orbitals(f: &M, x: &M) -> M {
    let e = (x.transpose() * f * x).symmetric_eigen();
    let mut ids: Vec<_> = (0..f.nrows()).collect();
    ids.sort_by(|&i, &j| e.eigenvalues[i].total_cmp(&e.eigenvalues[j]));
    x * e.eigenvectors.select_columns(&ids)
}

fn orbital_density(c: &M, occupied: usize) -> M {
    let filled = c.columns(0, occupied);
    filled * filled.transpose()
}

pub fn generate(r: f64) -> Result<Model> {
    if !(MIN - DELTA..=MAX + DELTA).contains(&r) {
        return Err("Distance outside the water lesson".into());
    }
    let (s, c) = (ANGLE.to_radians() / 2.).sin_cos();
    let atoms = [
        Atom {
            element: Element::O,
            xy: [0., 0.],
        },
        Atom {
            element: Element::H,
            xy: [-s * LEFT, c * LEFT],
        },
        Atom {
            element: Element::H,
            xy: [s * r, c * r],
        },
    ];
    // Use the authored scan coordinate directly to preserve exact point selection.
    let mut model = generate_active(&atoms, 0, Some(6))?;
    model.orbital_geometry.links = Some(&[[0, 1], [0, 2]]);
    model.r = r;
    Ok(model)
}

pub(super) fn generate_geometry(atoms: &[Atom], charge: i32) -> Result<Model> {
    generate_active(atoms, charge, None)
}

/// Basis size and total electron count for the closed-shell active-space builder.
pub(super) fn model_size(atoms: &[Atom], charge: i32) -> Result<(usize, usize)> {
    if atoms.len() < 2 {
        return Err("Place at least two atoms to build a molecule.".into());
    }
    let n: usize = atoms.iter().map(|a| a.element.orbitals()).sum();
    if n > MAX_ORBITALS {
        return Err(format!(
            "This geometry needs {n} orbitals. The editor supports up to {MAX_ORBITALS}."
        ));
    }
    let electrons: i64 =
        atoms.iter().map(|a| a.element.charge() as i64).sum::<i64>() - i64::from(charge);
    if electrons < 2 || electrons >= 2 * n as i64 {
        return Err(format!("{electrons} electrons in {n} orbitals. This model needs at least two electrons and an empty orbital."));
    }
    if electrons % 2 != 0 {
        return Err(format!("{electrons} electrons at charge {charge:+}. The builder currently requires an even electron count. Change the atoms, or set the charge if you intend to model an ion."));
    }
    Ok((n, electrons as usize))
}

#[derive(Debug)]
pub(super) struct ActiveIntegrals {
    pub(super) h1: M,
    /// Spatial integrals (pq|rs), indexed by (((p * m + q) * m + r) * m + s).
    pub(super) eri: Vec<f64>,
    pub(super) constant: f64,
    pub(super) weights: Vec<Vec<f64>>,
}

/// Each spin can occupy any k of m orbitals, independently of the other spin.
pub(super) fn determinant_count(electrons: usize, orbitals: usize) -> Option<usize> {
    if !(1..=MAX_ORBITALS).contains(&orbitals)
        || electrons == 0
        || !electrons.is_multiple_of(2)
        || electrons > 2 * orbitals
    {
        return None;
    }
    let occupied = electrons / 2;
    let k = occupied.min(orbitals - occupied);
    let per_spin = (1..=k).fold(1, |count, i| count * (orbitals + 1 - i) / i);
    let count = per_spin * per_spin;
    (count <= MAX_DETERMINANTS).then_some(count)
}

pub(super) fn valid_active_space(
    total_electrons: usize,
    basis_orbitals: usize,
    electrons: usize,
    orbitals: usize,
) -> bool {
    determinant_count(electrons, orbitals).is_some()
        && electrons < 2 * orbitals
        && electrons <= total_electrons
        && (total_electrons - electrons) / 2 + orbitals <= basis_orbitals
}

// Keep the physical contributions separate for the two-orbital teaching view.
struct ActiveTerms {
    kinetic: M,
    attraction: M,
    core_field: M,
    offsets: [f64; 4],
    repulsion: M,
    weights: Vec<Vec<f64>>,
}

pub(super) fn active_integrals(
    atoms: &[Atom],
    charge: i32,
    electrons: usize,
    orbitals: usize,
) -> Result<ActiveIntegrals> {
    let terms = active_terms(atoms, charge, electrons, orbitals, None)?;
    Ok(ActiveIntegrals {
        h1: terms.kinetic + terms.attraction + terms.core_field,
        eri: terms.repulsion.transpose().as_slice().to_vec(),
        constant: terms.offsets.iter().sum(),
        weights: terms.weights,
    })
}

fn active_terms(
    atoms: &[Atom],
    charge: i32,
    electrons: usize,
    orbitals_count: usize,
    projected_ao: Option<usize>,
) -> Result<ActiveTerms> {
    let (n, total_electrons) = model_size(atoms, charge)?;
    if !valid_active_space(total_electrons, n, electrons, orbitals_count) {
        return Err(format!("Cannot select {electrons} electrons in {orbitals_count} active orbitals for this geometry."));
    }
    let filled = total_electrons / 2;
    let core_orbitals = (total_electrons - electrons) / 2;
    let mut nuclear = 0.;
    for (i, a) in atoms.iter().enumerate() {
        for b in &atoms[..i] {
            let distance = a.distance(b);
            if !distance.is_finite() || distance < 0.1 {
                return Err("Place the nuclei at finite positions at least 0.1 Å apart.".into());
            }
            nuclear += BOHR * (a.element.charge() * b.element.charge()) as f64 / distance;
        }
    }
    let basis = basis::build(atoms);
    let err = |e| format!("Integral calculation failed ({e:?})");
    let overlap = M::from_row_slice(n, n, &rustint::overlap_matrix(&basis).map_err(err)?);
    let a = overlap.clone().symmetric_eigen();
    if !a.eigenvalues.iter().all(|&v| v.is_finite() && v > 1e-8) {
        return Err("The atomic orbitals at this geometry are linearly dependent. Move the nuclei farther apart.".into());
    }
    let x = &a.eigenvectors
        * M::from_diagonal(&a.eigenvalues.map(|z| 1. / z.sqrt()))
        * a.eigenvectors.transpose();
    let t = M::from_row_slice(n, n, &rustint::kinetic_matrix(&basis).map_err(err)?);
    let v = M::from_row_slice(n, n, &rustint::nuclear_matrix(&basis).map_err(err)?);
    let g = rustint::eri_tensor_cartesian(&basis).map_err(err)?;
    // Contract each trial density against the same Coulomb/exchange kernel.
    let eri = |i: usize, j: usize, k: usize, l: usize| g[((i * n + j) * n + k) * n + l];
    let kernel = M::from_fn(n * n, n * n, |row, col| {
        let (i, j, k, l) = (row % n, row / n, col % n, col / n);
        2. * eri(i, j, k, l) - eri(i, k, j, l)
    });
    let field = |p: &M| {
        let potential = &kernel * nalgebra::DVectorView::from_slice(p.as_slice(), n * n);
        M::from_column_slice(n, n, potential.as_slice())
    };
    let h = &t + &v;
    let mut c = orbitals(&h, &x);
    let mut p = orbital_density(&c, filled);
    let mut done = false;
    for _ in 0..160 {
        c = orbitals(&(&h + field(&p)), &x);
        let next = orbital_density(&c, filled);
        if (&p - &next).norm() < 1e-11 {
            p = next;
            done = true;
            break;
        }
        p = next * 0.75 + p * 0.25;
    }
    if !done {
        return Err(
            "The closed-shell orbital calculation did not converge for this geometry.".into(),
        );
    }
    let u = if let Some(ao) = projected_ao {
        // Project the movable H 1s into the occupied and virtual spaces for
        // the guided water stretch. This tracks the same bond along the scan.
        let occupied = &p * overlap.column(ao);
        let mut empty = -&occupied;
        empty[ao] += 1.;
        let normalize = |u: nalgebra::DVector<f64>| {
            let norm = u.dot(&(&overlap * &u)).sqrt();
            u / norm
        };
        M::from_columns(&[normalize(occupied), normalize(empty)])
    } else {
        c.columns(core_orbitals, orbitals_count).into_owned()
    };
    let frozen = if projected_ao.is_some() {
        p - u.column(0) * u.column(0).transpose()
    } else {
        orbital_density(&c, core_orbitals)
    };
    let j = field(&frozen);
    let transform = |matrix: &M| u.transpose() * matrix * &u;
    // A column contains the AO pair density of one active orbital pair (p,q).
    let m = orbitals_count;
    let pairs = M::from_fn(n * n, m * m, |i, k| u[(i / n, k / m)] * u[(i % n, k % m)]);
    let repulsion = pairs.transpose() * M::from_row_slice(n * n, n * n, &g) * pairs;

    let orthogonal = &x * (&overlap * &u);
    let mut weights = vec![vec![0.; m]; atoms.len()];
    for (shell, &start) in basis.shells.iter().zip(&basis.shell_offsets_cart) {
        for (column, weight) in weights[shell.atom_idx].iter_mut().enumerate() {
            *weight += orthogonal
                .column(column)
                .rows(start, shell.n_cart())
                .norm_squared();
        }
    }
    Ok(ActiveTerms {
        kinetic: transform(&t),
        attraction: transform(&v),
        core_field: transform(&j),
        offsets: [
            2. * frozen.dot(&t),
            2. * frozen.dot(&v),
            frozen.dot(&j),
            nuclear,
        ],
        repulsion,
        weights,
    })
}

fn generate_active(atoms: &[Atom], charge: i32, projected_ao: Option<usize>) -> Result<Model> {
    let terms = active_terms(atoms, charge, 2, 2, projected_ao)?;
    let one = |orbital: &M, constant: f64| {
        H::from_fn(|i, k| {
            let mut z = if i == k { constant } else { 0. };
            if i / 2 == k / 2 {
                z += orbital[(i % 2, k % 2)];
            }
            if i % 2 == k % 2 {
                z += orbital[(i / 2, k / 2)];
            }
            z
        })
    };
    let [t, v, j, nuclear] = terms.offsets;
    let ee = one(&terms.core_field, j)
        + H::from_fn(|i, k| terms.repulsion[(2 * (i % 2) + k % 2, 2 * (i / 2) + k / 2)]);
    let parts = [
        one(&terms.kinetic, t),
        one(&terms.attraction, v),
        ee,
        H::identity() * nuclear,
    ];
    let h = parts.iter().sum::<H>();
    if !h.iter().all(|v| v.is_finite()) {
        return Err("Invalid active orbitals".into());
    }
    Ok(Model {
        r: atoms[0].distance(&atoms[atoms.len() - 1]),
        parts,
        h,
        orbital_geometry: OrbitalGeometry {
            atoms: atoms.to_vec(),
            links: None,
            weights: terms.weights.iter().map(|w| [w[0], w[1]]).collect(),
        },
    })
}
pub const LABELS: [&str; 9] = ["II", "IX", "IZ", "XI", "XX", "XZ", "ZI", "ZX", "ZZ"];
pub fn op(k: usize) -> H {
    let f = |i, a, b| match i {
        0 => {
            if a == b {
                1.
            } else {
                0.
            }
        }
        1 => {
            if a != b {
                1.
            } else {
                0.
            }
        }
        _ => {
            if a != b {
                0.
            } else if a == 0 {
                1.
            } else {
                -1.
            }
        }
    };
    H::from_fn(|i, j| f(k / 3, i / 2, j / 2) * f(k % 3, i % 2, j % 2))
}
pub fn coefficients(h: &H) -> [f64; 9] {
    std::array::from_fn(|k| h.dot(&op(k)) / 4.)
}
pub fn read(c: &Circuit, step: usize, h: &H) -> (f64, [f64; 4]) {
    let v = c
        .run_prefix(step, &RunOptions::default())
        .final_state_vector
        .unwrap();
    let x = X::from_fn(|i, _| v[i].re as f64).normalize();
    let energy = coefficients(h)
        .iter()
        .enumerate()
        .map(|(i, w)| w * x.dot(&(op(i) * x)))
        .sum();
    (energy, std::array::from_fn(|i| x[i]))
}
fn solve(m: &Model, spin: usize) -> (Circuit, f64, f64) {
    let s = std::f64::consts::FRAC_1_SQRT_2;
    let mut x = if spin == 0 {
        let b =
            SMatrix::<f64, 4, 3>::from_row_slice(&[1., 0., 0., 0., s, 0., 0., s, 0., 0., 0., 1.]);
        let e = (b.transpose() * m.h * b).symmetric_eigen();
        b * e.eigenvectors.column(e.eigenvalues.imin())
    } else {
        // In two spatial orbitals the M_s = 0 triplet has one antisymmetric
        // orbital configuration, regardless of the molecular integrals.
        X::new(0., s, -s, 0.)
    };
    if x[0] < 0. {
        x = -x;
    }
    let angles = [
        2. * x[2].hypot(x[3]).atan2(x[0].hypot(x[1])),
        2. * x[1].atan2(x[0]),
        2. * x[3].atan2(x[2]),
    ];
    let circuit = RyPreparation::new(&angles).unwrap().circuit().clone();
    let (energy, [_, a01, a10, _]) = read(&circuit, circuit.steps.len(), &m.h);
    (circuit, energy, (a01 - a10).powi(2))
}
pub(super) fn preparation(model: &Model) -> (Circuit, f64) {
    let (circuit, energy, _) =
        frontier_preparation(model, 0).expect("two active electrons admit a singlet");
    (circuit, energy)
}
/// Prepare the selected state and read its energy and total spin from one gate replay.
pub(super) fn frontier_preparation(model: &Model, spin: usize) -> Result<(Circuit, f64, f64)> {
    if spin > 1 {
        return Err("Two active electrons admit singlet and triplet spin sectors.".into());
    }
    let (mut circuit, energy, spin_squared) = solve(model, spin);
    circuit.layout = Some(QubitLayout::line(2));
    for (start, end, label, description) in [
        (1, 1, "β orbital", "The first rotation sets the orbital weights for the β electron on q1."),
        (2, 5, "Conditional α rotation", "Two rotations and two controlled flips prepare the α electron on q0 conditional on q1."),
    ] {
        circuit.set_section(None, CircuitSection {automatic: false, start, end, label: label.into(), description: description.into()}).expect("fixed sections cover the five preparation steps");
    }
    for (ops, name) in circuit.steps.iter_mut().zip([
        "Set β orbital weights",
        "First α rotation",
        "Controlled orbital flip",
        "Second α rotation",
        "Complete the conditional rotation",
    ]) {
        ops[0].name = Some(name.into());
    }
    Ok((circuit, energy, spin_squared))
}
pub fn point(model: Model) -> Result<Point> {
    let (circuit, energy) = preparation(&model);
    let lo = solve(&generate(model.r - DELTA)?, 0).1;
    let hi = solve(&generate(model.r + DELTA)?, 0).1;
    Ok(Point {
        model,
        circuit,
        energy,
        force: EV * (lo - hi) / (2. * DELTA),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn active_space_limit_follows_configuration_count_and_geometry() {
        assert_eq!(determinant_count(4, 9), Some(1_296));
        assert_eq!(determinant_count(14, 9), Some(1_296));
        assert_eq!(determinant_count(22, 12), Some(144));
        assert!(valid_active_space(14, 9, 14, 9));
        assert!(!valid_active_space(14, 9, 4, 9)); // Five frozen orbitals need room too.
        assert!(!valid_active_space(8, 8, 8, 8)); // 4,900 configurations.
        assert!(!valid_active_space(22, 12, 21, 12));
        assert!(!valid_active_space(24, 12, 24, 12)); // No empty orbital.
    }

    fn check_orbital_weights(model: &Model, expected: &[[f64; 2]]) {
        let weights = &model.orbital_geometry.weights;
        assert_eq!(weights.len(), expected.len());
        for k in 0..2 {
            assert!((weights.iter().map(|w| w[k]).sum::<f64>() - 1.).abs() < 1e-10);
            for (computed, reference) in weights.iter().zip(expected) {
                assert!(
                    (computed[k] - reference[k]).abs() < 1e-7,
                    "{computed:?} {reference:?}"
                );
            }
        }
    }

    #[test]
    fn atom_weights_match_lowdin_orbitals() {
        // PySCF RHF/STO-3G, symmetric overlap square root times the active
        // columns; sum squared entries in each PySCF aoslice_by_atom().
        for (first, distance, expected) in [
            (Element::H, 0.74, [[0.5, 0.5]; 2]),
            (
                Element::Li,
                1.6,
                [[0.507374925, 0.981670789], [0.492625075, 0.018329211]],
            ),
        ] {
            let a = Atom {
                element: first,
                xy: [0., 0.],
            };
            let b = Atom {
                element: Element::H,
                xy: [distance, 0.],
            };
            for (atoms, weights) in [([a, b], expected), ([b, a], [expected[1], expected[0]])] {
                let model = generate_geometry(&atoms, 0).unwrap();
                assert_eq!(model.orbital_geometry.atoms, atoms);
                check_orbital_weights(&model, &weights);
            }
        }
        // The water lesson projects the right-H 1s into occupied and virtual
        // spaces. These reference weights use those same projected columns.
        check_orbital_weights(
            &generate(LEFT).unwrap(),
            &[
                [0.574434147, 0.433724956],
                [0.004975486, 0.009513698],
                [0.420590368, 0.556761346],
            ],
        );
    }

    #[test]
    fn frontier_pair_matches_independent_pyscf() {
        // PySCF 2.10.0: gto.M(..., basis="sto-3g", unit="Angstrom"),
        // RHF converged to 1e-13 Eh, then mcscf.CASCI(mf, 2, 2).kernel().
        for (a, b, d, charge, rhf, cas) in [
            (
                Element::H,
                Element::H,
                0.74,
                0,
                -1.1167593073964253,
                -1.137283834488502,
            ),
            (
                Element::He,
                Element::H,
                0.772,
                1,
                -2.841382489834082,
                -2.8510240299774203,
            ),
            (
                Element::Li,
                Element::H,
                1.6,
                0,
                -7.8618647698086415,
                -7.862128833372132,
            ),
        ] {
            let atoms = [
                Atom {
                    element: a,
                    xy: [0., 0.],
                },
                Atom {
                    element: b,
                    xy: [d, 0.],
                },
            ];
            let m = generate_geometry(&atoms, charge).unwrap();
            let (circuit, energy) = preparation(&m);
            assert!(
                (m.h[(0, 0)] - rhf).abs() < 1e-8,
                "{a:?}{b:?} RHF {}",
                m.h[(0, 0)]
            );
            assert!((energy - cas).abs() < 1e-8, "{a:?}{b:?} circuit {energy}");
            // The frozen-core offset and the nine displayed Pauli coefficients
            // reconstruct every diagonal and transition in the editor Hamiltonian.
            let rebuilt = coefficients(&m.h)
                .iter()
                .enumerate()
                .map(|(k, w)| op(k) * *w)
                .sum::<H>();
            assert!((rebuilt - m.h).norm() < 1e-10);
            let x = X::from(read(&circuit, circuit.steps.len(), &m.h).1);
            assert!((m.h * x - energy * x).norm() < 1e-6);
        }
    }

    #[test]
    fn custom_bent_geometry_is_independent_of_atom_order() {
        let o = Atom {
            element: Element::O,
            xy: [0., 0.],
        };
        let a = Atom {
            element: Element::H,
            xy: [0.98, 0.],
        };
        let b = Atom {
            element: Element::H,
            xy: [-0.23, 0.93],
        };
        for atoms in [[o, a, b], [b, o, a]] {
            let m = generate_geometry(&atoms, 0).unwrap();
            let (_, energy) = preparation(&m);
            // Same PySCF frontier-orbital reference as for the diatomics.
            assert!((m.h[(0, 0)] + 74.9641454253643).abs() < 1e-8);
            assert!((energy + 74.96538362312172).abs() < 1e-8);
        }
    }

    #[test]
    fn full_and_frozen_core_h6_integrals_match_pyscf() {
        // PySCF RHF/STO-3G, MC-SCF get_h1eff(), ao2mo.restore(1, get_h2eff(), m).
        // Diagonal h and (0m|0m) are invariant to RHF orbital sign choices.
        let atoms: Vec<_> = (0..6)
            .map(|i| Atom {
                element: Element::H,
                xy: [0., 1.4 * f64::from(i)],
            })
            .collect();
        for (m, offset, one, two) in [
            (4, 0.06856612083, -1.17880781828, 0.09679940264),
            (6, 3.28845838215, -1.78709834385, 0.07692779873),
        ] {
            let ints = active_integrals(&atoms, 0, m, m).unwrap();
            let eri = |i, j, k, l| ints.eri[((i * m + j) * m + k) * m + l];
            assert!((ints.constant - offset).abs() < 1e-7);
            assert!((ints.h1[(0, 0)] - one).abs() < 1e-7);
            assert!((eri(0, m - 1, 0, m - 1) - two).abs() < 1e-7);
            let mut rhf = ints.constant;
            for i in 0..m / 2 {
                rhf += 2. * ints.h1[(i, i)];
                for j in 0..m / 2 {
                    rhf += 2. * eri(i, i, j, j) - eri(i, j, j, i);
                }
            }
            assert!((rhf + 2.83731572422).abs() < 1e-7);
            for orbital in 0..m {
                let weight: f64 = ints.weights.iter().map(|row| row[orbital]).sum();
                assert!((weight - 1.).abs() < 1e-9);
            }
        }
        for (e, m) in [(7, 6), (6, 3), (2, 6), (6, 7), (0, 3)] {
            assert!(active_integrals(&atoms, 0, e, m).is_err());
        }
    }

    #[test]
    fn invalid_custom_geometries_are_rejected() {
        let a = Atom {
            element: Element::H,
            xy: [0., 0.],
        };
        let b = Atom {
            xy: [0.74, 0.],
            ..a
        };
        assert!(generate_geometry(&[a, a], 0).is_err());
        assert!(generate_geometry(&[a, b], 1).is_err());
        assert!(generate_geometry(&[a, b], -2).is_err());
        assert!(generate_geometry(&[a; MAX_ORBITALS + 1], 0).is_err());
        assert!(generate_geometry(
            &[
                a,
                Atom {
                    xy: [f64::NAN, 0.],
                    ..b
                }
            ],
            0
        )
        .is_err());
    }

    #[test]
    fn independent_water_reference() {
        for (r, rhf, cas, force) in [
            (0.78, -74.8876582824, -74.8950448885, 25.724037),
            (0.958, -74.9630485355, -74.9763425772, 3.052365),
            (1.073, -74.9562346104, -74.9751900145, -2.889858),
            (1.38, -74.8677448563, -74.9131768519, -6.187172),
        ] {
            let p = point(generate(r).unwrap()).unwrap();
            assert!(
                (p.model.h[(0, 0)] - rhf).abs() < 1e-8,
                "{}",
                p.model.h[(0, 0)]
            );
            assert!((p.energy - cas).abs() < 1e-8, "{}", p.energy);
            assert!((p.force - force).abs() < 2e-5, "{}", p.force);
            let h = coefficients(&p.model.h)
                .iter()
                .enumerate()
                .map(|(i, c)| op(i) * *c)
                .sum::<H>();
            assert!((h - p.model.h).norm() < 1e-10);
            let (_, state) = read(&p.circuit, p.circuit.steps.len(), &h);
            let x = X::from(state);
            assert!((h * x - p.energy * x).norm() < 1e-6);
        }
    }
}
