//! STO-3G restricted Hartree–Fock and a two-electron singlet active space.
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
pub struct Model {
    /// Distance from the first to the last nucleus (the scanned bond in the water lesson).
    pub r: f64,
    pub parts: [H; 4],
    pub h: H,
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
    model.r = r;
    Ok(model)
}

pub(super) fn generate_geometry(atoms: &[Atom], charge: i32) -> Result<Model> {
    generate_active(atoms, charge, None)
}

fn generate_active(atoms: &[Atom], charge: i32, projected_ao: Option<usize>) -> Result<Model> {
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
    if electrons < 2 || electrons % 2 != 0 || electrons >= 2 * n as i64 {
        return Err(format!("{electrons} electrons in {n} orbitals. This singlet model needs an even electron count, one occupied orbital and one empty orbital."));
    }
    let filled = electrons as usize / 2;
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
        [normalize(occupied), normalize(empty)]
    } else {
        // For freely placed nuclei, use the canonical HOMO and LUMO.
        [
            c.column(filled - 1).into_owned(),
            c.column(filled).into_owned(),
        ]
    };
    let frozen = p - &u[0] * u[0].transpose();
    let j = field(&frozen);
    let one = |a: &M, constant: f64| {
        let orbital = SMatrix::<f64, 2, 2>::from_fn(|i, k| u[i].dot(&(a * &u[k])));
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
    // Pair densities in AO order, for (alpha_bra alpha_ket | beta_bra beta_ket).
    let pairs = M::from_fn(n * n, 4, |i, k| u[k / 2][i / n] * u[k % 2][i % n]);
    let pair_g = pairs.transpose() * M::from_row_slice(n * n, n * n, &g) * pairs;
    let ee = one(&j, frozen.dot(&j))
        + H::from_fn(|i, k| pair_g[(2 * (i % 2) + k % 2, 2 * (i / 2) + k / 2)]);
    let parts = [
        one(&t, 2. * frozen.dot(&t)),
        one(&v, 2. * frozen.dot(&v)),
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
fn solve(m: &Model) -> (Circuit, f64) {
    let s = std::f64::consts::FRAC_1_SQRT_2;
    let b = SMatrix::<f64, 4, 3>::from_row_slice(&[1., 0., 0., 0., s, 0., 0., s, 0., 0., 0., 1.]);
    let e = (b.transpose() * m.h * b).symmetric_eigen();
    let mut x = b * e.eigenvectors.column(e.eigenvalues.imin());
    if x[0] < 0. {
        x = -x;
    }
    let angles = [
        2. * x[2].hypot(x[3]).atan2(x[0].hypot(x[1])),
        2. * x[1].atan2(x[0]),
        2. * x[3].atan2(x[2]),
    ];
    let circuit = RyPreparation::new(&angles).unwrap().circuit().clone();
    let energy = read(&circuit, circuit.steps.len(), &m.h).0;
    (circuit, energy)
}
pub(super) fn preparation(model: &Model) -> (Circuit, f64) {
    let (mut circuit, energy) = solve(model);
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
    (circuit, energy)
}
pub fn point(model: Model) -> Result<Point> {
    let (circuit, energy) = preparation(&model);
    let lo = solve(&generate(model.r - DELTA)?).1;
    let hi = solve(&generate(model.r + DELTA)?).1;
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
