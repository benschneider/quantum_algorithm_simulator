//! Water in STO-3G. Project the movable H 1s onto occupied and virtual
//! RHF subspaces to define a continuous pair of active orbitals.
use nalgebra::{SMatrix, SVector};
use quantsim_core::{
    circuit::{Circuit, CircuitSection, QubitLayout, RunOptions},
    ry_preparation::RyPreparation,
};
type M = SMatrix<f64, 7, 7>;
type V = SVector<f64, 7>;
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
fn occupied(f: M, x: M) -> M {
    let e = (x.transpose() * f * x).symmetric_eigen();
    let mut ids = [0, 1, 2, 3, 4, 5, 6];
    ids.sort_by(|&i, &j| e.eigenvalues[i].total_cmp(&e.eigenvalues[j]));
    let mut p = M::zeros();
    for &i in &ids[..5] {
        let c = x * e.eigenvectors.column(i);
        p += c * c.transpose();
    }
    p
}
fn eri(g: &[f64], i: usize, j: usize, k: usize, l: usize) -> f64 {
    g[((i * 7 + j) * 7 + k) * 7 + l]
}
fn field(g: &[f64], p: &M) -> M {
    M::from_fn(|i, j| {
        let mut s = 0.;
        for k in 0..7 {
            for l in 0..7 {
                s += p[(k, l)] * (2. * eri(g, i, j, k, l) - eri(g, i, k, j, l));
            }
        }
        s
    })
}
pub fn generate(r: f64) -> Result<Model> {
    if !(MIN - DELTA..=MAX + DELTA).contains(&r) {
        return Err("Distance outside the water lesson".into());
    }
    let mut basis = rustint::basis::test_systems::h2o_sto3g();
    let (s, c) = (ANGLE.to_radians() / 2.).sin_cos();
    let coords = [
        [0.; 3],
        [-s * LEFT / BOHR, c * LEFT / BOHR, 0.],
        [s * r / BOHR, c * r / BOHR, 0.],
    ];
    for (i, a) in basis.atoms.iter_mut().enumerate() {
        a.position = coords[i];
    }
    for sh in &mut basis.shells {
        sh.center = coords[sh.atom_idx];
    }
    let err = |e| format!("Integral calculation failed ({e:?})");
    let overlap = M::from_row_slice(&rustint::overlap_matrix(&basis).map_err(err)?);
    let t = M::from_row_slice(&rustint::kinetic_matrix(&basis).map_err(err)?);
    let v = M::from_row_slice(&rustint::nuclear_matrix(&basis).map_err(err)?);
    let g = rustint::eri_tensor_cartesian(&basis).map_err(err)?;
    let nuclear = BOHR
        * (8. / LEFT
            + 8. / r
            + 1. / (LEFT * LEFT + r * r - 2. * LEFT * r * ANGLE.to_radians().cos()).sqrt());
    let a = overlap.symmetric_eigen();
    let x = a.eigenvectors
        * M::from_diagonal(&a.eigenvalues.map(|z| 1. / z.sqrt()))
        * a.eigenvectors.transpose();
    let h = t + v;
    let mut p = occupied(h, x);
    let mut done = false;
    for _ in 0..160 {
        let next = occupied(h + field(&g, &p), x);
        if (p - next).norm() < 1e-11 {
            p = next;
            done = true;
            break;
        }
        p = next * 0.75 + p * 0.25;
    }
    if !done {
        return Err(format!("Orbital calculation did not converge at {r:.3} Å"));
    }
    let hydrogen = V::from_fn(|i, _| if i == 6 { 1. } else { 0. });
    let b = p * overlap * hydrogen;
    let norm = |z: V| z / z.dot(&(overlap * z)).sqrt();
    let u = [norm(b), norm(hydrogen - b)];
    let frozen = p - u[0] * u[0].transpose();
    let j = field(&g, &frozen);
    let one = |a: M, constant: f64| {
        H::from_fn(|i, k| {
            let mut z = if i == k { constant } else { 0. };
            if i / 2 == k / 2 {
                z += u[i % 2].dot(&(a * u[k % 2]));
            }
            if i % 2 == k % 2 {
                z += u[i / 2].dot(&(a * u[k / 2]));
            }
            z
        })
    };
    // Pair densities in AO order, for (alpha_bra alpha_ket | beta_bra beta_ket).
    let pairs = SMatrix::<f64, 49, 4>::from_fn(|i, k| u[k / 2][i / 7] * u[k % 2][i % 7]);
    let pair_g = pairs.transpose() * SMatrix::<f64, 49, 49>::from_row_slice(&g) * pairs;
    let ee = one(j, frozen.dot(&j))
        + H::from_fn(|i, k| pair_g[(2 * (i % 2) + k % 2, 2 * (i / 2) + k / 2)]);
    let parts = [
        one(t, 2. * frozen.dot(&t)),
        one(v, 2. * frozen.dot(&v)),
        ee,
        H::identity() * nuclear,
    ];
    let h = parts.iter().sum::<H>();
    if !h.iter().all(|v| v.is_finite()) {
        return Err("Invalid active orbitals".into());
    }
    Ok(Model { r, parts, h })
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
pub fn point(model: Model) -> Result<Point> {
    let (mut circuit, energy) = solve(&model);
    let lo = solve(&generate(model.r - DELTA)?).1;
    let hi = solve(&generate(model.r + DELTA)?).1;
    circuit.layout = Some(QubitLayout::line(2));
    for (start, end, label, description) in [
        (1, 1, "β orbital", "The first rotation sets the orbital weights for the β electron on q1."),
        (2, 5, "Conditional α rotation", "Two rotations and two controlled flips prepare the α electron on q0 conditional on q1."),
    ] {
        circuit.set_section(None, CircuitSection {automatic: false, start, end, label: label.into(), description: description.into()})?;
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
