//! Ideal binary64 matrix on the target of a built-in controlled or local gate.
use crate::core::{product_state::z_eigenvalue, types::Gate};
use num_complex::Complex64 as C;
const I: C = C::I;
const O: C = C::ZERO;
const U: C = C::ONE;
type Matrix = [C; 4];
pub(crate) fn h() -> Matrix {
    let c = C::from(std::f64::consts::FRAC_1_SQRT_2);
    [c, c, c, -c]
}
pub(crate) fn single(g: &Gate, a: f64) -> Option<Matrix> {
    Some(match g {
        Gate::H => h(),
        Gate::X | Gate::CX | Gate::CCNOT => [O, U, U, O],
        Gate::Y | Gate::CY => [O, -I, I, O],
        Gate::Z | Gate::CZ | Gate::CCZ => [U, O, O, -U],
        Gate::ZPow | Gate::CZPow | Gate::CCZPow => [U, O, O, z_eigenvalue(a)],
        Gate::CRz => [U, O, O, C::new(a.cos(), a.sin())],
        Gate::Rx | Gate::Ry | Gate::Rz => {
            let (s, c) = (a * 0.5).sin_cos();
            let c = C::from(c);
            match g {
                Gate::Rx => [c, -I * s, -I * s, c],
                Gate::Ry => [c, C::from(-s), C::from(s), c],
                _ => [c - I * s, O, O, c + I * s],
            }
        }
        _ => return None,
    })
}
