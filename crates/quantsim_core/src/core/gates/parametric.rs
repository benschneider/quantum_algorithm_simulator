use crate::core::endian_utils::build_controlled_gate_big_endian;
use crate::core::types::{BigEndian1Q, BigEndian2Q, Gate, Param};
use nalgebra::{Complex, Matrix2, OMatrix, U2};
use num_complex::Complex64;

fn scalar_param(params: &[Param], default: f32) -> f32 {
    if let Some(Param::Scalar(value)) = params.first() {
        *value
    } else {
        default
    }
}

/// Phase on the one branch of a Cirq-style Z power, including exact quarter turns.
pub fn z_eigenvalue(exponent: f64) -> Complex64 {
    match exponent % 2.0 {
        0.0 => Complex64::ONE,
        1.0 | -1.0 => -Complex64::ONE,
        0.5 | -1.5 => Complex64::I,
        -0.5 | 1.5 => -Complex64::I,
        turns => Complex64::from_polar(1.0, std::f64::consts::PI * turns),
    }
}

// For an equatorial Pauli P, give (I + P)/2 eigenvalue 1 and (I - P)/2
// eigenvalue exp(iπt). The branch phase matters when adding a control.
pub(in crate::core) fn phased_x_power(axis: Complex64, exponent: f64) -> Matrix2<Complex64> {
    let phase = z_eigenvalue(exponent);
    let diagonal = (Complex64::ONE + phase) * 0.5;
    let off = (Complex64::ONE - phase) * 0.5;
    Matrix2::new(diagonal, off * axis.conj(), off * axis, diagonal)
}

pub(in crate::core) fn pauli_power_matrix(gate: &Gate, exponent: f64) -> Matrix2<Complex64> {
    let axis = match gate {
        Gate::XPow | Gate::CXPow => Complex64::ONE,
        Gate::YPow | Gate::CYPow => Complex64::I,
        _ => unreachable!("expected an X or Y power"),
    };
    phased_x_power(axis, exponent)
}

pub(super) fn eval_x_pow_big(exponent: f32) -> BigEndian1Q {
    pauli_power_matrix(&Gate::XPow, exponent.into()).map(|z| Complex::new(z.re as f32, z.im as f32))
}

pub(super) fn eval_y_pow_big(exponent: f32) -> BigEndian1Q {
    pauli_power_matrix(&Gate::YPow, exponent.into()).map(|z| Complex::new(z.re as f32, z.im as f32))
}

pub(super) fn eval_z_pow_big(exponent: f32) -> BigEndian1Q {
    let phase = z_eigenvalue(exponent.into());
    let mut matrix = BigEndian1Q::identity();
    matrix[(1, 1)] = Complex::new(phase.re as f32, phase.im as f32);
    matrix
}

/// Builds the standard physics `Rz(theta)` matrix in big-endian ordering.
///
/// The parameter is a physical rotation angle in radians. In the single-qubit
/// big-endian basis `|0>, |1>`, the matrix is
/// `diag(exp(-i theta / 2), exp(+i theta / 2))`.
pub fn eval_rz_big(params: &[Param]) -> BigEndian1Q {
    let theta = scalar_param(params, 0.0);
    let minus = (Complex::new(0.0, -theta / 2.0)).exp();
    let plus = (Complex::new(0.0, theta / 2.0)).exp();
    OMatrix::<Complex<f32>, U2, U2>::from_row_slice(&[
        minus, Complex::new(0.0, 0.0),
        Complex::new(0.0, 0.0), plus,
    ])
}

/// Builds the standard physics `Rx(theta)` matrix in big-endian ordering.
///
/// The parameter is a physical rotation angle in radians. In the single-qubit
/// big-endian basis `|0>, |1>`, the matrix is
/// `cos(theta / 2) I - i sin(theta / 2) X`.
pub fn eval_rx_big(params: &[Param]) -> BigEndian1Q {
    let theta = scalar_param(params, 0.0);
    let (s, c) = (theta / 2.0).sin_cos();
    let i_s = Complex::new(0.0, -s);
    OMatrix::<Complex<f32>, U2, U2>::from_row_slice(&[
        Complex::new(c, 0.0), i_s,
        i_s, Complex::new(c, 0.0),
    ])
}

/// Builds the standard physics `Ry(theta)` matrix in big-endian ordering.
///
/// The parameter is a physical rotation angle in radians. In the single-qubit
/// big-endian basis `|0>, |1>`, the matrix is
/// `cos(theta / 2) I - i sin(theta / 2) Y`.
pub fn eval_ry_big(params: &[Param]) -> BigEndian1Q {
    let theta = scalar_param(params, 0.0);
    let (s, c) = (theta / 2.0).sin_cos();
    let s_real = Complex::new(s, 0.0);
    let neg_s_real = Complex::new(-s, 0.0);
    OMatrix::<Complex<f32>, U2, U2>::from_row_slice(&[
        Complex::new(c, 0.0), neg_s_real,
        s_real, Complex::new(c, 0.0),
    ])
}

/// Builds a physical controlled-`Rz(theta)` gate in big-endian ordering.
///
/// The control qubit is the most significant qubit. In the two-qubit
/// big-endian basis `|00>, |01>, |10>, |11>`, this is the block-diagonal matrix
/// `diag(I, Rz(theta))`.
pub fn eval_crz_big(params: &[Param]) -> BigEndian2Q {
    let target_gate = eval_rz_big(params);
    build_controlled_gate_big_endian(&target_gate)
}

/// Builds the Cirq-style `CXPow(t)` matrix in big-endian ordering.
///
/// The parameter is an exponent `t`, not a physical angle. The controlled block
/// is `XPow(t) = exp(i pi t / 2) Rx(pi t)`, so `CXPow(1)` is exactly the full
/// controlled-X gate in the `|00>, |01>, |10>, |11>` basis.
pub fn eval_cx_pow_big(params: &[Param]) -> BigEndian2Q {
    let exponent = scalar_param(params, 1.0);
    let x_pow = eval_x_pow_big(exponent);
    build_controlled_gate_big_endian(&x_pow)
}

/// Builds the Cirq-style `CYPow(t)` matrix in big-endian ordering.
///
/// The parameter is an exponent `t`, not a physical angle. The controlled block
/// is `YPow(t) = exp(i pi t / 2) Ry(pi t)`, so `CYPow(1)` is exactly the full
/// controlled-Y gate.
pub fn eval_cy_pow_big(params: &[Param]) -> BigEndian2Q {
    let exponent = scalar_param(params, 1.0);
    let y_pow = eval_y_pow_big(exponent);
    build_controlled_gate_big_endian(&y_pow)
}

/// Builds the Cirq-style `CZPow(t)` matrix in big-endian ordering.
///
/// The parameter is an exponent `t`, not a physical angle. The resulting matrix
/// is `diag(1, 1, 1, exp(i pi t))`, so `CZPow(1)` is exactly CZ.
pub fn eval_cz_pow_big(params: &[Param]) -> BigEndian2Q {
    let exponent = scalar_param(params, 1.0);
    let z_pow = eval_z_pow_big(exponent);
    build_controlled_gate_big_endian(&z_pow)
}
