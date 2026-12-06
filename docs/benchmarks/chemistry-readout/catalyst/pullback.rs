//! Local benchmark bridge for the public ideal rotation-tree operations.
use quantsim_core::ry_preparation::RyPreparation as Ry;
use std::slice::{from_raw_parts, from_raw_parts_mut};

/// # Safety
/// Provide a nonzero n and valid aligned, disjoint buffers of n-1 and n doubles.
#[no_mangle]
pub unsafe extern "C" fn state(n: usize, a: *const f64, x: *mut f64) -> bool {
    Ry::ideal_amplitudes_into(from_raw_parts(a, n - 1), from_raw_parts_mut(x, n)).is_ok()
}

/// # Safety
/// Provide a nonzero n and valid aligned, disjoint buffers of n-1, n and n-1 doubles.
#[no_mangle]
pub unsafe extern "C" fn gradient(n: usize, a: *const f64, w: *const f64, g: *mut f64) -> bool {
    Ry::ideal_pullback_into(
        from_raw_parts(a, n - 1),
        from_raw_parts(w, n),
        from_raw_parts_mut(g, n - 1),
    )
    .is_ok()
}

/// Normalized Walsh–Hadamard transform for benchmark coordinates.
///
/// # Safety
/// Provide a valid aligned writable array of n doubles.
#[no_mangle]
pub unsafe extern "C" fn mix(n: usize, data: *mut f64) -> bool {
    if !n.is_power_of_two() {
        return false;
    }
    let data = from_raw_parts_mut(data, n);
    let mut k = 1;
    while k < n {
        for block in data.chunks_exact_mut(2 * k) {
            let (l, r) = block.split_at_mut(k);
            for (x, y) in l.iter_mut().zip(r) {
                (*x, *y) = (*x + *y, *x - *y);
            }
        }
        k *= 2;
    }
    let scale = (n as f64).sqrt().recip();
    for v in data {
        *v *= scale;
    }
    true
}

/// Haar coefficients, mean first then signed differences in breadth-first order.
///
/// # Safety
/// Provide valid aligned disjoint input and output arrays of n doubles.
#[no_mangle]
pub unsafe extern "C" fn haar(n: usize, x: *const f64, y: *mut f64, inverse: bool) -> bool {
    use std::f64::consts::FRAC_1_SQRT_2 as S;
    fn up(i: usize, x: &[f64], y: &mut [f64]) -> f64 {
        if i >= x.len() {
            return x[i - x.len()];
        }
        let l = up(2 * i, x, y);
        let r = up(2 * i + 1, x, y);
        y[i] = (r - l) * S;
        (l + r) * S
    }
    fn down(i: usize, a: f64, x: &[f64], y: &mut [f64]) {
        if i >= x.len() {
            y[i - x.len()] = a;
            return;
        }
        down(2 * i, (a - x[i]) * S, x, y);
        down(2 * i + 1, (a + x[i]) * S, x, y);
    }
    if !n.is_power_of_two() {
        return false;
    }
    let x = from_raw_parts(x, n);
    let y = from_raw_parts_mut(y, n);
    if inverse {
        down(1, x[0], x, y);
    } else {
        y[0] = up(1, x, y);
    }
    true
}

/// Apply a real diagonal plus weighted XOR permutations.
///
/// # Safety
/// Provide aligned initialized read buffers of n, n, k and k elements, and
/// an aligned writable array of n doubles disjoint from all read buffers.
#[no_mangle]
pub unsafe extern "C" fn xor_sum(
    n: usize,
    x: *const f64,
    diag: *const f64,
    k: usize,
    masks: *const usize,
    coeff: *const f64,
    y: *mut f64,
) -> bool {
    let masks = from_raw_parts(masks, k);
    if !n.is_power_of_two() || masks.iter().any(|&m| m >= n) {
        return false;
    }
    let x = from_raw_parts(x, n);
    let diag = from_raw_parts(diag, n);
    let coeff = from_raw_parts(coeff, k);
    let y = from_raw_parts_mut(y, n);
    for i in 0..n {
        y[i] = diag[i] * x[i];
    }
    for (&m, &c) in masks.iter().zip(coeff) {
        for (i, v) in y.iter_mut().enumerate() {
            *v += c * x[i ^ m];
        }
    }
    true
}

/// Restrict a list of Pauli strings using the public sector planner.
///
/// # Safety
/// Provide valid aligned input arrays x and z of k words, and disjoint output
/// arrays with k slots for u, v and signs and width slots for the basis.
#[no_mangle]
pub unsafe extern "C" fn sector(
    width: usize,
    origin: u64,
    k: usize,
    x: *const u64,
    z: *const u64,
    u: *mut u64,
    v: *mut u64,
    signs: *mut f64,
    basis: *mut u64,
) -> isize {
    use quantsim_core::{core::pauli_sector::PauliSector, BasisIndex as B};
    if width > 64 {
        return -1;
    }
    let x: Vec<_> = from_raw_parts(x, k).iter().map(|&a| B::from(a)).collect();
    let z = from_raw_parts(z, k);
    let Ok(plan) = PauliSector::new(width, B::from(origin), &x) else {
        return -1;
    };
    for i in 0..k {
        let Ok(Some(p)) = plan.restrict(&x[i], &B::from(z[i])) else {
            return -1;
        };
        *u.add(i) = u64::try_from(p.x).unwrap();
        *v.add(i) = u64::try_from(p.z).unwrap();
        *signs.add(i) = if p.negative { -1. } else { 1. };
    }
    for i in 0..plan.rank() {
        *basis.add(i) = u64::try_from(plan.lift(&B::from(1u64 << i)).unwrap()).unwrap() ^ origin;
    }
    plan.rank() as isize
}

/// Apply a restricted Pauli rotation to interleaved real and imaginary parts.
///
/// # Safety
/// The caller must supply an aligned writable buffer of n complex doubles.
#[no_mangle]
pub unsafe extern "C" fn rotate(
    n: usize,
    data: *mut f64,
    x: u64,
    z: u64,
    negative: bool,
    angle: f64,
) -> bool {
    use quantsim_core::core::pauli_sector::RestrictedPauli;
    RestrictedPauli {
        x: x.into(),
        z: z.into(),
        negative,
    }
    .rotate_in_place(angle, from_raw_parts_mut(data.cast(), n))
    .is_ok()
}
