//! Benchmark bridge to the production Pauli response and real Ry tree APIs.
use quantsim_core::core::pauli_response::{Gate, Pauli, ResponsePlan};
#[path = "pullback.rs"]
mod pullback;
use std::slice::{from_raw_parts, from_raw_parts_mut};

pub struct Plans {
    plans: Vec<ResponsePlan>,
    n: usize,
}
/// # Safety
/// words points to count valid u32 entries. Free the returned handle exactly once.
#[no_mangle]
pub unsafe extern "C" fn plans_new(d: usize, count: usize, words: *const u32) -> *mut Plans {
    let size = d.next_power_of_two();
    let bits = size.ilog2() as usize;
    let mut gates = Vec::new();
    // A conditional Ry is a product of commuting Pauli rotations, expanding
    // the projector onto the prefix as a product of (I +/- Z)/2.
    for l in 0..bits {
        let n = 1 << l;
        for mask in 0..n {
            let mut string = vec![(bits - 1 - l, Pauli::Y)];
            for i in 0..l {
                if mask & (1 << i) != 0 {
                    string.push((bits - l + i, Pauli::Z));
                }
            }
            gates.push(Gate::Rotate {
                string,
                slot: n - 1 + mask,
                scale: 1.,
            });
        }
    }
    let mut plans = vec![];
    for &w in from_raw_parts(words, count) {
        let mut term = vec![];
        for i in 0..bits {
            let p = match (w >> (2 * i)) & 3 {
                0 => continue,
                1 => Pauli::X,
                2 => Pauli::Y,
                _ => Pauli::Z,
            };
            term.push((i, p));
        }
        match ResponsePlan::new(bits, size - 1, &gates, &term) {
            Ok(p) => plans.push(p),
            Err(_) => return std::ptr::null_mut(),
        }
    }
    Box::into_raw(Box::new(Plans { plans, n: size - 1 }))
}
/// # Safety
/// Live handle, n angles, count*(n+1) output doubles, disjoint buffers.
#[no_mangle]
pub unsafe extern "C" fn plans_eval(plan: *const Plans, a: *const f64, y: *mut f64) -> bool {
    let h = &*plan;
    let angles = from_raw_parts(a, h.n);
    for (i, p) in h.plans.iter().enumerate() {
        let Ok((v, g)) = p.evaluate(angles) else {
            return false;
        };
        let out = from_raw_parts_mut(y.add(i * (h.n + 1)), h.n + 1);
        out[0] = v;
        out[1..].copy_from_slice(&g);
    }
    true
}
/// # Safety
/// Handle must come from plans_new and be released exactly once.
#[no_mangle]
pub unsafe extern "C" fn plans_free(h: *mut Plans) {
    drop(Box::from_raw(h))
}

use quantsim_core::core::pauli_response::WeightedResponsePlan;

fn axes(x: u64, z: u64) -> Vec<(usize, Pauli)> {
    (0..64)
        .filter_map(|i| {
            Some((
                i,
                match ((x >> i) & 1, (z >> i) & 1) {
                    (1, 0) => Pauli::X,
                    (0, 1) => Pauli::Z,
                    (1, 1) => Pauli::Y,
                    _ => return None,
                },
            ))
        })
        .collect()
}
fn decode(desc: &[u64]) -> Vec<Gate> {
    desc.chunks_exact(3)
        .map(|r| {
            if r[2] == u64::MAX {
                Gate::Cz(r[0] as usize, r[1] as usize)
            } else {
                Gate::Rotate {
                    string: axes(r[0], r[1]),
                    slot: r[2] as usize,
                    scale: 1.,
                }
            }
        })
        .collect()
}
/// # Safety
/// desc has 3*ng words, addr d words, matrix d*d doubles and info n+2 words.
/// Input and output must be valid and disjoint. Release the handle once.
#[no_mangle]
pub unsafe extern "C" fn weighted_new(
    n: usize,
    p: usize,
    ng: usize,
    desc: *const u64,
    d: usize,
    addr: *const u64,
    matrix: *const f64,
    info: *mut u64,
) -> *mut WeightedResponsePlan {
    weighted_new_cap(n, p, ng, desc, d, addr, matrix, info, 1 << 20)
}
/// # Safety
/// Requires a live plan handle.
#[no_mangle]
pub unsafe extern "C" fn weighted_selected(h: *const WeightedResponsePlan) -> bool {
    (*h).uses_selected_addresses()
}
/// # Safety
/// desc has 3*ng words, addr d words, matrix d*d doubles and info n+2 words.
/// Input and output must be valid and disjoint. Release the handle once.
#[no_mangle]
pub unsafe extern "C" fn weighted_new_cap(
    n: usize,
    p: usize,
    ng: usize,
    desc: *const u64,
    d: usize,
    addr: *const u64,
    matrix: *const f64,
    info: *mut u64,
    cap: usize,
) -> *mut WeightedResponsePlan {
    let g = decode(from_raw_parts(desc, 3 * ng));
    let Ok(plan) = WeightedResponsePlan::new(
        n,
        p,
        &g,
        from_raw_parts(addr, d),
        from_raw_parts(matrix, d * d),
        cap,
    ) else {
        return std::ptr::null_mut();
    };
    let out = from_raw_parts_mut(info, n + 2);
    out.fill(0);
    out[0] = plan.coefficients() as u64;
    out[1] = plan.local_responses() as u64;
    for (i, ws) in plan.components().enumerate() {
        for w in ws {
            out[i + 2] |= 1 << w
        }
    }
    Box::into_raw(Box::new(plan))
}
/// # Safety
/// Live handle, p input doubles and p+1 output doubles, disjoint.
#[no_mangle]
pub unsafe extern "C" fn weighted_eval(
    h: *const WeightedResponsePlan,
    p: usize,
    x: *const f64,
    out: *mut f64,
) -> bool {
    let Ok((e, g)) = (*h).evaluate(from_raw_parts(x, p)) else {
        return false;
    };
    let out = from_raw_parts_mut(out, p + 1);
    out[0] = e;
    out[1..].copy_from_slice(&g);
    true
}
/// # Safety
/// Live handle returned by weighted_new, released exactly once.
#[no_mangle]
pub unsafe extern "C" fn weighted_free(h: *mut WeightedResponsePlan) {
    drop(Box::from_raw(h))
}
/// # Safety
/// desc has 3*ng words and obs has 2*nt words. Release via plans_free.
#[no_mangle]
pub unsafe extern "C" fn global_new(
    n: usize,
    p: usize,
    ng: usize,
    desc: *const u64,
    nt: usize,
    obs: *const u64,
) -> *mut Plans {
    let g = decode(from_raw_parts(desc, 3 * ng));
    let mut plans = vec![];
    for r in from_raw_parts(obs, 2 * nt).chunks_exact(2) {
        let Ok(plan) = ResponsePlan::new(n, p, &g, &axes(r[0], r[1])) else {
            return std::ptr::null_mut();
        };
        plans.push(plan);
    }
    Box::into_raw(Box::new(Plans { plans, n: p }))
}

/// # Safety
/// Live handle, contiguous frames*p input doubles and frames*(p+1)
/// writable output doubles, disjoint. This bridge requires p>0.
#[no_mangle]
pub unsafe extern "C" fn weighted_many(
    h: *const WeightedResponsePlan,
    frames: usize,
    p: usize,
    tile: usize,
    x: *const f64,
    out: *mut f64,
) -> bool {
    if p == 0 || tile == 0 {
        return false;
    }
    let xs: Vec<_> = from_raw_parts(x, frames * p).chunks_exact(p).collect();
    let mut dest = from_raw_parts_mut(out, frames * (p + 1)).chunks_exact_mut(p + 1);
    for ps in xs.chunks(tile) {
        let res = if tile == 1 {
            (*h).evaluate(ps[0]).map(|z| vec![z])
        } else {
            (*h).evaluate_batch(ps)
        };
        let Ok(vs) = res else {
            return false;
        };
        for (e, g) in vs {
            let dst = dest.next().unwrap();
            dst[0] = e;
            dst[1..].copy_from_slice(&g);
        }
    }
    true
}

/// # Safety
/// Requires a live plan handle.
#[no_mangle]
pub unsafe extern "C" fn weighted_products(h: *const WeightedResponsePlan) -> usize {
    (*h).shared_product_count().unwrap_or(0)
}
