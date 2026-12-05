//! Generate one column of a real molecular Hamiltonian in the determinant basis.
//! Spin orbitals are ordered as all alpha orbitals followed by all beta orbitals.
use std::slice;

struct Integrals<'a> {
    n: usize,
    one: &'a [f64],
    two: &'a [f64],
}

impl Integrals<'_> {
    // Spin selection followed by chemists' (p q | r s) spatial integral.
    fn eri(&self, p: usize, q: usize, r: usize, s: usize) -> f64 {
        let n = self.n;
        if p / n != q / n || r / n != s / n {
            return 0.0;
        }
        self.two[(((p % n * n + q % n) * n + r % n) * n) + s % n]
    }

    fn column(&self, det: u64) -> Vec<(u64, f64)> {
        let n = self.n;
        let (occupied, empty): (Vec<_>, Vec<_>) = (0..2 * n).partition(|&i| det & (1u64 << i) != 0);
        let mut diagonal = 0.0;
        for (index, &i) in occupied.iter().enumerate() {
            diagonal += self.one[i % n * n + i % n];
            for &j in &occupied[..index] {
                diagonal += self.eri(i, i, j, j) - self.eri(i, j, j, i);
            }
        }
        let mut result = vec![(det, diagonal)];
        for (index, &i) in occupied.iter().enumerate() {
            let (removed_i, sign_i) = toggle(det, i);
            for &a in &empty {
                if a / n == i / n {
                    let single = self.one[a % n * n + i % n]
                        + occupied
                            .iter()
                            .filter(|&&j| j != i)
                            .map(|&j| self.eri(a, i, j, j) - self.eri(a, j, j, i))
                            .sum::<f64>();
                    let (added_a, sign_a) = toggle(removed_i, a);
                    result.push((added_a, sign_i * sign_a * single));
                }
            }
            for &j in &occupied[index + 1..] {
                let (removed_ij, sign_j) = toggle(removed_i, j);
                for (pos, &a) in empty.iter().enumerate() {
                    // Sorted orbital pairs have the same spin multiset iff their
                    // first spins and their second spins are equal.
                    if i / n != a / n {
                        continue;
                    }
                    for &b in &empty[pos + 1..] {
                        if j / n != b / n {
                            continue;
                        }
                        let double = self.eri(a, i, b, j) - self.eri(a, j, b, i);
                        // Operator order a† b† j i, applied from right to left.
                        let (added_b, sign_b) = toggle(removed_ij, b);
                        let (added_ab, sign_a) = toggle(added_b, a);
                        result.push((added_ab, sign_i * sign_j * sign_b * sign_a * double));
                    }
                }
            }
        }
        result.sort_unstable_by_key(|&(key, _)| key);
        result
    }
}

fn toggle(det: u64, orbital: usize) -> (u64, f64) {
    let bit = 1u64 << orbital;
    let odd = (det & (bit - 1)).count_ones() % 2 == 1;
    (det ^ bit, if odd { -1.0 } else { 1.0 })
}

/// Fill one sorted Hamiltonian column in the caller's two output buffers.
/// A short capacity returns the required count without writing either buffer.
/// Zero signals an invalid register, determinant or input pointer.
///
/// # Safety
/// The caller must supply aligned readable n² and n⁴ double arrays for one-
/// and two-electron integrals, respectively. For sufficient capacity the two
/// output pointers must refer to disjoint writable buffers with at least that
/// many entries; neither buffer may overlap the input arrays.
#[no_mangle]
pub unsafe extern "C" fn connections(
    n: u32,
    h: *const f64,
    eri: *const f64,
    det: u64,
    keys: *mut u64,
    values: *mut f64,
    capacity: usize,
) -> usize {
    if !(1..=32).contains(&n) || h.is_null() || eri.is_null() || (n < 32 && det >> (2 * n) != 0) {
        return 0;
    }
    let n = n as usize;
    let integrals = Integrals {
        n,
        one: unsafe { slice::from_raw_parts(h, n * n) },
        two: unsafe { slice::from_raw_parts(eri, n.pow(4)) },
    };
    let column = integrals.column(det);
    let count = column.len();
    if capacity < count {
        return count;
    }
    if keys.is_null() || values.is_null() {
        return 0;
    }
    let keys = unsafe { slice::from_raw_parts_mut(keys, count) };
    let values = unsafe { slice::from_raw_parts_mut(values, count) };
    for ((key, value), (d, x)) in keys.iter_mut().zip(values).zip(column) {
        *key = d;
        *value = x;
    }
    count
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn abi_reports_count_and_preserves_short_buffers() {
        // One alpha and one beta electron in a two-orbital register have
        // exactly four connected keys, even with identically zero integrals.
        let one = [0.0; 4];
        let two = [0.0; 16];
        let mut keys = [u64::MAX; 4];
        let mut values = [-1.0; 4];
        for capacity in [0, 3, 4] {
            let needed = unsafe {
                connections(
                    2,
                    one.as_ptr(),
                    two.as_ptr(),
                    5,
                    keys.as_mut_ptr(),
                    values.as_mut_ptr(),
                    capacity,
                )
            };
            assert_eq!(needed, 4);
            if capacity < needed {
                assert_eq!(keys, [u64::MAX; 4]);
                assert_eq!(values, [-1.0; 4]);
            }
        }
        assert_eq!(keys, [5, 6, 9, 10]);
        assert_eq!(values, [0.0; 4]);
    }

    // This reference applies each term of H independently, including terms
    // in which creation and annihilation indices coincide. It does not use
    // excitation ranks, Slater–Condon rules or the worker's sign function.
    fn apply(source: usize, sequence: &[(usize, bool)]) -> Option<(usize, f64)> {
        let mut occupations: Vec<_> = (0..6).filter(|i| source >> i & 1 != 0).collect();
        let mut sign = 1.0;
        for &(i, create) in sequence {
            let position = match (occupations.binary_search(&i), create) {
                (Ok(pos), false) => {
                    occupations.remove(pos);
                    pos
                }
                (Err(pos), true) => {
                    occupations.insert(pos, i);
                    pos
                }
                _ => return None,
            };
            if position % 2 == 1 {
                sign = -sign;
            }
        }
        Some((occupations.iter().fold(0, |mask, i| mask | (1 << i)), sign))
    }

    #[test]
    fn every_column_matches_second_quantization() {
        let pair = |a: usize, b: usize| a.max(b) * (a.max(b) + 1) / 2 + a.min(b);
        let n = 3;
        let one: Vec<_> = (0..n * n)
            .map(|i| (pair(i / n, i % n) + 1) as f64 / 8.0)
            .collect();
        let two: Vec<_> = (0..n * n * n * n)
            .map(|i| {
                let pq = pair(i / 27, i / 9 % 3);
                let rs = pair(i / 3 % 3, i % 3);
                (pair(pq, rs) as f64 - 6.0) / 16.0
            })
            .collect();
        let data = Integrals {
            n,
            one: &one,
            two: &two,
        };
        for d in 0..64 {
            let mut expected = [0.0; 64];
            for p in 0..6 {
                for q in 0..6 {
                    if p / n != q / n {
                        continue;
                    }
                    if let Some((target, sign)) = apply(d, &[(q, false), (p, true)]) {
                        expected[target] += sign * data.one[(p % n) * n + q % n];
                    }
                    for r in 0..6 {
                        for s in 0..6 {
                            if r / n != s / n {
                                continue;
                            }
                            if let Some((target, sign)) =
                                apply(d, &[(q, false), (s, false), (r, true), (p, true)])
                            {
                                let idx = (((p % n) * n + q % n) * n + r % n) * n + s % n;
                                expected[target] += 0.5 * sign * data.two[idx];
                            }
                        }
                    }
                }
            }
            let mut got = [0.0; 64];
            let column = data.column(d as u64);
            assert!(column.windows(2).all(|p| p[0].0 < p[1].0));
            for (target, value) in column {
                got[target as usize] = value;
            }
            assert_eq!(got, expected, "source determinant {d}");
        }
    }
}
