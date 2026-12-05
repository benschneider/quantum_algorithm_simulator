//! Remove an internal binary summation when one factor's support fixes
//! its value separately for each value of a known output bit.
use super::{Leaf, MAX_LEAVES};
use num_complex::Complex64;

fn support(leaf: &Leaf, pos: usize) -> Option<[usize; 2]> {
    let stride = 1 << (leaf.axes.len() - pos - 1);
    let n = 1 << leaf.axes.len();
    let mut bits = [0; 2];
    for (row, values) in leaf.values.chunks_exact(n).enumerate() {
        let mut seen = None;
        for (i, &v) in values.iter().enumerate() {
            if v != Complex64::ZERO {
                let bit = usize::from(i & stride != 0);
                if seen.is_some_and(|b| b != bit) {
                    return None;
                }
                seen = Some(bit);
            }
        }
        // An all-zero row contributes zero for either choice.
        bits[row] = seen.unwrap_or(0);
    }
    if leaf.mask == 0 {
        bits[1] = bits[0];
    }
    Some(bits)
}

fn restrict_axis(leaf: &mut Leaf, pos: usize, mask: u128, bits: [usize; 2]) {
    let stride = 1 << (leaf.axes.len() - pos - 1);
    let n = 1 << leaf.axes.len();
    let rows = if mask == 0 { 1 } else { 2 };
    let mut out = Vec::with_capacity(rows * n / 2);
    for (row, &bit) in bits.iter().enumerate().take(rows) {
        let first = if leaf.mask == 0 { 0 } else { row * n };
        for chunk in leaf.values[first..first + n].chunks_exact(2 * stride) {
            out.extend_from_slice(&chunk[bit * stride..(bit + 1) * stride]);
        }
    }
    leaf.axes.remove(pos);
    leaf.mask = mask;
    leaf.values = out;
}

pub(super) fn simplify(leaves: &mut Vec<Leaf>) -> usize {
    // The validated network has two endpoints per edge. Removing an
    // edge from both leaves leaves every other endpoint ID intact.
    let mut other = vec![0; 2 * MAX_LEAVES];
    for (i, leaf) in leaves.iter().enumerate() {
        for &edge in &leaf.axes {
            other[edge] ^= i;
        }
    }
    let mut stack = (0..leaves.len()).collect::<Vec<_>>();
    let mut pinned = 0;
    while let Some(i) = stack.pop() {
        for pos in 0..leaves[i].axes.len() {
            let edge = leaves[i].axes[pos];
            let j = other[edge] ^ i;
            let Some(bits) = support(&leaves[i], pos) else {
                continue;
            };
            let source = leaves[i].mask;
            let target = leaves[j].mask | if bits[0] == bits[1] { 0 } else { source };
            // Each evaluator leaf indexes at most one physical query bit.
            if target.count_ones() > 1 {
                continue;
            }
            let to = leaves[j].axes.iter().position(|&a| a == edge).unwrap();
            restrict_axis(&mut leaves[i], pos, source, bits);
            restrict_axis(&mut leaves[j], to, target, bits);
            pinned += 1;
            // Absorb a scalar only if the target already indexes its row.
            if leaves[i].axes.is_empty() && (source == 0 || source == target) {
                let n = 1 << leaves[j].axes.len();
                for k in 0..leaves[j].values.len() {
                    let v = leaves[i].values[if source == 0 { 0 } else { k / n }];
                    leaves[j].values[k] *= v;
                }
                leaves[i].values.clear();
            }
            stack.extend([j, i]);
            break;
        }
    }
    leaves.retain(|x| !x.values.is_empty());
    pinned
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, RngCore, SeedableRng};

    // Enumerate only the edges still present. Removed IDs leave gaps.
    fn sum(leaves: &[Leaf], address: u128) -> Complex64 {
        let mut edges: Vec<_> = leaves.iter().flat_map(|l| l.axes.iter().copied()).collect();
        edges.sort_unstable();
        edges.dedup();
        (0..1usize << edges.len())
            .map(|bits| {
                leaves
                    .iter()
                    .map(|leaf| {
                        let row = usize::from(leaf.mask & address != 0);
                        let idx = leaf.axes.iter().fold(row, |i, e| {
                            2 * i + ((bits >> edges.binary_search(e).unwrap()) & 1)
                        });
                        leaf.values[idx]
                    })
                    .product::<Complex64>()
            })
            .sum()
    }

    #[test]
    fn inverted_dependency_propagates_across_edges_and_keeps_phase() {
        let (id, z, one, i) = (1 << 127, Complex64::ZERO, Complex64::ONE, Complex64::I);
        let mut leaves = vec![
            Leaf {
                axes: vec![7],
                mask: 0,
                values: vec![one, i],
            },
            Leaf {
                axes: vec![4, 7],
                mask: 0,
                values: vec![z, -i, one, z],
            },
            Leaf {
                axes: vec![4],
                mask: id,
                values: vec![-one, z, z, i],
            },
        ];
        let qs = [0, id, 1, id | 1];
        let expected = qs.map(|a| sum(&leaves, a));
        assert_eq!(simplify(&mut leaves), 2);
        assert_eq!(leaves.len(), 1);
        assert_eq!(leaves[0].mask, id);
        assert_eq!(qs.map(|a| sum(&leaves, a)), expected);
    }
    #[test]
    fn independent_output_bits_and_small_nonzeros_are_preserved() {
        let (z, one) = (Complex64::ZERO, Complex64::ONE);
        let mut leaves = vec![
            Leaf {
                axes: vec![0],
                mask: 1,
                values: vec![one, z, z, one],
            },
            Leaf {
                axes: vec![0],
                mask: 2,
                values: vec![one; 4],
            },
        ];
        assert_eq!(simplify(&mut leaves), 0);
        leaves[1].mask = 0;
        leaves[1].values.truncate(2);
        leaves[0].values[1] = Complex64::new(0., f64::from_bits(1));
        assert_eq!(simplify(&mut leaves), 0);
        leaves[0].values[0] = z;
        leaves[0].values[1] = z;
        assert_eq!(simplify(&mut leaves), 1);
        assert_eq!(sum(&leaves, 0), z);
        assert_eq!(sum(&leaves, 1), one);
    }

    #[test]
    fn sparse_binary_networks_match_explicit_sums() {
        let mut rng = StdRng::seed_from_u64(1420);
        let mut draw = || rng.next_u32() as usize;
        let mut pins = 0;
        let mut nonzero = 0;
        for _ in 0..256 {
            let mut leaves: Vec<_> = (0..5)
                .map(|_| Leaf {
                    axes: vec![],
                    values: vec![],
                    mask: [0, 0, 1, 2, 4][draw() % 5],
                })
                .collect();
            for edge in 0..8 {
                let (a, b) = (draw() % 5, draw() % 5);
                if a != b && leaves[a].axes.len() < 4 && leaves[b].axes.len() < 4 {
                    leaves[a].axes.push(edge);
                    leaves[b].axes.push(edge);
                }
            }
            for l in &mut leaves {
                let n = 1 << (l.axes.len() + usize::from(l.mask != 0));
                l.values = (0..n)
                    .map(|_| match draw() % 6 {
                        0 => Complex64::I,
                        1 => -Complex64::ONE,
                        2 => Complex64::ONE,
                        _ => Complex64::ZERO,
                    })
                    .collect();
            }
            let expected: Vec<_> = (0..8).map(|q| sum(&leaves, q)).collect();
            nonzero += expected.iter().filter(|&&z| z != Complex64::ZERO).count();
            pins += simplify(&mut leaves);
            assert!(!leaves.is_empty());
            for (q, value) in expected.into_iter().enumerate() {
                assert_eq!(value, sum(&leaves, q as u128));
            }
        }
        assert!(pins > 256 && nonzero > 256);
    }
}
