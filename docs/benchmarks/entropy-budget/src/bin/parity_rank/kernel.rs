use super::Op;

pub(super) const MAX_RANK: usize = 16;

pub struct Index {
    pub rank: usize,
    // Sorted by basis address. The common amplitude denominator is 2^rank.
    support: Vec<(u64, i64)>,
}

impl Index {
    pub fn support(&self) -> &[(u64, i64)] {
        &self.support
    }

    pub fn amplitude(&self, address: u64) -> f64 {
        self.support
            .binary_search_by_key(&address, |entry| entry.0)
            .map_or(0.0, |i| {
                self.support[i].1 as f64 / (1u64 << self.rank) as f64
            })
    }
}

struct Basis {
    // Leading wire -> reduced mask and its coordinate in the independent basis.
    pivots: [Option<(u64, usize)>; 63],
    masks: Vec<u64>,
    limit: usize,
}

impl Basis {
    fn coordinates(&mut self, mut mask: u64) -> Result<usize, String> {
        let mut coordinates = 0;
        while mask != 0 {
            let pivot = mask.ilog2() as usize;
            if let Some((row, coordinate)) = self.pivots[pivot] {
                mask ^= row;
                coordinates ^= coordinate;
            } else {
                if self.masks.len() == self.limit {
                    return Err(format!("rank budget exceeded (limit {})", self.limit));
                }
                let coordinate = 1 << self.masks.len();
                self.pivots[pivot] = Some((mask, coordinate));
                self.masks.push(mask);
                return Ok(coordinates ^ coordinate);
            }
        }
        Ok(coordinates)
    }
}

fn is_full_h(layer: &[Op], n: usize) -> bool {
    let mut covered = 0u64;
    for op in layer {
        match *op {
            Op::H(w) if w < n => covered |= 1u64 << w,
            _ => return false,
        }
    }
    covered == (1u64 << n) - 1
}

pub(super) fn sign_terms(
    n: usize,
    ops: &[Op],
    mut visit: impl FnMut(&[u64]) -> Result<(), String>,
) -> Result<u64, String> {
    if !(1..=63).contains(&n) {
        return Err("unsupported width (expected 1..=63)".into());
    }
    if ops.len() < 2 * n || !is_full_h(&ops[..n], n) || !is_full_h(&ops[ops.len() - n..], n) {
        return Err("expected complete initial and final Hadamard layers".into());
    }
    let mut wires: Vec<_> = (0..n).map(|i| 1u64 << i).collect();
    let mut linear = 0;
    // Before the last H layer the amplitude is a sign times 2^(-n/2).
    // Walk backwards to express that sign in the coordinates of those wires.
    for op in ops[n..ops.len() - n].iter().rev() {
        match *op {
            Op::Cx(c, t) if c < n && t < n && c != t => wires[t] ^= wires[c],
            Op::Z(q) if q < n => linear ^= wires[q],
            Op::Cz(a, b) if a < n && b < n && a != b => {
                visit(&[wires[a], wires[b]])?;
            }
            Op::Ccz(a, b, c) if a < n && b < n && c < n && a != b && a != c && b != c => {
                visit(&[wires[a], wires[b], wires[c]])?;
            }
            _ => return Err("expected a valid CX, Z, CZ or CCZ between Hadamard layers".into()),
        }
    }

    Ok(linear)
}

pub(super) fn walsh_coefficients(
    rank: usize,
    pairs: &[[usize; 2]],
    triples: &[[usize; 3]],
) -> Vec<i64> {
    let size = 1usize << rank;
    let mut coefficients = vec![1i64; size];
    for (x, sign) in coefficients.iter_mut().enumerate() {
        for [a, b] in pairs {
            if (a & x).count_ones() & (b & x).count_ones() & 1 != 0 {
                *sign = -*sign;
            }
        }
        for term in triples {
            if term.iter().all(|m| (m & x).count_ones() % 2 == 1) {
                *sign = -*sign;
            }
        }
    }
    let mut half = 1;
    while half < size {
        for block in coefficients.chunks_exact_mut(2 * half) {
            let (low, high) = block.split_at_mut(half);
            for (a, b) in low.iter_mut().zip(high) {
                (*a, *b) = (*a + *b, *a - *b);
            }
        }
        half *= 2;
    }
    coefficients
}

pub fn compile(n: usize, ops: &[Op], max_rank: usize) -> Result<Index, String> {
    let mut basis = Basis {
        pivots: [None; 63],
        masks: Vec::new(),
        limit: max_rank.min(MAX_RANK),
    };
    let mut pairs = Vec::new();
    let mut triples = Vec::new();
    let linear = sign_terms(n, ops, |masks| {
        match *masks {
            [a, b] => pairs.push([basis.coordinates(a)?, basis.coordinates(b)?]),
            [a, b, c] => triples.push([
                basis.coordinates(a)?,
                basis.coordinates(b)?,
                basis.coordinates(c)?,
            ]),
            _ => unreachable!(),
        }
        Ok(())
    })?;

    // For phase f(Bx) + linear·x, output addresses are linear XOR B^T t.
    // A Z gate shifts support without growing the Walsh transform.
    let rank = basis.masks.len();
    let coefficients = walsh_coefficients(rank, &pairs, &triples);
    let size = coefficients.len();
    let mut support = Vec::new();
    let mut address = linear;
    for i in 0..size {
        // Gray order changes a single basis mask at each step.
        if i > 0 {
            address ^= basis.masks[i.trailing_zeros() as usize];
        }
        let coefficient = coefficients[i ^ (i >> 1)];
        if coefficient != 0 {
            support.push((address, coefficient));
        }
    }
    support.sort_unstable_by_key(|entry| entry.0);
    Ok(Index { rank, support })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sandwich(n: usize, middle: &[Op]) -> Vec<Op> {
        (0..n)
            .map(Op::H)
            .chain(middle.iter().copied())
            .chain((0..n).rev().map(Op::H))
            .collect()
    }

    #[test]
    fn output_coordinates_and_sign_match_forward_enumeration() {
        let n = 6;
        let middle = [
            Op::Cx(0, 4),
            Op::Ccz(1, 2, 4),
            Op::Cx(1, 2),
            Op::Ccz(1, 2, 4),
            Op::Cx(5, 4),
            Op::Cx(0, 5),
        ];
        let index = compile(n, &sandwich(n, &middle), 16).unwrap();
        assert_eq!(index.rank, 3);
        check_forward(n, &middle, &index);
    }

    fn check_forward(n: usize, middle: &[Op], index: &Index) {
        for addr in 0u64..1 << n {
            let mut sum = 0;
            for mut wire in 0u64..1 << n {
                let mut phase = 0;
                for &op in middle {
                    match op {
                        Op::Cx(c, t) => wire ^= ((wire >> c) & 1) << t,
                        Op::Z(q) => phase ^= (wire >> q) & 1,
                        Op::Cz(a, b) => phase ^= (wire >> a) & (wire >> b) & 1,
                        Op::Ccz(a, b, c) => phase ^= (wire >> a) & (wire >> b) & (wire >> c) & 1,
                        _ => unreachable!(),
                    }
                }
                let parity = ((wire & addr).count_ones() as u64 ^ phase) & 1;
                sum += 1 - 2 * parity as i64;
            }
            assert_eq!(index.amplitude(addr), sum as f64 / (1u64 << n) as f64);
        }
        assert!(index.support().windows(2).all(|w| w[0].0 < w[1].0));
    }

    #[test]
    fn mixed_signs_and_cancellations_match_forward_enumeration() {
        let middle = [
            Op::Z(5),
            Op::Cz(1, 0),
            Op::Cx(2, 1),
            Op::Ccz(0, 1, 4),
            Op::Cz(2, 3),
            Op::Cz(3, 2),
            Op::Z(4),
            Op::Cx(3, 4),
        ];
        let index = compile(6, &sandwich(6, &middle), 16).unwrap();
        check_forward(6, &middle, &index);

        let cancelling = [Op::Z(1), Op::Cx(0, 1), Op::Z(1), Op::Cz(2, 4), Op::Cz(4, 2)];
        let index = compile(6, &sandwich(6, &cancelling), 2).unwrap();
        assert_eq!(index.support(), &[(1, 4)]);
        check_forward(6, &cancelling, &index);

        let linear = [Op::Z(0), Op::Cx(3, 0), Op::Z(0)];
        let index = compile(6, &sandwich(6, &linear), 0).unwrap();
        assert_eq!(index.support(), &[(8, 1)]);
        check_forward(6, &linear, &index);
    }

    #[test]
    fn bounded_and_invalid_inputs() {
        let ops = sandwich(63, &[Op::Ccz(0, 1, 62)]);
        assert!(compile(63, &ops, 2).err().unwrap().contains("rank budget"));
        assert_eq!(compile(63, &ops, 3).unwrap().support().len(), 8);
        let empty = compile(63, &sandwich(63, &[Op::Cx(0, 62)]), 0).unwrap();
        assert_eq!(empty.support(), &[(0, 1)]);
        let mut invalid_h = sandwich(3, &[]);
        invalid_h[1] = Op::H(0);
        assert!(compile(3, &invalid_h, 3).is_err());
        assert!(compile(3, &sandwich(3, &[Op::Ccz(0, 1, 0)]), 3).is_err());
        assert!(compile(3, &sandwich(3, &[Op::Z(3)]), 3).is_err());
        assert!(compile(3, &sandwich(3, &[Op::Cz(2, 2)]), 3).is_err());
        assert!(compile(64, &[], 0).is_err());
        let gates: Vec<_> = (0..18)
            .step_by(3)
            .map(|a| Op::Ccz(a, a + 1, a + 2))
            .collect();
        assert!(compile(18, &sandwich(18, &gates), usize::MAX)
            .err()
            .unwrap()
            .contains("rank budget"));
    }
}
