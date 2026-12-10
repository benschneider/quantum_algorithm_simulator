//! The logical bit on each wire is its physical bit XOR a frame bit.
//! An authored X toggles that frame. Exchange gates require equal frame
//! bits on their operands at that instant. Diagonal gates impose no constraint.
use super::{conserving, Gate, Operation};

pub(super) fn flip(op: &Operation) -> bool {
    op.id == Gate::X && op.params.is_empty() && op.qubits.len() == 1
}

// Component masks and the relative frame bits within each component.
// Attach the smaller component so each wire moves at most log2(n) times.
struct Constraints {
    group: [usize; 128],
    masks: [u128; 128],
    relative: u128,
}

impl Constraints {
    fn new(n: usize) -> Self {
        Self {
            group: std::array::from_fn(|i| i),
            masks: std::array::from_fn(|i| if i < n { 1 << i } else { 0 }),
            relative: 0,
        }
    }

    fn join(&mut self, a: usize, b: usize, flips: u128) -> bool {
        let current = self.relative ^ flips;
        let differ = ((current >> a) ^ (current >> b)) & 1 != 0;
        let (mut keep, mut move_from) = (self.group[a], self.group[b]);
        if keep == move_from {
            return !differ;
        }
        if self.masks[keep].count_ones() < self.masks[move_from].count_ones() {
            std::mem::swap(&mut keep, &mut move_from);
        }
        let moved = std::mem::take(&mut self.masks[move_from]);
        if differ {
            self.relative ^= moved;
        }
        self.masks[keep] |= moved;
        let mut remaining = moved;
        while remaining != 0 {
            self.group[remaining.trailing_zeros() as usize] = keep;
            remaining &= remaining - 1;
        }
        true
    }

    fn initial_frame(self, input: u128) -> u128 {
        let mut frame = self.relative;
        for mask in self.masks {
            // Complementing a whole component satisfies the same equations.
            if ((input ^ frame) & mask).count_ones() * 2 > mask.count_ones() {
                frame ^= mask;
            }
        }
        frame
    }
}

pub(super) fn prefix<'a>(
    n: usize,
    input: u128,
    ops: impl Iterator<Item = &'a Operation>,
) -> Option<(usize, u128)> {
    let mut constraints = Constraints::new(n);
    let mut flips = 0;
    let mut gates = 0;
    let mut exchange = false;
    for op in ops {
        if flip(op) {
            flips ^= 1u128 << op.qubits[0];
        } else if !conserving(op) {
            break;
        } else if matches!(op.id, Gate::SYC | Gate::FSim | Gate::SWAP) {
            if !constraints.join(op.qubits[0] as usize, op.qubits[1] as usize, flips) {
                break;
            }
            exchange |= op.id != Gate::SWAP;
        }
        gates += 1;
    }
    exchange.then(|| (gates, constraints.initial_frame(input)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frame_constraints_agree_with_enumerating_all_conventions() {
        let edges = [(0, 1), (3, 4), (1, 2), (2, 0), (4, 1), (0, 3)];
        for signs in 0..64 {
            let mut possible: Vec<u128> = (0..64).collect();
            let mut constraints = Constraints::new(6);
            for (i, &(a, b)) in edges.iter().enumerate() {
                let sign = (signs >> i) & 1;
                let next: Vec<_> = possible
                    .iter()
                    .copied()
                    .filter(|f| ((f >> a) ^ (f >> b)) & 1 == sign)
                    .collect();
                assert_eq!(constraints.join(a, b, sign << a), !next.is_empty());
                if !next.is_empty() {
                    possible = next;
                }
            }
            let frame = constraints.initial_frame(signs);
            assert!(possible.contains(&frame));
            assert_eq!(
                (signs ^ frame).count_ones(),
                possible
                    .iter()
                    .map(|p| (signs ^ p).count_ones())
                    .min()
                    .unwrap()
            );
        }
    }
}
