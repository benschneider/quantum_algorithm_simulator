//! Pull back a transition through a permutation and a quadratic sign.
use super::*;

fn bits(mut x: u64) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        if x == 0 {
            return None;
        }
        let i = x.trailing_zeros() as usize;
        x &= x - 1;
        Some(i)
    })
}

// Input terms have zero parity and have already passed the sector checks.
pub(super) fn pull_back(all: u64, k: usize, tail: &[&Gate], terms: &mut [(LocalTransition, u64)]) {
    let mut wire: [usize; 64] = std::array::from_fn(|i| i);
    let mut edges = [0u64; 64];
    let mut linear = 0u64;
    for g in tail {
        match **g {
            Gate::Swap(a, b) => wire.swap(a, b),
            Gate::Z(a) => linear ^= 1 << wire[a],
            Gate::Cz(a, b) => {
                edges[wire[a]] ^= 1 << wire[b];
                edges[wire[b]] ^= 1 << wire[a];
            }
            _ => unreachable!(),
        }
    }
    let map = |x| bits(x).fold(0u64, |v, i| v | (1 << wire[i]));
    for (t, p) in terms {
        t.mask = map(t.mask);
        t.row = map(t.row);
        t.column = map(t.column);
        // q(x+f)+q(x) = q(f) + (Af).x over GF(2).
        let flip = t.row ^ t.column;
        let mut sign = (linear & flip).count_ones();
        for i in bits(flip) {
            *p ^= edges[i];
            sign ^= (edges[i] & flip & ((1u64 << i) - 1)).count_ones();
        }
        sign ^= (*p & t.column).count_ones();
        let free = all ^ t.mask;
        *p &= free;
        let occupied = k as u32 - t.column.count_ones();
        // Parities of complementary spectator sets differ by the
        // known parity of the total spectator occupation.
        let other = free ^ *p;
        if occupied == 0 {
            *p = 0;
        } else if occupied == free.count_ones() {
            sign ^= p.count_ones();
            *p = 0;
        } else if (other.count_ones(), other) < (p.count_ones(), *p) {
            *p = other;
            sign ^= occupied;
        }
        if sign & 1 != 0 {
            t.weight = -t.weight;
        }
    }
}
