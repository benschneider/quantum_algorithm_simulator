//! Exact benchmark candidate for a signed nearest-neighbor phase chain with
//! terminal Hadamards on odd wires. Only one even bit crosses a site boundary.
use num_complex::Complex64;
use quantsim_core::{
    circuit::Circuit,
    types::{Gate, Operation, Param, QubitPrep},
};
use rand::{rngs::StdRng, Rng, SeedableRng};

struct Site {
    // Input signs and controlled-edge phases, in quarter turns.
    even_sign: usize,
    odd_sign: usize,
    left_edge: usize,
    right_edge: usize,
    // Twice P(odd output | even input, next even input), indexed in that order.
    // With even and odd outputs fixed, the final pair is the boundary message.
    weights: [[[u8; 2]; 2]; 2],
}

impl Site {
    fn new(even_sign: usize, odd_sign: usize, left_edge: usize, right_edge: usize) -> Self {
        let weights = std::array::from_fn(|even| {
            std::array::from_fn(|odd| {
                std::array::from_fn(|next| {
                    [2, 1, 0, 1][(odd_sign + even * left_edge + next * right_edge + 2 * odd) % 4]
                })
            })
        });
        Self {
            even_sign,
            odd_sign,
            left_edge,
            right_edge,
            weights,
        }
    }
}

pub(super) struct AlternatingChain {
    width: usize,
    sites: Vec<Site>,
}

fn one_qubit_mask(column: &[Operation], gate: Gate, width: usize) -> Option<u128> {
    let mut mask = 0;
    for op in column {
        let &[q] = op.qubits.as_slice() else {
            return None;
        };
        if op.id != gate || !op.params.is_empty() || op.matrix.is_some() || q as usize >= width {
            return None;
        }
        let bit = 1u128 << q;
        if mask & bit != 0 {
            return None;
        }
        mask |= bit;
    }
    Some(mask)
}

impl AlternatingChain {
    /// Recognize the actual authored benchmark prefix, including input state,
    /// edge order (which fixes grouped digit order), and all terminal targets.
    pub(super) fn from_circuit(circuit: &Circuit) -> Option<Self> {
        let width = circuit.num_qubits;
        if !(2..=100).contains(&width)
            || width % 2 != 0
            || circuit.initial_state.is_some()
            || circuit.initial_preps.len() != width
            || circuit
                .initial_preps
                .iter()
                .any(|p| !matches!(p, None | Some(QubitPrep::Zero)))
        {
            return None;
        }
        let [prep, signs, phase_columns @ .., terminal] = circuit.steps.as_slice() else {
            return None;
        };
        let all = (1u128 << width) - 1;
        if one_qubit_mask(prep, Gate::H, width)? != all
            || one_qubit_mask(terminal, Gate::H, width)? != (all / 3) << 1
        {
            return None;
        }
        let signs = one_qubit_mask(signs, Gate::Z, width)?;
        let mut edges = vec![0usize; width]; // last wire has no right neighbor
        let mut previous = 0;
        for column in phase_columns {
            let [op] = column.as_slice() else { return None };
            let &[a, b] = op.qubits.as_slice() else {
                return None;
            };
            let q = a.min(b) as usize;
            if op.id != Gate::CZPow
                || op.matrix.is_some()
                || b.abs_diff(a) != 1
                || q >= width - 1
                || q < previous
            {
                return None;
            }
            let turn = match op.params.as_slice() {
                [Param::Scalar(0.5)] => 1,
                [Param::Scalar(-0.5)] => 3,
                _ => return None,
            };
            edges[q] = (edges[q] + turn) % 4;
            if edges[q] == 0 {
                return None;
            }
            previous = q;
        }
        if edges[..width - 1].contains(&0) {
            return None;
        }
        let sign = |q: usize| 2 * ((signs >> q) & 1) as usize;
        let sites = (0..width)
            .step_by(2)
            .map(|q| Site::new(sign(q), sign(q + 1), edges[q], edges[q + 1]))
            .collect();
        Some(Self { width, sites })
    }

    pub(super) fn amplitude(&self, address: u128) -> Complex64 {
        let mut eighths = 0i32;
        let mut free = self.width;
        for (i, site) in self.sites.iter().enumerate() {
            let local = (address >> (2 * i)) as usize;
            let even = local & 1;
            let odd = (local >> 1) & 1;
            let next = (local >> 2) & 1;
            eighths += (2 * site.even_sign * even) as i32;
            match (site.odd_sign + even * site.left_edge + next * site.right_edge + 2 * odd) % 4 {
                0 => free -= 1,
                1 => eighths += 1,
                2 => return Complex64::ZERO,
                _ => eighths -= 1,
            }
        }
        let (re, im) = [
            (1, 0),
            (1, 1),
            (0, 1),
            (-1, 1),
            (-1, 0),
            (-1, -1),
            (0, -1),
            (1, -1),
        ][eighths.rem_euclid(8) as usize];
        let scale = 2f64.powf(-0.5 * (free + (eighths & 1) as usize) as f64);
        Complex64::new(f64::from(re) * scale, f64::from(im) * scale)
    }

    /// Invert the exact CDF in the native grouped factor's basis order. Given
    /// the next even bit, all lower unmeasured outputs sum to one; each pair
    /// receives weight P(even)*P(odd | even,next). Total mass fits in 2^width.
    pub(super) fn sample(&self, count: u32, seed: u64) -> Vec<u128> {
        let mut rng = StdRng::seed_from_u64(seed);
        let total = 1u128 << self.width;
        (0..count)
            .map(|_| {
                let mut draw = if self.width <= f64::MANTISSA_DIGITS as usize {
                    (rng.gen::<f64>() * total as f64) as u128
                } else {
                    rng.gen::<u128>() >> (128 - self.width)
                };
                let mut mass = total;
                let mut address = 0;
                let mut next = 0;
                for (i, site) in self.sites.iter().enumerate().rev() {
                    let unit = mass / 4;
                    for digit in 0..4 {
                        let (even, odd) = if i == 0 {
                            (digit >> 1, digit & 1)
                        } else {
                            (digit & 1, digit >> 1)
                        };
                        let branch = unit * u128::from(site.weights[even][odd][next]);
                        if draw < branch {
                            address |= ((even + 2 * odd) as u128) << (2 * i);
                            next = even;
                            mass = branch;
                            break;
                        }
                        draw -= branch;
                    }
                }
                address
            })
            .collect()
    }

    /// Match the paired-site MPS draw protocol: one f64 per site moving from
    /// low to high wires, with the physical legs exchanged on alternating sites.
    pub(super) fn sample_pairs(&self, count: u32, seed: u64) -> Vec<u128> {
        let mut rng = StdRng::seed_from_u64(seed);
        (0..count)
            .map(|_| {
                let mut incoming = [1u8; 2];
                let mut address = 0;
                for (i, site) in self.sites.iter().enumerate() {
                    let total = 4 * (incoming[0] + incoming[1]);
                    let mut draw = (rng.gen::<f64>() * f64::from(total)) as u8;
                    for digit in 0..4 {
                        let (even, odd) = if i % 2 == 0 {
                            (digit & 1, digit >> 1)
                        } else {
                            (digit >> 1, digit & 1)
                        };
                        let outgoing = site.weights[even][odd];
                        let weight = incoming[even] * (outgoing[0] + outgoing[1]);
                        if draw < weight {
                            address |= ((even + 2 * odd) as u128) << (2 * i);
                            incoming = outgoing;
                            break;
                        }
                        draw -= weight;
                    }
                }
                address
            })
            .collect()
    }
}

#[cfg(test)]
#[path = "alternating_sampling.rs"]
mod sampling_experiment;
