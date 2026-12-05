//! Exact local expectations for the three-layer open-chain Ising benchmark.
//! A backward X cone grows by at most one wire per side per CZ layer.
//! ZZ commutes through the last CZ layer, so its cone also fits in seven wires.
use super::{rotation_factors, LAYERS, X_COEFFICIENT};

pub(super) const WIDTH: usize = 2 * LAYERS + 1;
const DIM: usize = 1 << WIDTH;

#[derive(Clone, Copy)]
struct Amplitude<const L: usize> {
    re: [f64; L],
    im: [f64; L],
}

impl<const L: usize> Amplitude<L> {
    const ZERO: Self = Self {
        re: [0.; L],
        im: [0.; L],
    };
}

#[derive(Clone, Copy)]
struct Rotation<const L: usize> {
    sin: [f64; L],
    cos: [f64; L],
    phase: Amplitude<L>,
}

// Basis major, window lane minor throughout. The two-lane kernel applies the
// same local gate to independent windows with their own angles and phases.
fn rotate<const L: usize, const INVERSE: bool>(
    state: &mut [Amplitude<L>],
    wire: usize,
    rot: &Rotation<L>,
) {
    let stride = 1 << wire;
    for block in state.chunks_exact_mut(2 * stride) {
        let (low, high) = block.split_at_mut(stride);
        for (a, b) in low.iter_mut().zip(high) {
            for lane in 0..L {
                let (s, c) = (rot.sin[lane], rot.cos[lane]);
                let (pr, pi) = (rot.phase.re[lane], rot.phase.im[lane]);
                let (ar, ai) = (a.re[lane], a.im[lane]);
                if INVERSE {
                    let br = pr * b.re[lane] + pi * b.im[lane];
                    let bi = pr * b.im[lane] - pi * b.re[lane];
                    a.re[lane] = c * ar + s * br;
                    a.im[lane] = c * ai + s * bi;
                    b.re[lane] = c * br - s * ar;
                    b.im[lane] = c * bi - s * ai;
                } else {
                    let br = s * ar + c * b.re[lane];
                    let bi = s * ai + c * b.im[lane];
                    a.re[lane] = c * ar - s * b.re[lane];
                    a.im[lane] = c * ai - s * b.im[lane];
                    b.re[lane] = pr * br - pi * bi;
                    b.im[lane] = pr * bi + pi * br;
                }
            }
        }
    }
}

// The initial layer acts on independent zero inputs. Append each rotated
// |0> to the initialized prefix and use the product rule for the tied angle.
// tangent holds twice the derivative, as used in the real energy gradient.
fn prepare_first_layer<const L: usize>(
    gates: &[Rotation<L>; WIDTH],
    state: &mut [Amplitude<L>],
    tangent: &mut [Amplitude<L>],
) {
    state[0] = Amplitude {
        re: [1.; L],
        im: [0.; L],
    };
    tangent[0] = Amplitude::ZERO;
    for (wire, rot) in gates.iter().enumerate() {
        let stride = 1 << wire;
        for i in 0..stride {
            for lane in 0..L {
                let (s, c) = (rot.sin[lane], rot.cos[lane]);
                let (pr, pi) = (rot.phase.re[lane], rot.phase.im[lane]);
                let (ar, ai) = (state[i].re[lane], state[i].im[lane]);
                let (dr, di) = (tangent[i].re[lane], tangent[i].im[lane]);
                state[i].re[lane] = c * ar;
                state[i].im[lane] = c * ai;
                tangent[i].re[lane] = c * dr - s * ar;
                tangent[i].im[lane] = c * di - s * ai;
                let (br, bi) = (s * ar, s * ai);
                state[i + stride].re[lane] = pr * br - pi * bi;
                state[i + stride].im[lane] = pr * bi + pi * br;
                let (tr, ti) = (s * dr + c * ar, s * di + c * ai);
                tangent[i + stride].re[lane] = pr * tr - pi * ti;
                tangent[i + stride].im[lane] = pr * ti + pi * tr;
            }
        }
    }
}

fn apply_cz<const L: usize>(state: &mut [Amplitude<L>], negatives: &[usize]) {
    for &index in negatives {
        for lane in 0..L {
            state[index].re[lane] = -state[index].re[lane];
            state[index].im[lane] = -state[index].im[lane];
        }
    }
}

struct Batch<const L: usize> {
    start: [usize; L],
    x_terms: Vec<(usize, [f64; L])>,
    diagonal: Vec<[f64; L]>,
    active: [std::ops::Range<usize>; LAYERS],
}

impl<const L: usize> Batch<L> {
    fn new(n: usize, first: usize) -> Self {
        let count = n - WIDTH + 1;
        // Inactive lanes in the trailing batch get zero Hamiltonian weight.
        let start = std::array::from_fn(|i| (first + i).min(count - 1));
        let mut x_terms = Vec::new();
        let mut diagonal = vec![[0.; L]; DIM];
        for bit in 0..WIDTH {
            let mut coeff = [0.; L];
            for lane in 0..L {
                let q = start[lane] + bit;
                let owner = q.saturating_sub(LAYERS).min(count - 1);
                if owner != first + lane {
                    continue;
                }
                coeff[lane] = X_COEFFICIENT;
                if q + 1 < n {
                    for (i, row) in diagonal.iter_mut().enumerate() {
                        let disagree = ((i ^ (i >> 1)) >> bit) & 1;
                        row[lane] += 2. * disagree as f64 - 1.;
                    }
                }
            }
            if coeff.iter().any(|&x| x != 0.) {
                x_terms.push((1usize << bit, coeff));
            }
        }
        // Each owned X(q) reaches its two neighbors through the last CZ
        // layer. Its paired ZZ(q,q+1) commutes through that layer. Earlier
        // CZ layers each add at most one wire per side. Use the union across
        // lanes so the same rotations appear in the primal and the adjoint.
        let first_bit = x_terms.first().unwrap().0.trailing_zeros() as usize;
        let last_bit = x_terms.last().unwrap().0.trailing_zeros() as usize;
        let active = std::array::from_fn(|layer| {
            let radius = LAYERS - layer;
            first_bit.saturating_sub(radius)..(last_bit + radius + 1).min(WIDTH)
        });
        Self {
            start,
            x_terms,
            diagonal,
            active,
        }
    }

    fn seed_adjoint(&self, psi: &[Amplitude<L>], dual: &mut [Amplitude<L>]) -> f64 {
        let mut energy = [0.; L];
        for (i, out) in dual.iter_mut().enumerate() {
            for lane in 0..L {
                out.re[lane] = self.diagonal[i][lane] * psi[i].re[lane];
                out.im[lane] = self.diagonal[i][lane] * psi[i].im[lane];
            }
            for &(mask, coef) in &self.x_terms {
                let other = psi[i ^ mask];
                for lane in 0..L {
                    out.re[lane] += coef[lane] * other.re[lane];
                    out.im[lane] += coef[lane] * other.im[lane];
                }
            }
            for lane in 0..L {
                energy[lane] += out.re[lane] * psi[i].re[lane] + out.im[lane] * psi[i].im[lane];
            }
        }
        energy.iter().sum()
    }
}

struct Evaluator<const L: usize> {
    batches: Vec<Batch<L>>,
    negatives: Vec<usize>,
    state: Vec<Amplitude<L>>,
    dual: Vec<Amplitude<L>>,
    first_tangent: Vec<Amplitude<L>>,
    inputs: Vec<Amplitude<L>>,
    gates: Vec<Vec<Rotation<1>>>,
}

impl<const L: usize> Evaluator<L> {
    fn new(n: usize) -> Self {
        assert!(n >= WIDTH);
        let windows = n - WIDTH + 1;
        Self {
            batches: (0..windows).step_by(L).map(|i| Batch::new(n, i)).collect(),
            negatives: (0..DIM)
                .filter(|&i| (i & (i >> 1)).count_ones() % 2 == 1)
                .collect(),
            state: vec![Amplitude::ZERO; DIM],
            dual: vec![Amplitude::ZERO; DIM],
            first_tangent: vec![Amplitude::ZERO; DIM],
            inputs: vec![Amplitude::ZERO; DIM * (LAYERS - 1)],
            gates: vec![
                vec![
                    Rotation {
                        sin: [0.],
                        cos: [0.],
                        phase: Amplitude::ZERO
                    };
                    n
                ];
                LAYERS
            ],
        }
    }

    fn evaluate(&mut self, theta: f64) -> (f64, f64) {
        for (layer, gates) in self.gates.iter_mut().enumerate() {
            for (q, r) in gates.iter_mut().enumerate() {
                let (s, c, p) = rotation_factors(q, layer, theta);
                *r = Rotation {
                    sin: [s],
                    cos: [c],
                    phase: Amplitude {
                        re: [p.re],
                        im: [p.im],
                    },
                };
            }
        }
        let mut energy = 0.;
        let mut derivative = [0.; L];
        for batch in &self.batches {
            let rotations: [[Rotation<L>; WIDTH]; LAYERS] = std::array::from_fn(|layer| {
                std::array::from_fn(|bit| {
                    let gates = batch.start.map(|start| self.gates[layer][start + bit]);
                    Rotation {
                        sin: gates.map(|x| x.sin[0]),
                        cos: gates.map(|x| x.cos[0]),
                        phase: Amplitude {
                            re: gates.map(|x| x.phase.re[0]),
                            im: gates.map(|x| x.phase.im[0]),
                        },
                    }
                })
            });
            prepare_first_layer(&rotations[0], &mut self.state, &mut self.first_tangent);
            apply_cz(&mut self.state, &self.negatives);
            for (layer, gates) in rotations.iter().enumerate().skip(1) {
                self.inputs[(layer - 1) * DIM..layer * DIM].copy_from_slice(&self.state);
                for bit in batch.active[layer].clone() {
                    rotate::<L, false>(&mut self.state, bit, &gates[bit]);
                }
                apply_cz(&mut self.state, &self.negatives);
            }
            energy += batch.seed_adjoint(&self.state, &mut self.dual);
            for (layer, gates) in rotations.iter().enumerate().skip(1).rev() {
                apply_cz(&mut self.dual, &self.negatives);
                for bit in batch.active[layer].clone() {
                    rotate::<L, true>(&mut self.dual, bit, &gates[bit]);
                }
                // 2 Re <dual | R† dR | input>, summed over the tied gates.
                let input = &self.inputs[(layer - 1) * DIM..layer * DIM];
                for bit in batch.active[layer].clone() {
                    let stride = 1 << bit;
                    for (d, p) in self
                        .dual
                        .chunks_exact(stride * 2)
                        .zip(input.chunks_exact(stride * 2))
                    {
                        for i in 0..stride {
                            for (lane, g) in derivative.iter_mut().enumerate() {
                                *g += d[stride + i].re[lane] * p[i].re[lane]
                                    + d[stride + i].im[lane] * p[i].im[lane]
                                    - d[i].re[lane] * p[stride + i].re[lane]
                                    - d[i].im[lane] * p[stride + i].im[lane];
                            }
                        }
                    }
                }
            }
            // Bring the adjoint to the output of the initial rotations.
            apply_cz(&mut self.dual, &self.negatives);
            for (d, t) in self.dual.iter().zip(&self.first_tangent) {
                for (lane, g) in derivative.iter_mut().enumerate() {
                    *g += d.re[lane] * t.re[lane] + d.im[lane] * t.im[lane];
                }
            }
        }
        (energy, derivative.iter().sum())
    }
}

enum Kernel {
    Single(Evaluator<1>),
    Batched(Evaluator<2>),
}

pub(super) struct Windows(Kernel);

impl Windows {
    pub(super) fn new(n: usize, batched: bool) -> Self {
        Self(if batched {
            Kernel::Batched(Evaluator::new(n))
        } else {
            Kernel::Single(Evaluator::new(n))
        })
    }
    pub(super) fn evaluate(&mut self, theta: f64) -> (f64, f64) {
        match &mut self.0 {
            Kernel::Single(e) => e.evaluate(theta),
            Kernel::Batched(e) => e.evaluate(theta),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{dense_terms, energy, hamiltonian};

    #[test]
    fn batched_cones_cover_both_lanes() {
        assert_eq!(Batch::<2>::new(8, 0).active, [0..7, 0..7, 0..7]);
        assert_eq!(Batch::<2>::new(64, 2).active, [0..7, 1..6, 2..5]);
        // The final batch on nine wires has one live right-boundary lane.
        assert_eq!(Batch::<2>::new(9, 2).active, [0..7, 1..7, 2..7]);
    }

    #[test]
    fn windows_match_full_dense_energy_and_gradient() {
        // Twelve wires includes a two-lane batch with two interior cones.
        for n in [7, 8, 9, 12] {
            let terms = hamiltonian(n);
            let objective = |angle| energy(&terms, &dense_terms(n, angle));
            for batched in [false, true] {
                let mut windows = Windows::new(n, batched);
                for theta in [-0.3, 0.37, 1.17] {
                    let (e, g) = windows.evaluate(theta);
                    assert!((objective(theta) - e).abs() < 2e-12);
                    let h = 1e-4;
                    let fd = (objective(theta - 2. * h) - 8. * objective(theta - h)
                        + 8. * objective(theta + h)
                        - objective(theta + 2. * h))
                        / (12. * h);
                    assert!((fd - g).abs() < 1e-8);
                }
            }
        }
    }
}
