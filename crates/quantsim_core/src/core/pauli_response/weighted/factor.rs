//! Evaluate local density entries from amplitudes in the span of reachable flips.
use super::*;
use crate::{
    core::pauli_sector::{pairs, PauliSector},
    BasisIndex as B,
};

pub(super) struct Factor {
    pub(super) wires: Vec<usize>,
    pub(super) pairs: usize,
    pub(super) size: usize,
    // Local coordinates 0..255, or the sentinel at size.
    pub(super) indices: Vec<u16>,
    ops: Vec<Op>,
}

// Sign (-1)^(z·i) of the generator from source i to i xor x.
// The constant sign from Pauli restriction is included in scale.
struct Angle {
    z: usize,
    slot: usize,
    scale: f64,
}
enum Op {
    Rotate(usize, Vec<Angle>),
    H(usize, usize),
    Flip(usize, Option<usize>),
    Phase(usize, usize),
}

fn bit(a: usize, b: usize) -> bool {
    (a & b).count_ones() & 1 != 0
}
fn parity(a: usize, b: usize) -> f64 {
    if bit(a, b) {
        -1.
    } else {
        1.
    }
}
fn mask(g: &Gate) -> u64 {
    match *g {
        Gate::Swap(a, b) => (1 << a) | (1 << b),
        _ => support(g).0,
    }
}
fn small(v: B) -> usize {
    usize::try_from(v).expect("restricted to rank <= 8")
}
impl Factor {
    pub(super) fn new(ws: Vec<usize>, gs: &[&Gate], used: &[u64]) -> Result<Self> {
        Ok(Self::with_sector(ws, gs, used)?.0)
    }
    pub(super) fn with_sector(
        ws: Vec<usize>,
        gs: &[&Gate],
        used: &[u64],
    ) -> Result<(Self, PauliSector)> {
        let flips = gs.iter().map(|g| B::from(mask(g))).collect::<Vec<_>>();
        let sector = PauliSector::new(64, B::default(), &flips)?;
        if sector.rank() > 8 {
            return Err(LIMIT);
        }
        let size = 1 << sector.rank();
        let project = sector.word_projector()?;
        let indices = used
            .iter()
            .map(|&a| project(a).unwrap_or(size as u64) as u16)
            .collect();
        let mut ops = Vec::new();
        let z = |w: usize| {
            small(
                sector
                    .restrict(&B::default(), &B::from(1u64 << w))
                    .unwrap()
                    .unwrap()
                    .z,
            )
        };
        for &g in gs {
            let x = small(sector.project(&B::from(mask(g)))?.unwrap());
            let op = match *g {
                Gate::Rotate { slot, scale, .. } => {
                    let p = sector
                        .restrict(&B::from(mask(g)), &B::from(support(g).1))?
                        .unwrap();
                    let z = small(p.z);
                    let negative = p.negative ^ ((x & z).count_ones() & 2 != 0);
                    let a = Angle {
                        z,
                        slot,
                        scale: if negative { -0.5 * scale } else { 0.5 * scale },
                    };
                    if let Some(Op::Rotate(prev, run)) = ops.last_mut() {
                        if *prev == x {
                            run.push(a);
                            continue;
                        }
                    }
                    Op::Rotate(x, vec![a])
                }
                Gate::H(a) => Op::H(x, z(a)),
                Gate::X(_) => Op::Flip(x, None),
                Gate::Cx(a, _) => Op::Flip(x, Some(z(a))),
                Gate::Swap(a, b) => Op::Flip(x, Some(z(a) ^ z(b))),
                Gate::Z(a) => Op::Phase(z(a), z(a)),
                Gate::Cz(a, b) => Op::Phase(z(a), z(b)),
                _ => unreachable!("validated real gate"),
            };
            ops.push(op);
        }
        Ok((
            Self {
                wires: ws,
                size,
                indices,
                ops,
                pairs: 0, // set after checking the tensor budget, unused for selected addresses
            },
            sector,
        ))
    }

    pub(super) fn state(&self, params: &[f64]) -> Result<Vec<f64>> {
        // Extra immutable zero represents addresses outside the sector.
        let mut v = vec![0.; self.size + 1];
        self.prepare(params, &mut v)?;
        Ok(v)
    }
    pub(super) fn prepare(&self, params: &[f64], v: &mut [f64]) -> Result<()> {
        v[..=self.size].fill(0.);
        v[0] = 1.;
        for op in &self.ops {
            op.apply(params, &mut v[..self.size], None)?;
        }
        Ok(())
    }
    pub(super) fn evaluate(&self, params: &[f64]) -> Result<(Vec<f64>, Vec<f64>)> {
        let v = self.state(params)?;
        let mut rho = Vec::with_capacity(self.pairs);
        for (j, &b) in self.indices.iter().enumerate() {
            for &a in &self.indices[..=j] {
                let (a, b) = (a as usize, b as usize);
                rho.push(v[a] * v[b]);
            }
        }
        Ok((rho, v))
    }

    pub(super) fn pullback(
        &self,
        mut v: Vec<f64>,
        dv: &[f64],
        params: &[f64],
        gradient: &mut [f64],
    ) -> Result<()> {
        let mut d = vec![0.; self.size + 1];
        let mut k = 0;
        for (j, &b) in self.indices.iter().enumerate() {
            for &a in &self.indices[..=j] {
                let (a, b) = (a as usize, b as usize);
                d[a] += dv[k] * v[b];
                d[b] += dv[k] * v[a];
                k += 1;
            }
        }
        self.reverse(&mut v, &mut d, params, gradient)
    }
    pub(super) fn reverse(
        &self,
        v: &mut [f64],
        d: &mut [f64],
        params: &[f64],
        gradient: &mut [f64],
    ) -> Result<()> {
        // Reconstruct each previous state by unitarity. No per-gate state history.
        for op in self.ops.iter().rev() {
            op.apply(
                params,
                &mut v[..self.size],
                Some((&mut d[..self.size], gradient)),
            )?;
        }
        Ok(())
    }
}

fn rotate(v: &mut [f64], i: usize, j: usize, s: f64, c: f64) {
    let (a, b) = (v[i], v[j]);
    v[i] = c * a - s * b;
    v[j] = s * a + c * b;
}

impl Op {
    fn fixed(&self, v: &mut [f64]) {
        match *self {
            Self::H(x, z) => pairs(v.len(), x, |i, j| {
                let p = parity(i, z);
                let (a, b) = (v[i], v[j]);
                let h = std::f64::consts::FRAC_1_SQRT_2;
                v[i] = h * (p * a + b);
                v[j] = h * (a - p * b);
            }),
            Self::Flip(x, z) => pairs(v.len(), x, |i, j| {
                if z.is_none_or(|z| bit(i, z)) {
                    v.swap(i, j)
                }
            }),
            Self::Phase(z, w) => {
                for (i, a) in v.iter_mut().enumerate() {
                    if bit(i, z) && bit(i, w) {
                        *a = -*a
                    }
                }
            }
            _ => unreachable!(),
        }
    }
    fn apply(
        &self,
        params: &[f64],
        v: &mut [f64],
        mut reverse: Option<(&mut [f64], &mut [f64])>,
    ) -> Result<()> {
        let Self::Rotate(x, run) = self else {
            self.fixed(v);
            if let Some((d, _)) = reverse {
                self.fixed(d)
            }
            return Ok(());
        };
        let n = v.len();
        // Short runs share a single sin/cos per gate. Use Walsh for long
        // runs to bound parity summation by O(m + rank * 2^rank).
        // Large arguments can absorb small angles in the sum. Let
        // sin_cos reduce each such argument independently.
        if run.len() <= n.ilog2() as usize
            || run
                .iter()
                .any(|a| (a.scale * params[a.slot]).abs() > std::f64::consts::PI)
        {
            for k in 0..run.len() {
                let a = &run[if reverse.is_some() {
                    run.len() - 1 - k
                } else {
                    k
                }];
                let angle = a.scale * params[a.slot];
                if !angle.is_finite() {
                    return Err("nonfinite angle");
                }
                let (s, c) = angle.sin_cos();
                if let Some((d, g)) = reverse.as_mut() {
                    let mut sum = 0.;
                    pairs(n, *x, |i, j| {
                        let p = parity(i, a.z);
                        sum += p * (v[i] * d[j] - v[j] * d[i]);
                        rotate(v, i, j, -s * p, c);
                        rotate(d, i, j, -s * p, c);
                    });
                    g[a.slot] += a.scale * sum;
                } else {
                    pairs(n, *x, |i, j| rotate(v, i, j, s * parity(i, a.z), c));
                }
            }
        } else {
            let mut alpha = vec![0.; n];
            for a in run {
                alpha[a.z] += a.scale * params[a.slot];
            }
            walsh(&mut alpha);
            if alpha.iter().any(|a| !a.is_finite()) {
                return Err("nonfinite combined angle");
            }
            if let Some((d, g)) = reverse {
                pairs(n, *x, |i, j| {
                    let (s, c) = alpha[i].sin_cos();
                    alpha[i] = v[i] * d[j] - v[j] * d[i];
                    alpha[j] = 0.;
                    rotate(v, i, j, -s, c);
                    rotate(d, i, j, -s, c);
                });
                walsh(&mut alpha);
                for a in run {
                    g[a.slot] += a.scale * alpha[a.z];
                }
            } else {
                pairs(n, *x, |i, j| {
                    let (s, c) = alpha[i].sin_cos();
                    rotate(v, i, j, s, c)
                });
            }
        }
        Ok(())
    }
}
fn walsh(xs: &mut [f64]) {
    let mut k = 1;
    while k < xs.len() {
        for block in xs.chunks_exact_mut(2 * k) {
            let (lo, hi) = block.split_at_mut(k);
            for (a, b) in lo.iter_mut().zip(hi) {
                (*a, *b) = (*a + *b, *a - *b)
            }
        }
        k *= 2;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn large_cancelling_rotations_keep_small_angle() {
        let gates = (0..3)
            .map(|slot| Gate::Rotate {
                string: vec![(0, Pauli::Y)],
                slot,
                scale: 1.,
            })
            .collect::<Vec<_>>();
        let plan = WeightedResponsePlan::new(1, 3, &gates, &[0, 1], &[1., 0., 0., -1.], 3).unwrap();
        let (v, g) = plan.evaluate(&[1e18, 0.4, -1e18]).unwrap();
        assert!((v - 0.4f64.cos()).abs() < 1e-14);
        for x in g {
            assert!((x + 0.4f64.sin()).abs() < 1e-14);
        }
    }

    #[test]
    fn wide_component_uses_two_independent_flips() {
        use Pauli::{X, Y, Z};
        let a = Gate::Rotate {
            string: (0..64).map(|i| (i, if i >= 61 { Y } else { X })).collect(),
            slot: 0,
            scale: 1.,
        };
        let b = Gate::Rotate {
            string: vec![(0, Y), (63, Z)],
            slot: 1,
            scale: -0.8,
        };
        let gates = [a.clone(), b.clone(), a, b];
        let addresses = [0, 1, u64::MAX, u64::MAX ^ 1, 1 << 63];
        let mut matrix = [0.; 25];
        for (i, &a) in addresses.iter().enumerate() {
            matrix[6 * i] = if a & 1 != 0 { -1. } else { 1. };
        }
        // Unreachable address and its cross term must contribute exactly zero.
        matrix[4] = 123.;
        let plan = WeightedResponsePlan::new(64, 2, &gates, &addresses, &matrix, 15).unwrap();
        assert_eq!(plan.components().next().unwrap().len(), 64);
        assert_eq!(plan.local_amplitudes(), 4);
        let refplan = ResponsePlan::new(64, 2, &gates, &[(0, Z)]).unwrap();
        for p in [[0.4, -0.2], [-0.9, 2.1], [0., 1.]] {
            let (v, g) = plan.evaluate(&p).unwrap();
            let (r, h) = refplan.evaluate(&p).unwrap();
            assert!((v - r).abs() < 1e-12);
            for (v, r) in g.iter().zip(h) {
                assert!((v - r).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn connected_sector_rank_boundary() {
        let plan = |n| {
            let gates = (0..n)
                .map(|i| Gate::Rotate {
                    string: vec![(i, Pauli::Y), ((i + 1) % n, Pauli::Z)],
                    slot: 0,
                    scale: 1.,
                })
                .collect::<Vec<_>>();
            WeightedResponsePlan::new(n, 1, &gates, &[0], &[1.], 1)
        };
        assert_eq!(plan(8).unwrap().local_amplitudes(), 256);
        assert!(plan(9).is_err());
    }
    #[test]
    fn joint_response_matches_whole_circuit() {
        use Pauli::{X, Y, Z};
        let rotation = |string: Vec<_>, slot| Gate::Rotate {
            string,
            slot,
            scale: -0.73,
        };
        for suffix in [
            vec![
                rotation(vec![(2, Y), (1, Z)], 0),
                Gate::Swap(1, 4),
                Gate::Cx(2, 3),
                Gate::Cz(0, 1),
                Gate::X(2),
                Gate::Z(4),
                Gate::H(1),
                rotation(vec![(0, Y), (3, X), (4, Z)], 1),
            ],
            (0..8)
                .map(|i| {
                    rotation(
                        if i % 2 == 0 {
                            vec![(0, Y), (1, Y), (4, Y)]
                        } else {
                            vec![(0, X), (1, Y), (4, X)]
                        },
                        i % 2,
                    )
                })
                .collect(),
            vec![rotation(vec![(2, Y), (1, Z)], 0)],
            vec![rotation(vec![(0, Y), (1, Y), (4, Y)], 0)],
            vec![rotation(vec![(4, X), (2, Z), (1, Y)], 0)],
            vec![
                rotation(vec![(0, Y), (1, Y), (4, Y)], 0),
                rotation(vec![(0, X), (1, Y), (4, X), (3, Z)], 1),
                rotation(vec![(0, X), (1, X), (4, Y)], 0),
                rotation(vec![(0, Y), (1, Y), (4, Y)], 1),
            ],
        ] {
            // Noncontiguous factors {0,2,4}, {1,3}; several gates
            // and the joining rotation share a slot across groups.
            let mut gates = vec![
                rotation(vec![(0, Y)], 0),
                Gate::H(1),
                rotation(vec![(0, Z), (2, Y)], 1),
                rotation(vec![(2, Z), (4, Y)], 0),
                rotation(vec![(1, X), (3, Y)], 1),
            ];
            gates.extend(suffix);
            gates.extend([Gate::Cz(0, 3), Gate::Swap(0, 1)]);
            let addresses: Vec<_> = (0..32).rev().collect();
            for (x, z) in [
                (0u64, 1u64),
                (3, 0),
                (11, 3),
                (0, 8),
                (27, 27),
                (4, 16),
                (0, 0),
            ] {
                let mut m = vec![0.; 1024];
                for (j, &b) in addresses.iter().enumerate() {
                    let i = (31 - (x ^ b)) as usize;
                    m[i * 32 + j] = if ((z & b).count_ones() + (x & z).count_ones() / 2) % 2 == 0 {
                        1.
                    } else {
                        -1.
                    };
                }
                let obs: Vec<_> = (0..5)
                    .filter_map(|i| {
                        Some((
                            i,
                            match ((x >> i) & 1, (z >> i) & 1) {
                                (0, 1) => Z,
                                (1, 0) => X,
                                (1, 1) => Y,
                                _ => return None,
                            },
                        ))
                    })
                    .collect();
                let weighted =
                    WeightedResponsePlan::new(5, 2, &gates, &addresses, &m, 528).unwrap();
                assert_eq!(weighted.components().count(), 1);
                assert!(weighted.local_amplitudes() <= 32);
                let sparse = WeightedResponsePlan::new(5, 2, &gates, &addresses, &m, 32).unwrap();
                assert!(sparse.uses_selected_addresses());
                let full = ResponsePlan::new(5, 2, &gates, &obs).unwrap();
                for params in [[0., 1.], [0.9, -0.9], [1.1, -0.45], [-2.4, 2.1]] {
                    let (v, g) = weighted.evaluate(&params).unwrap();
                    let (r, h) = full.evaluate(&params).unwrap();
                    let (se, sg) = sparse.evaluate(&params).unwrap();
                    assert!((se - r).abs() < 1e-12);
                    assert!(sg.iter().zip(&h).all(|(a, b)| (a - b).abs() < 1e-12));
                    assert!((v - r).abs() < 1e-12);
                    for (a, b) in g.iter().zip(h) {
                        assert!((a - b).abs() < 1e-12)
                    }
                }
            }
        }
    }
    #[test]
    fn different_flip_and_three_groups_admitted() {
        let rot = |a, b| Gate::Rotate {
            string: vec![(a, Pauli::Y), (b, Pauli::Z)],
            slot: 0,
            scale: 1.,
        };
        let test = |g: &[Gate]| WeightedResponsePlan::new(5, 1, g, &[0], &[1.], 1);
        let mut gs = vec![rot(0, 1), rot(2, 3), rot(3, 4), rot(1, 2)];
        assert!(test(&gs).is_ok());
        gs.push(rot(0, 4));
        assert!(test(&gs).is_ok());
        assert!(test(&[
            rot(0, 1),
            rot(2, 3),
            Gate::Rotate {
                string: vec![(0, Pauli::Y), (2, Pauli::Z), (4, Pauli::Z)],
                slot: 0,
                scale: 1.
            }
        ])
        .is_ok());
    }
}
