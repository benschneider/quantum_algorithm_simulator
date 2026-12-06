//! Contraction on an explicitly listed observable domain.
use super::*;
mod products;
use products::Products;

pub(super) struct Layout {
    products: Option<Products>,
    // Lower triangle with transposed entries merged.
    offsets: Vec<usize>,
    columns: Vec<u32>,
}

impl WeightedResponsePlan {
    /// Number of multiplications in the shared product tree, if used
    /// for local amplitude products on selected addresses.
    pub fn shared_product_count(&self) -> Option<usize> {
        self.selected
            .as_ref()?
            .products
            .as_ref()
            .map(Products::count)
    }

    pub(super) fn selected(
        n: usize,
        params: usize,
        body: &[&Gate],
        tail: &[&Gate],
        addresses: &[u64],
        matrix: Matrix<'_>,
        cap: usize,
    ) -> Result<Self> {
        let d = addresses.len();
        let moved: Vec<_> = addresses.iter().map(|&a| undo(a, tail)).collect();
        let mut reachable = vec![true; d];
        let mut factors = Vec::new();
        for (ws, gs) in groups(n, body)? {
            let mask = ws.iter().fold(0u64, |m, w| m | (1 << w));
            let local: Vec<_> = moved.iter().map(|(a, _)| a & mask).collect();
            let f = Factor::new(ws, &gs, &local)?;
            for (r, &i) in reachable.iter_mut().zip(&f.indices) {
                *r &= usize::from(i) != f.size;
            }
            factors.push(f);
        }
        let (mut offsets, mut columns, mut coeff) = (vec![0], Vec::new(), Vec::new());
        matrix.visit(d, |i, j, v| {
            if reachable[i] && reachable[j] {
                if coeff.len() >= cap {
                    return Err(LIMIT);
                }
                if offsets.len() <= i {
                    offsets.resize(i + 1, coeff.len());
                }
                columns.push(j as u32);
                coeff.push(v * moved[i].1 * moved[j].1);
            }
            Ok(())
        })?;
        offsets.resize(d + 1, coeff.len());
        coeff.shrink_to_fit();
        columns.shrink_to_fit();
        // Packed amplitudes, adjoints and local states. Target the
        // same 8 MiB payload as the tensor path, excluding results.
        let local: usize = factors.iter().map(|f| f.size + 1).sum();
        let products = Products::new(&mut factors, d, local);
        let frame = products
            .as_ref()
            .map_or(2 * d + 2 * local + factors.len() + 1, |v| {
                2 * (local + v.count())
            });
        let batch_size = ((1 << 20) / frame).clamp(1, 16);
        Ok(Self {
            factors,
            params,
            coeff,
            selected: Some(Layout {
                products,
                offsets,
                columns,
            }),
            split: 0,
            batch_size,
        })
    }
}

impl Layout {
    pub(super) fn evaluate(
        &self,
        plan: &WeightedResponsePlan,
        params: &[f64],
    ) -> Result<(f64, Vec<f64>)> {
        if let Some(products) = &self.products {
            let [out] = products.tile::<1>(self, plan, &[params])?;
            return Ok(out);
        }
        plan.validate(params)?;
        let d = self.offsets.len() - 1;
        let states = plan
            .factors
            .iter()
            .map(|f| f.state(params))
            .collect::<Result<Vec<_>>>()?;
        let mut v = vec![1.; d];
        for (state, f) in states.iter().zip(&plan.factors) {
            for (a, &i) in v.iter_mut().zip(&f.indices) {
                *a *= state[i as usize];
            }
        }
        // E = sum c_ij v_i v_j. Both endpoint derivatives contribute,
        // including for the diagonal and when one amplitude is zero.
        let mut adj = vec![0.; d];
        let [energy] = self.contract(plan, v.as_chunks::<1>().0, adj.as_chunks_mut::<1>().0);
        let mut ds: Vec<_> = states.iter().map(|s| vec![0.; s.len()]).collect();
        let mut prefix = vec![1.; states.len() + 1];
        for (i, &w) in adj.iter().enumerate() {
            if w == 0. {
                continue;
            }
            for (k, state) in states.iter().enumerate() {
                prefix[k + 1] = prefix[k] * state[plan.factors[k].indices[i] as usize];
            }
            let mut suffix = w;
            for k in (0..states.len()).rev() {
                let j = plan.factors[k].indices[i] as usize;
                ds[k][j] += prefix[k] * suffix;
                suffix *= states[k][j];
            }
        }
        let mut g = vec![0.; params.len()];
        for ((f, mut s), mut d) in plan.factors.iter().zip(states).zip(ds) {
            f.reverse(&mut s, &mut d, params, &mut g)?;
        }
        Ok((energy, g))
    }
    fn contract<const N: usize>(
        &self,
        plan: &WeightedResponsePlan,
        v: &[[f64; N]],
        adj: &mut [[f64; N]],
    ) -> [f64; N] {
        let mut energy = [0.; N];
        for (i, row) in self.offsets.windows(2).enumerate() {
            let mut dot = [0.; N];
            let a = &v[i];
            for k in row[0]..row[1] {
                let j = self.columns[k] as usize;
                let c = plan.coeff[k];
                let b = &v[j];
                let w = &mut adj[j];
                for t in 0..N {
                    dot[t] += c * b[t];
                    w[t] += c * a[t];
                }
            }
            for t in 0..N {
                adj[i][t] += dot[t];
                energy[t] += a[t] * dot[t];
            }
        }
        energy
    }
    pub(super) fn batch(
        &self,
        plan: &WeightedResponsePlan,
        mut params: &[&[f64]],
    ) -> Result<Vec<(f64, Vec<f64>)>> {
        let mut out = Vec::with_capacity(params.len());
        while !params.is_empty() {
            let max = params.len().min(plan.batch_size);
            let width = 1usize << max.ilog2();
            let (p, r) = params.split_at(width);
            params = r;
            match width {
                16 => out.extend(self.tile::<16>(plan, p)?),
                8 => out.extend(self.tile::<8>(plan, p)?),
                4 => out.extend(self.tile::<4>(plan, p)?),
                2 => out.extend(self.tile::<2>(plan, p)?),
                1 => out.push(plan.evaluate(p[0])?),
                _ => unreachable!("tile size is at most sixteen"),
            };
        }
        Ok(out)
    }
    // Pack independent trials into adjacent lanes. A coefficient and
    // its column index are loaded once per tile. Each lane preserves
    // the single-frame summation order, including diagonal terms.
    fn tile<const N: usize>(
        &self,
        plan: &WeightedResponsePlan,
        ps: &[&[f64]],
    ) -> Result<[(f64, Vec<f64>); N]> {
        if let Some(products) = &self.products {
            return products.tile(self, plan, ps);
        }
        debug_assert_eq!(N, ps.len());
        for p in ps {
            plan.validate(p)?;
        }
        let d = self.offsets.len() - 1;
        let mut v = vec![[1.; N]; d];
        let mut local = Vec::with_capacity(plan.factors.len());
        let mut scratch = Scratch::new(plan);
        for f in &plan.factors {
            let mut state = vec![[0.; N]; f.size + 1];
            scratch.prepare(f, ps, &mut state)?;
            for (a, &i) in v.iter_mut().zip(&f.indices) {
                let b = &state[i as usize];
                for t in 0..N {
                    a[t] *= b[t];
                }
            }
            local.push(state);
        }
        let mut adj = vec![[0.; N]; d];
        let energy = self.contract(plan, &v, &mut adj);
        let mut ds: Vec<_> = local.iter().map(|s| vec![[0.; N]; s.len()]).collect();
        let mut prefix = vec![[1.; N]; local.len() + 1];
        for (i, &w) in adj.iter().enumerate() {
            if w.iter().all(|&x| x == 0.) {
                continue;
            }
            for (k, s) in local.iter().enumerate() {
                let a = &s[plan.factors[k].indices[i] as usize];
                for t in 0..N {
                    prefix[k + 1][t] = prefix[k][t] * a[t];
                }
            }
            let mut suffix = w;
            for k in (0..local.len()).rev() {
                let j = plan.factors[k].indices[i] as usize;
                let (a, b) = (&local[k][j], &mut ds[k][j]);
                for t in 0..N {
                    b[t] += prefix[k][t] * suffix[t];
                    suffix[t] *= a[t];
                }
            }
        }
        let mut out = std::array::from_fn(|t| (energy[t], vec![0.; plan.params]));
        for ((f, st), ds) in plan.factors.iter().zip(local).zip(ds) {
            scratch.reverse(f, ps, &st, &ds, &mut out)?;
        }
        Ok(out)
    }
}

// Gate evolution is per trial. Only the products and contraction
// use adjacent lanes. Reuse the same two local buffers for both layouts.
struct Scratch {
    state: Vec<f64>,
    delta: Vec<f64>,
}
impl Scratch {
    fn new(plan: &WeightedResponsePlan) -> Self {
        let n = plan.factors.iter().map(|f| f.size + 1).max().unwrap();
        Self {
            state: vec![0.; n],
            delta: vec![0.; n],
        }
    }
    fn prepare<const N: usize>(
        &mut self,
        f: &Factor,
        ps: &[&[f64]],
        v: &mut [[f64; N]],
    ) -> Result<()> {
        for (t, p) in ps.iter().enumerate() {
            f.prepare(p, &mut self.state)?;
            for (dst, &x) in v.iter_mut().zip(&self.state) {
                dst[t] = x;
            }
        }
        Ok(())
    }
    fn reverse<const N: usize>(
        &mut self,
        f: &Factor,
        ps: &[&[f64]],
        v: &[[f64; N]],
        dv: &[[f64; N]],
        out: &mut [(f64, Vec<f64>); N],
    ) -> Result<()> {
        for t in 0..N {
            for (a, b) in self.state.iter_mut().zip(v) {
                *a = b[t];
            }
            for (a, b) in self.delta.iter_mut().zip(dv) {
                *a = b[t];
            }
            f.reverse(&mut self.state, &mut self.delta, ps[t], &mut out[t].1)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn lanes_preserve_order_and_match_individual_derivatives() {
        use Pauli::{Y, Z};
        let r = |string, slot| Gate::Rotate {
            string,
            slot,
            scale: -0.8,
        };
        let gates = [
            r(vec![(0, Y)], 0),
            r(vec![(0, Z), (2, Y)], 1),
            r(vec![(1, Y)], 0),
            r(vec![(3, Y)], 1),
            Gate::Cz(0, 1),
            Gate::Swap(2, 3),
        ];
        let addresses = [0, 1, 15, 3, 16];
        // Include cross terms, diagonals, an unreachable coordinate and a zero row.
        let mut m = [0.; 25];
        m[0] = 0.3;
        m[1] = 2.;
        m[5] = -1.;
        m[7] = -2.1;
        m[12] = 0.7;
        m[21] = 1.;
        let mut plan = WeightedResponsePlan::new(5, 2, &gates, &addresses, &m, 4).unwrap();
        assert!(plan.uses_selected_addresses());
        let reference = WeightedResponsePlan::new(5, 2, &gates, &addresses, &m, 4096).unwrap();
        assert!(!reference.uses_selected_addresses());
        let inputs = (0..67)
            .map(|k| [0.1 * k as f64, 0.2 * (k % 9) as f64])
            .collect::<Vec<_>>();
        let mut ps = inputs.iter().map(|x| x.as_slice()).collect::<Vec<_>>();
        let expected = ps
            .iter()
            .map(|x| plan.evaluate(x).unwrap())
            .collect::<Vec<_>>();
        for ((e, g), p) in expected.iter().zip(&ps) {
            let (v, h) = reference.evaluate(p).unwrap();
            assert!((e - v).abs() < 1e-14);
            assert!(g.iter().zip(h).all(|(a, b)| (a - b).abs() < 1e-14));
        }
        for cap in [1, 3, 15, 16] {
            plan.batch_size = cap;
            for n in [0, 1, 2, 3, 4, 7, 8, 15, 16, 31, 32, 33, 67] {
                assert_eq!(plan.evaluate_batch(&ps[..n]).unwrap(), expected[..n]);
            }
        }
        ps[51] = &[1., f64::INFINITY];
        assert!(plan.evaluate_batch(&ps).is_err());
        ps[51] = &[0.];
        assert!(plan.evaluate_batch(&ps).is_err());
    }

    #[test]
    fn omit_only_structurally_unreachable_terms() {
        // |00> and |11> form the flip sector. The extra matrix
        // entries at |01> are unreachable for every angle.
        let gs = [Gate::Rotate {
            string: vec![(0, Pauli::Y), (1, Pauli::X)],
            slot: 0,
            scale: 1.,
        }];
        let m = [0., 1., 7., 1., 0., 8., 7., 8., 9.];
        let p = WeightedResponsePlan::new(2, 1, &gs, &[0, 3, 1], &m, 1).unwrap();
        assert_eq!(p.coefficients(), 1);
        for theta in [0., 0.7, -2.] {
            let (v, g) = p.evaluate(&[theta]).unwrap();
            assert!((v - theta.sin()).abs() < 1e-14);
            assert!((g[0] - theta.cos()).abs() < 1e-14);
        }
    }
    #[test]
    fn zero_amplitude_can_have_a_derivative() {
        let gs = (0..64)
            .map(|w| Gate::Rotate {
                string: vec![(w, Pauli::Y)],
                slot: w,
                scale: 1.,
            })
            .collect::<Vec<_>>();
        // The final address forces a 3^64 density table. The observable's
        // only term couples zero and the high bit, with unequal matrix halves.
        let m = [0., 3., 0., -1., 0., 0., 0., 0., 0.];
        let addrs = [0, 1 << 63, u64::MAX];
        let plan = WeightedResponsePlan::new(64, 64, &gs, &addrs, &m, 1).unwrap();
        assert_eq!(plan.coefficients(), 1);
        assert!(plan.uses_selected_addresses());
        let (v, g) = plan.evaluate(&[0.; 64]).unwrap();
        assert_eq!(v, 0.);
        assert_eq!(g[63], 1.);
        assert!(g[..63].iter().all(|a| *a == 0.));
        assert!(WeightedResponsePlan::new(64, 64, &gs, &addrs, &m, 0).is_err());
        let ps = [0.1; 64];
        let p = plan.evaluate(&ps).unwrap();
        assert!(plan
            .evaluate_batch(&[ps.as_slice(); 33])
            .unwrap()
            .iter()
            .all(|x| *x == p));
        assert!(plan.evaluate(&[f64::NAN; 64]).is_err());
    }
}
