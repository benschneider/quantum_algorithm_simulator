//! A balanced product tree with shared nodes for identical local coordinates.
use super::*;
use std::collections::HashMap;

pub(super) struct Products {
    leaves: usize,
    children: Vec<[u16; 2]>,
}
impl Products {
    pub(super) fn count(&self) -> usize {
        self.children.len()
    }

    pub(super) fn new(factors: &mut [Factor], d: usize, leaves: usize) -> Option<Self> {
        // Require at least a factor of two reduction in multiplications.
        // With two u16 children per node this also bounds the graph's
        // retained indices by the size of the original coordinate lists.
        let cap = (d.saturating_mul(factors.len() - 1) / 2).min((1 << 16) - leaves);
        // d root nodes, at least one node per other internal subtree.
        if factors.len() < 4 || d + factors.len() - 2 > cap {
            return None;
        }
        let mut node = Self {
            leaves,
            children: Vec::new(),
        };
        let mid = factors.len() / 2;
        let mut off = 0;
        let left = node.half(&factors[..mid], &mut off, cap - d)?;
        let right = node.half(&factors[mid..], &mut off, cap - d)?;
        // Contiguous roots in the requested address order.
        node.children
            .extend(left.into_iter().zip(right).map(|(a, b)| [a, b]));
        node.children.shrink_to_fit();
        for f in factors {
            f.indices = Vec::new();
        }
        Some(node)
    }

    fn half(&mut self, fs: &[Factor], off: &mut u16, cap: usize) -> Option<Vec<u16>> {
        if let [f] = fs {
            let result = f.indices.iter().map(|i| *off + *i).collect();
            *off += (f.size + 1) as u16;
            return Some(result);
        }
        let mid = fs.len() / 2;
        let mut left = self.half(&fs[..mid], off, cap)?;
        let right = self.half(&fs[mid..], off, cap)?;
        let mut seen = HashMap::new();
        for (a, b) in left.iter_mut().zip(right) {
            let key = [*a, b];
            let next = self.leaves + self.count();
            let id = *seen.entry(key).or_insert(next as u16);
            if id as usize == next {
                if self.count() >= cap {
                    return None;
                }
                self.children.push(key);
            }
            *a = id;
        }
        Some(left)
    }

    pub(super) fn tile<const N: usize>(
        &self,
        layout: &Layout,
        plan: &WeightedResponsePlan,
        ps: &[&[f64]],
    ) -> Result<[(f64, Vec<f64>); N]> {
        debug_assert_eq!(N, ps.len());
        for p in ps {
            plan.validate(p)?;
        }
        let len = self.leaves + self.count();
        let mut v = vec![[0.; N]; len];
        let mut offset = 0;
        let mut scratch = Scratch::new(plan);
        for f in &plan.factors {
            let slice = &mut v[offset..][..f.size + 1];
            offset += slice.len();
            scratch.prepare(f, ps, slice)?;
        }
        for (k, &[a, b]) in self.children.iter().enumerate() {
            let (a, b) = (a as usize, b as usize);
            v[self.leaves + k] = std::array::from_fn(|t| v[a][t] * v[b][t]);
        }
        let mut dv = vec![[0.; N]; len];
        let start = len - (layout.offsets.len() - 1);
        let energy = layout.contract(plan, &v[start..], &mut dv[start..]);
        for (k, &[a, b]) in self.children.iter().enumerate().rev() {
            let (a, b) = (a as usize, b as usize);
            let seed = dv[self.leaves + k];
            for t in 0..N {
                dv[a][t] += seed[t] * v[b][t];
            }
            for t in 0..N {
                dv[b][t] += seed[t] * v[a][t];
            }
        }
        let mut out = std::array::from_fn(|t| (energy[t], vec![0.; plan.params]));
        offset = 0;
        for f in &plan.factors {
            let end = offset + f.size + 1;
            scratch.reverse(f, ps, &v[offset..end], &dv[offset..end], &mut out)?;
            offset = end;
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn rot(w: usize) -> Gate {
        Gate::Rotate {
            string: vec![(w, Pauli::Y)],
            slot: w % 3,
            scale: 0.7,
        }
    }
    #[test]
    fn graph_matches_tensor_with_shared_slots_and_zero_coordinates() {
        // Eight factors, one two-wire factor and one inactive wire.
        let mut gs = (0..8).map(rot).collect::<Vec<_>>();
        gs.extend([
            Gate::Rotate {
                string: vec![(1, Pauli::Z), (4, Pauli::Y)],
                slot: 0,
                scale: -0.3,
            },
            Gate::Swap(0, 6),
            Gate::Cz(0, 1),
            Gate::Cx(7, 2),
        ]);
        let mut addr = vec![0, 3, 127, 256];
        addr.extend((0..8).map(|i| 1 << i));
        let m = (0..addr.len().pow(2))
            .map(|i| (i as f64).sin())
            .collect::<Vec<_>>();
        let make = |cap| WeightedResponsePlan::new(9, 3, &gs, &addr, &m, cap).unwrap();
        let p = make(128);
        let h = make(1 << 20);
        let count = p.shared_product_count().unwrap();
        assert!(count * 2 <= (p.components().count() - 1) * addr.len());
        assert!(!h.uses_selected_addresses());
        assert!(p.factors.iter().all(|f| f.indices.is_empty()));
        let angles = (0..31)
            .map(|k| [0.6 * k as f64, (k % 4) as f64, -(k as f64)])
            .collect::<Vec<_>>();
        let mut ps = angles.iter().map(|x| x.as_slice()).collect::<Vec<_>>();
        let ys = p.evaluate_batch(&ps).unwrap();
        for (y, x) in ys.iter().zip(&ps) {
            assert_eq!(y, &p.evaluate(x).unwrap());
            let (e, g) = h.evaluate(x).unwrap();
            assert!((y.0 - e).abs() < 1e-12);
            for (a, b) in y.1.iter().zip(g) {
                assert!((a - b).abs() < 1e-12);
            }
        }
        ps[20] = &[0.];
        assert!(p.evaluate_batch(&ps).is_err());
    }
    #[test]
    fn decline_unique_pairs_without_consuming_indices() {
        // Every coordinate is distinct even in each local factor.
        let mut factors = (0..4)
            .map(|_| Factor::new(vec![0, 1], &[&rot(0), &rot(1)], &[0, 1, 2, 3]).unwrap())
            .collect::<Vec<_>>();
        assert!(Products::new(&mut factors, 4, 20).is_none());
        assert!(factors.iter().all(|f| f.indices == [0, 1, 2, 3]));
    }

    #[test]
    fn index_limit_includes_leaves_and_roots() {
        // All-zero duplicated coordinates exercise maximum sharing.
        // 4 leaves of size 2 including sentinel, 2 inner nodes plus d roots.
        for d in [65526, 65527] {
            let mut fs = (0..4)
                .map(|_| Factor::new(vec![0], &[], &vec![0; d]).unwrap())
                .collect::<Vec<_>>();
            let v = Products::new(&mut fs, d, 8);
            if d == 65526 {
                assert_eq!(v.unwrap().count() + 8, 65536)
            } else {
                assert!(v.is_none());
            }
        }
    }
}
