//! Ordered floating-point CDF for a shared diagram of power-of-two weights.
use std::collections::HashMap;

const SPAN: u64 = 1 << 52;
const FRACTION: u64 = SPAN - 1;
// Each entry is one node's two possible advances at a particular ULP spacing.
// Construction declines the compact backend if the diagram needs more entries.
const MAX_TRANSFERS: usize = 1 << 17;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(super) struct Branch {
    // 0 is zero weight, 1 is the base weight. Other IDs index nodes at ID - 2.
    pub(super) node: usize,
    pub(super) shift: u8,
}

impl Branch {
    fn child(self, dag: &SumDag, bit: usize) -> Self {
        let child = dag.nodes[self.node - 2][bit];
        Self {
            node: child.node,
            shift: self.shift + child.shift,
        }
    }
}

#[derive(Debug, Clone)]
pub(super) struct SumDag {
    pub(super) nodes: Vec<[Branch; 2]>,
    pub(super) root: Branch,
}

type Key = (usize, i16);
type Advance = [u64; 2];

// A node's transfer depends only on the difference between the exponents
// of its incoming sum and its smallest possible positive weight. Compact
// diagrams can address the whole useful range directly. Larger diagrams
// retain their sparse, demand-driven cache.
#[derive(Debug, Clone)]
enum Transfers {
    Dense {
        base_exponent: i16,
        bins: usize,
        slots: Vec<Advance>,
    },
    Sparse(HashMap<Key, Advance>),
}

impl Transfers {
    fn new(dag: &SumDag, base_weight: f64) -> Self {
        // Every positive leaf is base_weight times a power of two. Above
        // this last exponent difference even the largest leaf is below
        // half an ULP of the starting sum. Node IDs are in postorder.
        let mut largest_shift = vec![0usize; dag.nodes.len() + 2];
        for (i, children) in dag.nodes.iter().enumerate() {
            largest_shift[i + 2] = children
                .iter()
                .filter(|b| b.node != 0)
                .map(|b| largest_shift[b.node] + usize::from(b.shift))
                .max()
                .unwrap_or(0);
        }
        let bins = f64::MANTISSA_DIGITS as usize + largest_shift.into_iter().max().unwrap_or(0);
        let count = dag.nodes.len().saturating_mul(bins);
        if count > MAX_TRANSFERS {
            return Self::Sparse(HashMap::new());
        }
        Self::Dense {
            base_exponent: (base_weight.to_bits() >> 52) as i16,
            bins,
            slots: vec![[u64::MAX; 2]; count],
        }
    }

    fn get(&self, key: Key) -> Option<Advance> {
        match self {
            Self::Dense {
                base_exponent,
                bins,
                slots,
            } => {
                let delta = key.1 - base_exponent;
                // Every node has at least one positive descendant. When
                // the smallest possible weight spans the bin, traversal
                // must open the block and replay its exponent crossing.
                if delta <= 0 {
                    return Some([SPAN; 2]);
                }
                // Every individual weight is strictly below half an ULP.
                if delta as usize > *bins {
                    return Some([0; 2]);
                }
                let value = slots[(key.0 - 2) * bins + (delta as usize - 1)];
                (value[0] != u64::MAX).then_some(value)
            }
            Self::Sparse(cache) => cache.get(&key).copied(),
        }
    }

    fn insert(&mut self, key: Key, value: Advance) -> Option<()> {
        match self {
            Self::Dense {
                base_exponent,
                bins,
                slots,
            } => {
                let delta = key.1 - *base_exponent;
                slots[(key.0 - 2) * *bins + (delta as usize - 1)] = value;
            }
            Self::Sparse(cache) => {
                if cache.len() >= MAX_TRANSFERS {
                    return None;
                }
                cache.insert(key, value);
            }
        }
        Some(())
    }
}

// A contiguous address range whose positive partial sums stay in one exponent,
// or a single leaf that crosses the exponent boundary.
#[derive(Debug, Clone)]
struct Block {
    prefix: u64,
    branch: Branch,
    start: f64,
    end: f64,
}

#[derive(Debug, Clone)]
pub(super) struct RoundedCdf {
    dag: SumDag,
    base_weight: f64,
    advances: Transfers,
    blocks: Vec<Block>,
}

impl RoundedCdf {
    pub(super) fn new(dag: SumDag, base_weight: f64) -> Option<Self> {
        if !base_weight.is_normal() || base_weight <= 0.0 {
            return None;
        }
        let root = dag.root;
        let advances = Transfers::new(&dag, base_weight);
        let mut cdf = Self {
            dag,
            base_weight,
            advances,
            blocks: Vec::new(),
        };
        let end = cdf.build_blocks(root, 0, 0.0)?;
        (end.is_finite() && end > 0.0).then_some(cdf)
    }

    pub(super) fn into_dag(self) -> SumDag {
        self.dag
    }

    pub(super) fn total(&self) -> f64 {
        self.blocks.last().unwrap().end
    }

    pub(super) fn index(&self, unit_draw: f64) -> u64 {
        let draw = unit_draw * self.total();
        let pos = self.blocks.partition_point(|b| b.end <= draw);
        let Some(block) = self.blocks.get(pos) else {
            // Match grouped dense's last-positive fallback if scaling rounds up.
            let mut branch = self.dag.root;
            let mut prefix = 0;
            while branch.node >= 2 {
                let high = branch.child(&self.dag, 1);
                let bit = usize::from(high.node != 0);
                branch = branch.child(&self.dag, bit);
                prefix = (prefix << 1) | bit as u64;
            }
            return prefix;
        };
        let mut branch = block.branch;
        let mut prefix = block.prefix;
        let mut start = block.start;
        let bin = start.to_bits() & !FRACTION;
        while branch.node >= 2 {
            let low = branch.child(&self.dag, 0);
            let advances = match low.node {
                0 => [0, 0],
                1 => self.leaf_advance(low.shift, bin),
                _ => self.advances.get(key(low, bin)).unwrap(),
            };
            let bits = start.to_bits();
            let low_end = f64::from_bits(bits + advances[(bits & 1) as usize]);
            let bit = usize::from(low_end <= draw);
            if bit == 1 {
                start = low_end;
            }
            branch = branch.child(&self.dag, bit);
            prefix = (prefix << 1) | bit as u64;
        }
        prefix
    }

    fn weight(&self, shift: u8) -> f64 {
        // Weights here are normal; scaling by a power of two is exact.
        self.base_weight * f64::from_bits((1023 + u64::from(shift)) << 52)
    }

    fn leaf_advance(&self, shift: u8, bin: u64) -> Advance {
        let weight = self.weight(shift);
        [0, 1].map(|parity| {
            let origin = bin + parity;
            ((f64::from_bits(origin) + weight).to_bits() - origin).min(SPAN)
        })
    }

    // In one normal binary exponent, translating the incoming sum by any even
    // number of ULPs preserves all ties-to-even. Each subtree therefore has
    // just two possible advances before crossing that exponent's upper edge.
    fn advance(&mut self, branch: Branch, bin: u64) -> Option<Advance> {
        match branch.node {
            0 => return Some([0, 0]),
            1 => return Some(self.leaf_advance(branch.shift, bin)),
            _ => {}
        }
        let key = key(branch, bin);
        if let Some(cached) = self.advances.get(key) {
            return Some(cached);
        }
        let low = self.advance(branch.child(&self.dag, 0), bin)?;
        let combined = if low == [SPAN, SPAN] {
            low
        } else {
            let high = self.advance(branch.child(&self.dag, 1), bin)?;
            [0, 1].map(|p| (low[p] + high[p ^ (low[p] & 1) as usize]).min(SPAN))
        };
        self.advances.insert(key, combined)?;
        Some(combined)
    }

    fn build_blocks(&mut self, branch: Branch, prefix: u64, start: f64) -> Option<f64> {
        if branch.node == 0 {
            return Some(start);
        }
        let end = if branch.node == 1 {
            Some(start + self.weight(branch.shift))
        } else if start == 0.0 {
            None
        } else {
            let bits = start.to_bits();
            let bin = bits & !FRACTION;
            let advance = self.advance(branch, bin)?[(bits & 1) as usize];
            (advance <= FRACTION - (bits & FRACTION)).then(|| f64::from_bits(bits + advance))
        };
        if let Some(end) = end {
            if end > start {
                self.blocks.push(Block {
                    prefix,
                    branch,
                    start,
                    end,
                });
            }
            return Some(end);
        }
        // Only blocks touching zero or a power of two require ordered replay.
        let low = self.build_blocks(branch.child(&self.dag, 0), prefix << 1, start)?;
        self.build_blocks(branch.child(&self.dag, 1), (prefix << 1) | 1, low)
    }
}

// Simultaneously scaling a normal weight and ULP by two leaves its advances
// identical. Share the transfer across both cumulative exponents and shifts.
fn key(branch: Branch, bin: u64) -> Key {
    (branch.node, (bin >> 52) as i16 - i16::from(branch.shift))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn br(node: usize, shift: u8) -> Branch {
        Branch { node, shift }
    }

    fn check_every_boundary(dag: SumDag, base: f64, width: u32) {
        let mut ends = Vec::with_capacity(1 << width);
        let mut total = 0.0;
        let mut last_positive = 0;
        for address in 0..(1 << width) {
            let mut branch = dag.root;
            for bit in (0..width).rev() {
                if branch.node == 0 {
                    break;
                }
                branch = branch.child(&dag, (address >> bit) & 1);
            }
            if branch.node != 0 {
                assert_eq!(branch.node, 1);
                total += base * 2.0f64.powi(i32::from(branch.shift));
                last_positive = address;
            }
            ends.push(total);
        }
        let cdf = RoundedCdf::new(dag, base).unwrap();
        assert_eq!(cdf.total().to_bits(), total.to_bits());
        for &end in &ends {
            let unit = (end / total).to_bits();
            for bits in [unit.saturating_sub(1), unit, unit + 1] {
                let unit = f64::from_bits(bits);
                if unit > 1.0 {
                    continue;
                }
                let pos = ends.partition_point(|&end| end <= unit * total);
                let expected = if pos == ends.len() {
                    last_positive
                } else {
                    pos
                };
                assert_eq!(cdf.index(unit), expected as u64, "unit={unit:e}");
            }
        }
    }

    #[test]
    fn shared_diagrams_match_every_rounded_boundary() {
        let mut nodes = vec![[br(1, 0), br(1, 1)], [br(0, 0), br(1, 0)]];
        let (mut a, mut b) = (2, 3);
        for level in 1..12 {
            let next = nodes.len() + 2;
            nodes.push([br(b, (level % 3) as u8), br(a, 0)]);
            nodes.push([br(a, 0), br(b, (level % 2) as u8)]);
            (a, b) = (next, next + 1);
        }
        check_every_boundary(
            SumDag {
                nodes,
                root: br(a, 2),
            },
            0.3 * 2.0f64.powi(-18),
            12,
        );
    }

    #[test]
    fn half_ulp_ties_include_prefixes_with_rounded_away_weights() {
        // The first positive mass is 1. Its small successors include half ULP
        // ties from both incoming parities, before a second exponent crossing.
        let nodes = vec![
            [br(1, 53), br(1, 0)],
            [br(1, 1), br(1, 0)],
            [br(2, 0), br(3, 0)],
            [br(3, 0), br(2, 0)],
            [br(4, 0), br(5, 0)],
            [br(6, 0), br(0, 0)],
        ];
        check_every_boundary(
            SumDag {
                nodes,
                root: br(7, 0),
            },
            2.0f64.powi(-53),
            4,
        );
    }

    #[test]
    fn dense_and_sparse_caches_match_ordered_replay_at_bin_edges() {
        // Feed a unit, half-ULP ties, then smaller terms from a nested
        // shift on the opposite branch. Both cache layouts see the same
        // leaves, including sums spanning multiple binary exponents.
        let nodes = vec![
            [br(1, 0), br(1, 1)],
            [br(1, 54), br(1, 0)],
            [br(3, 1), br(2, 0)],
            [br(2, 1), br(3, 0)],
            [br(4, 0), br(5, 1)],
        ];
        let base = 2.0f64.powi(-55);
        let mut dag = SumDag {
            nodes,
            root: br(6, 0),
        };
        assert!(matches!(
            Transfers::new(&dag, base),
            Transfers::Dense { .. }
        ));
        check_every_boundary(dag.clone(), base, 3);
        let mut cdf = RoundedCdf::new(dag.clone(), base).unwrap();
        let Transfers::Dense { bins, .. } = cdf.advances else {
            unreachable!()
        };
        // Probe both sides of the direct table too. An incoming prefix can
        // start at either parity, and the non-root node has a shifted edge.
        let branch = br(2, 1);
        for delta in [-1, 0, 1, 52, 53, 54, bins as i16, bins as i16 + 1] {
            let bin = (((base.to_bits() >> 52) as i16 + 1 + delta) as u64) << 52;
            let advances = cdf.advance(branch, bin).unwrap();
            for (parity, step) in advances.into_iter().enumerate() {
                let bits = bin + parity as u64;
                let expected = (f64::from_bits(bits) + 2.0 * base) + 4.0 * base;
                if expected.to_bits() & !FRACTION == bin {
                    assert_eq!(bits + step, expected.to_bits());
                } else {
                    assert!(bits + step >= bin + SPAN);
                }
            }
        }
        // A graph with many distinct nodes retains the bounded sparse cache.
        dag.nodes
            .resize(MAX_TRANSFERS / 54 + 1, [br(1, 0), br(1, 0)]);
        assert!(matches!(Transfers::new(&dag, base), Transfers::Sparse(_)));
        check_every_boundary(dag, base, 3);
    }

    #[test]
    fn one_shared_node_per_bit_covers_all_fifty_three_bit_draws() {
        let mut branch = br(1, 0);
        let mut nodes = Vec::new();
        for _ in 0..53 {
            nodes.push([branch, branch]);
            branch = br(nodes.len() + 1, 0);
        }
        let base = 2.0f64.powi(-53);
        let cdf = RoundedCdf::new(
            SumDag {
                nodes,
                root: branch,
            },
            base,
        )
        .unwrap();
        assert_eq!(cdf.total(), 1.0);
        for rank in [0, 1, 1 << 31, (1 << 48) + 113, (1 << 53) - 2, (1 << 53) - 1] {
            assert_eq!(cdf.index(rank as f64 * base), rank);
        }
        assert_eq!(cdf.into_dag().nodes.len(), 53);
    }
}
