//! Sum complete slices of a Hermitian environment against the two-observable detector.
mod packed;

use super::{cache, heap_bytes as allocation, Meter, Order, Tensor};
use num_complex::Complex64;
use packed::{Conjugation, Packed, Symmetry};

// Loop locals and allocator bookkeeping. Tree traversal itself uses an explicit tape.
const EXECUTION_RESERVE: u64 = 64 << 10;
const NO_TAG: u16 = u16::MAX;

fn reserve(meter: &mut Meter, live: &mut u64, n: u64) -> Option<()> {
    *live = live.checked_add(n)?;
    meter.space(*live)
}

fn entries(bits: usize) -> Option<usize> {
    // Address maps use u32 even on 64-bit targets.
    Some(1u32.checked_shl(u32::try_from(bits).ok()?)? as usize)
}

struct Join {
    left: usize,
    right: usize,
    left_rows: Vec<u32>,
    left_inner: Vec<u32>,
    right_inner: Vec<u32>,
    right_cols: Vec<u32>,
    rows: Symmetry,
    cols: Symmetry,
    inner: Symmetry,
}

struct Node {
    join: Option<Join>,
    symmetry: Symmetry,
    dep: u16,
    entries: usize,
    tape_len: usize,
}

enum Payload {
    Environment(Packed),
    Detector(Vec<Complex64>, Vec<u8>),
}

struct Source {
    data: Payload,
    columns: u32,
    // Uncut coordinates and the high bits supplied by the slice combine with OR.
    free: Vec<u32>,
    fixed: [u32; 12],
    sites: usize,
}

impl Source {
    fn fixed_address(&self, mut word: u16) -> u32 {
        let mut address = 0;
        while word != 0 {
            address |= self.fixed[word.trailing_zeros() as usize];
            word &= word - 1;
        }
        address
    }

    fn slice(&self, node: &Node, word: u16, meter: &mut Meter) -> Option<Packed> {
        let Payload::Environment(base) = &self.data else {
            return None;
        };
        let sz = node.entries;
        // One source probe, one address gather and at most one packed store per entry.
        meter.charge((4 * sz + sz.div_ceil(64) + word.count_ones() as usize) as u64)?;
        let mut out = Packed::zeros(sz, self.columns, node.symmetry.at(word));
        let fixed = self.fixed_address(word);
        for (i, &raw) in self.free.iter().enumerate() {
            if let Some(z) = base.get(fixed | raw) {
                out.set(i as u32, z);
            }
        }
        Some(out)
    }
}

// Build a gather map by adding one retained bit at a time. Both the map and
// its construction are charged before allocation, including temporary maps.
fn offsets(
    axes: &[usize],
    picked: &[usize],
    meter: &mut Meter,
    live: &mut u64,
) -> Option<Vec<u32>> {
    let n = entries(picked.len())?;
    reserve(meter, live, allocation::<u32>(n))?;
    meter.charge((3 * n + 4 * axes.len() * picked.len()) as u64)?;
    let mut out = vec![0; n];
    for (i, axis) in picked.iter().rev().enumerate() {
        let pos = axes.iter().position(|e| e == axis)?;
        let bit = 1u32.checked_shl((axes.len() - 1 - pos) as u32)?;
        for j in 0..1 << i {
            out[j + (1 << i)] = out[j] | bit;
        }
    }
    Some(out)
}

struct Plan {
    sources: Vec<Source>,
    nodes: Vec<Node>,
    fixed: u64,
}

impl Plan {
    fn prepare(sources: Vec<Tensor>, order: &Order, meter: &mut Meter) -> Option<Self> {
        let count = sources.len();
        if !(2..=super::MAX_SOURCES).contains(&count)
            || order.joins.len() != count - 1
            || order.cuts.len() > 12
        {
            return None;
        }
        let cuts = &order.cuts;
        if cuts
            .iter()
            .enumerate()
            .any(|(i, e)| e % 2 != 0 || cuts[..i].contains(e))
        {
            return None;
        }
        let total = 2 * count - 1;
        let input_headers = allocation::<Tensor>(sources.capacity());
        let axes_headers = allocation::<Vec<usize>>(total);
        let order_bytes = allocation::<usize>(order.cuts.capacity())
            + allocation::<(usize, usize)>(order.joins.capacity());
        let mut live = EXECUTION_RESERVE
            + input_headers
            + order_bytes
            + sources.iter().map(Tensor::heap_bytes).sum::<u64>();
        reserve(
            meter,
            &mut live,
            allocation::<Node>(total) + allocation::<Source>(count) + axes_headers,
        )?;
        let mut nodes = Vec::with_capacity(total);
        let mut leaves = Vec::with_capacity(count);
        let mut shapes = Vec::with_capacity(total);

        for (id, tensor) in sources.into_iter().enumerate() {
            let raw_bytes = tensor.heap_bytes();
            let sites = tensor.axes.len();
            let raw_entries = entries(2 * sites)?;
            if tensor.values.len() != raw_entries || tensor.support.len() != raw_entries {
                return None;
            }
            // Physical operations have at most four charge legs. Keep raw axis
            // scratch on the stack so its lifetime and cost are explicit.
            if sites > 4 {
                return None;
            }
            let mut binary = [0usize; 8];
            let mut fixed = [0u32; 12];
            let mut dep = 0u16;
            reserve(meter, &mut live, allocation::<usize>(2 * sites))?;
            let mut axes = Vec::with_capacity(2 * sites);
            for (i, &axis) in tensor.axes.iter().enumerate() {
                let high = axis.checked_mul(2)?;
                let low = high.checked_add(1)?;
                binary[2 * i] = high;
                binary[2 * i + 1] = low;
                if let Some(j) = cuts.iter().position(|&cut| cut == high) {
                    fixed[j] |= 1 << (2 * (sites - 1 - i) + 1);
                    dep |= 1 << j;
                } else {
                    axes.push(high);
                }
                axes.push(low);
            }
            let len = entries(axes.len())?;
            let symmetry = Symmetry::new(&axes, cuts)?;
            let mut middle = axes.len() / 2;
            if middle > 0 && axes[middle] % 2 != 0 && axes[middle - 1] + 1 == axes[middle] {
                middle -= 1;
            }
            let columns = entries(axes.len() - middle)? as u32;
            let free = if dep != 0 || id + 1 == count {
                offsets(&binary[..2 * sites], &axes, meter, &mut live)?
            } else {
                Vec::new()
            };
            let data = if id + 1 == count {
                live -= allocation::<usize>(tensor.axes.capacity());
                Payload::Detector(tensor.values, tensor.support)
            } else {
                reserve(meter, &mut live, Packed::bytes(raw_entries))?;
                meter.charge(8 * raw_entries as u64)?;
                let carry = (0..sites).fold(0, |bits, i| bits | (1 << (2 * i)));
                let width = entries(2 * (sites / 2))? as u32;
                let mut base = Packed::zeros(raw_entries, width, Conjugation { carry, flip: 0 });
                for (i, (&z, &present)) in tensor.values.iter().zip(&tensor.support).enumerate() {
                    if present != 0 {
                        base.set(i as u32, z);
                    }
                }
                live -= raw_bytes;
                Payload::Environment(base)
            };
            leaves.push(Source {
                data,
                columns,
                free,
                fixed,
                sites,
            });
            nodes.push(Node {
                join: None,
                symmetry,
                dep,
                entries: len,
                tape_len: 2,
            });
            shapes.push(axes);
        }
        live -= input_headers;

        for &(a, b) in &order.joins {
            let index = nodes.len();
            if a >= index || b >= index || a == b {
                return None;
            }
            let lhs = std::mem::take(&mut shapes[a]);
            let rhs = std::mem::take(&mut shapes[b]);
            let scratch = 2 * allocation::<usize>(lhs.len()) + allocation::<usize>(rhs.len());
            reserve(meter, &mut live, scratch)?;
            meter.charge((250 + (lhs.len() + rhs.len() + 1) * 220) as u64)?;
            let mut row = Vec::with_capacity(lhs.len());
            let mut shared = Vec::with_capacity(lhs.len());
            let mut col = Vec::with_capacity(rhs.len());
            for &e in &lhs {
                if rhs.contains(&e) {
                    shared.push(e)
                } else {
                    row.push(e)
                }
            }
            col.extend(rhs.iter().copied().filter(|e| !lhs.contains(e)));
            let items = entries(row.len() + col.len())?;
            // Any intermediate with a value alone larger than the cap is
            // impossible, irrespective of the cache policy or sparse mask.
            if Packed::bytes(items) > meter.cap {
                return None;
            }
            reserve(meter, &mut live, allocation::<usize>(row.len() + col.len()))?;
            let mut shape = Vec::with_capacity(row.len() + col.len());
            shape.extend_from_slice(&row);
            shape.extend_from_slice(&col);
            let join = Join {
                left: a,
                right: b,
                left_rows: offsets(&lhs, &row, meter, &mut live)?,
                left_inner: offsets(&lhs, &shared, meter, &mut live)?,
                right_inner: offsets(&rhs, &shared, meter, &mut live)?,
                right_cols: offsets(&rhs, &col, meter, &mut live)?,
                rows: Symmetry::new(&row, cuts)?,
                cols: Symmetry::new(&col, cuts)?,
                inner: Symmetry::new(&shared, cuts)?,
            };
            let symmetry = Symmetry::new(&shape, cuts)?;
            let tape_len = nodes[a]
                .tape_len
                .checked_add(nodes[b].tape_len)?
                .checked_add(2)?;
            if tape_len > 2 * total {
                return None;
            }
            nodes.push(Node {
                join: Some(join),
                symmetry,
                dep: nodes[a].dep | nodes[b].dep,
                entries: items,
                tape_len,
            });
            shapes.push(shape);
            live -=
                scratch + allocation::<usize>(lhs.capacity()) + allocation::<usize>(rhs.capacity());
        }
        live -= axes_headers
            + shapes
                .iter()
                .map(|shape| allocation::<usize>(shape.capacity()))
                .sum::<u64>();
        let terminal = nodes.last()?.join.as_ref()?;
        if terminal.right != count - 1 || nodes.last()?.entries != 1 {
            return None;
        }
        Some(Self {
            sources: leaves,
            nodes,
            fixed: live - order_bytes,
        })
    }

    fn frames(&self) -> Vec<cache::Frame> {
        self.nodes
            .iter()
            .enumerate()
            .map(|(id, node)| {
                let value = Packed::bytes(node.entries);
                if let Some(join) = &node.join {
                    let m = join.left_rows.len();
                    let n = join.right_cols.len();
                    let k = join.left_inner.len();
                    cache::Frame {
                        value,
                        temp: packed::scratch_bytes(m, n),
                        ops: (m as u64).saturating_mul(n as u64).saturating_mul(k as u64) / 2
                            + 2 * (m as u64 + n as u64) * k as u64
                            + m as u64 * n as u64
                            + 250,
                        left: join.left,
                        right: join.right,
                        dep: node.dep,
                    }
                } else {
                    // An unsliced source already lives in packed form in the plan.
                    let direct = node.dep == 0 && id + 1 < self.sources.len();
                    cache::Frame {
                        value: if direct { 0 } else { value },
                        temp: 0,
                        ops: if direct {
                            6
                        } else {
                            (node.entries as u64) * 5 + 32
                        },
                        left: 0,
                        right: 0,
                        dep: node.dep,
                    }
                }
            })
            .collect()
    }

    fn value<'a>(&'a self, slots: &'a [Option<Packed>], id: usize) -> Option<&'a Packed> {
        if self.nodes[id].dep == 0 && id < self.sources.len() {
            if let Payload::Environment(ref base) = self.sources[id].data {
                return Some(base);
            }
        }
        slots[id].as_ref()
    }

    fn dot(&self, environment: &Packed, word: u16, meter: &mut Meter) -> Option<Complex64> {
        let root = self.nodes.last()?.join.as_ref()?;
        let source = self.sources.last()?;
        let Payload::Detector(weights, support) = &source.data else {
            return None;
        };
        meter.charge((24 + root.left_inner.len() * (12 + 5 * source.sites)) as u64)?;
        let fixed = source.fixed_address(word);
        let mut sum = Complex64::default();
        for (&a, &b) in root.left_inner.iter().zip(&root.right_inner) {
            let address = (fixed | source.free[b as usize]) as usize;
            if support[address] != 0 {
                if let Some(value) = environment.get(a) {
                    sum += value * weights[address];
                }
            }
        }
        Some(sum)
    }
}

#[derive(Clone, Copy)]
enum Action {
    Enter(usize, usize),
    Finish(usize),
}

fn tape(
    nodes: &[Node],
    root: usize,
    reverse: &[bool],
    meter: &mut Meter,
    fixed: u64,
) -> Option<Vec<Action>> {
    // At most one sibling plus an exit instruction is pending per level.
    meter.space(fixed + allocation::<(usize, bool)>(2 * nodes.len()))?;
    meter.charge(10 * nodes.len() as u64)?;
    let mut instructions = Vec::with_capacity(nodes[root].tape_len);
    let mut stack = Vec::with_capacity(2 * nodes.len());
    stack.push((root, false));
    while let Some((id, finish)) = stack.pop() {
        if finish {
            instructions.push(Action::Finish(id));
        } else {
            let next = instructions.len() + nodes[id].tape_len;
            instructions.push(Action::Enter(id, next));
            stack.push((id, true));
            if let Some(join) = &nodes[id].join {
                let (first, second) = if reverse[id] {
                    (join.right, join.left)
                } else {
                    (join.left, join.right)
                };
                stack.push((second, false));
                stack.push((first, false));
            }
        }
    }
    Some(instructions)
}

pub(super) fn execute(
    sources: Vec<Tensor>,
    order: Order,
    meter: &mut Meter,
) -> Option<([f64; 2], usize)> {
    let cuts = order.cuts.len();
    let plan = Plan::prepare(sources, &order, meter)?;
    drop(order);
    let nodes = &plan.nodes;
    let total = nodes.len();
    let root = nodes.last()?.join.as_ref()?.left;
    let fixed = plan.fixed
        + allocation::<cache::Frame>(total)
        + allocation::<Option<Packed>>(total)
        + allocation::<u16>(total)
        + allocation::<Action>(nodes[root].tape_len);
    meter.space(fixed)?;
    meter.charge(36 * total as u64)?;
    let frames = plan.frames();
    let policy = cache::select(&frames, plan.sources.len(), cuts, fixed, meter)?;
    drop(frames);
    meter.space(policy.peak)?;
    let live = fixed - allocation::<cache::Frame>(total)
        + allocation::<bool>(policy.keep.capacity())
        + allocation::<bool>(policy.reverse.capacity())
        + allocation::<usize>(policy.order.capacity());
    let instructions = tape(nodes, root, &policy.reverse, meter, live)?;
    let mut slots: Vec<Option<Packed>> = (0..total).map(|_| None).collect();
    let mut tags = vec![NO_TAG; total];
    let mut sum = Complex64::default();
    let mut correction = Complex64::default();
    let slices = entries(cuts)?;
    for slice in 0..slices {
        let gray = slice ^ (slice >> 1);
        let word = policy
            .order
            .iter()
            .enumerate()
            .fold(0u16, |word, (j, &cut)| {
                word | (((gray >> j) & 1) as u16) << cut
            });
        meter.charge(2 * cuts as u64)?;
        let mut pc = 0;
        while let Some(&action) = instructions.get(pc) {
            pc += 1;
            match action {
                Action::Enter(id, next) => {
                    meter.charge(6)?;
                    if policy.keep[id] {
                        if tags[id] == word & nodes[id].dep {
                            meter.charge(3)?;
                            pc = next;
                        } else {
                            slots[id] = None;
                            tags[id] = NO_TAG;
                        }
                    }
                }
                Action::Finish(id) => {
                    let node = &nodes[id];
                    if let Some(join) = &node.join {
                        let left = plan.value(&slots, join.left)?;
                        let right = plan.value(&slots, join.right)?;
                        let value =
                            packed::multiply(left, right, join, node.symmetry, word, meter)?;
                        slots[id] = Some(value);
                        for child in [join.left, join.right] {
                            if !policy.keep[child] {
                                slots[child] = None;
                            }
                        }
                    } else if node.dep != 0 {
                        slots[id] = Some(plan.sources[id].slice(node, word, meter)?);
                    }
                    if policy.keep[id] {
                        meter.charge(3)?;
                        tags[id] = word & node.dep;
                    }
                }
            }
        }
        let term = plan.dot(plan.value(&slots, root)?, word, meter)? - correction;
        let next = sum + term;
        correction = (next - sum) - term;
        sum = next;
        if !policy.keep[root] {
            slots[root] = None;
        }
    }
    Some(([(1. - sum.re) * 0.5, (1. - sum.im) * 0.5], slices))
}

#[cfg(test)]
mod tests {
    use super::*;

    // Matrix units swap under adjoint. A pair of independently chosen
    // sparse Hermitian factors exercises both fixed addresses and pairs.
    fn factor(axes: [usize; 2], seed: usize, detector: bool) -> Tensor {
        let mut values = Vec::new();
        let mut support = Vec::new();
        for i in 0usize..16 {
            let partner = i ^ ((i >> 1) & 0b0101);
            let key = if detector { i } else { i.min(partner) };
            let present = (key + seed) % 4 != 1;
            let re = ((key + 3 * seed) % 13) as f64 / 32.;
            let im = ((2 * key + seed) % 7) as f64 / 32.;
            let value = if detector || i < partner {
                Complex64::new(re, im)
            } else if i == partner {
                Complex64::new(re, 0.)
            } else {
                Complex64::new(re, -im)
            };
            support.push(u8::from(present));
            values.push(if present { value } else { Complex64::default() });
        }
        Tensor {
            axes: axes.to_vec(),
            values,
            support,
        }
    }

    fn tensors() -> Vec<Tensor> {
        vec![
            factor([0, 1], 3, false),
            factor([1, 2], 7, false),
            factor([0, 2], 1, true),
        ]
    }

    #[test]
    fn sliced_hermitian_products_match_direct_complex_sums() {
        let data = tensors();
        let mut expected = Complex64::default();
        for i in 0..4 {
            for j in 0..4 {
                for k in 0..4 {
                    expected += data[0].values[4 * i + j]
                        * data[1].values[4 * j + k]
                        * data[2].values[4 * i + k];
                }
            }
        }
        for cuts in [vec![], vec![0], vec![2], vec![4], vec![0, 2, 4]] {
            let count = 1 << cuts.len();
            let order = Order {
                joins: vec![(0, 1), (3, 2)],
                cuts,
            };
            let mut meter = Meter::new(2 << 20, 1_000_000);
            let (p, slices) = execute(tensors(), order, &mut meter).unwrap();
            assert_eq!(slices, count);
            assert!((p[0] - (1. - expected.re) / 2.).abs() < 1e-14);
            assert!((p[1] - (1. - expected.im) / 2.).abs() < 1e-14);
        }
    }

    #[test]
    fn partial_slice_sum_is_never_published() {
        let order = || Order {
            joins: vec![(0, 1), (3, 2)],
            cuts: vec![0, 2, 4],
        };
        let mut full = Meter::new(2 << 20, 1_000_000);
        assert_eq!(execute(tensors(), order(), &mut full).unwrap().1, 8);
        let mut short = Meter::new(2 << 20, full.used - 1);
        assert!(execute(tensors(), order(), &mut short).is_none());
        assert!(short.used <= short.limit);
        let mut small = Meter::new(1024, 1_000_000);
        assert!(execute(tensors(), order(), &mut small).is_none());
        assert!(small.peak <= small.cap);
    }
}
