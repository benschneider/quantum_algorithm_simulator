//! Factor commuting local projections of measured Paulis on the flip span.
use super::{BTreeMap, Bits, Frame, JointParityPlan, OutputMap, ResponsePlan, SharedFrame};

type Op = (Bits, Bits, usize);
fn high(x: Bits, z: Bits) -> Option<(bool, usize)> {
    x.high()
        .map(|i| (true, i))
        .or_else(|| z.high().map(|i| (false, i)))
}

struct Block {
    labels: Vec<Op>,
    masks: Vec<Vec<u64>>,
    angles: Vec<(usize, f64)>,
}

// Reduce local XZ products against commuting Hermitian pivots. The
// leftover scalar contributes to the physical output sign. A local
// anticommutation means these projections cannot be sampled jointly.
fn reduce(ops: &[Op], axes: Bits, phases: &mut [usize], limit: usize) -> Option<Block> {
    let mut labels: Vec<Op> = vec![];
    let mut masks: Vec<Vec<u64>> = vec![];
    let mut piv = BTreeMap::new();
    for (j, &(x, z, _)) in ops.iter().enumerate() {
        let (mut x, mut z) = (x.and(axes), z.and(axes));
        if labels.iter().any(|&(a, b, _)| x.dot(b) ^ z.dot(a)) {
            return None;
        }
        while let Some(key) = high(x, z) {
            let k = *piv.entry(key).or_insert(labels.len());
            if k == labels.len() {
                if (1usize.checked_shl((k + 1) as u32)? - 1) > limit {
                    return None;
                }
                labels.push((x, z, usize::from(x.dot(z))));
                masks.push(vec![0; ops.len().div_ceil(64)]);
            }
            let (a, b, p) = labels[k];
            phases[j] += p + 2 * usize::from(z.dot(a));
            masks[k][j / 64] |= 1 << (j % 64);
            x.xor(a);
            z.xor(b);
        }
    }
    Some(Block {
        angles: vec![(0, 0.); labels.len()],
        labels,
        masks,
    })
}

pub(super) fn compile(
    f: &Frame,
    coords: &[Bits],
    owners: &[usize],
    params: usize,
    n: usize,
    mut limit: usize,
) -> Option<(JointParityPlan, OutputMap)> {
    let m = f.anti.len();
    let mut axes = Bits::default();
    let mut parts = BTreeMap::<usize, Bits>::new();
    for i in n + 1..=m {
        axes.union(coords[i]);
        parts.entry(owners[i]).or_default().union(coords[i]);
    }
    if coords[1..=n].iter().any(|&x| x.and(axes) != x) {
        return None;
    }
    let mut all = Bits::default();
    for j in 1..=m {
        all.set(j);
    }
    let zx = f.cross_terms(all);
    // Rephase coordinate states by a product of CZ gates between
    // pivot axes of different groups. Cross-group z_i.x_j is symmetric
    // on pivots since their generators commute.
    let mut links = vec![Bits::default(); m + 1];
    for i in axes.ones() {
        let mut other = axes;
        other.xor(parts[&owners[i]]);
        links[i] = zx[i].and(other);
    }
    let ops = (0..=m)
        .map(|i| {
            let x = coords[i];
            let mut z = zx[i].and(axes);
            let mut p = f.phase(i);
            let mut prev = Bits::default();
            for j in x.ones() {
                p += 2 * usize::from(links[j].dot(prev));
                prev.set(j);
                z.xor(links[j]);
            }
            (x, z, p)
        })
        .collect::<Vec<_>>();
    let mut phases = ops[1..=n].iter().map(|v| v.2).collect::<Vec<_>>();
    let mut work = vec![];
    for (owner, axes) in parts {
        let mut block = reduce(&ops[1..=n], axes, &mut phases, limit)?;
        if block.masks.is_empty() {
            continue;
        }
        limit = limit.checked_sub((1 << block.masks.len()) - 1)?;
        for i in n + 1..=m {
            if owners[i] == owner {
                let (x, z, p) = ops[i];
                debug_assert!(x.and(axes) == x && z.and(axes) == z);
                block.labels.push((x, z, p));
                block.angles.push(f.angles[i - 1]);
            }
        }
        work.push(block);
    }
    let mut offset = vec![0; n.div_ceil(64)];
    for (j, p) in phases.into_iter().enumerate() {
        debug_assert_eq!(p & 1, 0);
        if p & 2 != 0 {
            offset[j / 64] |= 1 << (j % 64);
        }
    }
    let mut basis = vec![];
    let mut groups = vec![];
    let mut tables = vec![];
    let mut start = 0;
    for b in work {
        let r = b.masks.len();
        let frame = SharedFrame::logical(&b.labels, b.angles, r);
        let mut t = vec![];
        for i in 1..(1usize << r) {
            let mut s = Bits::default();
            for j in 0..r {
                if i >> j & 1 != 0 {
                    s.set(j + 1)
                }
            }
            t.push((
                ResponsePlan::from_frame(params, frame.moment(s), true).ok()?,
                1.,
            ));
        }
        tables.push(t);
        basis.push(b.masks);
        groups.push((start..start + r).collect());
        start += r;
    }
    Some((
        JointParityPlan::latent(params, groups, tables),
        OutputMap { basis, offset },
    ))
}
