//! Change the basis of commuting measurements to separate generator groups.
use super::{
    components, BTreeMap, Bits, Frame, JointParityPlan, OutputMap, ResponsePlan, Result,
    SharedFrame, LIMIT,
};

pub(super) fn compile(
    f: Frame,
    params: usize,
    n: usize,
    mut budget: usize,
) -> Result<(JointParityPlan, OutputMap)> {
    let (mut comp, coords) = components(&f, n);
    let m = f.anti.len();
    let owners = (0..=m).map(|i| comp.root(i)).collect::<Vec<_>>();
    let mut outputs = Bits::default();
    let mut flips = vec![Bits::default(); m + 1];
    for (i, x) in coords.iter().enumerate().take(n + 1).skip(1) {
        outputs.set(i);
        for j in x.ones() {
            flips[j].set(i);
        }
    }
    // Each signature column belongs to one generator component or
    // independent extra flip coordinate. Include both parts of the
    // measurement action: flip coordinates and commutation signs.
    let mut columns = vec![];
    for (i, &v) in flips.iter().enumerate().skip(1) {
        for col in [v, f.anti[i - 1].and(outputs)] {
            if !col.empty() {
                columns.push((i, col));
            }
        }
    }
    // Reduced row echelon form, tracking products of original
    // measurements. Original pivot columns give the reconstruction.
    let mut select = (1..=n).map(Bits::unit).collect::<Vec<_>>();
    let mut piv = vec![];
    for &(owner, col) in &columns {
        let k = piv.len();
        if let Some(i) = (k..n).find(|&i| select[i].dot(col)) {
            select.swap(i, k);
            let v = select[k];
            for (j, r) in select.iter_mut().enumerate() {
                if j != k && r.dot(col) {
                    r.xor(v)
                }
            }
            piv.push((owner, col));
            if piv.len() == n {
                break;
            }
        }
    }
    select.truncate(piv.len());
    for (&s, &(owner, _)) in select.iter().zip(&piv) {
        for &(i, col) in &columns {
            if s.dot(col) {
                comp.join(owner, i);
            }
        }
    }
    let mut blocks = BTreeMap::<usize, Vec<usize>>::new();
    for (k, &(i, _)) in piv.iter().enumerate() {
        blocks.entry(comp.root(i)).or_default().push(k);
    }
    // Partial requests can mix components even in the best basis
    // of the requested rows. Try local commuting measurements when
    // they could reduce the total number of moments.
    if (n + 1..=m).any(|i| comp.root(i) != owners[i]) {
        let cost = blocks.values().try_fold(0usize, |acc, ids| {
            acc.checked_add(1usize.checked_shl(ids.len() as u32)? - 1)
        });
        let limit = cost.map_or(budget, |v| budget.min(v.saturating_sub(1)));
        if let Some(plan) = super::local::compile(&f, &coords, &owners, params, n, limit) {
            return Ok(plan);
        }
    }
    for ids in blocks.values() {
        let size = 1usize.checked_shl(ids.len() as u32).ok_or(LIMIT)?;
        budget = budget
            .checked_sub(size - 1)
            .ok_or("phase parity moment budget exhausted")?;
    }
    let shared = SharedFrame::new(f, coords, n);
    let words = n.div_ceil(64);
    let mut offset = vec![0; words];
    if piv.len() < n {
        for i in 0..n {
            let mut s = Bits::unit(i + 1);
            for (&(_, col), &u) in piv.iter().zip(&select) {
                if col.has(i + 1) {
                    s.xor(u)
                }
            }
            // The residual has zero signature. It is diagonal and
            // commutes with every generator, so its sign is fixed.
            if shared.fixed_negative(s) {
                offset[i / 64] |= 1 << (i % 64);
            }
        }
    }
    let mut basis = vec![];
    let mut tables = vec![];
    let mut groups = vec![];
    for ids in blocks.into_values() {
        let mut masks = vec![];
        for &k in &ids {
            let mut out = vec![0; words];
            for j in piv[k].1.ones() {
                out[(j - 1) / 64] |= 1 << ((j - 1) % 64);
            }
            masks.push(out);
        }
        let mut t = vec![];
        for k in 1..(1usize << ids.len()) {
            let mut s = Bits::default();
            for (i, &j) in ids.iter().enumerate() {
                if k >> i & 1 != 0 {
                    s.xor(select[j]);
                }
            }
            t.push((
                ResponsePlan::from_frame(params, shared.moment(s), true)?,
                1.,
            ));
        }
        basis.push(masks);
        groups.push(ids);
        tables.push(t);
    }
    Ok((
        JointParityPlan::latent(params, groups, tables),
        OutputMap { offset, basis },
    ))
}
