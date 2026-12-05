//! Bounded native experiment for exact H / classical predicates / H lookups.
use quantsim_core::{circuit::Circuit, types::Gate};
use std::collections::{BTreeMap, BTreeSet};

type Poly = BTreeSet<u32>;

fn toggle(row: &mut Poly, term: u32) {
    if !row.insert(term) {
        row.remove(&term);
    }
}

fn deduce_units(equations: &[Poly], n: usize) -> Vec<Poly> {
    let mut edges = vec![Vec::new(); 2 * n];
    for row in equations {
        let wires = row.iter().fold(0, |m, t| m | t);
        if wires.count_ones() != 2 {
            continue;
        }
        let i = wires.trailing_zeros() as usize;
        let j = (wires & (wires - 1)).trailing_zeros() as usize;
        for a in 0..2 {
            for b in 0..2 {
                let bits = ((a << i) | (b << j)) as u32;
                if row.iter().filter(|&&m| bits & m == m).count() % 2 != 0 {
                    edges[2 * i + a].push(2 * j + 1 - b);
                    edges[2 * j + b].push(2 * i + 1 - a);
                }
            }
        }
    }
    let mut units = vec![];
    for start in 0..2 * n {
        let mut seen = 0u64;
        let mut pending = vec![start];
        while let Some(literal) = pending.pop() {
            if seen >> literal & 1 == 1 {
                continue;
            }
            seen |= 1 << literal;
            pending.extend(&edges[literal]);
        }
        if seen >> (start ^ 1) & 1 == 1 {
            let mut row = Poly::from([1 << (start / 2)]);
            if start % 2 == 0 {
                row.insert(0);
            }
            units.push(row);
        }
    }
    units
}

fn solve(
    n: usize,
    predicates: &[Poly],
    target: u64,
    queries: &[(usize, u32)],
    outputs: &mut [i32],
    implication: bool,
) {
    let mut equations = predicates.to_vec();
    for (k, row) in equations.iter_mut().enumerate() {
        if (target >> k) & 1 == 1 {
            toggle(row, 0);
        }
    }
    if implication {
        equations.extend(deduce_units(&equations, n));
    }
    let mut pivots = BTreeMap::new();
    for row in &equations {
        let mut row = row.clone();
        while let Some(&p) = row.iter().max_by_key(|&m| (m.count_ones(), *m)) {
            if p == 0 {
                return;
            } // Contradiction: all requested numerators stay zero.
            if let Some(rhs) = pivots.get(&p) {
                row = &row ^ rhs;
            } else {
                pivots.insert(p, row);
                break;
            }
        }
    }
    // Build every data bit as an affine expression in the free variables.
    // Bit 31 stores the constant; this probe accepts at most 18 data wires.
    let mut free = 0;
    let mut affine = vec![0u32; n];
    for i in 0..n {
        if let Some(row) = pivots.get(&(1 << i)) {
            for &m in row {
                if m == 0 {
                    affine[i] ^= 1 << 31;
                } else if m != 1 << i {
                    affine[i] ^= affine[m.trailing_zeros() as usize];
                }
            }
        } else {
            affine[i] = 1 << free;
            free += 1;
        }
    }
    let mut queries: Vec<_> = queries
        .iter()
        .map(|&(pos, y)| {
            let mask = (0..n)
                .filter(|q| y >> q & 1 == 1)
                .fold(0, |v, q| v ^ affine[q]);
            (pos, mask)
        })
        .collect();
    // Multiple queries on the same character may differ only in their sign.
    queries.sort_unstable_by_key(|&(_, m)| m & 0x7fff_ffff);
    let assignments = 1usize << free;
    let chunks = assignments.div_ceil(64);
    let mut valid = vec![u64::MAX; chunks];
    if assignments < 64 {
        valid[0] = (1u64 << assignments) - 1;
    }
    let low = [
        0xaaaa_aaaa_aaaa_aaaau64,
        0xcccc_cccc_cccc_cccc,
        0xf0f0_f0f0_f0f0_f0f0,
        0xff00_ff00_ff00_ff00,
        0xffff_0000_ffff_0000,
        0xffff_ffff_0000_0000,
    ];
    let char_word = |m: u32, chunk: usize| {
        let mut w = if (((m >> 6) & chunk as u32).count_ones() + (m >> 31)) % 2 == 1 {
            u64::MAX
        } else {
            0
        };
        for (i, l) in low.iter().enumerate() {
            if m >> i & 1 == 1 {
                w ^= l;
            }
        }
        w
    };
    // Affine equations have already been substituted. Recheck nonlinear rows.
    let nonlinear: Vec<_> = equations
        .iter()
        .filter(|r| r.iter().any(|x| x.count_ones() > 1))
        .collect();
    let mut wire_words = vec![0; n];
    for (chunk, mask) in valid.iter_mut().enumerate() {
        for (value, &expr) in wire_words.iter_mut().zip(&affine) {
            *value = char_word(expr, chunk);
        }
        for row in &nonlinear {
            let mut bad = 0;
            for &term in row.iter() {
                let mut m = term;
                let mut val = u64::MAX;
                while m != 0 {
                    val &= wire_words[m.trailing_zeros() as usize];
                    m &= m - 1;
                }
                bad ^= val;
            }
            *mask &= !bad;
        }
    }
    let population: i32 = valid.iter().map(|v| v.count_ones() as i32).sum();
    for group in queries.chunk_by(|a, b| (a.1 & 0x7fff_ffff) == (b.1 & 0x7fff_ffff)) {
        let expr = group[0].1 & 0x7fff_ffff;
        let negatives: i32 = valid
            .iter()
            .enumerate()
            .map(|(c, v)| (v & char_word(expr, c)).count_ones() as i32)
            .sum();
        let value = population - 2 * negatives;
        for &(pos, mask) in group {
            outputs[pos] = if mask >> 31 == 1 { -value } else { value };
        }
    }
}

pub fn batch(
    c: &Circuit,
    addresses: &[u64],
    implication: bool,
    price: bool,
) -> Option<(usize, Vec<i32>)> {
    // The measured parser receives the same single-operation authored steps as
    // the public solver, and validates this experiment's gate family.
    if c.num_qubits > 63 || c.initial_state.is_some() || c.initial_preps.iter().any(Option::is_some)
    {
        return None;
    }
    let mut gates = Vec::new();
    for step in &c.steps {
        if step.len() != 1 {
            return None;
        }
        let op = &step[0];
        if !op.params.is_empty() || op.matrix.is_some() {
            return None;
        }
        gates.push(op);
    }
    let first = gates.iter().take_while(|g| g.id == Gate::H).count();
    if first == 0 || first > 18 || gates.len() <= 2 * first {
        return None;
    }
    let mut data = vec![];
    for op in &gates[..first] {
        let &[q] = op.qubits.as_slice() else {
            return None;
        };
        if q as usize >= c.num_qubits || data.contains(&q) {
            return None;
        }
        data.push(q);
    }
    let mut ends = vec![];
    for op in &gates[gates.len() - first..] {
        let &[q] = op.qubits.as_slice() else {
            return None;
        };
        if op.id != Gate::H || !data.contains(&q) || ends.contains(&q) {
            return None;
        }
        ends.push(q);
    }
    let ancillas: Vec<_> = (0..c.num_qubits as u32)
        .filter(|q| !data.contains(q))
        .collect();
    let mut equations = vec![Poly::new(); ancillas.len()];
    for op in &gates[first..gates.len() - first] {
        let (target, controls) = op.qubits.split_last()?;
        let expected = match op.id {
            Gate::CCNOT => 2,
            Gate::CX => 1,
            _ => return None,
        };
        if controls.len() != expected {
            return None;
        }
        let k = ancillas.iter().position(|q| q == target)?;
        let mut monomial = 0;
        for q in controls {
            let p = 1 << data.iter().position(|c| c == q)?;
            if monomial & p != 0 {
                return None;
            }
            monomial |= p;
        }
        toggle(&mut equations[k], monomial);
    }
    let extract = |x: u64, wires: &[u32]| {
        wires
            .iter()
            .enumerate()
            .fold(0u64, |m, (i, q)| m | ((x >> q & 1) << i))
    };
    let mut groups = BTreeMap::<u64, Vec<_>>::new();
    for (i, &x) in addresses.iter().enumerate() {
        if x >> c.num_qubits != 0 {
            return None;
        }
        groups
            .entry(extract(x, &ancillas))
            .or_default()
            .push((i, extract(x, &data) as u32));
    }
    if price {
        // Compare entries in a grouped evolution with a conservative estimate
        // of testing every predicate and query on every packed 64-assignment word.
        let words = (1u64 << first).div_ceil(64);
        let work = words * (groups.len() as u64 * c.steps.len() as u64 + addresses.len() as u64);
        if quantsim_core::grouped::amplitude_bound(c) <= work {
            return None;
        }
    }
    let mut out = vec![0; addresses.len()];
    for (target, queries) in groups {
        solve(first, &equations, target, &queries, &mut out, implication);
    }
    Some((first, out))
}
