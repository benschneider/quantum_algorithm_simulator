pub fn profile(plans: &[(usize, ParityPlan)]) {
    use std::collections::HashMap;
    let mut registry = HashMap::<Vec<u64>, u64>::new();
    let mut stats = Vec::<(usize, usize, usize, usize, usize, usize)>::new();
    let mut intern = |sig: Vec<u64>, states: usize, inputs: usize, plan: usize, slice: usize| {
        let id = registry.len() as u64;
        let id = *registry.entry(sig).or_insert(id);
        if id == stats.len() as u64 {
            stats.push((states, inputs, 0, 0, 0, usize::MAX));
        }
        let row = &mut stats[id as usize];
        row.2 += 1;
        if row.5 / 4 != plan {
            row.3 += 1;
        }
        if row.5 != 4 * plan + slice {
            row.4 += 1;
        }
        row.5 = 4 * plan + slice;
        id
    };
    for (p, (_, plan)) in plans.iter().enumerate() {
        for slice in 0..plan.assignments() {
            let mut ids = HashMap::new();
            for leaf in &plan.leaves {
                let (kind, slot, scale) = match leaf.source {
                    Source::Trace(z) => (0, usize::from(z), 0),
                    Source::Phase(i, k) => (1, i, k.to_bits()),
                    Source::Mix(i, k) => (2, i, k.to_bits()),
                };
                let key = vec![
                    kind,
                    slot as u64,
                    scale,
                    leaf.len as u64,
                    ((leaf.slice_mask & slice).count_ones() & 1) as u64,
                ];
                ids.insert(leaf.offset, intern(key, 0, 0, p, slice));
            }
            for b in &plan.buckets {
                let mut sig = vec![3, b.states as u64, b.inputs as u64];
                for &idx in &b.steps[..b.inputs] {
                    sig.push(ids[&(idx as usize)]);
                }
                sig.extend(b.steps[b.inputs..].iter().map(|&x| x as u64));
                ids.insert(b.output, intern(sig, b.states, b.inputs, p, slice));
            }
        }
    }
    let mut bins = std::collections::BTreeMap::<usize, [usize; 8]>::new();
    for (states, inputs, calls, plans, assignments, _) in stats {
        if states == 0 {
            continue;
        }
        let visits = states * inputs;
        let row = bins.entry(states).or_default();
        let entries = (states / 2).max(1);
        for (a, b) in row.iter_mut().zip([
            calls,
            1,
            visits * calls,
            visits * (calls - assignments),
            visits * (assignments - plans),
            visits * (plans - 1),
            entries * usize::from(calls > 1),
            entries * usize::from(plans > 1),
        ]) {
            *a += b;
        }
    }
    println!("states,calls,unique,visits,duplicate_in_assignment,duplicate_between_assignments,duplicate_between_plans,entries_repeated,entries_repeated_between_plans");
    for (k, row) in bins {
        print!("{k}");
        for x in row {
            print!(",{x}");
        }
        println!();
    }
}
