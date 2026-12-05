//! Native counterpart of sweep.cones. Full keys include every gate in every layer.
use std::collections::HashMap;

pub fn extract(text: &str, depth: usize) -> Vec<(usize, Vec<usize>)> {
    let mut words = text.split_whitespace().map(|x| x.parse::<usize>().unwrap());
    let n = words.next().unwrap();
    let mut adjacent = vec![Vec::new(); n];
    let mut edges = Vec::new();
    while let Some(a) = words.next() {
        let b = words.next().unwrap();
        assert!(a < b && b < n);
        edges.push((a, b));
        adjacent[a].push(b);
        adjacent[b].push(a);
    }
    let mut lookup = HashMap::new();
    let mut groups: Vec<(usize, Vec<usize>)> = vec![];
    let mut ids = vec![usize::MAX; n];
    let mut queue = vec![];
    let mut pairs = vec![];
    let mut layers = vec![Vec::new(); depth];
    let mut key = vec![];
    for (a, b) in edges {
        ids[a] = 0;
        ids[b] = 1;
        queue.extend([a, b]);
        for layer in layers.iter_mut().rev() {
            let size = queue.len();
            pairs.clear();
            for i in 0..size {
                for &v in &adjacent[queue[i]] {
                    if ids[v] == usize::MAX {
                        ids[v] = queue.len();
                        queue.push(v);
                    }
                    if i < ids[v] {
                        pairs.push((i, ids[v]));
                    }
                }
            }
            pairs.sort_unstable();
            layer.clear();
            layer.push(pairs.len());
            for &(i, j) in &pairs {
                layer.extend([i, j]);
            }
            layer.push(size);
            layer.extend(0..size);
        }
        key.clear();
        key.extend([queue.len(), 0]);
        for layer in &layers {
            key.extend(layer);
        }
        if let Some(&i) = lookup.get(&key) {
            let entry: &mut (usize, Vec<usize>) = &mut groups[i];
            entry.0 += 1;
        } else {
            lookup.insert(key.clone(), groups.len());
            groups.push((1, key.clone()));
        }
        for v in queue.drain(..) {
            ids[v] = usize::MAX;
        }
    }
    groups
}

// Relabel a rooted neighborhood, preserving both endpoints of the measured
// product as an unordered pair. Refinement only suggests the permutation.
// Equality of the full relabeled layer lists is the actual sharing test.
fn relabel(key: &[usize]) -> Vec<usize> {
    let n = key[0];
    assert_eq!(key[1], 0);
    let mut adj = vec![vec![]; n];
    for pair in key[3..3 + 2 * key[2]].chunks_exact(2) {
        adj[pair[0]].push(pair[1]);
        adj[pair[1]].push(pair[0]);
    }
    let mut colors = vec![1; n];
    colors[..2].fill(0);
    loop {
        let signatures: Vec<_> = adj
            .iter()
            .enumerate()
            .map(|(i, ns)| {
                let mut cs = ns.iter().map(|&j| colors[j]).collect::<Vec<_>>();
                cs.sort_unstable();
                (colors[i], cs)
            })
            .collect();
        let mut ids: Vec<_> = (0..n).collect();
        ids.sort_unstable_by_key(|&i| &signatures[i]);
        let mut updated = vec![0; n];
        for pair in ids.windows(2) {
            let (i, j) = (pair[0], pair[1]);
            updated[j] = updated[i] + usize::from(signatures[i] != signatures[j]);
        }
        if updated == colors {
            break;
        }
        colors = updated;
    }
    for ns in &mut adj {
        ns.sort_unstable_by_key(|&i| (colors[i], i));
    }
    let candidate = |a: usize| {
        let mut rank = vec![usize::MAX; n];
        rank[a] = 0;
        rank[1 - a] = 1;
        let mut order = vec![a, 1 - a];
        for i in 0..n {
            for &j in &adj[order[i]] {
                if rank[j] == usize::MAX {
                    rank[j] = order.len();
                    order.push(j);
                }
            }
        }
        let mut result = vec![n, 0];
        let mut t = key[2..].iter().copied();
        while let Some(k) = t.next() {
            let mut pairs = Vec::with_capacity(k);
            for _ in 0..k {
                let u = rank[t.next().unwrap()];
                let v = rank[t.next().unwrap()];
                pairs.push((u.min(v), u.max(v)));
            }
            pairs.sort_unstable();
            result.push(k);
            for (u, v) in pairs {
                result.extend([u, v]);
            }
            let m = t.next().unwrap();
            let mut mix: Vec<_> = t.by_ref().take(m).map(|j| rank[j]).collect();
            mix.sort_unstable();
            result.push(m);
            result.extend(mix);
        }
        result
    };
    candidate(0).min(candidate(1))
}

type Groups = Vec<(usize, Vec<usize>)>;
pub fn refine(groups: Groups) -> (Groups, Vec<usize>) {
    let mut ids = HashMap::new();
    let mut selected: Groups = vec![];
    let mut back = vec![];
    for (count, k) in groups {
        let j = *ids.entry(relabel(&k)).or_insert_with(|| {
            // Execute the original representative.
            selected.push((0, k));
            selected.len() - 1
        });
        selected[j].0 += count;
        back.push(j);
    }
    (selected, back)
}
