//! Screen a saved benchmark circuit's gate graph. Build with rustc -O --edition 2021.
use std::{collections::BTreeSet, env, fs, path::Path};

type Graph = Vec<BTreeSet<usize>>;
const WIDTH_BUDGET: usize = 16;

fn graph(input: &str) -> Graph {
    let mut g = Graph::new();
    let mut previous = Vec::new();
    for line in input.lines() {
        let mut fields = line.split_whitespace();
        let arity = match fields.next() {
            None | Some("TICK") => continue,
            Some("H" | "S" | "Z" | "X") => 1,
            Some("CX") => 2,
            other => panic!("unsupported benchmark instruction {other:?}"),
        };
        let wires: Vec<usize> = fields.map(|q| q.parse().unwrap()).collect();
        assert_eq!(wires.len() % arity, 0);
        for targets in wires.chunks_exact(arity) {
            let v = g.len();
            g.push(BTreeSet::new());
            for &q in targets {
                if q >= previous.len() {
                    previous.resize(q + 1, None::<usize>);
                }
                if let Some(u) = previous[q].replace(v) {
                    g[u].insert(v);
                    g[v].insert(u);
                }
            }
        }
    }
    g
}

// Bag for v contains v and every earlier gate with a neighbor at v or later.
fn chronological_width(g: &Graph) -> usize {
    let mut expire = vec![0; g.len()];
    let (mut live, mut width) = (0, 0);
    for (v, neighbors) in g.iter().enumerate() {
        width = width.max(live);
        live -= expire[v];
        if let Some(&last) = neighbors.last().filter(|&&u| u > v) {
            expire[last] += 1;
            live += 1;
        }
    }
    width
}

fn degrees(g: &Graph) -> BTreeSet<(usize, usize)> {
    g.iter().enumerate().map(|(v, n)| (n.len(), v)).collect()
}

// Eliminate a minimum-degree vertex by completing its neighborhood to a clique.
// Return the width only for complete orders. Count each new fill edge once.
fn greedy(mut g: Graph) -> (Option<usize>, usize, usize) {
    let mut queue = degrees(&g);
    let (mut width, mut fill) = (0, 0);
    while let Some((degree, v)) = queue.pop_first() {
        if degree > WIDTH_BUDGET {
            return (None, g.len() - queue.len() - 1, fill);
        }
        width = width.max(degree);
        let neighbors: Vec<_> = std::mem::take(&mut g[v]).into_iter().collect();
        for &u in &neighbors {
            queue.remove(&(g[u].len(), u));
            g[u].remove(&v);
        }
        for (i, &u) in neighbors.iter().enumerate() {
            for &w in &neighbors[..i] {
                if g[u].insert(w) {
                    g[w].insert(u);
                    fill += 1;
                }
            }
        }
        for u in neighbors {
            queue.insert((g[u].len(), u));
        }
    }
    (Some(width), g.len(), fill)
}

// Minimum degree lower-bounds treewidth for every minor. Contract a
// minimum-degree vertex into its least-degree neighbor without clique fill.
fn minor_bound(mut g: Graph) -> usize {
    let mut queue = degrees(&g);
    let mut bound = 0;
    while let Some((degree, v)) = queue.pop_first() {
        bound = bound.max(degree);
        let neighbors = std::mem::take(&mut g[v]);
        let Some(&u) = neighbors.iter().min_by_key(|&&w| (g[w].len(), w)) else {
            continue;
        };
        queue.remove(&(g[u].len(), u));
        g[u].remove(&v);
        for w in neighbors.into_iter().filter(|&w| w != u) {
            queue.remove(&(g[w].len(), w));
            g[w].remove(&v);
            g[w].insert(u);
            g[u].insert(w);
            queue.insert((g[w].len(), w));
        }
        queue.insert((g[u].len(), u));
    }
    bound
}

fn main() {
    println!(
        "circuit,gates,edges,minor_lower,chronological_upper,greedy_upper,eliminated,fill_edges"
    );
    for path in env::args().skip(1) {
        let g = graph(&fs::read_to_string(&path).unwrap());
        let n = g.len();
        let edges = g.iter().map(BTreeSet::len).sum::<usize>() / 2;
        let upper = chronological_width(&g);
        let (greedy, done, fill) = greedy(g.clone());
        let lower = minor_bound(g);
        assert!(lower <= upper && greedy.is_none_or(|w| lower <= w));
        let name = Path::new(&path).file_stem().unwrap().to_str().unwrap();
        let gwidth = greedy.map(|w| w.to_string()).unwrap_or_default();
        println!("{name},{n},{edges},{lower},{upper},{gwidth},{done},{fill}");
    }
}
