// Research alternative. Intern the two complete exact parity coefficients on
// each tree node. The hash set and all node references share the same payload.
fn value_parities(nodes: &[Node], wires: &[Wire], address: &BasisIndex) -> [Coeff; 2] {
    use std::collections::HashSet;
    use std::rc::Rc;
    let mut palette: HashSet<Rc<[Coeff; 2]>> = HashSet::new();
    let mut values: Vec<Rc<[Coeff; 2]>> = Vec::with_capacity(nodes.len());
    let leaves = (0..8)
        .map(|p| Rc::new([root(0), root(p)]))
        .collect::<Vec<_>>();
    for node in nodes {
        let v = match *node {
            Node::Wire(q) => {
                let phase = wires[q].phase ^ (4 * u8::from(address.bit(q as u64)));
                values.push(leaves[usize::from(phase)].clone());
                continue;
            }
            Node::Combine { left, right, join } => merge(&values[left], &values[right], join),
            Node::Residual(ref module) => module.parity_sums(address),
            Node::Frontier(ref plan) => plan.parity_sums(address),
        };
        values.push(if let Some(stored) = palette.get(&v) {
            Rc::clone(stored)
        } else {
            let stored = Rc::new(v);
            palette.insert(Rc::clone(&stored));
            stored
        });
    }
    drop(palette);
    Rc::unwrap_or_clone(values.pop().unwrap())
}
