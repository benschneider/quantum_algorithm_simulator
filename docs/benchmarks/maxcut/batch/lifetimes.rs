// Bound for reversing in one arena. Each input has exactly one consumer.
// Once that consumer has been reversed, its input values can be replaced
// by their adjoints. Scratch for the current input adjoints can live above
// the current output, in the space already released by later outputs.
pub fn lifetimes(plans: &[(usize, ParityPlan)]) {
    use std::collections::HashMap;
    let groups = std::env::var("LIFETIMES").as_deref() == Ok("2");
    if groups {
        println!("id,entries,visits,largest_group,largest_product,unary_input_entries");
    } else {
        println!("id,visits,entries,peak_live_entries,largest_input_set");
    }
    for (j, (_, p)) in plans.iter().enumerate() {
        let mut sizes: HashMap<_, _> = p.leaves.iter().map(|l| (l.offset, l.len)).collect();
        let mut peak = p.entries;
        let mut largest = 0;
        let mut product = 0;
        let mut unary = 0;
        for b in &p.buckets {
            let inputs: usize = b.steps[..b.inputs]
                .iter()
                .map(|&i| sizes.remove(&(i as usize)).unwrap())
                .sum();
            let n = (b.states / 2).max(1);
            sizes.insert(b.output, n);
            peak = peak.max(b.output + n + inputs);
            largest = largest.max(inputs);
            if b.inputs == 1 {
                unary += inputs;
            } else {
                product = product.max(inputs);
            }
        }
        assert_eq!(sizes.len(), 1);
        if groups {
            println!(
                "{j},{},{},{largest},{product},{unary}",
                p.entries,
                p.input_visits()
            );
        } else {
            println!("{j},{},{},{peak},{largest}", p.input_visits(), p.entries);
        }
    }
}
