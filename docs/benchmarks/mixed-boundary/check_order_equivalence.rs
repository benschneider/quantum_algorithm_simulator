//! Append to plan.rs in an isolated test copy containing plan/legacy.rs.
#[cfg(test)]
mod legacy;
#[cfg(test)]
mod equivalence {
    use super::*;
    #[test]
    fn deterministic_order_matches_legacy() {
        let mut rng = StdRng::seed_from_u64(311);
        let (mut successes, mut failures) = (0, 0);
        for n in [1, 2, 7, 16, 33, 64, 128] {
            for density in [0, 1, 2, 3, 4] {
                let mut leaves: Vec<_> = (0..n)
                    .map(|i| Leaf {
                        axes: vec![],
                        mask: if i % 3 == 1 { 0 } else { 1 << i },
                        values: vec![],
                    })
                    .collect();
                for edge in 0..n * density {
                    let i = rng.next_u32() as usize % n;
                    let j = rng.next_u32() as usize % n;
                    if i != j && leaves[i].axes.len() < MAX_RANK && leaves[j].axes.len() < MAX_RANK
                    {
                        leaves[i].axes.push(edge);
                        leaves[j].axes.push(edge);
                    }
                }
                let network = Network::new(&leaves).unwrap();
                for count in [1, 7, 64, 4096] {
                    let addresses: Vec<u128> = (0..count)
                        .map(|_| ((rng.next_u64() as u128) << 64) | rng.next_u64() as u128)
                        .collect();
                    let mut old = legacy::Projections::new(&addresses);
                    let mut new = Projections::new(&addresses);
                    // Force the irregular-batch budget to expire within a search.
                    if density % 2 == 0 {
                        old.remaining_probes = count * 3;
                        new.remaining_probes = count * 3;
                    }
                    for attempt in 0..96 {
                        let p = [
                            Priority::OutputRank,
                            Priority::ShrinkInput,
                            Priority::WorkPerInput,
                        ][attempt % 3];
                        let seed = (attempt / 3) as u64;
                        let x = legacy::order(&leaves, count, seed, p, &mut old);
                        let y = order(&network, count, seed, p, &mut new, f64::MAX);
                        assert_eq!(new.remaining_probes, old.remaining_probes);
                        assert_eq!(new.counts, old.counts);
                        match (x, y) {
                            (None, None) => failures += 1,
                            (Some((a, b, c)), Some((d, e, f))) => {
                                successes += 1;
                                assert_eq!(a.to_bits(), d.to_bits());
                                assert_eq!(c, f);
                                assert_eq!(b.len(), e.len());
                                for (x, y) in b.iter().zip(&e) {
                                    assert_eq!(
                                        (x.left, x.right, &x.axes, x.mask, x.cache),
                                        (y.left, y.right, &y.axes, y.mask, y.cache)
                                    );
                                }
                            }
                            _ => panic!("order changed at {n}/{density}/{count}/{attempt}"),
                        }
                    }
                }
            }
        }
        eprintln!("{successes} completed, {failures} rejected");
        assert!(successes > 0 && failures > 0);
    }
}
