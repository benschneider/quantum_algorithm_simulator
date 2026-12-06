use super::{Gate, Pauli};
use quantsim_core::core::pauli_response::LinearParityPlan;

pub(super) fn run(n: usize, params: usize, gates: &[Gate], args: &[String]) {
    let rows = (0..n).map(|i| vec![i]).collect::<Vec<_>>();
    let build = |g: &[Gate]| {
        LinearParityPlan::design(n, params, g, &rows, 4096)
            .unwrap()
            .unwrap()
    };
    let base = build(gates);
    let w = u128::from_str_radix(&args[4], 16).unwrap();
    let edit = u128::from_str_radix(&args[5], 16).unwrap();
    let rate: f64 = args[6].parse().unwrap();
    let actual: f64 = args[7].parse().unwrap();
    let seed: u64 = args[8].parse().unwrap();
    let p = std::fs::read_to_string(&args[9])
        .unwrap()
        .split_whitespace()
        .map(|s| s.parse().unwrap())
        .collect::<Vec<f64>>();
    let mut g = gates.to_vec();
    if edit != 0 {
        g.push(Gate::Rotate {
            slot: params - 1,
            scale: 1.,
            string: (0..n)
                .filter(|j| edit >> j & 1 != 0)
                .map(|j| (j, Pauli::X))
                .collect(),
        });
    }
    let other = build(&g);
    let mask = [w as u64, (w >> 64) as u64];
    let mask = &mask[..n.div_ceil(64)];
    let refrec = base.recovery(mask, rate, 4096).unwrap();
    let common = base.common_recovery(&other, mask, rate, 4096).unwrap();
    println!("{:?}", refrec.checks());
    println!("{:?}", common.checks());
    println!("{:?}", refrec.syndrome_probabilities());
    println!("{:?}", [refrec.attenuation(), common.attenuation()]);
    let mut scan = std::collections::BTreeSet::new();
    for j in 0..n {
        let mut shot = base.offset().to_vec();
        shot[j / 64] ^= 1 << (j % 64);
        scan.insert(refrec.diagnose(&shot).unwrap().syndrome);
    }
    scan.remove(&0);
    let scan = scan.into_iter().collect::<Vec<_>>();
    println!("{scan:?}");
    let mut sampler = other
        .sampler(&p, actual, seed)
        .unwrap()
        .with_lookup(1 << 20);
    let mut shot = vec![0; n.div_ceil(64)];
    let mut hist = vec![0; refrec.syndrome_probabilities().len()];
    for _ in 0..64 {
        hist.fill(0);
        let mut sums = [0; 3];
        for _ in 0..4096 {
            sampler.draw(&mut shot).unwrap();
            let d = refrec.diagnose(&shot).unwrap();
            sums[0] += usize::from(!d.raw);
            sums[1] += usize::from(!d.corrected);
            sums[2] += usize::from(!common.corrected(&shot).unwrap());
            hist[d.syndrome] += 1;
        }
        println!(
            "{:?}",
            sums.into_iter()
                .chain([hist[0]])
                .chain(scan.iter().map(|&i| hist[i]))
                .collect::<Vec<_>>()
        );
    }
}
