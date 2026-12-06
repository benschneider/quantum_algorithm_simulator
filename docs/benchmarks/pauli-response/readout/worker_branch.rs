use super::{Gate, Pauli};
use quantsim_core::core::pauli_response::LinearParityPlan;
pub(super) fn run(n: usize, params: usize, gates: &[Gate], args: &[String]) {
    let rows = (0..n).map(|j| vec![j]).collect::<Vec<_>>();
    let build = |g: &[Gate]| {
        LinearParityPlan::design(n, params, g, &rows, 4096)
            .unwrap()
            .unwrap()
    };
    let base = build(gates);
    let j: usize = args[4].parse().unwrap();
    let seed: u64 = args[5].parse().unwrap();
    let mut mask = vec![0; n.div_ceil(64)];
    mask[j / 64] = 1 << (j % 64);
    let rec = base.recovery(&mask, 0.01, 4096).unwrap();
    let probe = rec.branch_readout(&mask).unwrap().unwrap();
    println!("{:?}", rec.checks());
    println!("{:?}", rec.syndrome_probabilities());
    println!("{}", probe.contrast());
    let mut g = gates.to_vec();
    for slot in params - 2..params {
        g.push(Gate::Rotate {
            slot,
            scale: 1.,
            string: vec![(j, Pauli::X)],
        });
    }
    let plan = build(&g);
    let mut toggle = gates.to_vec();
    toggle.extend([
        Gate::S(j),
        Gate::S(j),
        g[g.len() - 2].clone(),
        Gate::S(j),
        Gate::S(j),
        g[g.len() - 1].clone(),
    ]);
    let toggle = build(&toggle);
    let coin = LinearParityPlan::design(1, 0, &[], &[vec![0]], 0)
        .unwrap()
        .unwrap();
    for (i, line) in std::fs::read_to_string(&args[6])
        .unwrap()
        .lines()
        .enumerate()
    {
        let v = line
            .split_whitespace()
            .map(|x| x.parse().unwrap())
            .collect::<Vec<f64>>();
        let (theta, extra, actual, mag, offset) = (v[0], v[1], v[2], v[3], v[4]);
        let seed = seed + 100 * i as u64;
        let make = |plan: &LinearParityPlan, angle: f64, k: u64| {
            let mut p = vec![0.78; params];
            p[params - 2] = theta;
            p[params - 1] = angle;
            plan.sampler(&p, actual, seed + k)
                .unwrap()
                .with_lookup(1 << 20)
        };
        let mut pos = make(&plan, offset - mag, 1);
        let mut neg = make(&plan, offset + mag, 2);
        let mut toggled = make(&toggle, offset - mag + v[5], 5);
        let mut noise = coin.sampler(&[], extra, seed + 3).unwrap();
        let mut choose = coin.sampler(&[], 0.5, seed + 4).unwrap();
        let mut shot = mask.clone();
        for _ in 0..64 {
            let mut sums = [0; 3];
            for _ in 0..2048 {
                let mut t = [0];
                choose.draw(&mut t).unwrap();
                let opposite = t[0] != 0;
                let mut draw = |s: &mut quantsim_core::core::pauli_response::ParitySampler| {
                    s.draw(&mut shot).unwrap();
                    noise.draw(&mut t).unwrap();
                    if t[0] != 0 {
                        shot[j / 64] ^= 1 << (j % 64);
                    }
                    !probe.shifted(&shot).unwrap()
                };
                let b = draw(&mut pos);
                sums[0] += usize::from(b);
                sums[2] += usize::from(if opposite { !draw(&mut toggled) } else { b });
                sums[1] += usize::from(if opposite { !draw(&mut neg) } else { b });
            }
            println!("{sums:?}");
        }
    }
}
