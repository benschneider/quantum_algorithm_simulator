//! Production expectation plans, public amplitude dispatch and automatic sampled circuits.
use quantsim_core::{
    circuit::Circuit,
    core::{
        compact::CompactState,
        pauli_response::{Gate as P, Pauli, ResponsePlan},
    },
    types::{Gate, Operation},
    BasisIndex,
};
use std::{
    io::{self, BufRead},
    time::Instant,
};

fn sample(s: &CompactState, seed: u64) -> (&'static str, Vec<BasisIndex>) {
    macro_rules! cases { ($($v:ident),*) => {match s { $(CompactState::$v(s)=>(stringify!($v),s.sample_wide(4096,seed))),* }} }
    cases!(Stabilizer, CliffordDiagonal, Product, PairedSite, Grouped)
}

fn circuit(gates: &[P], theta: f64) -> Circuit {
    let mut c = Circuit::new(2);
    c.steps = gates
        .iter()
        .map(|g| {
            vec![match g {
                P::X(q) => Operation::new(Gate::X, vec![*q as u32], vec![]),
                P::Rotate {
                    string,
                    slot: 0,
                    scale,
                } if matches!(string.as_slice(), [(1, Pauli::Y)]) => {
                    Operation::new(Gate::Ry, vec![1], vec![(theta * scale) as f32])
                }
                P::Cx(a, b) => Operation::new(Gate::CX, vec![*a as u32, *b as u32], vec![]),
                _ => unreachable!(),
            }]
        })
        .collect();
    c
}
fn main() {
    use Pauli::{X, Y, Z};
    let gates = [
        P::X(0),
        P::Rotate {
            string: vec![(1, Y)],
            slot: 0,
            scale: 1.,
        },
        P::Cx(1, 0),
    ];
    let terms = [
        vec![(0, Z)],
        vec![(1, Z)],
        vec![(0, Z), (1, Z)],
        vec![(0, X), (1, X)],
        vec![(0, Y), (1, Y)],
    ];
    let plans = terms.map(|o| ResponsePlan::new(2, 1, &gates, &o).unwrap());
    let addr: Vec<BasisIndex> = (0..4u8).map(Into::into).collect();
    let start = Instant::now();
    for (i, line) in io::stdin().lock().lines().enumerate() {
        let theta: f64 = line.unwrap().parse().unwrap();
        for (j, p) in plans.iter().enumerate() {
            let (e, g) = p.evaluate(&[theta]).unwrap();
            println!("P,{i},{j},{e:.17e},{:.17e}", g[0]);
        }
        for setting in 0..3 {
            let mut c = circuit(&gates, theta);
            let mut both = |gate: Gate| {
                c.steps.push(
                    (0..2)
                        .map(|q| Operation::new(gate.clone(), vec![q], vec![]))
                        .collect(),
                )
            };
            if setting == 2 {
                both(Gate::SqrtZ);
                both(Gate::Z);
            } // S-dagger
            if setting > 0 {
                both(Gate::H);
            }
            let b = c.amplitudes_prefix(c.steps.len(), &addr).unwrap();
            print!("A,{i},{setting},{:?}", b.method());
            for z in b.amplitudes() {
                print!(",{:.17e},{:.17e}", z.re, z.im);
            }
            println!();
            let (plan, s) = c.run_compact_prefix_with_method(c.steps.len()).unwrap();
            for rep in 0..16 {
                let seed = 8311 + ((i * 3 + setting) * 16 + rep) as u64;
                let (route, shots) = sample(&s, seed);
                assert_eq!(shots.len(), 4096);
                if rep == 0 {
                    assert_eq!(shots, sample(&s, seed).1);
                }
                let mut bins = [0; 4];
                for (j, v) in shots.iter().enumerate() {
                    assert!(v.bits() <= 2);
                    bins[v.bit(0) as usize + 2 * v.bit(1) as usize] += 1;
                    if [256, 1024, 4096].contains(&(j + 1)) {
                        println!(
                            "S,{i},{setting},{plan:?},{route},{rep},{seed},{},{},{},{},{}",
                            j + 1,
                            bins[0],
                            bins[1],
                            bins[2],
                            bins[3]
                        );
                    }
                }
            }
        }
    }
    eprintln!("worker {:?}", start.elapsed());
}
