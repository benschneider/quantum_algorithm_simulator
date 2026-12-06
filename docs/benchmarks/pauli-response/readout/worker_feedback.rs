//! The estimator receives only the authored gate layout and measured bitstrings.
use quantsim_core::core::pauli_response::{Gate, RealReadout};
use std::io::{self, BufRead, Write};

pub(super) fn run(n: usize, params: usize, gates: &[Gate], budget: usize) {
    assert!(n < 64 && budget > 0);
    let plan = RealReadout::design(n, params, gates).unwrap().unwrap();
    let changes = plan
        .basis_change()
        .map(|g| match g {
            Gate::H(i) => format!("H {i}"),
            Gate::Sdg(i) => format!("D {i}"),
            Gate::Cx(i, j) => format!("C {i} {j}"),
            Gate::X(i) => format!("X {i}"),
            _ => panic!("unsupported gate in feedback fixture"),
        })
        .collect::<Vec<_>>();
    println!("{}", changes.join(","));
    io::stdout().flush().unwrap();
    for line in io::stdin().lock().lines() {
        let mut sums = vec![0.; params];
        let mut count = 0;
        for shot in line.unwrap().split_whitespace() {
            let bits: u64 = shot.parse().unwrap();
            assert!(bits >> n == 0 && count < budget);
            for (v, score) in sums.iter_mut().zip(plan.score(&[bits]).unwrap()) {
                *v += score;
            }
            count += 1;
        }
        assert_eq!(count, budget);
        println!(
            "{}",
            sums.into_iter()
                .map(|s| (-s / budget as f64).to_string())
                .collect::<Vec<_>>()
                .join(" ")
        );
        io::stdout().flush().unwrap();
    }
}
