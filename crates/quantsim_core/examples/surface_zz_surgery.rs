//! Ideal ZZ surgery on two mirrored rotated distance-3 patches, numbered
//! row-major within each patch. Sites 6,7,8 face sites 15,16,17 across the seam.
//! Fresh ancillas defer every measurement to the end of the Clifford circuit.
use quantsim_core::circuit::Circuit;
use quantsim_core::types::{Gate, Operation};

const Z_CHECKS: [&[u32]; 4] = [&[0, 1, 3, 4], &[2, 5], &[3, 6], &[4, 5, 7, 8]];
const X_CHECKS: [&[u32]; 4] = [&[0, 1], &[1, 2, 4, 5], &[3, 4, 6, 7], &[7, 8]];

fn gate(c: &mut Circuit, g: Gate, wires: &[u32]) {
    c.steps
        .push(vec![Operation::new(g, wires.to_vec(), vec![])]);
}

fn check(c: &mut Circuit, x_basis: bool, sites: &[u32]) -> u32 {
    let record = u32::try_from(c.num_qubits).unwrap();
    c.num_qubits += 1;
    c.initial_preps.push(None);
    if x_basis {
        gate(c, Gate::H, &[record]);
        for &q in sites {
            gate(c, Gate::CX, &[record, q]);
        }
        gate(c, Gate::H, &[record]);
    } else {
        for &q in sites {
            gate(c, Gate::CX, &[q, record]);
        }
    }
    record
}

fn patch_sites(offset: u32, sites: &[u32]) -> Vec<u32> {
    sites.iter().map(|q| q + offset).collect()
}

fn run(measure_one_logical_z: bool) -> ([usize; 4], usize) {
    let mut c = Circuit::new(18);
    for q in 0..18 {
        gate(&mut c, Gate::H, &[q]);
    }
    // Prepare |+_L> on each patch. Each correction flips only its own Z check.
    for offset in [0, 9] {
        for (sites, correction) in Z_CHECKS.iter().zip([0, 2, 6, 7]) {
            let bit = check(&mut c, false, &patch_sites(offset, sites));
            gate(&mut c, Gate::CX, &[bit, offset + correction]);
        }
    }
    let mut quiet = Vec::new();
    let mut seam = Vec::new();
    for _ in 0..3 {
        for offset in [0, 9] {
            for sites in Z_CHECKS {
                quiet.push(check(&mut c, false, &patch_sites(offset, sites)));
            }
            for sites in &X_CHECKS[..3] {
                quiet.push(check(&mut c, true, &patch_sites(offset, sites)));
            }
        }
        // Fuse the facing X checks. The two new Z checks tile both edge strings.
        quiet.push(check(&mut c, true, &[7, 8, 16, 17]));
        seam.push([
            check(&mut c, false, &[6, 7, 15, 16]),
            check(&mut c, false, &[8, 17]),
        ]);
    }
    // Split by restoring the two original X checks. Their product was fixed
    // during the merge. Z on each outer corner restores its patch's + frame.
    let split = [check(&mut c, true, &[7, 8]), check(&mut c, true, &[16, 17])];
    for (bit, corner) in split.into_iter().zip([8, 17]) {
        gate(&mut c, Gate::H, &[corner]);
        gate(&mut c, Gate::CX, &[bit, corner]);
        gate(&mut c, Gate::H, &[corner]);
    }
    for offset in [0, 9] {
        for (x, checks) in [(true, X_CHECKS), (false, Z_CHECKS)] {
            for sites in checks {
                quiet.push(check(&mut c, x, &patch_sites(offset, sites)));
            }
        }
    }
    // Use the far edges for terminal Z. Joint logical XX commutes with joint
    // logical ZZ, so both Bell-state witnesses can be checked on the same shot.
    // Negative control: leaking one patch's logical Z leaves the joint Z
    // parity intact but destroys the Bell pair's deterministic XX correlation.
    if measure_one_logical_z {
        check(&mut c, false, &[0, 1, 2]);
    }
    let zz = check(&mut c, false, &[0, 1, 2, 9, 10, 11]);
    let xx = check(&mut c, true, &[0, 3, 6, 9, 12, 15]);
    let state = c.run_stabilizer_prefix(c.steps.len()).unwrap();
    let mut counts = [0; 4];
    let mut xx_odd = 0;
    for sample in state.sample(1024, 20261201) {
        let bit = |q: u32| ((sample >> q) & 1) as usize;
        assert!(quiet.iter().all(|&q| bit(q) == 0));
        assert_eq!(bit(split[0]), bit(split[1]));
        let [a, b] = seam[0].map(bit);
        for round in &seam[1..] {
            assert_eq!(round.map(bit), [a, b]);
        }
        assert_eq!(bit(zz), a ^ b);
        xx_odd += bit(xx);
        counts[a * 2 + b] += 1;
    }
    assert!(counts.iter().all(|&n| n > 0));
    (counts, xx_odd)
}

fn main() {
    let (counts, xx_odd) = run(false);
    assert_eq!(xx_odd, 0);
    let (_, disturbed_xx_odd) = run(true);
    assert!((1..1024).contains(&disturbed_xx_odd));
    println!("Shots by seam record [00, 01, 10, 11]: {counts:?}");
    println!("Odd logical XX: {xx_odd}/1024 intact, {disturbed_xx_odd}/1024 after measuring one logical Z");
}
