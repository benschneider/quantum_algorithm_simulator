//! Diagnostic only. Compare a local ideal H formula with grouped normalization.
#[allow(dead_code)]
mod schedule_prefix;
use quantsim_core::{
    types::{Gate, Operation},
    BasisIndex,
};

fn main() {
    println!("width,queries,bitwise_different,max_abs,relative_batch_l2");
    for width in [12, 16, 20, 22] {
        let mut c = schedule_prefix::phase_sequence(width, "tilted");
        let end = (1u128 << width) - 1;
        let addresses: Vec<_> = (0..64).map(|i| end * i / 63).collect();
        let pairs: Vec<_> = addresses
            .iter()
            .flat_map(|x| [BasisIndex::from(*x & !1), BasisIndex::from(*x | 1)])
            .collect();
        let inputs = c.amplitudes_prefix(c.steps.len(), &pairs).unwrap();
        c.steps.push(vec![Operation::new(Gate::H, vec![0], vec![])]);
        let grouped = c.run_grouped_prefix(c.steps.len()).unwrap();
        let mut unequal = 0;
        let (mut worst, mut diff, mut mass) = (0f64, 0., 0.);
        for (&x, ab) in addresses.iter().zip(inputs.amplitudes().chunks_exact(2)) {
            let z = (if x & 1 == 0 {
                ab[0] + ab[1]
            } else {
                ab[0] - ab[1]
            }) * std::f64::consts::FRAC_1_SQRT_2;
            let r = grouped.amplitude(x).unwrap();
            unequal +=
                usize::from(z.re.to_bits() != r.re.to_bits() || z.im.to_bits() != r.im.to_bits());
            worst = worst.max((z - r).norm());
            diff += (z - r).norm_sqr();
            mass += r.norm_sqr();
        }
        println!("{width},64,{unequal},{worst:e},{:e}", (diff / mass).sqrt());
    }
}
