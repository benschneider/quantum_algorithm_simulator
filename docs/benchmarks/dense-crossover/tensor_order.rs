//! Join three independently populated complex factors with varying widths.
use quantsim_core::{
    circuit::Circuit,
    types::{Gate, Operation},
};
use std::{
    env,
    fs::File,
    io::{BufWriter, Write},
    time::Instant,
};
pub(crate) fn sizes(n: u32, case: u32) -> [u32; 3] {
    let large = n - 4;
    match case {
        0 => [large, 2, 2],
        1 => [2, large, 2],
        2 => [2, 2, large],
        3 => [n / 3, n / 3, n - 2 * (n / 3)],
        _ => panic!("expected size case 0 through 3"),
    }
}
pub(crate) fn fixture(n: u32, case: u32) -> Circuit {
    let [lo, mid, hi] = sizes(n, case);
    let mut c = Circuit::new(n as usize);
    // Build in reverse field order. The newest factor occupies the low bits.
    for (start, width) in [(lo + mid, hi), (lo, mid), (0, lo)] {
        for q in start..start + width {
            let gate = if q % 3 == 0 { Gate::Rx } else { Gate::Ry };
            c.steps.push(vec![Operation::new(
                gate,
                vec![q],
                vec![0.65 + 0.027 * q as f32],
            )]);
            if q > start {
                c.steps
                    .push(vec![Operation::new(Gate::CX, vec![start, q], vec![])]);
            }
        }
    }
    c.steps.push(vec![Operation::new(
        Gate::CCNOT,
        vec![lo, lo + mid, 0],
        vec![],
    )]);
    c
}
fn main() {
    let mut args = env::args().skip(1);
    let n: u32 = args.next().unwrap().parse().unwrap();
    let case: u32 = args.next().unwrap().parse().unwrap();
    let path = args.next();
    let c = fixture(n, case);
    let limit = 16 * ((1u64 << n) + sizes(n, case).iter().map(|s| 1u64 << s).sum::<u64>());
    if path.is_some() {
        let e = c
            .run_grouped_prefix_with_budget(c.steps.len(), Some(limit - 1))
            .unwrap_err();
        assert_eq!(e.step, c.steps.len() - 1);
    }
    let start = Instant::now();
    let state = c
        .run_grouped_prefix_with_budget(c.steps.len(), Some(limit))
        .unwrap();
    println!("{}", start.elapsed().as_secs_f64());
    assert_eq!(state.largest_group_size(), n as usize);
    if let Some(path) = path {
        let mut out = BufWriter::new(File::create(path).unwrap());
        for i in 0..1u128 << n {
            let z = state.amplitude(i).unwrap();
            assert!(z.re != 0. || z.im != 0.);
            out.write_all(&z.re.to_le_bytes()).unwrap();
            out.write_all(&z.im.to_le_bytes()).unwrap();
        }
        writeln!(out, "{:?}", state.sample_wide(256, 42)).unwrap();
    }
}
