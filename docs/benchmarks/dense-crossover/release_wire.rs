//! Repeatedly attach and detach one wire from a sparse entangled factor.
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
fn main() {
    let reverse = env::args().nth(1).as_deref() == Some("reverse");
    let spread = reverse || env::args().nth(1).as_deref() == Some("spread");
    let mut out = env::args()
        .nth(1 + usize::from(spread))
        .map(|p| BufWriter::new(File::create(p).unwrap()));
    for n in [9u32, 12, 16, 18] {
        let cases = if spread {
            if n < 12 {
                continue;
            }
            vec![(true, 1), (true, 4), (true, 5), (true, 8), (true, n - 2)]
        } else {
            vec![(false, 0), (true, 0)]
        };
        for (offset, rotations) in cases {
            let mut c = Circuit::new(n as usize);
            c.steps
                .push(vec![Operation::new(Gate::Ry, vec![0], vec![0.71])]);
            for q in 1..n - 1 {
                if offset && q % 3 == 1 {
                    c.steps.push(vec![Operation::new(Gate::X, vec![q], vec![])]);
                }
                c.steps
                    .push(vec![Operation::new(Gate::CX, vec![0, q], vec![])]);
            }
            for q in 1..=rotations {
                let gate = if q % 2 == 0 { Gate::Ry } else { Gate::Rx };
                c.steps.push(vec![Operation::new(
                    gate,
                    vec![if reverse { n - 1 - q } else { q }],
                    vec![0.35 + q as f32 * 0.03],
                )]);
            }
            for _ in 0..24 {
                c.steps
                    .push(vec![Operation::new(Gate::CX, vec![0, n - 1], vec![])]);
            }
            for attached in [true, false] {
                let start = Instant::now();
                let state = c
                    .run_grouped_prefix(c.steps.len() - usize::from(attached))
                    .unwrap();
                let elapsed = start.elapsed().as_secs_f64();
                assert_eq!(
                    state.largest_group_size(),
                    n as usize - usize::from(!attached)
                );
                if spread {
                    println!("{n},{rotations},{attached},{elapsed}");
                } else {
                    println!("{n},{offset},{attached},{elapsed}");
                }
                if let Some(out) = out.as_mut() {
                    let mut occupied = 0;
                    for i in 0..1u128 << n {
                        let z = state.amplitude(i).unwrap();
                        occupied += usize::from(z.re != 0. || z.im != 0.);
                        out.write_all(&z.re.to_le_bytes()).unwrap();
                        out.write_all(&z.im.to_le_bytes()).unwrap();
                    }
                    assert_eq!(occupied, 2usize << rotations);
                    writeln!(out, "{:?}", state.sample_wide(256, 42)).unwrap();
                }
            }
        }
    }
}
