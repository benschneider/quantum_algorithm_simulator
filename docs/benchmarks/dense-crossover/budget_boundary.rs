//! Rejoin two or more detached leaves under a caller's dense-buffer limit.
#[allow(dead_code)]
#[path = "release_position.rs"]
mod position;
use quantsim_core::types::{Gate, Operation};
use std::{
    env,
    fs::File,
    io::{BufWriter, Write},
    time::Instant,
};

fn main() {
    let args: Vec<_> = env::args().collect();
    let n: u32 = args[1].parse().unwrap();
    let leaves: u32 = args[2].parse().unwrap();
    let limit: u64 = args[3].parse().unwrap();
    let mut c = position::fixture(n, n - 1, "zero");
    let last = n / 2 - 1;
    assert!(leaves > 0 && leaves <= last);
    for i in (1..leaves).chain(0..leaves) {
        c.steps
            .push(vec![Operation::new(Gate::CX, vec![0, last - i], vec![])]);
    }
    let start = Instant::now();
    match c.run_grouped_prefix_with_budget(c.steps.len(), Some(limit)) {
        Ok(s) => {
            println!("ok,{}", start.elapsed().as_secs_f64());
            assert_eq!(s.largest_group_size(), n as usize);
            if let Some(path) = args.get(4) {
                let mut out = BufWriter::new(File::create(path).unwrap());
                for i in 0..1u128 << n {
                    let z = s.amplitude(i).unwrap();
                    out.write_all(&z.re.to_le_bytes()).unwrap();
                    out.write_all(&z.im.to_le_bytes()).unwrap();
                }
                writeln!(out, "{:?}", s.sample_wide(256, 42)).unwrap();
                out.flush().unwrap();
            }
        }
        Err(e) => {
            assert!(e.message.contains("grouped dense-buffer limit"));
            println!("step{0},{1}", e.step, start.elapsed().as_secs_f64());
        }
    }
}
