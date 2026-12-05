#[allow(dead_code)]
mod fixture {
    include!("small_factors.rs");
    pub fn make(n: u32, seed: u64, f: &str) -> Circuit {
        fixture(n, seed, f)
    }
}
use std::{hint::black_box, time::Instant};
fn main() {
    let mut args = std::env::args().skip(1);
    let n = args.next().unwrap().parse::<u32>().unwrap();
    let iters = args.next().unwrap().parse::<usize>().unwrap();
    for family in args {
        for seed in [53, 197, 311] {
            let c = fixture::make(n, seed, &family);
            for i in 0..=iters {
                let start = Instant::now();
                let state = c.run_grouped_prefix(c.steps.len()).unwrap();
                let elapsed = start.elapsed().as_secs_f64() * 1000.;
                black_box(state);
                if i > 0 {
                    println!("{family},{seed},{i},{elapsed}");
                }
            }
        }
    }
}
