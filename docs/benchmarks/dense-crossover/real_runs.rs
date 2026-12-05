#[allow(dead_code)]
mod controls {
    include!("small_factors.rs");
    pub fn make(n: u32, seed: u64, family: &str) -> Circuit {
        if matches!(family, "exchange" | "matrix" | "coupled") {
            return fixture(n, seed, family);
        }
        let mut c = fixture(n, seed, "boundary");
        if family == "mixed" {
            return c;
        }
        let mut rng = seed;
        c.steps.truncate((2 * n - 1) as usize);
        for j in 0..150 {
            let a = next(&mut rng) % n;
            let b = (a + 1 + next(&mut rng) % (n - 1)) % n;
            let angle = next(&mut rng) as i32 as f32 * 5e-10;
            let op = match next(&mut rng) % 4 {
                _ if family == "phase" && j == 75 => Operation::new(Gate::Rz, vec![a], vec![angle]),
                _ if family == "short" && j % 6 == 5 => {
                    Operation::new(Gate::CZ, vec![a, b], vec![])
                }
                _ if family == "relabel" && j % 6 == 5 => {
                    Operation::new(Gate::SWAP, vec![a, b], vec![])
                }
                0 => Operation::new(Gate::H, vec![a], vec![]),
                1 => Operation::new(Gate::CX, vec![a, b], vec![]),
                _ => Operation::new(Gate::Ry, vec![a], vec![angle]),
            };
            c.steps.push(vec![op]);
        }
        c
    }
}
use std::{
    fs::File,
    hint::black_box,
    io::{BufWriter, Write},
    time::Instant,
};
fn main() {
    let mut out = BufWriter::new(File::create(std::env::args().nth(1).unwrap()).unwrap());
    for n in [8, 9, 12, 15, 16] {
        for seed in [53, 197, 311] {
            for family in ["real", "phase", "short", "relabel", "mixed"] {
                let c = controls::make(n, seed, family);
                let run = || c.run_grouped_prefix(c.steps.len()).unwrap();
                let state = run();
                let start = Instant::now();
                let repeats = if n <= 12 { 20 } else { 4 };
                for _ in 0..repeats {
                    black_box(run());
                }
                println!(
                    "{n},{seed},{family},{}",
                    start.elapsed().as_secs_f64() * 1000. / repeats as f64
                );
                for i in 0..1u128 << n {
                    let z = state.amplitude(i).unwrap();
                    out.write_all(&z.re.to_le_bytes()).unwrap();
                    out.write_all(&z.im.to_le_bytes()).unwrap();
                }
                writeln!(out, "{:?}", state.sample_wide(256, 42)).unwrap();
            }
        }
    }
}
