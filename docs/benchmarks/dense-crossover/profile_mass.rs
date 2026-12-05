//! Time a repeated public call, excluding input preparation. Pass an angle
//! frame saved by capture_trial.py, or "mixed" for the 12-wire seed-311 case.
#[allow(dead_code)]
mod controls {
    include!("small_factors.rs");

    pub fn mixed() -> Circuit {
        fixture(12, 311, "boundary")
    }
}
use quantsim_core::ry_preparation::RyPreparation;
use std::{env, fs, hint::black_box, time::Instant};

fn time<T>(iters: u32, mut run: impl FnMut() -> T) {
    assert!(iters > 0);
    let start = Instant::now();
    for _ in 0..iters {
        black_box(run());
    }
    println!("{}", start.elapsed().as_secs_f64() * 1e3 / f64::from(iters));
}

fn main() {
    let case = env::args().nth(1).expect("angle frame path or mixed");
    let iters = env::args().nth(2).map(|s| s.parse::<u32>().unwrap());
    if case == "mixed" {
        let c = controls::mixed();
        time(iters.unwrap_or(500), || {
            c.run_grouped_prefix(c.steps.len()).unwrap()
        });
    } else {
        let bytes = fs::read(case).unwrap();
        let (angles, tail) = bytes.as_chunks::<8>();
        assert!(tail.is_empty());
        let angles: Vec<_> = angles.iter().copied().map(f64::from_le_bytes).collect();
        let plan = RyPreparation::new(&angles).unwrap();
        let c = plan.circuit();
        let addresses: Vec<_> = (0..=angles.len()).map(Into::into).collect();
        time(iters.unwrap_or(15), || {
            c.amplitudes_prefix(c.steps.len(), &addresses).unwrap()
        });
    }
}
