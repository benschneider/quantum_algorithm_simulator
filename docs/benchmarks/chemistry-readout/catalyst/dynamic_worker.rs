//! Native timing and trace worker for growing Pauli sectors.
use quantsim_core::{
    core::pauli_sector::{PauliSector, PauliSectorState},
    BasisIndex as B,
};
use std::{
    io::{self, Write},
    time::Instant,
};
mod trace_helpers;
use trace_helpers::*;
fn main() {
    let args = std::env::args().collect::<Vec<_>>();
    let input = std::fs::read_to_string(&args[1]).unwrap();
    let mut it = input.split_whitespace();
    let width: usize = it.next().unwrap().parse().unwrap();
    let origin: B = it.next().unwrap().parse().unwrap();
    let split: usize = it.next().unwrap().parse().unwrap();
    let mut gates = Vec::new();
    while let Some(x) = it.next() {
        gates.push((
            x.parse::<B>().unwrap(),
            it.next().unwrap().parse::<B>().unwrap(),
            it.next().unwrap().parse::<f64>().unwrap(),
        ));
    }
    let mut out = io::BufWriter::new(io::stdout().lock());
    let start = Instant::now();
    let flips = if args[2] != "dynamic" {
        gates
            .iter()
            .filter(|g| g.2 != 0.)
            .map(|g| g.0.clone())
            .collect()
    } else {
        Vec::new()
    };
    let plan = PauliSector::new(width, origin.clone(), &flips).unwrap();
    let mut s = if args[2] == "reserved" {
        let mut s = PauliSectorState::new(width, origin, 1 << 22).unwrap();
        s.reserve_rank(plan.rank()).unwrap();
        s
    } else {
        PauliSectorState::with_plan(plan, 1 << 22).unwrap()
    };
    let planned = start.elapsed().as_secs_f64();
    let mut prefix = (0., 0, 0.);
    let mut work = 0usize;
    for (index, (x, z, a)) in gates.iter().enumerate() {
        if index == split {
            prefix = (start.elapsed().as_secs_f64(), s.sector().rank(), peak());
        }
        s.rotate(x, z, *a).unwrap();
        work += s.amplitudes().len();
        if args[3] == "trace" {
            trace(&mut out, &s);
        }
    }
    let total = start.elapsed().as_secs_f64();
    let final_rss = peak();
    let read = Instant::now();
    let shots = s.sample_wide(4096, 311);
    let shot_s = read.elapsed().as_secs_f64();
    if args[3] == "timing" {
        writeln!(
            out,
            "{planned},{},{},{},{total},{},{final_rss},{work},{shot_s},{}",
            prefix.0,
            prefix.1,
            prefix.2,
            s.sector().rank(),
            peak()
        )
        .unwrap();
    } else {
        if args[3] == "final" {
            trace(&mut out, &s);
        }
        for shot in shots {
            word(&mut out, u64::try_from(shot).unwrap());
        }
        use rand::{rngs::StdRng, Rng, SeedableRng};
        let mut rng = StdRng::seed_from_u64(311);
        for _ in 0..4096 {
            word(&mut out, rng.gen::<f64>().to_bits());
        }
    }
}
