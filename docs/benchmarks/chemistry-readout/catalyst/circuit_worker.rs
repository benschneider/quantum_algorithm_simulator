//! Public circuit prefix benchmark for affine evolution and automatic amplitude lookup.
mod trace_helpers;
use quantsim_core::{
    core::{
        circuit::Circuit,
        types::{Gate, Operation},
    },
    BasisIndex as B,
};
use std::{
    io::{self, Write},
    time::Instant,
};
use trace_helpers::*;
fn main() {
    let args = std::env::args().collect::<Vec<_>>();
    let text = std::fs::read_to_string(&args[1]).unwrap();
    let mut lines = text.lines();
    let width = lines.next().unwrap().parse().unwrap();
    let mut c = Circuit::new(width);
    let addresses: Vec<B> = lines
        .next()
        .unwrap()
        .split_whitespace()
        .map(|x| x.parse().unwrap())
        .collect();
    for line in lines {
        let mut it = line.split_whitespace();
        let name = it.next().unwrap();
        let g: Gate = serde_json::from_str(&format!("\"{name}\"")).unwrap();
        let par = it.next().unwrap();
        let p = if par == "-" {
            vec![]
        } else {
            vec![par.parse().unwrap()]
        };
        let w = it.map(|v| v.parse().unwrap()).collect();
        c.steps.push(vec![Operation::new(g, w, p)]);
    }
    let mode = &args[2];
    let end = c.steps.len();
    let limit = 1 << 22;
    let mut out = io::BufWriter::new(io::stdout().lock());
    if mode == "trace" || mode == "final" {
        for step in (if mode == "trace" { 1 } else { end })..=end {
            let state = c.run_pauli_sector_prefix(step, limit).unwrap();
            trace(&mut out, &state);
            if step == end {
                for v in state.sample_wide(4096, 311) {
                    word(&mut out, u64::try_from(v).unwrap());
                }
                use rand::{rngs::StdRng, Rng, SeedableRng};
                let mut rng = StdRng::seed_from_u64(311);
                for _ in 0..4096 {
                    word(&mut out, rng.gen::<f64>().to_bits());
                }
            }
        }
        return;
    }
    let start = Instant::now();
    let (path, v) = if mode == "chunked" {
        let mut v = Vec::with_capacity(addresses.len());
        for chunk in addresses.chunks(16384) {
            let batch = c.amplitudes_prefix(end, chunk).unwrap();
            assert_eq!(format!("{:?}", batch.method()), "PartialPaths");
            v.extend_from_slice(batch.amplitudes());
        }
        ("Chunked".into(), v)
    } else if mode == "auto" || mode == "mono" {
        let batch = if mode == "mono" {
            c.amplitudes_monomial_prefix(end, &addresses)
        } else {
            c.amplitudes_prefix(end, &addresses)
        }
        .unwrap();
        (format!("{:?}", batch.method()), batch.amplitudes().to_vec())
    } else {
        let s = c.run_pauli_sector_prefix(end, limit).unwrap();
        let v = addresses.iter().map(|a| s.amplitude(a).unwrap()).collect();
        (format!("rank{}", s.sector().rank()), v)
    };
    let t = start.elapsed().as_secs_f64();
    let rss = peak();
    writeln!(out, "{path},{t},{rss}").unwrap();
    for a in v {
        word(&mut out, a.re.to_bits());
        word(&mut out, a.im.to_bits());
    }
}
