//! Repeated joint measurements on one immutable automatic paired-site state.
use quantsim_core::{
    circuit::Circuit,
    core::compact::CompactState,
    types::{Gate, Operation},
};
use std::{
    env,
    fs::File,
    io::{BufWriter, Write},
    time::Instant,
};

fn gate(c: &mut Circuit, g: Gate, wires: &[usize], params: &[f32]) {
    c.steps.push(vec![Operation::new(
        g,
        wires.iter().map(|&q| q as u32).collect(),
        params.to_vec(),
    )]);
}

fn circuit(n: usize, fixture: &str) -> Circuit {
    let mut c = Circuit::new(n);
    match fixture {
        "bell" => {
            for q in (0..n).step_by(2) {
                gate(&mut c, Gate::H, &[q], &[]);
                gate(&mut c, Gate::CX, &[q, q + 1], &[]);
            }
            for q in (2..n).step_by(2) {
                gate(&mut c, Gate::CZPow, &[q - 2, q], &[0.25]);
            }
        }
        "alternating" => {
            for q in 0..n {
                gate(&mut c, Gate::H, &[q], &[]);
            }
            for q in 1..n {
                gate(&mut c, Gate::CZPow, &[q - 1, q], &[0.5]);
            }
            for q in (1..n).step_by(2) {
                gate(&mut c, Gate::H, &[q], &[]);
            }
        }
        "chain" | "shallow" | "reverse" => {
            let rounds = if fixture == "shallow" { 1 } else { 4 };
            for layer in 0..rounds {
                for q in 0..n {
                    let angle = ((q * 7 + layer * 19) % 23 + 1) as f32 / 9.;
                    gate(&mut c, Gate::Ry, &[q], &[angle]);
                    gate(&mut c, Gate::Rz, &[q], &[angle * 0.75]);
                }
                for offset in [0, 1] {
                    for q in (offset..n - 1).step_by(2) {
                        let q = if fixture == "reverse" { n - 2 - q } else { q };
                        gate(&mut c, Gate::CX, &[q, q + 1], &[]);
                    }
                }
            }
        }
        _ => panic!("unknown fixture"),
    }
    c
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = env::args().skip(1).collect();
    if !(5..=6).contains(&args.len()) {
        return Err("usage: mps_sampling_probe FIXTURE WIDTH SHOTS BATCHES direct|prepared [verification file]".into());
    }
    let n: usize = args[1].parse()?;
    let count: u32 = args[2].parse()?;
    let batches: usize = args[3].parse()?;
    assert!(batches > 0 && n >= 4);
    let c = circuit(n, &args[0]);
    let start = Instant::now();
    let CompactState::PairedSite(state) =
        c.run_compact_prefix(c.steps.len()).map_err(|e| e.message)?
    else {
        return Err("expected paired-site MPS".into());
    };
    assert_eq!(state.uses_two_weight_readout(), args[0] == "alternating");
    let evolve = start.elapsed();
    let mut out = args
        .get(5)
        .map(File::create)
        .transpose()?
        .map(BufWriter::new);
    let prepare = Instant::now();
    let sampler = match args[4].as_str() {
        "direct" => None,
        "prepared" => Some(state.prepare_sampler()),
        _ => return Err("unknown readout".into()),
    };
    let extra = sampler.as_ref().map_or(0, |s| s.retained_tensor_bytes());
    let prep = prepare.elapsed();
    let mut first = std::time::Duration::ZERO;
    let mut rest = std::time::Duration::ZERO;
    for batch in 0..batches {
        let s = Instant::now();
        let seed = 42 + 117 * batch as u64;
        let got = match &sampler {
            Some(s) => s.sample_wide(count, seed),
            None => state.sample_wide(count, seed),
        };
        let time = s.elapsed();
        std::hint::black_box(&got);
        if batch == 0 {
            first = time;
        } else {
            rest += time;
        }
        if let Some(out) = &mut out {
            for shot in got {
                writeln!(out, "{batch} {shot:x}")?;
            }
        }
    }
    if let Some(mut out) = out {
        out.flush()?;
    }
    println!(
        "{},{n},{},{count},{batches},{},{},{extra},{:.6},{:.6},{:.6},{:.6}",
        args[0],
        args[4],
        state.max_bond(),
        state.retained_bytes(),
        evolve.as_secs_f64() * 1000.,
        prep.as_secs_f64() * 1000.,
        first.as_secs_f64() * 1000.,
        rest.as_secs_f64() * 1000.
    );
    Ok(())
}
