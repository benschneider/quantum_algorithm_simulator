//! Public grouped execution and readout probe for run-grouped-lookup.py.
use quantsim_core::{
    circuit::Circuit,
    core::compact::CompactState,
    types::{Gate, Operation},
    BasisIndex,
};
use rand::{rngs::StdRng, Rng, SeedableRng};
use std::{
    env,
    fs::File,
    io::{BufWriter, Write},
    time::Instant,
};

fn main() {
    let args: Vec<_> = env::args().collect();
    let (shape, mode) = (&*args[1], &*args[4]);
    let n: usize = args[2].parse().unwrap();
    let edges: usize = args[3].parse().unwrap();
    let seed: u64 = args[5].parse().unwrap();
    let mut c = Circuit::new(n);
    let mut signs = StdRng::seed_from_u64(seed);
    let mut edge_rng = StdRng::seed_from_u64(seed + 1177);
    c.steps.push(
        (0..n)
            .map(|q| Operation::new(Gate::H, vec![q as u32], vec![]))
            .collect(),
    );
    c.steps.push(
        (0..n)
            .filter(|_| signs.gen::<bool>())
            .map(|q| Operation::new(Gate::Z, vec![q as u32], vec![]))
            .collect(),
    );
    for e in 0..edges {
        let pair = match shape {
            "star" => [0, e + 1],
            "chain" => [e, e + 1],
            "pairs" | "split-pairs" => [2 * e, 2 * e + 1],
            _ => unreachable!(),
        };
        let turn = if edge_rng.gen::<bool>() { 0.5 } else { -0.5 };
        c.steps.push(vec![Operation::new(
            Gate::CZPow,
            pair.map(|q| q as u32).to_vec(),
            vec![turn],
        )]);
        if shape == "split-pairs" {
            c.steps.push(vec![Operation::new(
                Gate::CZPow,
                pair.map(|q| q as u32).to_vec(),
                vec![-turn],
            )]);
        }
    }
    if edges != 0 {
        c.steps.push(vec![
            Operation::new(Gate::H, vec![0], vec![]),
            Operation::new(Gate::H, vec![1], vec![]),
        ]);
    }

    let build = || match mode {
        "grouped" => c.run_grouped_prefix(c.steps.len()).unwrap(),
        "auto" => match c.run_compact_prefix(c.steps.len()).unwrap() {
            CompactState::Grouped(g) => g,
            _ => panic!("expected a grouped state for {shape}"),
        },
        _ => unreachable!(),
    };
    // Batched preparations on narrow registers reduce timer noise.
    let repeats = if n <= 100 && edges < 15 { 21 } else { 1 };
    let mut times = Vec::with_capacity(repeats);
    let start = Instant::now();
    let mut g = build();
    times.push(start.elapsed().as_nanos());
    for _ in 1..repeats {
        drop(g);
        let start = Instant::now();
        g = build();
        times.push(start.elapsed().as_nanos());
    }
    times.sort_unstable();
    let mut rng = StdRng::seed_from_u64(99);
    let mut buf = vec![0u8; n.div_ceil(8)];
    let addresses: Vec<_> = (0..256)
        .map(|_| {
            rng.fill(buf.as_mut_slice());
            if n % 8 != 0 {
                *buf.last_mut().unwrap() &= (1 << (n % 8)) - 1;
            }
            BasisIndex::from_bytes_le(&buf)
        })
        .collect();
    let start = Instant::now();
    let amps = addresses
        .iter()
        .map(|addr| g.amplitude_wide(addr).unwrap())
        .collect::<Vec<_>>();
    let lookup = start.elapsed().as_nanos();
    let start = Instant::now();
    let shots = g.sample_wide(256, 42);
    let sample = start.elapsed().as_nanos();

    // Compare bytes between executables: includes complex signs, seeded order
    // and factor-local wire order; wide underflow is counted separately.
    let mut out = BufWriter::new(File::create(&args[6]).unwrap());
    for a in &amps {
        assert!(a.re.is_finite() && a.im.is_finite());
        out.write_all(&a.re.to_le_bytes()).unwrap();
        out.write_all(&a.im.to_le_bytes()).unwrap();
    }
    for bits in &shots {
        let mut bytes = bits.to_bytes_le();
        bytes.resize(buf.len(), 0);
        out.write_all(&bytes).unwrap();
    }
    for q in (0..n.min(32)).map(|i| i * (n - 1) / (n.min(32) - 1)) {
        out.write_all(&g.probability_one(q).unwrap().to_le_bytes())
            .unwrap();
        let wires = g.group_wires(q).unwrap();
        out.write_all(&(wires.len() as u32).to_le_bytes()).unwrap();
        for wire in wires {
            out.write_all(&wire.to_le_bytes()).unwrap();
        }
    }
    let phase = g.reference_phase();
    write!(
        out,
        "{:?} {:?} {:?}",
        phase.re.to_bits(),
        phase.im.to_bits(),
        g.basis_slice_wide()
    )
    .unwrap();
    out.flush().unwrap();
    println!(
        "{},{},{},{},{},{}",
        times[repeats / 2],
        lookup,
        sample,
        g.stored_amplitudes(),
        g.largest_group_size(),
        amps.iter().filter(|a| a.re != 0. || a.im != 0.).count()
    );
}
