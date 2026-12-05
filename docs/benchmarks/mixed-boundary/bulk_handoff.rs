mod bulk_frame;
mod fixture;
use num_complex::Complex32;
use quantsim_core::{
    circuit::{Circuit, RunOptions, RunResult},
    core::compact::{CliffordDiagonalState, CompactState},
};
use std::{
    env, fs,
    io::{BufWriter, Write},
    time::Instant,
};

const SHOTS: u32 = 256;
const SHOT_SEED: u64 = 42;

fn prepare(circuit: &Circuit, depth: usize) -> CliffordDiagonalState {
    match circuit.run_compact_prefix(depth).unwrap() {
        CompactState::CliffordDiagonal(state) => state,
        _ => panic!("unexpected prefix solver"),
    }
}

fn export(
    circuit: &Circuit,
    depth: usize,
    state: &CliffordDiagonalState,
    mode: &str,
) -> Vec<Complex32> {
    let len = 1usize << circuit.num_qubits;
    let budget = len * size_of::<Complex32>();
    match mode {
        "scalar" => (0..len)
            .map(|i| {
                let z = state.amplitude(i as u128).unwrap();
                Complex32::new(z.re as f32, z.im as f32)
            })
            .collect(),
        "affine" => state.export_dense_f32(budget).unwrap(),
        "quadratic" => bulk_frame::export(circuit, depth, state, budget).unwrap(),
        _ => panic!("unknown export {mode}"),
    }
}

fn set_tail(circuit: &mut Circuit, depth: usize, input: Vec<Complex32>) {
    circuit.steps = circuit.steps.split_off(depth);
    circuit.initial_state = Some(input);
}

fn evolve(circuit: &Circuit, opts: &RunOptions) -> RunResult {
    let result = circuit.run(opts);
    assert!(result.diagnostics.is_empty(), "{:?}", result.diagnostics);
    result
}

fn compare(a: &[Complex32], b: &[Complex32]) -> (usize, usize, f32) {
    assert_eq!(a.len(), b.len());
    let mut changed = 0;
    let mut bits_changed = 0;
    let mut max_error = 0f32;
    for (x, y) in a.iter().zip(b) {
        assert!(x.is_finite() && y.is_finite());
        changed += usize::from(x != y);
        bits_changed +=
            usize::from(x.re.to_bits() != y.re.to_bits() || x.im.to_bits() != y.im.to_bits());
        max_error = max_error.max((*x - *y).norm());
    }
    (changed, bits_changed, max_error)
}

fn verify(circuit: Circuit, depth: usize) {
    let state = prepare(&circuit, depth);
    let reference_input = export(&circuit, depth, &state, "scalar");
    let opts = RunOptions {
        shots: Some(SHOTS),
        rng_seed: Some(SHOT_SEED),
        ..Default::default()
    };
    let mut reference_tail = circuit.clone();
    set_tail(&mut reference_tail, depth, reference_input);
    let reference = evolve(&reference_tail, &opts);
    let grouped = match circuit.run_compact_prefix(circuit.steps.len()).unwrap() {
        CompactState::Grouped(grouped) => grouped,
        _ => panic!("unexpected full-circuit solver"),
    };
    let grouped_shots = grouped.sample(SHOTS, SHOT_SEED);
    let dense_shots = reference.measurements.as_ref().unwrap();
    let grouped_matches = dense_shots
        .iter()
        .zip(grouped_shots)
        .filter(|(bits, grouped)| {
            let address = bits.iter().enumerate().fold(0u128, |value, (wire, &bit)| {
                value | (u128::from(bit) << wire)
            });
            address == *grouped
        })
        .count();
    for mode in ["affine", "quadratic"] {
        let input = export(&circuit, depth, &state, mode);
        let n = input.len();
        let (prefix_diff, prefix_bits, prefix_error) =
            compare(reference_tail.initial_state.as_ref().unwrap(), &input);
        let mut tail = circuit.clone();
        set_tail(&mut tail, depth, input);
        let result = evolve(&tail, &opts);
        let (final_diff, final_bits, final_error) = compare(
            reference.final_state_vector.as_ref().unwrap(),
            result.final_state_vector.as_ref().unwrap(),
        );
        let expected = reference.measurements.as_ref().unwrap();
        let measured = result.measurements.unwrap();
        assert_eq!(expected.len(), SHOTS as usize);
        assert_eq!(measured.len(), expected.len());
        let shots = expected
            .iter()
            .zip(&measured)
            .filter(|(a, b)| a == b)
            .count();
        assert_eq!(
            (prefix_bits, final_bits),
            (0, 0),
            "{mode} changed amplitude bits"
        );
        assert_eq!(shots, SHOTS as usize, "{mode} changed dense shots");
        println!("{mode},{n},{prefix_diff},{prefix_bits},{prefix_error:e},{final_diff},{final_bits},{final_error:e},{SHOT_SEED},{shots},{SHOTS},{grouped_matches}");
    }
}

fn main() {
    let args: Vec<_> = env::args().collect();
    let n = args[1].parse().unwrap();
    let mut circuit = fixture::circuit(n, &args[2]);
    let depth = args[3].parse().unwrap();
    let mode = &args[4];
    if mode == "remap" {
        let plan = circuit.terminal_basis_remap(depth).unwrap();
        let addresses = fs::read_to_string(&args[5]).unwrap();
        let mut output = BufWriter::new(std::io::stdout().lock());
        writeln!(output, "{}", plan.source_depth()).unwrap();
        for line in addresses.lines() {
            let index = line.parse::<quantsim_core::BasisIndex>().unwrap();
            writeln!(output, "{}", plan.source_index(&index).unwrap()).unwrap();
        }
        return;
    }
    if mode == "verify" {
        return verify(circuit, depth);
    }
    let probes = fixture::indices(n, &args[5]);
    let start = Instant::now();
    let mut prep_ms = 0.;
    let mut export_ms = 0.;
    let values: Vec<(f64, f64)> = if mode == "grouped" {
        let state = circuit.run_grouped_prefix(circuit.steps.len()).unwrap();
        probes
            .iter()
            .map(|&i| {
                let z = state.amplitude(i).unwrap();
                (z.re, z.im)
            })
            .collect()
    } else {
        if mode != "dense" {
            let state = prepare(&circuit, depth);
            prep_ms = start.elapsed().as_secs_f64() * 1e3;
            let t = Instant::now();
            let input = export(&circuit, depth, &state, mode);
            set_tail(&mut circuit, depth, input);
            export_ms = t.elapsed().as_secs_f64() * 1e3;
        }
        let state = evolve(&circuit, &Default::default())
            .final_state_vector
            .unwrap();
        probes
            .iter()
            .map(|&i| {
                let z = state[i as usize];
                (f64::from(z.re), f64::from(z.im))
            })
            .collect()
    };
    let total_ms = start.elapsed().as_secs_f64() * 1e3;
    let mut out = BufWriter::new(fs::File::create(&args[6]).unwrap());
    for (re, im) in values {
        out.write_all(&re.to_le_bytes()).unwrap();
        out.write_all(&im.to_le_bytes()).unwrap();
    }
    println!("{total_ms:.6},{prep_ms:.6},{export_ms:.6}");

    if let Some(shot_path) = args.get(7) {
        assert_eq!(mode, "affine");
        let mut output = BufWriter::new(fs::File::create(shot_path).unwrap());
        for seed in [42, 159, 1027] {
            let opts = RunOptions {
                shots: Some(SHOTS),
                rng_seed: Some(seed),
                ..RunOptions::default()
            };
            for bits in evolve(&circuit, &opts).measurements.unwrap() {
                let address = bits
                    .iter()
                    .enumerate()
                    .fold(0u128, |value, (q, &bit)| value | (u128::from(bit) << q));
                output.write_all(&address.to_le_bytes()).unwrap();
            }
        }
        output.flush().unwrap();
    }
}
