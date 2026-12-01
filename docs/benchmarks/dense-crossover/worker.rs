use quantsim_core::{
    circuit::{Circuit, RunOptions},
    core::{compact::CompactState, grouped::GroupedState},
    types::{Gate, Operation},
};
use std::{
    env, fs,
    io::{BufWriter, Write},
    time::Instant,
};

enum State {
    Dense(Vec<nalgebra::Complex<f32>>, Vec<f32>),
    Grouped(GroupedState),
}

impl State {
    fn amplitude(&self, i: usize) -> (f64, f64) {
        match self {
            Self::Dense(v, _) => (v[i].re.into(), v[i].im.into()),
            Self::Grouped(g) => {
                let z = g.amplitude(i as u128).unwrap();
                (z.re, z.im)
            }
        }
    }
}

fn main() {
    let args: Vec<_> = env::args().collect();
    let n: usize = args[1].parse().unwrap();
    let depth: usize = args[2].parse().unwrap();
    let route = &args[3];
    let mut circuit = Circuit::new(n);
    for line in fs::read_to_string(&args[4]).unwrap().lines() {
        let fields: Vec<_> = line.split_whitespace().collect();
        let layer: usize = fields[0].parse().unwrap();
        if layer >= 2 * depth {
            break;
        }
        if circuit.steps.len() == layer {
            circuit.steps.push(Vec::new());
        }
        let q: u32 = fields[2].parse().unwrap();
        let op = match fields[1] {
            "RX" | "RY" => Operation::new(
                if fields[1] == "RX" {
                    Gate::Rx
                } else {
                    Gate::Ry
                },
                vec![q],
                vec![fields[3].parse().unwrap()],
            ),
            "CX" => Operation::new(Gate::CX, vec![q, fields[3].parse().unwrap()], vec![]),
            _ => panic!("unknown operation"),
        };
        circuit.steps[layer].push(op);
    }
    let probes: Vec<usize> = fs::read_to_string(&args[5])
        .unwrap()
        .split_whitespace()
        .map(|s| s.parse().unwrap())
        .collect();
    let start = Instant::now();
    let state = if route == "dense" || (route == "auto" && n <= 21) {
        let result = circuit.run(&RunOptions::default());
        assert!(result.diagnostics.is_empty());
        State::Dense(
            result.final_state_vector.unwrap(),
            result.final_probabilities,
        )
    } else if route == "auto" {
        match circuit.run_compact_prefix(circuit.steps.len()).unwrap() {
            CompactState::Grouped(s) => State::Grouped(s),
            _ => panic!("unexpected automatic backend on crossover fixture"),
        }
    } else {
        assert_eq!(route, "grouped");
        State::Grouped(circuit.run_grouped_prefix(circuit.steps.len()).unwrap())
    };
    let run_time = start.elapsed();
    let start = Instant::now();
    let mut values = Vec::new();
    for &q in &[0, n / 2, n - 1] {
        values.push(match &state {
            State::Dense(_, ps) => ps
                .chunks_exact(2 << q)
                .flat_map(|c| &c[1 << q..])
                .map(|&p| f64::from(p))
                .sum(),
            State::Grouped(g) => f64::from(g.probability_one(q).unwrap()),
        });
    }
    for &i in &probes {
        let (re, im) = state.amplitude(i);
        values.extend([re, im]);
    }
    let query_time = start.elapsed();
    let (backend, group) = match &state {
        State::Dense(..) => ("dense", 0),
        State::Grouped(g) => ("grouped", g.largest_group_size()),
    };
    println!(
        "{backend},{group},{},{}",
        run_time.as_nanos(),
        query_time.as_nanos()
    );
    println!(
        "{}",
        values
            .iter()
            .map(f64::to_string)
            .collect::<Vec<_>>()
            .join(",")
    );
    if let Some(path) = args.get(6) {
        let mut out = BufWriter::new(fs::File::create(path).unwrap());
        for i in 0..1 << n {
            let (re, im) = state.amplitude(i);
            out.write_all(&re.to_le_bytes()).unwrap();
            out.write_all(&im.to_le_bytes()).unwrap();
        }
        out.flush().unwrap();
    }
}
