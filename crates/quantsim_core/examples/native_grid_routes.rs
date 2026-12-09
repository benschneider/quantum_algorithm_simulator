//! Exercise the public planners on a phase-decorated five-by-eight grid.
//! Arguments: base|angle|czpow|diagonal-fsim|fsim|far-fsim, logical|shuffled, compact|compact256|full|batch.
use num_complex::Complex64;
use quantsim_core::{
    circuit::Circuit,
    core::compact::CompactState,
    types::{Gate, Operation},
    BasisIndex,
};
use serde_json::json;
use std::{env, time::Instant};

const WIRES: u32 = 40;
const PROBE: u32 = 19;

fn physical_wire(q: u32, shuffled: bool) -> u32 {
    if shuffled {
        (17 * q + 3) % WIRES
    } else {
        q
    }
}

fn power(q: u32, edit: &str) -> f32 {
    if edit == "angle" && q == PROBE {
        -0.107
    } else {
        (((q as f64 + 1.).sqrt() / 7.) / std::f64::consts::PI) as f32
    }
}

fn edges(edit: &str) -> Vec<(u32, u32)> {
    let mut edges = Vec::new();
    for row in 0..5 {
        for col in 0..7 {
            let a = 8 * row + col;
            edges.push(if edit == "far-fsim" && a == 18 {
                (3, 19)
            } else {
                (a, a + 1)
            });
        }
    }
    for row in 0..4 {
        for j in 0..5 {
            let a = 8 * row + (3 * j + row) % 8;
            edges.push((a, a + 8));
        }
    }
    edges
}

fn circuit(edit: &str, shuffled: bool, edges: &[(u32, u32)]) -> Circuit {
    let wire = |q| physical_wire(q, shuffled);
    let mut circuit = Circuit::new(WIRES as usize);
    circuit.steps.push(
        (0..WIRES)
            .map(|q| Operation::new(Gate::H, vec![wire(q)], vec![]))
            .collect(),
    );
    circuit.steps.push(
        (0..WIRES)
            .map(|q| Operation::new(Gate::ZPow, vec![wire(q)], vec![power(q, edit)]))
            .collect(),
    );
    for (i, &(a, b)) in edges.iter().enumerate() {
        let (gate, params) = match (i + 1 == edges.len(), edit) {
            (true, "czpow") => (Gate::CZPow, vec![-0.375]),
            (_, "far-fsim") if (a, b) == (3, 19) => (Gate::FSim, vec![0.31, -0.47]),
            (true, "diagonal-fsim") => (Gate::FSim, vec![0., -0.47]),
            (true, "fsim") => (Gate::FSim, vec![0.31, -0.47]),
            _ => (Gate::CZ, vec![]),
        };
        circuit
            .steps
            .push(vec![Operation::new(gate, vec![wire(a), wire(b)], params)]);
    }
    circuit
        .steps
        .push(vec![Operation::new(Gate::H, vec![wire(PROBE)], vec![])]);
    circuit
}

// Calculate the physical complex amplitude by summing the two inputs to the
// last H and, for fSim, up to two inputs to its single-excitation block.
fn reference(x: u64, edit: &str, edges: &[(u32, u32)]) -> Complex64 {
    let edited = if edit == "far-fsim" {
        edges.iter().position(|edge| *edge == (3, 19)).unwrap()
    } else {
        edges.len() - 1
    };
    let (a, b) = edges[edited];
    let bit = |z: u64, q: u32| (z >> q) & 1;
    let sign = |z, edges: &[(u32, u32)]| {
        if edges
            .iter()
            .fold(0, |parity, &(u, v)| parity ^ (bit(z, u) & bit(z, v)))
            == 0
        {
            1.
        } else {
            -1.
        }
    };
    let incoming = |z| {
        let angle: f64 = (0..WIRES)
            .map(|q| bit(z, q) as f64 * f64::from(power(q, edit)) * std::f64::consts::PI)
            .sum();
        Complex64::from_polar(sign(z, &edges[..edited]), angle)
    };
    let final_pair = |z| {
        let v = incoming(z);
        let pair = match (bit(z, a) + bit(z, b), edit) {
            (2, "diagonal-fsim" | "fsim" | "far-fsim") => {
                v * Complex64::from_polar(1., -f64::from(-0.47_f32))
            }
            (1, "fsim" | "far-fsim") => {
                let theta = f64::from(0.31_f32);
                theta.cos() * v
                    + Complex64::new(0., -theta.sin()) * incoming(z ^ (1 << a) ^ (1 << b))
            }
            (2, "czpow") => v * Complex64::from_polar(1., -0.375 * std::f64::consts::PI),
            (2, _) => -v,
            _ => v,
        };
        pair * sign(z, &edges[edited + 1..])
    };
    let low = x & !(1 << PROBE);
    let sign = if bit(x, PROBE) == 0 { 1. } else { -1. };
    (final_pair(low) + sign * final_pair(low | (1 << PROBE)))
        * 2_f64.powf(-(f64::from(WIRES) + 1.) / 2.)
}

fn main() {
    let args: Vec<_> = env::args().skip(1).collect();
    assert!(
        args.len() == 3
            && matches!(
                args[0].as_str(),
                "base" | "angle" | "czpow" | "diagonal-fsim" | "fsim" | "far-fsim"
            )
            && matches!(args[1].as_str(), "logical" | "shuffled")
            && matches!(
                args[2].as_str(),
                "compact" | "compact256" | "full" | "batch"
            ),
        "expected edit, ordering, route"
    );
    let (edit, shuffled) = (&args[0], args[1] == "shuffled");
    let edges = edges(edit);
    let c = circuit(edit, shuffled, &edges);
    let depth = c.steps.len();
    let logical: Vec<_> = (0..128u64)
        .map(|i| i.wrapping_mul(0x9e3779b97f4a7c15) & ((1 << WIRES) - 1))
        .collect();
    let expected: Vec<_> = logical
        .iter()
        .map(|&v| reference(v, edit, &edges))
        .collect();
    let indices: Vec<BasisIndex> = logical
        .iter()
        .map(|&v| {
            (0..WIRES)
                .fold(0u64, |n, q| {
                    n | (((v >> q) & 1) << physical_wire(q, shuffled))
                })
                .into()
        })
        .collect();
    let start = Instant::now();
    let mut report = json!({"edit":edit, "order":args[1],"query":args[2],"qubits":WIRES,"gates":c.steps.iter().map(Vec::len).sum::<usize>(),"addresses":indices.len()});
    let outcome = if args[2] != "batch" {
        match args[2].as_str() {
            "compact" => c.run_compact_prefix_with_budget(depth, Some(8 << 20)),
            "compact256" => c.run_compact_prefix_with_budget(depth, Some(256 << 20)),
            _ => c.run_compact_prefix_with_method(depth),
        }
        .map(|(planned, state)| {
            report["initial_plan"] = json!(format!("{planned:?}"));
            let read = |f: &dyn Fn(&BasisIndex) -> Option<Complex64>| {
                indices.iter().map(|i| f(i).unwrap()).collect::<Vec<_>>()
            };
            let (method, amps) = match state {
                CompactState::Grouped(s) => ("Grouped", read(&|i| s.amplitude_wide(i))),
                CompactState::CliffordDiagonal(s) => {
                    ("CliffordDiagonal", read(&|i| s.amplitude_wide(i)))
                }
                CompactState::PairedSite(s) => ("PairedSite", read(&|i| s.amplitude_wide(i))),
                CompactState::Product(s) => ("Product", read(&|i| s.amplitude_wide(i))),
                CompactState::Stabilizer(s) => {
                    let view = s.amplitude_view();
                    ("Stabilizer", read(&|i| view.amplitude_wide(i)))
                }
            };
            (method.to_string(), amps)
        })
    } else {
        c.amplitudes_prefix(depth, &indices)
            .map(|b| (format!("{:?}", b.method()), b.amplitudes().to_vec()))
    };
    report["seconds"] = json!(start.elapsed().as_secs_f64());
    match outcome {
        Ok((method, amps)) => {
            assert_eq!(amps.len(), expected.len());
            assert!(amps.iter().all(|z| z.is_finite()));
            let worst = amps
                .iter()
                .zip(&expected)
                .map(|(a, b)| (a - b).norm() * 2_f64.powi(20))
                .fold(0., f64::max);
            assert!(worst < 3e-5, "{edit} {} {method}: {worst}", args[1]);
            report["method"] = json!(method);
            report["max_scaled_amplitude_error"] = json!(worst);
        }
        Err(e) => {
            report["declined"] = json!(e.message);
            report["step"] = json!(e.step);
        }
    }
    // Query detailed planning diagnostics after the timed normal entry point.
    let plan = c.plan_compact_prefix(depth).unwrap();
    report["full_plan"] = json!(format!("{:?}", plan.method()));
    report["strip_workspace_bytes"] = json!(plan.strip_replay_workspace_bytes());
    println!("{report}");
}
