//! A fixed phase section queried in its final wire coordinates.
use super::*;
use quantsim_core::core::engine::QuantumState;
use rand::Rng;
use std::{hint::black_box, path::Path};

fn index(circuit: &Circuit, end: usize) -> quantsim_core::circuit::PhaseIndex {
    let (index, stop) = quantsim_core::circuit::PhaseIndex::prefix(circuit, end).unwrap();
    assert_eq!(stop, end);
    index
}

fn bench(
    build_us: f64,
    queries: &[usize],
    amplitude: impl Fn(usize) -> Complex32,
    export: impl FnOnce() -> Vec<Complex32>,
) {
    let start = Instant::now();
    for &index in queries {
        black_box(amplitude(black_box(index)));
    }
    let single_ns = start.elapsed().as_secs_f64() * 1e9 / queries.len() as f64;
    let mut output = vec![Complex32::default(); 1024];
    let start = Instant::now();
    for batch in queries.chunks_exact(1024) {
        for (z, &i) in output.iter_mut().zip(black_box(batch)) {
            *z = amplitude(i);
        }
        black_box(&output);
    }
    let batch_us = start.elapsed().as_secs_f64() * 1e6 / (queries.len() / 1024) as f64;
    let start = Instant::now();
    let full = export();
    black_box(&full);
    println!(
        "{build_us:.4},{single_ns:.4},{batch_us:.4},{:.4}",
        start.elapsed().as_secs_f64() * 1000.
    );
}

fn dump(dir: &Path, name: &str, values: &[Complex32]) {
    let mut out = std::io::BufWriter::new(std::fs::File::create(dir.join(name)).unwrap());
    for z in values {
        out.write_all(&z.re.to_le_bytes()).unwrap();
        out.write_all(&z.im.to_le_bytes()).unwrap();
    }
    out.flush().unwrap();
}

pub(super) fn probe(args: &[String], circuit: &Circuit) {
    let n = circuit.num_qubits;
    let dim = 1 << n;
    let end = circuit.steps.len();
    let mut rng = StdRng::seed_from_u64(314159);
    let queries: Vec<_> = (0..65536).map(|_| rng.gen_range(0..dim)).collect();
    let start = Instant::now();
    match args[1].as_str() {
        "section" => {
            let section = index(circuit, end);
            bench(
                start.elapsed().as_secs_f64() * 1e6,
                &queries,
                |i| section.amplitude(i).unwrap(),
                || section.materialize(),
            );
        }
        "labels" => {
            let d = Dictionary::build(circuit);
            let values = d.readout_palette();
            bench(
                start.elapsed().as_secs_f64() * 1e6,
                &queries,
                |i| values[d.labels[i] as usize],
                || d.labels.iter().map(|&id| values[id as usize]).collect(),
            );
        }
        "transition" => {
            let dir = Path::new(&args[6]);
            let q = (n / 2) as u32;
            let mut authored = circuit.clone();
            authored
                .steps
                .push(vec![Operation::new(Gate::H, vec![q], vec![])]);
            authored
                .steps
                .push(vec![Operation::new(Gate::CX, vec![q, 0], vec![])]);
            // Stop before the first column with an operation outside this phase section.
            let stop = 1 + authored.steps[1..]
                .iter()
                .take_while(|column| {
                    column.iter().all(|op| {
                        op.matrix.is_none()
                            && (op.id == Gate::CX
                                || (op.id == Gate::ZPow
                                    && op.params.as_slice()
                                        == [quantsim_core::types::Param::Scalar(0.25)]))
                    })
                })
                .count();
            assert_eq!(stop, end);
            dump(dir, "last-t", &index(&authored, stop - 1).materialize());
            let section = index(&authored, stop);
            let values = section.materialize();
            let reference = Dictionary::build(circuit).materialize();
            for (i, (&z, &expected)) in values.iter().zip(&reference).enumerate() {
                assert_eq!(z, expected);
                assert_eq!(section.amplitude(i).unwrap(), expected);
            }
            dump(dir, "last-cx", &values);
            let mut state = QuantumState::from_owned_vector(n, values).unwrap();
            let mut tail = Circuit::new(n);
            tail.steps = authored.steps.split_off(stop);
            assert!(tail.prepare_for_execution().is_empty());
            for (step, name) in tail.steps.iter().zip(["after-h", "after-cx"]) {
                for op in step {
                    state.apply_operation(op, &tail.registry);
                }
                dump(dir, name, state.state_vector.as_slice());
            }
        }
        _ => unreachable!(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn output_coordinates_follow_cx_and_wrap_past_64_terms() {
        let mut c = fixture(3, 0, "phase", 53);
        for _ in 0..65 {
            c.steps
                .push(vec![Operation::new(Gate::ZPow, vec![1], vec![0.25])]);
        }
        c.steps
            .push(vec![Operation::new(Gate::CX, vec![2, 1], vec![])]);
        for end in [1, 2, 65, 66, 67] {
            let mut prefix = c.clone();
            prefix.steps.truncate(end);
            let expected = Dictionary::build(&prefix).materialize();
            let section = index(&c, end);
            assert_eq!(section.materialize(), expected);
            for (i, &z) in expected.iter().enumerate() {
                assert_eq!(section.amplitude(i).unwrap(), z);
            }
        }
    }
}
