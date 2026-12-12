//! Compare Algorithm 2 of Bravyi, Gosset & Liu (arXiv:2112.08499) with the
//! existing joint samplers. The experimental route uses only public prefix
//! amplitude queries. Input is a zero-initialized circuit of built-in unitaries.
use num_complex::Complex64;
use quantsim_core::{
    circuit::{Circuit, CircuitData, RunOptions},
    core::compact::{AmplitudeBatchMethod, CompactState},
    types::{Gate, QubitPrep},
    BasisIndex,
};
use rand::{rngs::StdRng, Rng, SeedableRng};
use serde_json::{json, Value};
use std::{env, fs::File, ops::Range, time::Instant};

fn since_ms(start: Instant) -> f64 {
    start.elapsed().as_secs_f64() * 1000.
}

struct GateSteps {
    circuit: Circuit,
    groups: Vec<Range<usize>>,
    sectors: Option<Vec<GateSectors>>,
    split_query_size: Option<std::num::NonZeroUsize>,
    log_split_queries: bool,
}

// With the exterior bits fixed, a connected component of the gate's bipartite
// input/output support preserves total probability. Draw only within its output
// rows. For a one-row component unitarity makes the update deterministic.
struct GateSectors {
    wires: Vec<u32>,         // ascending physical order, most significant local bit first
    outputs: Vec<Vec<u128>>, // physical output offsets for each local input
}

impl GateSectors {
    fn prepare(c: &Circuit, op: &quantsim_core::types::Operation) -> Result<Self, String> {
        let mut wires = op.qubits.to_vec();
        wires.sort_unstable();
        let n = 1usize << wires.len();
        let offset = |row: usize| {
            wires.iter().rev().enumerate().fold(0u128, |bits, (i, q)| {
                bits | ((((row >> i) & 1) as u128) << q)
            })
        };
        // Fixed built-ins have known literal structural zeros. For rotations
        // use the whole family's possible support, even at a near-zero angle.
        let fixed = if op.params.is_empty() {
            Some(
                c.registry
                    .eval(&op.id, &op.params, &op.qubits)
                    .ok_or("missing gate matrix")?
                    .to_dmatrix(),
            )
        } else {
            None
        };
        let mut masks = vec![0u16; n];
        for (col, mask) in masks.iter_mut().enumerate() {
            for row in 0..n {
                let connected = if is_diagonal(&op.id) {
                    row == col
                } else if let Some(m) = &fixed {
                    let z = m[(row, col)];
                    z.re != 0. || z.im != 0.
                } else {
                    match op.id {
                        Gate::FSim => row == col || (row + col == 3 && (1..=2).contains(&row)),
                        Gate::CXPow | Gate::CYPow => {
                            let control = if op.qubits[0] < op.qubits[1] { 2 } else { 1 };
                            row == col || (row & col & control) != 0
                        }
                        _ => true,
                    }
                };
                if connected {
                    *mask |= 1 << row;
                }
            }
        }
        let mut outputs = Vec::with_capacity(n);
        for &start in &masks {
            let mut rows = start;
            loop {
                let prev = rows;
                for &other in &masks {
                    if other & rows != 0 {
                        rows |= other;
                    }
                }
                if rows == prev {
                    break;
                }
            }
            if rows == 0 {
                return Err("empty gate support".into());
            }
            outputs.push(
                (0..n)
                    .filter(|r| rows & (1 << r) != 0)
                    .map(offset)
                    .collect(),
            );
        }
        Ok(Self { wires, outputs })
    }

    fn outputs(&self, word: u128) -> &[u128] {
        let input = self
            .wires
            .iter()
            .fold(0usize, |index, q| (index << 1) | ((word >> q) & 1) as usize);
        &self.outputs[input]
    }
}

struct Transition {
    words: Vec<u128>,
    probabilities: Vec<f64>,
    amplitude_method: Option<AmplitudeBatchMethod>,
    split_queries: Vec<(usize, AmplitudeBatchMethod)>,
}

fn is_diagonal(gate: &Gate) -> bool {
    matches!(
        gate,
        Gate::Z
            | Gate::SqrtZ
            | Gate::Rz
            | Gate::ZPow
            | Gate::CZ
            | Gate::CZPow
            | Gate::CRz
            | Gate::CCZ
            | Gate::CCZPow
    )
}

fn probabilities(values: &[Complex64], t: usize, before: u128) -> Result<Vec<f64>, String> {
    let mut weights: Vec<_> = values.iter().map(|a| a.norm()).collect();
    let scale = weights.iter().copied().fold(0., f64::max);
    if scale == 0. || weights.iter().any(|v| !v.is_finite()) {
        return Err(format!(
            "undefined conditional after gate {t} on input {before}"
        ));
    }
    for w in &mut weights {
        *w = (*w / scale).powi(2);
    }
    let sum: f64 = weights.iter().sum();
    for w in &mut weights {
        *w /= sum;
    }
    Ok(weights)
}

fn draw_index(probabilities: &[f64], draw: f64) -> usize {
    let mut cumulative = 0.;
    let mut last_positive = 0;
    for (i, &p) in probabilities.iter().enumerate() {
        if p > 0. {
            last_positive = i;
            cumulative += p;
            if draw < cumulative {
                break;
            }
        }
    }
    last_positive
}

impl GateSteps {
    fn new(mut circuit: Circuit) -> Result<Self, String> {
        if circuit.initial_state.is_some()
            || circuit
                .initial_preps
                .iter()
                .flatten()
                .any(|p| !matches!(p, QubitPrep::Zero))
        {
            return Err("the experiment requires zero-initialized wires".into());
        }
        for gate in circuit.steps.iter().flatten() {
            if gate.qubits.is_empty()
                || gate.qubits.len() > 3
                || gate.matrix.is_some()
                || gate.id == Gate::Custom
            {
                return Err(
                    "the experiment requires built-in unitaries on one to three wires".into(),
                );
            }
        }
        // The paper conditions after each individual gate, including operations
        // sharing an authored timestep. Every earlier operation remains present.
        circuit.steps = circuit
            .steps
            .into_iter()
            .flatten()
            .map(|op| vec![op])
            .collect();
        circuit.sections.clear();
        Ok(Self {
            groups: (0..circuit.steps.len()).map(|t| t..t + 1).collect(),
            circuit,
            sectors: None,
            split_query_size: None,
            log_split_queries: false,
        })
    }

    fn with_sectors(mut self) -> Result<Self, String> {
        self.sectors = Some(
            self.circuit
                .steps
                .iter()
                .map(|step| GateSectors::prepare(&self.circuit, &step[0]))
                .collect::<Result<_, _>>()?,
        );
        Ok(self)
    }

    fn for_mode(circuit: Circuit, mode: &str, max_gates: usize) -> Result<Self, String> {
        if !mode.starts_with("joint") {
            let sampler = Self::new(circuit)?;
            return if mode.starts_with("sector") {
                sampler.with_sectors()
            } else {
                Ok(sampler)
            };
        }
        let lengths: Vec<_> = circuit.steps.iter().map(Vec::len).collect();
        let mut sampler = Self::new(circuit)?.with_sectors()?;
        let sectors = sampler.sectors.as_ref().unwrap();
        let max_outputs = |i: usize| sectors[i].outputs.iter().map(Vec::len).max().unwrap();
        sampler.groups.clear();
        let mut start = 0;
        for length in lengths {
            // Gates in a validated editor column act on disjoint wires.
            let end = start + length;
            while start < end {
                let mut next = start + 1;
                let mut rows = max_outputs(start);
                while next < end && next - start < max_gates {
                    rows *= max_outputs(next);
                    if rows > (1 << max_gates) {
                        break;
                    }
                    next += 1;
                }
                sampler.groups.push(start..next);
                start = next;
            }
        }
        Ok(sampler)
    }

    fn transition(&self, group: Range<usize>, before: u128) -> Result<Transition, String> {
        let t = group.end - 1;
        let ops = &self.circuit.steps[group.clone()];
        if ops.iter().all(|step| is_diagonal(&step[0].id)) {
            return Ok(Transition {
                words: vec![before],
                probabilities: vec![1.],
                amplitude_method: None,
                split_queries: Vec::new(),
            });
        }
        let mut words = vec![before];
        if let Some(sectors) = &self.sectors {
            // A tensor product of local sectors preserves their joint mass.
            // The probabilities inside that product can still be correlated.
            for gate in &sectors[group] {
                let mask = gate.wires.iter().fold(0, |m, q| m | (1u128 << q));
                let outputs = gate.outputs(before);
                let count = words.len();
                for i in 0..count {
                    let exterior = words[i] & !mask;
                    words[i] = exterior | outputs[0];
                    words.extend(outputs[1..].iter().map(|offset| exterior | offset));
                }
            }
        } else {
            let op = &ops[0][0];
            words[0] = op
                .qubits
                .iter()
                .fold(before, |word, q| word & !(1u128 << q));
            for q in &op.qubits {
                for i in 0..words.len() {
                    words.push(words[i] | (1u128 << q));
                }
            }
        }
        if words.len() == 1 {
            return Ok(Transition {
                words,
                probabilities: vec![1.],
                amplitude_method: None,
                split_queries: Vec::new(),
            });
        }
        let addresses: Vec<_> = words.iter().copied().map(BasisIndex::from).collect();
        if let Some(size) = self.split_query_size {
            let mut values = Vec::with_capacity(addresses.len());
            let mut split_queries = Vec::new();
            for (i, chunk) in addresses.chunks(size.get()).enumerate() {
                if self.log_split_queries {
                    eprintln!("query {t} {i} {} start", chunk.len());
                }
                let batch = self
                    .circuit
                    .amplitudes_prefix(t + 1, chunk)
                    .map_err(|e| e.message)?;
                if self.log_split_queries {
                    eprintln!("query {t} {i} {} {:?}", chunk.len(), batch.method());
                }
                values.extend_from_slice(batch.amplitudes());
                split_queries.push((chunk.len(), batch.method()));
            }
            return Ok(Transition {
                words,
                probabilities: probabilities(&values, t, before)?,
                amplitude_method: None,
                split_queries,
            });
        }
        let batch = self
            .circuit
            .amplitudes_prefix(t + 1, &addresses)
            .map_err(|e| e.message)?;
        let weights = probabilities(batch.amplitudes(), t, before)?;
        Ok(Transition {
            words,
            probabilities: weights,
            amplitude_method: Some(batch.method()),
            split_queries: Vec::new(),
        })
    }

    fn shot(&self, rng: &mut StdRng, mut trace: Option<&mut Vec<Value>>) -> Result<u128, String> {
        let mut word = 0;
        for group in &self.groups {
            let t = group.end - 1;
            let before = word;
            let Transition {
                words,
                probabilities: probs,
                amplitude_method,
                split_queries,
            } = self.transition(group.clone(), before)?;
            word = if words.len() == 1 {
                words[0]
            } else {
                words[draw_index(&probs, rng.gen())]
            };
            if let Some(log) = &mut trace {
                let mut entry = json!({"gate":t,"before":before,"words":words,"probabilities":probs,"after":word,"amplitude_method":amplitude_method.map(|m| format!("{m:?}"))});
                if self.split_query_size.is_some() {
                    entry["split_queries"] = json!(split_queries
                        .into_iter()
                        .map(|(rows, method)| json!({"rows":rows, "method": format!("{method:?}")}))
                        .collect::<Vec<_>>());
                }
                log.push(entry);
            }
        }
        Ok(word)
    }

    // Enumerate the transition law for validation only. No statistical error.
    fn laws(&self) -> Result<Vec<Vec<f64>>, String> {
        if self.circuit.num_qubits > 8 {
            return Err("law check limited to eight wires".into());
        }
        let mut prior = vec![0.; 1 << self.circuit.num_qubits];
        prior[0] = 1.;
        let mut laws = Vec::new();
        for group in &self.groups {
            let mut next = vec![0.; prior.len()];
            for (i, &mass) in prior.iter().enumerate().filter(|(_, p)| **p > 0.) {
                let Transition {
                    words,
                    probabilities: p,
                    ..
                } = self.transition(group.clone(), i as u128)?;
                for (w, p) in words.into_iter().zip(p) {
                    next[w as usize] += mass * p;
                }
            }
            laws.push(next.clone());
            prior = next;
        }
        Ok(laws)
    }
}

fn validate_patch(circuit: &Circuit) -> Result<(), String> {
    // JSON numeric results use 64-bit output words.
    if circuit.num_qubits > 64 {
        return Err("this experiment reports up to 64 wires".into());
    }
    for (t, column) in circuit.steps.iter().enumerate() {
        let mut used = 0u64;
        for op in column {
            let meta = circuit
                .registry
                .get_meta(&op.id)
                .ok_or("unregistered gate")?;
            if op.params.len() != meta.parameter_labels().len() {
                return Err(format!("invalid parameters at step {}", t + 1));
            }
            if op.qubits.len() != meta.arity.as_usize() {
                return Err(format!("invalid arity at step {}", t + 1));
            }
            for &q in &op.qubits {
                if q as usize >= circuit.num_qubits || used & (1u64 << q) != 0 {
                    return Err(format!("invalid or repeated wire {q} at step {}", t + 1));
                }
                used |= 1u64 << q;
            }
        }
    }
    Ok(())
}

fn main() -> Result<(), String> {
    let args: Vec<_> = env::args().skip(1).collect();
    let optional_size = args
        .get(1)
        .is_some_and(|mode| mode == "batched" || mode.starts_with("joint"));
    let split = args.get(1).is_some_and(|mode| mode == "joint-split-trace");
    let seeded_batch = args.get(1).is_some_and(|mode| mode == "joint-seeds");
    if ((split || seeded_batch) && args.len() != 6)
        || (!split && !seeded_batch && args.len() != 4 && !(args.len() == 5 && optional_size))
    {
        return Err(
            "expected CIRCUIT.json current|dense|bgl|batched|sectors|joint|trace|sector-trace|joint-trace|law|sector-law|joint-law SHOTS SEED [BATCH_SIZE or MAX_JOINT_GATES (1-4)], joint-serial-seeds SHOTS FIRST_SEED MAX_JOINT_GATES, joint-seeds SHOTS FIRST_SEED MAX_JOINT_GATES BATCH_SIZE, or joint-split-trace SHOTS SEED MAX_JOINT_GATES MAX_QUERY_ADDRESSES"
                .into(),
        );
    }
    let max_joint_gates = if args[1].starts_with("joint") {
        let width = args
            .get(4)
            .map(|s| s.parse::<usize>())
            .transpose()
            .map_err(|_| "invalid joint gate count")?
            .unwrap_or(2);
        if !(1..=4).contains(&width) {
            return Err("joint gate count must be 1 to 4".into());
        }
        width
    } else {
        1
    };
    let data: CircuitData =
        serde_json::from_reader(File::open(&args[0]).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
    let mut c = Circuit::new(data.num_qubits);
    c.update_from_data(data)?;
    validate_patch(&c)?;
    let nshots: u32 = args[2].parse().map_err(|_| "invalid shot count")?;
    if nshots == 0 {
        return Err("expected positive shot count".into());
    }
    let seed: u64 = args[3].parse().map_err(|_| "invalid seed")?;
    let start = Instant::now();
    let mut first_ms = None;
    let mut setup_ms = None;
    let mut trace = Vec::new();
    let (method, shots) = match args[1].as_str() {
        "law" | "sector-law" | "joint-law" => {
            let sampler = GateSteps::for_mode(c, &args[1], max_joint_gates)?;
            let ends: Vec<_> = sampler.groups.iter().map(|g| g.end).collect();
            println!("{}", json!({"laws":sampler.laws()?, "ends":ends}));
            return Ok(());
        }
        "joint-serial-seeds" | "joint-seeds" => {
            let sampler = c
                .prepare_gate_by_gate_sampler(c.steps.len())
                .map_err(|e| e.message)?;
            let limit = std::num::NonZeroUsize::new(max_joint_gates).unwrap();
            let seeds: Vec<_> = (0..nshots)
                .map(|i| seed.wrapping_add(u64::from(i)))
                .collect();
            setup_ms = Some(since_ms(start));
            let shots = if seeded_batch {
                let width = args[5]
                    .parse()
                    .map_err(|_| "expected a positive batch size")?;
                sampler
                    .sample_joint_seeds(&seeds, limit, width)
                    .map_err(|e| e.message)?
            } else {
                seeds
                    .iter()
                    .map(|&s| {
                        sampler
                            .sample_joint(1, s, limit)
                            .map(|words| words[0])
                            .map_err(|e| e.message)
                    })
                    .collect::<Result<Vec<_>, _>>()?
            };
            ("BGL joint independent seeds", shots)
        }
        "joint" => {
            let sampler = c
                .prepare_gate_by_gate_sampler(c.steps.len())
                .map_err(|e| e.message)?;
            let width = std::num::NonZeroUsize::new(max_joint_gates).unwrap();
            setup_ms = Some(since_ms(start));
            (
                "BGL joint sectors",
                sampler
                    .sample_joint(nshots, seed, width)
                    .map_err(|e| e.message)?,
            )
        }
        "batched" => {
            let max_batch = args
                .get(4)
                .map(|s| s.parse::<usize>())
                .transpose()
                .map_err(|_| "invalid batch size")?
                .unwrap_or(16);
            let width =
                std::num::NonZeroUsize::new(max_batch).ok_or("expected positive batch size")?;
            let sampler = c
                .prepare_gate_by_gate_sampler(c.steps.len())
                .map_err(|e| e.message)?;
            setup_ms = Some(since_ms(start));
            (
                "BGL batched",
                sampler.sample(nshots, seed, width).map_err(|e| e.message)?,
            )
        }
        "bgl" | "trace" | "sectors" | "sector-trace" | "joint-trace" | "joint-split-trace" => {
            let mut sampler = GateSteps::for_mode(c, &args[1], max_joint_gates)?;
            if split {
                sampler.split_query_size = Some(
                    args[5]
                        .parse()
                        .map_err(|_| "expected a positive query address limit")?,
                );
                sampler.log_split_queries = env::var_os("QUANTSIM_LOG_SPLIT_QUERIES").is_some();
            }
            let name = match args[1].as_str() {
                "joint-trace" => "BGL joint sectors",
                "joint-split-trace" => "BGL joint sectors with split queries",
                "sectors" | "sector-trace" => "BGL sectors",
                _ => "BGL",
            };
            let mut rng = StdRng::seed_from_u64(seed);
            let mut shots = Vec::with_capacity(nshots as usize);
            setup_ms = Some(since_ms(start));
            let draws = Instant::now();
            for i in 0..nshots {
                shots.push(
                    sampler.shot(&mut rng, args[1].ends_with("trace").then_some(&mut trace))?,
                );
                if i == 0 {
                    first_ms = Some(since_ms(draws));
                }
            }
            (name, shots)
        }
        "current" => {
            let state = c.run_compact_prefix(c.steps.len()).map_err(|e| e.message)?;
            setup_ms = Some(since_ms(start));
            let (method, outcomes) = match state {
                CompactState::Grouped(s) => ("Grouped", s.sample_wide(nshots, seed)),
                CompactState::Stabilizer(s) => ("Stabilizer", s.sample_wide(nshots, seed)),
                CompactState::Product(s) => ("Product", s.sample_wide(nshots, seed)),
                CompactState::PairedSite(s) => ("PairedSite", s.sample_wide(nshots, seed)),
                CompactState::CliffordDiagonal(s) => {
                    ("CliffordDiagonal", s.sample_wide(nshots, seed))
                }
            };
            (
                method,
                outcomes
                    .into_iter()
                    .map(|v| u128::try_from(v).unwrap())
                    .collect(),
            )
        }
        "dense" => {
            if c.num_qubits > 22 {
                return Err("dense benchmark limited to 22 wires".into());
            }
            let run = c.run(&RunOptions {
                shots: Some(nshots),
                rng_seed: Some(seed),
                ..Default::default()
            });
            if let Some(err) = run.diagnostics.first() {
                return Err(err.message.clone());
            }
            let shots = run
                .measurements
                .ok_or("missing dense measurements")?
                .into_iter()
                .map(|bits| {
                    bits.iter()
                        .enumerate()
                        .fold(0u128, |word, (q, &b)| word | (u128::from(b) << q))
                })
                .collect();
            ("Dense", shots)
        }
        _ => return Err("unknown method".into()),
    };
    let total_ms = since_ms(start);
    println!(
        "{}",
        json!({"method":method,"setup_ms":setup_ms,"first_ms":first_ms,"total_ms":total_ms,"shots":shots,"trace":trace})
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture(raw: &str) -> Circuit {
        let data: CircuitData = serde_json::from_str(raw).unwrap();
        let mut circuit = Circuit::new(data.num_qubits);
        circuit.update_from_data(data).unwrap();
        circuit
    }

    #[test]
    fn skipped_diagonal_still_interferes_at_the_next_mixing_gate() {
        let c = fixture(
            r#"{"num_qubits":2,"steps":[[{"id":"H","qubits":[0]},{"id":"X","qubits":[1]}],[{"id":"CZ","qubits":[0,1]}],[{"id":"H","qubits":[0]}]]}"#,
        );
        let bgl = GateSteps::new(c).unwrap();
        let laws = bgl.laws().unwrap();
        assert_eq!(laws.len(), 4);
        assert!(laws[3][3] > 1. - 1e-12);
        for seed in 0..4 {
            assert_eq!(bgl.shot(&mut StdRng::seed_from_u64(seed), None).unwrap(), 3);
        }
    }

    #[test]
    fn batched_conditionals_preserve_serial_order_across_chunks() {
        let c = fixture(
            r#"{"num_qubits":4,"steps":[[{"id":"H","qubits":[0]},{"id":"H","qubits":[2]}],[{"id":"CX","qubits":[0,3]}],[{"id":"FSim","qubits":[3,2],"params":[0.31,-0.2]}],[{"id":"CZ","qubits":[0,2]}],[{"id":"CCNOT","qubits":[3,0,1]}],[{"id":"Ry","qubits":[2],"params":[0.48]}]]}"#,
        );
        let batched = c.prepare_gate_by_gate_sampler(c.steps.len()).unwrap();
        let serial = GateSteps::new(c).unwrap();
        let mut rng = StdRng::seed_from_u64(311);
        let expected: Vec<_> = (0..37)
            .map(|_| serial.shot(&mut rng, None).unwrap())
            .collect();
        for width in [1, 4, 16, 64] {
            assert_eq!(
                batched
                    .sample(37, 311, std::num::NonZeroUsize::new(width).unwrap())
                    .unwrap(),
                expected
            );
        }
    }

    #[test]
    fn support_sectors_preserve_laws_and_phase_across_permutations() {
        let raw = r#"{"num_qubits":4,"steps":[
            [{"id":"Ry","qubits":[0],"params":[0.73]},{"id":"Ry","qubits":[2],"params":[1.1]}],
            [{"id":"H","qubits":[3]}],[{"id":"CX","qubits":[3,1]}],
            [{"id":"CCNOT","qubits":[3,0,1]}],[{"id":"CY","qubits":[2,0]}],
            [{"id":"SWAP","qubits":[0,1]}],[{"id":"MOVE","qubits":[2,3]}],
            [{"id":"CXPow","qubits":[1,0],"params":[0.32]}],
            [{"id":"FSim","qubits":[2,0],"params":[0.00000001,-0.6]}],
            [{"id":"FSim","qubits":[3,0],"params":[0.73,0.18]}],
            [{"id":"H","qubits":[1]},{"id":"H","qubits":[2]}]]}"#;
        let ordinary = GateSteps::new(fixture(raw)).unwrap().laws().unwrap();
        let sector = GateSteps::new(fixture(raw))
            .unwrap()
            .with_sectors()
            .unwrap();
        let restricted = sector.laws().unwrap();
        assert_eq!(ordinary.len(), restricted.len());
        for (index, (a, b)) in ordinary.iter().zip(restricted).enumerate() {
            assert_eq!(a.len(), b.len());
            for (p, q) in a.iter().zip(b) {
                assert!((p - q).abs() < 2e-7, "probability mismatch at gate {index}");
            }
        }
        // With a very small exchange angle the odd-parity block still retains
        // both physical rows. Equal bits pass through without a prefix lookup.
        let t = sector
            .circuit
            .steps
            .iter()
            .position(|s| s[0].id == Gate::FSim)
            .unwrap();
        assert_eq!(sector.sectors.as_ref().unwrap()[t].outputs(1).len(), 2);
        assert!(sector
            .transition(t..t + 1, 5)
            .unwrap()
            .amplitude_method
            .is_none());
    }

    #[test]
    fn deterministic_transitions_move_the_sampled_word() {
        let raw = r#"{"num_qubits":4,"steps":[
            [{"id":"X","qubits":[3]},{"id":"X","qubits":[2]}],
            [{"id":"CCNOT","qubits":[3,2,1]}],[{"id":"SWAP","qubits":[1,0]}],
            [{"id":"CX","qubits":[0,3]}]]}"#;
        for mode in ["sectors", "joint"] {
            let plan = GateSteps::for_mode(fixture(raw), mode, 4).unwrap();
            let mut rng = StdRng::seed_from_u64(991);
            let mut untouched = rng.clone();
            assert_eq!(plan.shot(&mut rng, None).unwrap(), 0b0101);
            assert_eq!(rng.gen::<u64>(), untouched.gen::<u64>());
        }
    }

    #[test]
    fn disjoint_gate_updates_preserve_joint_interference() {
        let raw = r#"{"num_qubits":4,"steps":[[{"id":"H","qubits":[0]}],
          [{"id":"CX","qubits":[0,3]}],[],
          [{"id":"H","qubits":[0]},{"id":"H","qubits":[3]},{"id":"X","qubits":[1]}],
          [{"id":"FSim","qubits":[3,2],"params":[0.31,-0.57]},{"id":"CY","qubits":[1,0]}],
          [{"id":"Ry","qubits":[1],"params":[0.43]}]]}"#;
        let circuit = fixture(raw);
        let public = circuit
            .prepare_gate_by_gate_sampler(circuit.steps.len())
            .unwrap();
        for width in 1..=4 {
            let diagnostic = GateSteps::for_mode(fixture(raw), "joint", width).unwrap();
            let mut rng = StdRng::seed_from_u64(778);
            let expected: Vec<_> = (0..43)
                .map(|_| diagnostic.shot(&mut rng, None).unwrap())
                .collect();
            assert_eq!(
                public
                    .sample_joint(43, 778, std::num::NonZeroUsize::new(width).unwrap())
                    .unwrap(),
                expected
            );
        }
        let control = GateSteps::new(fixture(raw)).unwrap().laws().unwrap();
        let joint = GateSteps::for_mode(fixture(raw), "joint", 2).unwrap();
        let ends: Vec<_> = joint.groups.iter().map(|g| g.end).collect();
        assert_eq!(ends, [1, 2, 4, 5, 7, 8]);
        let laws = joint.laws().unwrap();
        assert_eq!(laws.len(), ends.len());
        for (law, end) in laws.iter().zip(ends) {
            for (p, q) in law.iter().zip(&control[end - 1]) {
                assert!((p - q).abs() < 2e-7);
            }
        }
        // H on both members of a Bell pair preserves its correlated outcomes.
        assert!((laws[2][0] - 0.5).abs() < 1e-10 && (laws[2][9] - 0.5).abs() < 1e-10);
    }

    #[test]
    fn split_queries_normalize_across_unequal_chunks_and_draw_once() {
        let raw = r#"{"num_qubits":2,"steps":[
            [{"id":"Ry","qubits":[0],"params":[0.37]},{"id":"Ry","qubits":[1],"params":[1.93]}],
            [{"id":"CZ","qubits":[0,1]}],[{"id":"H","qubits":[0]},{"id":"H","qubits":[1]}]]}"#;
        let whole = GateSteps::for_mode(fixture(raw), "joint-trace", 2).unwrap();
        let mut split = GateSteps::for_mode(fixture(raw), "joint-split-trace", 2).unwrap();
        split.split_query_size = std::num::NonZeroUsize::new(3);
        let first = split.transition(split.groups[0].clone(), 0).unwrap();
        let sizes: Vec<_> = first.split_queries.iter().map(|(n, _)| *n).collect();
        assert_eq!(sizes, [3, 1]);
        let mut rng = StdRng::seed_from_u64(9719);
        let mut control = rng.clone();
        for _ in 0..32 {
            assert_eq!(
                split.shot(&mut rng, None).unwrap(),
                whole.shot(&mut control, None).unwrap()
            );
        }
        assert_eq!(rng.gen::<u64>(), control.gen::<u64>());
    }

    #[test]
    fn flattened_steps_keep_the_authored_conflict_check() {
        let c = fixture(
            r#"{"num_qubits":1,"steps":[[{"id":"Z","qubits":[0]},{"id":"H","qubits":[0]}]]}"#,
        );
        assert!(validate_patch(&c).is_err());
    }
}
