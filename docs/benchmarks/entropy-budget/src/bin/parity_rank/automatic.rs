use super::{Op, Run};
use quantsim_core::{
    circuit::{Circuit, RunOptions},
    core::compact::CompactState,
    types::{Gate, Operation},
    BasisIndex,
};
use std::time::Instant;

pub fn author(n: usize, ops: &[Op]) -> Circuit {
    let mut circuit = Circuit::new(n);
    let mut layer = Vec::new();
    let mut occupied = vec![false; n];
    for &op in ops {
        if let Op::H(q) = op {
            if occupied[q] {
                circuit.steps.push(std::mem::take(&mut layer));
                occupied.fill(false);
            }
            occupied[q] = true;
            layer.push(Operation::new(Gate::H, vec![q as u32], vec![]));
            continue;
        }
        if !layer.is_empty() {
            circuit.steps.push(std::mem::take(&mut layer));
            occupied.fill(false);
        }
        let (gate, wires) = match op {
            Op::Cx(a, b) => (Gate::CX, vec![a as u32, b as u32]),
            Op::Z(q) => (Gate::Z, vec![q as u32]),
            Op::Cz(a, b) => (Gate::CZ, vec![a as u32, b as u32]),
            Op::Ccz(a, b, c) => (Gate::CCZ, vec![a as u32, b as u32, c as u32]),
            Op::H(_) => unreachable!(),
        };
        circuit
            .steps
            .push(vec![Operation::new(gate, wires, vec![])]);
    }
    if !layer.is_empty() {
        circuit.steps.push(layer);
    }
    circuit
}

fn ms(start: Instant) -> f64 {
    start.elapsed().as_secs_f64() * 1000.0
}

/// Diagnostic only. Replay the rank weights in the order exposed by an
/// independently evolved, single dense grouped factor. Separate factors
/// consume separate blocks of RNG draws, including deterministic factors.
pub fn grouped_draws(
    circuit: &Circuit,
    support: &[(u64, i64)],
    shots: usize,
    seed: u64,
) -> Result<Option<Vec<u64>>, String> {
    let state = circuit
        .run_compact_prefix(circuit.steps.len())
        .map_err(|e| e.message)?;
    let CompactState::Grouped(group) = state else {
        return Ok(None);
    };
    let wires = group.group_wires(0).ok_or("missing grouped factor")?;
    if wires.len() != circuit.num_qubits || group.stored_amplitudes() == 0 {
        return Ok(None);
    }
    ordered_draws(wires, support, shots, seed).map(Some)
}

/// Sample exact integer weights in a single factor's local wire order.
pub fn ordered_draws(
    wires: &[u32],
    support: &[(u64, i64)],
    shots: usize,
    seed: u64,
) -> Result<Vec<u64>, String> {
    use rand::{rngs::StdRng, Rng, SeedableRng};

    let mut cdf: Vec<_> = support
        .iter()
        .map(|&(global, coeff)| {
            let local = wires
                .iter()
                .enumerate()
                .fold(0_u64, |acc, (i, &q)| acc | (((global >> q) & 1) << i));
            (local, global, coeff * coeff)
        })
        .collect();
    cdf.sort_unstable_by_key(|&(local, _, _)| local);
    let mut total = 0;
    for (_, _, end) in &mut cdf {
        total += *end;
        *end = total;
    }
    if total == 0 {
        return Err("empty probability distribution".into());
    }
    let mut rng = StdRng::seed_from_u64(seed);
    Ok((0..shots)
        .map(|_| {
            let draw = rng.gen::<f64>() * total as f64;
            cdf[cdf.partition_point(|&(_, _, end)| (end as f64) <= draw)].1
        })
        .collect())
}

pub fn run(
    circuit: &Circuit,
    queries: &[u64],
    shots: usize,
    seed: u64,
    dense: bool,
) -> Result<Run, String> {
    let count = u32::try_from(shots).map_err(|_| "shot count exceeds u32")?;
    if dense {
        // This independent complex32 reference is only used at small widths.
        // Circuit::run includes requested measurements in the execution time.
        let start = Instant::now();
        let result = circuit.run(&RunOptions {
            shots: (count != 0).then_some(count),
            rng_seed: Some(seed),
            ..Default::default()
        });
        let build_ms = ms(start);
        if !result.diagnostics.is_empty() {
            return Err(format!("{:?}", result.diagnostics));
        }
        let state = result.final_state_vector.ok_or("missing dense state")?;
        let start = Instant::now();
        let amplitudes = queries
            .iter()
            .map(|&q| {
                state
                    .get(q as usize)
                    .map(|z| (f64::from(z.re), f64::from(z.im)))
                    .ok_or_else(|| format!("invalid address {q}"))
            })
            .collect::<Result<_, _>>()?;
        let lookup_ms = ms(start);
        let shots = result
            .measurements
            .unwrap_or_default()
            .iter()
            .map(|bits| {
                bits.iter()
                    .enumerate()
                    .fold(0, |addr, (i, &b)| addr | (u64::from(b) << i))
            })
            .collect();
        return Ok(Run {
            build_ms,
            lookup_ms,
            sample_ms: 0.0,
            amplitudes,
            shots,
            backend: "dense-f32".to_owned(),
        });
    }

    let start = Instant::now();
    let state = circuit
        .run_compact_prefix(circuit.steps.len())
        .map_err(|e| e.message)?;
    let build_ms = ms(start);
    let start = Instant::now();
    let stabilizer = match &state {
        CompactState::Stabilizer(s) => Some(s.amplitude_view()),
        _ => None,
    };
    let amplitudes = queries
        .iter()
        .map(|&address| {
            let q = u128::from(address);
            let z = match &state {
                CompactState::Grouped(s) => s.amplitude(q),
                CompactState::Product(s) => s.amplitude(q),
                CompactState::CliffordDiagonal(s) => s.amplitude(q),
                CompactState::Stabilizer(_) => stabilizer.as_ref().unwrap().amplitude(q),
                CompactState::PairedSite(s) => s.amplitude_wide(&BasisIndex::from(address)),
            }
            .ok_or_else(|| format!("invalid address {address}"))?;
            Ok::<_, String>((z.re, z.im))
        })
        .collect::<Result<_, _>>()?;
    let lookup_ms = ms(start);
    let start = Instant::now();
    let (backend, shots) = match &state {
        CompactState::Grouped(s) => ("grouped", s.sample(count, seed)),
        CompactState::Product(s) => ("product", s.sample(count, seed)),
        CompactState::CliffordDiagonal(s) => ("clifford-diagonal", s.sample(count, seed)),
        CompactState::Stabilizer(_) => (
            "stabilizer",
            stabilizer.as_ref().unwrap().sample(count, seed),
        ),
        CompactState::PairedSite(s) => (
            "paired-site",
            s.sample_wide(count, seed)
                .iter()
                .map(|v| u128::try_from(v).expect("bounded benchmark width"))
                .collect(),
        ),
    };
    let shots = shots
        .into_iter()
        .map(|v| u64::try_from(v).expect("bounded benchmark width"))
        .collect();
    Ok(Run {
        build_ms,
        lookup_ms,
        sample_ms: ms(start),
        amplitudes,
        shots,
        backend: backend.to_owned(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn single_ccz_replays_grouped_seed_in_local_wire_order() {
        let circuit = author(
            3,
            &[
                Op::H(0),
                Op::H(1),
                Op::H(2),
                Op::Ccz(0, 1, 2),
                Op::H(0),
                Op::H(1),
                Op::H(2),
            ],
        );
        let weights: Vec<_> = (0..8_u64)
            .map(|a| {
                let coefficient = if a == 0 {
                    6
                } else if a.count_ones() % 2 == 0 {
                    -2
                } else {
                    2
                };
                (a, coefficient)
            })
            .collect();
        for seed in [0, 42] {
            let actual = run(&circuit, &[], 256, seed, false).unwrap();
            assert_eq!(
                grouped_draws(&circuit, &weights, 256, seed).unwrap(),
                Some(actual.shots)
            );
        }
        let with_spectator = author(4, &[Op::H(0), Op::H(1), Op::H(2), Op::Ccz(0, 1, 2)]);
        assert_eq!(
            grouped_draws(&with_spectator, &weights, 256, 42).unwrap(),
            None
        );
    }
}
