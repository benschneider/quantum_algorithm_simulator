//! Contract two Z observables that share a terminal interaction in the
//! identity, Z, raising and lowering basis. The two observables share the
//! same Hermitian subtrees until the final projection.
mod cache;
mod contract;
mod network;
mod order;

use super::{Circuit, SlicedMarginalReadout};
use num_complex::Complex64;

const MAX_SOURCES: usize = 256;

struct Tensor {
    axes: Vec<usize>,
    values: Vec<Complex64>,
    support: Vec<u8>,
}

// Reserve size-class padding separately for each vector. Small allocations
// use increasing bin widths and large buffers round up to 16 KiB pages.
// This bounds malloc's usable sizes on the native benchmark machine.
fn heap_bytes<T>(capacity: usize) -> u64 {
    let bytes = (capacity as u64).saturating_mul(size_of::<T>() as u64);
    let quantum = if bytes > 32 * 1024 {
        16 * 1024
    } else {
        (bytes.next_power_of_two() / 8).max(16)
    };
    bytes.checked_next_multiple_of(quantum).unwrap_or(u64::MAX)
}

impl Tensor {
    fn heap_bytes(&self) -> u64 {
        heap_bytes::<usize>(self.axes.capacity())
            + heap_bytes::<Complex64>(self.values.capacity())
            + heap_bytes::<u8>(self.support.capacity())
    }
}

struct Order {
    joins: Vec<(usize, usize)>,
    cuts: Vec<usize>,
}

struct Meter {
    cap: u64,
    limit: u64,
    used: u64,
    peak: u64,
}

impl Meter {
    fn new(cap: u64, limit: u64) -> Self {
        Self {
            cap,
            limit,
            used: 0,
            peak: 0,
        }
    }

    fn remaining(&self) -> u64 {
        self.limit - self.used
    }

    fn charge(&mut self, units: u64) -> Option<()> {
        if units > self.remaining() {
            return None;
        }
        self.used += units;
        Some(())
    }

    // A stage must price simultaneous live inputs, temporaries, and retained
    // results before allocation. Sequential stages share a high-water mark.
    fn space(&mut self, total_live_bytes: u64) -> Option<()> {
        if total_live_bytes > self.cap {
            return None;
        }
        self.peak = self.peak.max(total_live_bytes);
        Some(())
    }
}

pub(super) fn read(
    circuit: &Circuit,
    depth: usize,
    wires: &[usize],
    workspace_limit: u64,
    work_limit: u64,
    prior_work: u64,
    prior_peak: u64,
) -> Option<SlicedMarginalReadout> {
    let mut meter = Meter::new(workspace_limit, work_limit);
    meter.charge(prior_work)?;
    meter.space(prior_peak)?;
    let sources = network::build(circuit, depth, wires, &mut meter)?;
    let order = order::plan(&sources, &mut meter)?;
    let (values, slices) = contract::execute(sources, order, &mut meter)?;
    if values.iter().any(|p| !(-1e-10..=1.0 + 1e-10).contains(p)) {
        return None;
    }
    Some(SlicedMarginalReadout {
        probabilities: values.map(|p| p.clamp(0., 1.)).to_vec(),
        workspace_bytes: meter.peak,
        work: meter.used,
        slices,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::{Gate, Operation};

    #[test]
    fn rotated_fsim_pairs_match_dense_after_an_edge_edit() {
        for omit_edge in [false, true] {
            let mut circuit = Circuit::new(6);
            for round in 0..3 {
                circuit.steps.push(
                    (0..6)
                        .map(|q| {
                            Operation::new(Gate::PhasedXPow, vec![q], vec![0.13 * q as f32, 0.4])
                        })
                        .collect(),
                );
                for (i, [a, b]) in [[1, 4], [3, 5], [0, 2], [2, 3], [5, 1], [4, 0]]
                    .into_iter()
                    .enumerate()
                {
                    if omit_edge && round == 1 && i == 3 {
                        continue;
                    }
                    circuit.steps.push(vec![Operation::new(
                        Gate::FSim,
                        vec![a, b],
                        vec![0.32, -0.18],
                    )]);
                }
            }
            circuit
                .steps
                .push(vec![Operation::new(Gate::YPow, vec![4], vec![0.5])]);
            let dense = circuit.run(&Default::default()).final_probabilities;
            let wires = [0, 4];
            let expected = wires.map(|q| {
                dense
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| i & (1 << q) != 0)
                    .map(|(_, p)| f64::from(*p))
                    .sum::<f64>()
            });
            let depth = circuit.steps.len();
            let cap = 2 << 20;
            let run = read(&circuit, depth, &wires, cap, 1_000_000_000, 0, 0).unwrap();
            assert!(run.work > 0 && run.workspace_bytes <= cap);
            for (value, expected) in run.probabilities.iter().zip(expected) {
                assert!((value - expected).abs() < 2e-6, "{value} vs {expected}");
            }
            // Spent work is charged before lowering. A short allowance must
            // never publish the sum of a subset of the admitted slices.
            assert!(read(&circuit, depth, &wires, cap, run.work, 1, 0).is_none());
            assert!(read(&circuit, depth, &wires, 1024, run.work, 0, 0).is_none());
            assert!(read(&circuit, depth, &[4, 2], cap, 1_000_000_000, 0, 0).is_none());
        }
    }
}
