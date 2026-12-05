//! Indexed readout of two forward QFTs surrounding equal-width phase intervals.
use super::amplitude::{AmplitudeBatch, AmplitudeBatchMethod};
use crate::core::{
    circuit::{fourier, Circuit},
    engine::QuantumState,
    types::{Gate, Operation, Param},
};
use num_complex::{Complex32, Complex64};

const MAX_INTERVALS: usize = 32;

pub(super) fn try_batch(
    circuit: &Circuit,
    depth: usize,
    addresses: impl ExactSizeIterator<Item = usize>,
) -> Option<AmplitudeBatch> {
    let input = circuit.initial_state.as_deref()?;
    let middle = fourier::between_forward_qfts(circuit.steps.get(..depth)?, circuit.num_qubits)?;
    let (period, levels) = phase_intervals(circuit, middle)?;
    QuantumState::validate_input_vector(circuit.num_qubits, input).ok()?;
    let n = input.len();
    // The sparse method evaluates one cotangent per contributing input/output pair.
    // Forced-route sweeps crossed near half of N log2(N) pairs at 12–20 wires.
    let max_pairs = n.saturating_mul(circuit.num_qubits) / 2;
    let stride = n / period;
    let max_entries = std::mem::size_of_val(input) / std::mem::size_of::<(usize, Complex64)>();
    let max_inputs = max_pairs.checked_div(addresses.len())?.min(max_entries);
    let gather = stride > 1 && period <= max_inputs;
    let spectrum = || {
        (
            levels.iter().sum::<Complex64>() / levels.len() as f64,
            jump_transform(&levels),
        )
    };
    // For tiny periods a direct gather is already cheap. Otherwise, count
    // occupied inputs until their cost exceeds that of the cheaper alternative.
    if max_inputs != 0 && !(gather && period <= MAX_INTERVALS) {
        let limit = if gather { period - 1 } else { max_inputs };
        let occupied = || {
            input
                .iter()
                .enumerate()
                .filter(|(_, z)| **z != Complex32::ZERO)
        };
        let count = occupied().take(limit + 1).count();
        if count <= limit {
            let mut support = Vec::with_capacity(count);
            support.extend(occupied().map(|(i, z)| (i, widen(*z))));
            let (mean, jumps) = spectrum();
            let shift = stride.trailing_zeros();
            let values = addresses
                .map(|y| {
                    support
                        .iter()
                        .filter_map(|&(x, z)| {
                            let t = (x + y) & (n - 1);
                            (t & (stride - 1) == 0)
                                .then(|| transfer(period, t >> shift, mean, &jumps) * z)
                        })
                        .sum()
                })
                .collect();
            return Some(AmplitudeBatch::new(
                AmplitudeBatchMethod::FourierWindow,
                values,
            ));
        }
    }
    if gather {
        // Repeated periods force the Fourier kernel to zero except at multiples
        // of stride. Gather the corresponding inputs, including for dense states.
        let (mean, jumps) = spectrum();
        let mut kernel = Vec::with_capacity(period);
        kernel.extend(
            (0..period)
                .map(|t| (t * stride, transfer(period, t, mean, &jumps)))
                .filter(|&(_, z)| z != Complex64::ZERO),
        );
        let values = addresses
            .map(|y| {
                kernel
                    .iter()
                    .map(|&(offset, k)| k * widen(input[offset.wrapping_sub(y) & (n - 1)]))
                    .sum()
            })
            .collect();
        return Some(AmplitudeBatch::new(
            AmplitudeBatchMethod::FourierWindow,
            values,
        ));
    }
    let mut state = input.to_vec();
    fourier::apply_forward_fft(&mut state);
    for (block, phase) in state
        .chunks_exact_mut(period / levels.len())
        .zip(levels.iter().cycle())
    {
        let phase = Complex32::new(phase.re as f32, phase.im as f32);
        for z in block {
            *z *= phase;
        }
    }
    fourier::apply_forward_fft(&mut state);
    let values = addresses.map(|y| widen(state[y])).collect();
    Some(AmplitudeBatch::new(
        AmplitudeBatchMethod::FourierFft,
        values,
    ))
}

fn transfer(n: usize, t: usize, mean: Complex64, jumps: &[Complex64]) -> Complex64 {
    if t == 0 {
        return mean;
    }
    let jump = jumps[t % jumps.len()];
    if jump == Complex64::ZERO {
        return Complex64::ZERO;
    }
    // (1 - exp(i theta))^-1, using the nearest signed angle.
    let signed = if t > n / 2 {
        t as isize - n as isize
    } else {
        t as isize
    };
    let angle = std::f64::consts::PI * signed as f64 / n as f64;
    jump * Complex64::new(1.0, angle.tan().recip()) / (2 * n) as f64
}

fn widen(z: Complex32) -> Complex64 {
    Complex64::new(z.re.into(), z.im.into())
}

fn phase_intervals(
    circuit: &Circuit,
    middle: &[Vec<Operation>],
) -> Option<(usize, Vec<Complex64>)> {
    let wires = circuit.num_qubits;
    // A diagonal whose highest target is bit h repeats every 2^(h+1) bins.
    let highest = middle
        .iter()
        .flatten()
        .filter_map(|op| op.qubits.first())
        .max();
    if highest.is_some_and(|&q| q as usize >= wires) {
        return None;
    }
    let period_bits = highest.map_or(0, |&q| q as usize + 1);
    let mut levels = vec![Complex64::ONE];
    for column in middle {
        let mut used = 0usize;
        for op in column {
            let &[q] = op.qubits.as_slice() else {
                return None;
            };
            let q = q as usize;
            if q >= wires || used & (1 << q) != 0 || op.matrix.is_some() || op.id == Gate::Custom {
                return None;
            }
            used |= 1 << q;
            let intervals = 1usize << (period_bits - q);
            if intervals > MAX_INTERVALS {
                return None;
            }
            let meta = circuit.registry.get_meta(&op.id)?;
            if meta.arity.as_usize() != 1
                || op.params.len() != usize::from(meta.is_parametric)
                || op.params.iter().any(|Param::Scalar(p)| !p.is_finite())
            {
                return None;
            }
            let [zero, b, c, one] = circuit.registry.single_qubit_coefficients(op)?;
            if b != Complex32::ZERO || c != Complex32::ZERO || !zero.is_finite() || !one.is_finite()
            {
                return None;
            }
            if intervals > levels.len() {
                let copies = intervals / levels.len();
                levels = levels
                    .into_iter()
                    .flat_map(|v| std::iter::repeat_n(v, copies))
                    .collect();
            }
            let span = levels.len() / intervals;
            for (i, level) in levels.iter_mut().enumerate() {
                *level *= widen(if (i / span) & 1 == 0 { zero } else { one });
            }
        }
    }
    Some((1 << period_bits, levels))
}

// For t != 0, multiplying the Fourier sum by (1 - exp(2πit/N)) gives the
// Fourier sum of cyclic differences. Their equally spaced locations make
// this numerator periodic with period levels.len().
fn jump_transform(levels: &[Complex64]) -> Vec<Complex64> {
    let count = levels.len();
    let roots: Vec<_> = (0..count)
        .map(|i| match 4 * i {
            0 => Complex64::ONE,
            k if k == count => Complex64::I,
            k if k == 2 * count => -Complex64::ONE,
            k if k == 3 * count => -Complex64::I,
            k => Complex64::from_polar(1.0, std::f64::consts::FRAC_PI_2 * k as f64 / count as f64),
        })
        .collect();
    let mut transformed = vec![Complex64::ZERO; count];
    for (r, value) in transformed.iter_mut().enumerate().skip(1) {
        *value = levels
            .iter()
            .enumerate()
            .map(|(i, phase)| (phase - levels[(i + count - 1) % count]) * roots[r * i % count])
            .sum();
    }
    transformed
}
