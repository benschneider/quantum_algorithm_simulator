//! Inverse CDF in grouped factor order for a bounded terminal Hadamard layer.
use super::phase_layer::{add_signature, Layer};
use rand::{rngs::StdRng, Rng};

#[derive(Clone, Debug)]
pub(super) struct LayerCdf {
    // Each row integrates over the low local address bits. The remaining
    // address matters only through its exterior phases and H output bits.
    rows: Vec<Vec<u64>>,
    wires: Vec<Wire>,
    outputs: usize,
}

#[derive(Clone, Copy, Debug)]
enum Wire {
    Target(usize),
    Exterior(u8),
}

impl Wire {
    fn with_one(self, signature: u8, output: usize) -> (u8, usize) {
        match self {
            Self::Target(mask) => (signature, output ^ mask),
            Self::Exterior(delta) => (add_signature(signature, delta), output),
        }
    }
}

impl LayerCdf {
    pub(super) fn new(layer: &Layer, width: usize) -> Self {
        let targets = layer.targets.len();
        let outputs = 1 << targets;
        let signatures = layer.signature_count();
        let mut wires = vec![Wire::Exterior(0); width];
        for &(q, delta) in &layer.exterior {
            wires[q as usize] = Wire::Exterior(delta);
        }
        for (i, &q) in layer.targets.iter().enumerate() {
            wires[q as usize] = Wire::Target(1 << i);
        }

        let mut weights = Vec::with_capacity(signatures * outputs);
        for sig in 0..signatures {
            weights.extend(
                layer.weights(sig as u8)[..outputs]
                    .iter()
                    .map(|&w| u64::from(w)),
            );
        }
        let mut rows = vec![weights];
        for &wire in &wires[..width - 1] {
            let previous = rows.last().unwrap();
            let mut next = Vec::with_capacity(previous.len());
            for sig in 0..signatures {
                for y in 0..outputs {
                    let (s1, y1) = wire.with_one(sig as u8, y);
                    next.push(
                        previous[sig * outputs + y] + previous[usize::from(s1) * outputs + y1],
                    );
                }
            }
            rows.push(next);
        }
        Self {
            rows,
            wires,
            outputs,
        }
    }

    pub(super) fn sample(&self, rng: &mut StdRng) -> u64 {
        // The integer mass is 2^(width+k). At most 53 address bits and k<=5
        // fit in u64, and scaling a uniform f64 by a power of two is exact.
        let total = (1u64 << self.wires.len()) * self.outputs as u64;
        let mut draw = (rng.gen::<f64>() * total as f64) as u64;
        let (mut sig, mut y, mut local) = (0u8, 0usize, 0u64);
        for q in (0..self.wires.len()).rev() {
            let zero = self.rows[q][usize::from(sig) * self.outputs + y];
            if draw >= zero {
                draw -= zero;
                (sig, y) = self.wires[q].with_one(sig, y);
                local |= 1u64 << q;
            }
        }
        local
    }
}
