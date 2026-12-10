//! Energy measurement on the published 8-electron, 6-orbital Ru Hamiltonians.
//! Exponentiation of the complete small sector is a classical reference compilation.
use crate::{
    circuit::{Circuit, CircuitData, CircuitSection, QubitRole},
    types::{Gate, GateMatrix, Operation},
};
use nalgebra::{Complex, DMatrix};
use nalgebra_sparse::CsrMatrix;
use std::f64::consts::TAU;

const LEVELS: usize = 225; // C(6,4)^2 in the four-up, four-down sector.
const CLOCK_BITS: usize = 8;
const WORK_BITS: usize = 8;
const FINE_PERIOD: f64 = 0.128; // Hartree, 0.5 mHa per bin.

pub(super) const NAMES: [&str; 4] = [
    "ruthenium_ii.json",
    "ruthenium_ii_iii.json",
    "ruthenium_ii_refined.json",
    "ruthenium_ii_iii_refined.json",
];

pub(super) fn json(name: &str) -> Option<String> {
    let (geometry, bytes, fine) = match name {
        "ruthenium_ii.json" | "ruthenium_ii_refined.json" => (
            "Intermediate II",
            include_bytes!("catalyst_data/ii.f64le").as_slice(),
            name.ends_with("_refined.json"),
        ),
        "ruthenium_ii_iii.json" | "ruthenium_ii_iii_refined.json" => (
            "Transition state II–III",
            include_bytes!("catalyst_data/ii_iii.f64le").as_slice(),
            name.ends_with("_refined.json"),
        ),
        _ => return None,
    };
    let elements = bytes
        .chunks_exact(8)
        .map(|b| f64::from_le_bytes(b.try_into().unwrap()));
    let h = DMatrix::from_row_iterator(LEVELS, LEVELS, elements);
    Some(
        serde_json::to_string(&CircuitData::from(lesson(geometry, h, fine)))
            .expect("finite Ru propagators"),
    )
}

fn section(c: &mut Circuit, start: usize, label: &str, description: String) {
    c.sections.push(CircuitSection {
        start,
        end: c.steps.len(),
        label: label.into(),
        description,
        automatic: false,
    });
}

// Sorted local wires put the clock control in bit zero. Preserve the unused
// determinant addresses and the entire control-zero half as identity.
fn controlled_matrix(u: &DMatrix<Complex<f64>>) -> GateMatrix {
    let dim = 2 << WORK_BITS;
    let mut offsets = vec![0];
    let mut columns = Vec::with_capacity(LEVELS * LEVELS + dim);
    let mut values = Vec::with_capacity(columns.capacity());
    for row in 0..dim {
        if row % 2 == 0 || row / 2 >= LEVELS {
            columns.push(row);
            values.push(Complex::new(1., 0.));
        } else {
            for col in 0..LEVELS {
                columns.push(2 * col + 1);
                let v = u[(row / 2, col)];
                values.push(Complex::new(v.re as f32, v.im as f32));
            }
        }
        offsets.push(columns.len());
    }
    GateMatrix::LittleEndian(
        CsrMatrix::try_from_csr_data(dim, dim, offsets, columns, values)
            .expect("ordered columns in complete determinant rows"),
    )
}

fn lesson(geometry: &str, h: DMatrix<f64>, fine: bool) -> Circuit {
    // Gershgorin bounds require only H, not its eigenvalues. Rounding outwards
    // gives an unambiguous interval and a readable absolute energy scale.
    let mut lower = f64::INFINITY;
    let mut upper = f64::NEG_INFINITY;
    for i in 0..LEVELS {
        let radius: f64 = (0..LEVELS)
            .filter(|&j| j != i)
            .map(|j| h[(i, j)].abs())
            .sum();
        lower = lower.min(h[(i, i)] - radius);
        upper = upper.max(h[(i, i)] + radius);
    }
    let origin = lower.floor();
    let period = if fine {
        FINE_PERIOD
    } else {
        upper.ceil() - origin
    };
    let generator = DMatrix::from_fn(LEVELS, LEVELS, |i, j| {
        let shifted = if i == j {
            h[(i, j)] - origin
        } else {
            h[(i, j)]
        };
        Complex::new(0., TAU * shifted / period)
    });
    let mut u = generator.exp();
    let mut c = Circuit::new(CLOCK_BITS + WORK_BITS);
    c.qubit_roles[..CLOCK_BITS].fill(Some(QubitRole::Ancilla));
    c.qubit_roles[CLOCK_BITS..].fill(Some(QubitRole::Data));
    c.steps.push(
        (0..CLOCK_BITS as u32)
            .map(|q| Operation::new(Gate::H, vec![q], vec![]))
            .collect(),
    );
    section(&mut c, 1, geometry, format!(
        "q0–q7 count phase. q8–q15 encode 225 determinants with four spin-up and four spin-down electrons in six orbitals. Address zero fills the first four orbitals for both spins. The Hamiltonian includes the published scalar energy. Phase origin {origin:.0} Ha, period {period:.3} Ha."
    ));
    for power in 0..CLOCK_BITS {
        let mut wires = vec![power as u32];
        wires.extend(CLOCK_BITS as u32..(CLOCK_BITS + WORK_BITS) as u32);
        let mut gate = Operation::new(Gate::Custom, wires, vec![]);
        gate.name = Some(format!("U^{} · {geometry}", 1 << power));
        gate.matrix = Some(Box::new(controlled_matrix(&u)));
        c.steps.push(vec![gate]);
        if power + 1 < CLOCK_BITS {
            u = &u * &u;
        }
    }
    section(&mut c, 2, "Controlled molecular evolution", format!(
        "Each clock bit controls twice the preceding evolution time. The first gate applies exp(2πi (H − ({origin:.0})I)/{period:.3}) on the physical sector when q0 is one. These matrix gates are compiled classically from the six-orbital integrals."
    ));
    let start = c.steps.len() + 1;
    c.steps.extend(super::inverse_counting_qft(CLOCK_BITS));
    let branch = if fine {
        "Add an integer multiple of 0.128 Ha to match the same peak in the broad spectrum. Excited states can fold onto the same bin."
    } else {
        "The interval covers all eigenenergies. Each peak is weighted by the starting determinant's overlap with its electronic state."
    };
    section(&mut c, start, "Inverse Fourier transform", format!(
        "Open Results → Ancilla register probabilities. Bin k gives {origin:.0} + k × {:.9} Ha. {branch}",
        period / (1 << CLOCK_BITS) as f64
    ));
    c
}
