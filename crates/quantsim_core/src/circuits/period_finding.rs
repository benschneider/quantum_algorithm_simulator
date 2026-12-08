//! Editable period-finding lessons with the complete modular permutation as a sparse gate.
pub(super) mod inspect;
mod rotation;

use crate::{
    circuit::{forward_qft_steps, Circuit, CircuitData, CircuitSection, QubitRole},
    types::{Gate, GateMatrix, Operation, Param},
};
use nalgebra::Complex;
use nalgebra_sparse::CsrMatrix;
use std::sync::LazyLock;

pub(super) const NAMES: [&str; 2] = ["period_finding_15.json", "period_finding_221.json"];
static MOD_15: LazyLock<String> = LazyLock::new(|| lesson(15, 4));
static MOD_221: LazyLock<String> = LazyLock::new(|| lesson(221, 6));

pub(super) fn json(name: &str) -> Option<String> {
    match name {
        "period_finding_15.json" => Some(MOD_15.clone()),
        "period_finding_221.json" => Some(MOD_221.clone()),
        _ => None,
    }
}

fn section(start: usize, end: usize, label: &str, description: String) -> CircuitSection {
    CircuitSection {
        start,
        end,
        label: label.into(),
        description,
        automatic: false,
    }
}

fn lesson(modulus: usize, count: usize) -> String {
    let work = modulus.ilog2() as usize + 1;
    let witness = count + work;
    let mut circuit = Circuit::new(witness + 1);
    circuit.qubit_roles[..count].fill(Some(QubitRole::Ancilla));
    circuit.qubit_roles[count..witness].fill(Some(QubitRole::Data));

    let mut prepare: Vec<_> = (0..count)
        .map(|q| Operation::new(Gate::H, vec![q as u32], vec![]))
        .collect();
    prepare.push(Operation::new(Gate::X, vec![count as u32], vec![]));
    prepare.push(Operation::new(
        Gate::Ry,
        vec![witness as u32],
        vec![std::f32::consts::FRAC_PI_3],
    ));
    circuit.steps.push(prepare);
    circuit.sections.push(section(1, 1, "Prepare registers", format!(
        "q0–q{} count in superposition. q{}–q{} start at residue 1. The independent wire q{witness} has a 25% chance of reading 1.", count-1, count, witness-1
    )));

    // Repeated squaring determines every controlled power directly from the base and modulus.
    let mut multiplier = 2;
    for control in 0..count {
        if multiplier != 1 {
            let mut wires = vec![control as u32];
            wires.extend((count..witness).map(|q| q as u32));
            let mut op = Operation::new(Gate::Custom, wires, vec![]);
            op.name = Some(format!("×{multiplier} mod {modulus} if q{control} = 1"));
            let dim = 2 << work;
            let mut columns = vec![0; dim];
            // In sorted wire order the control is the least significant bit.
            for input in 0..dim {
                let y = input >> 1;
                let output = if input & 1 == 1 && y < modulus {
                    ((y * multiplier % modulus) << 1) | 1
                } else {
                    input
                };
                columns[output] = input;
            }
            let matrix = CsrMatrix::try_from_csr_data(
                dim,
                dim,
                (0..=dim).collect(),
                columns,
                vec![Complex::new(1., 0.); dim],
            )
            .expect("multiplication by a power of two permutes residues modulo an odd integer");
            op.matrix = Some(Box::new(GateMatrix::LittleEndian(matrix)));
            circuit.steps.push(vec![op]);
        }
        multiplier = multiplier * multiplier % modulus;
    }
    let modular_end = circuit.steps.len();
    circuit.sections.push(section(2, modular_end, "Controlled modular powers", format!(
        "Each counting bit controls one power of 2. At the end of this section, count x is paired with 2^x modulo {modulus}. Powers equal to 1 need no gate."
    )));

    let mut inverse = forward_qft_steps(0, count).expect("valid lesson counting register");
    inverse.reverse();
    for op in inverse.iter_mut().flatten() {
        if op.id == Gate::CZPow {
            let Param::Scalar(exponent) = &mut op.params[0];
            *exponent = -*exponent;
        }
    }
    inverse
        .last_mut()
        .unwrap()
        .push(Operation::new(Gate::X, vec![witness as u32], vec![]));
    circuit.steps.extend(inverse);
    circuit.sections.push(section(modular_end + 1, circuit.steps.len(), "Inverse Fourier transform", format!(
        "Read q0–q{} together (q0 is the low bit). If the period is r, peaks occur near multiples of {}/r. The final X on independent q{witness} raises its chance of reading 1 to 75%.", count-1, 1usize << count
    )));
    serde_json::to_string(&CircuitData::from(circuit)).expect("finite unitary lesson")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::circuits::load_template;

    #[test]
    fn modular_gates_permute_all_inputs_and_fix_out_of_range_residues() {
        for (name, modulus) in [("period_finding_15", 15_u64), ("period_finding_221", 221)] {
            let c = load_template(name).unwrap();
            for op in c.steps.iter().flatten().filter(|op| op.id == Gate::Custom) {
                let Some(GateMatrix::LittleEndian(matrix)) = op.matrix.as_deref() else {
                    panic!("expected an editable sparse permutation");
                };
                let multiplier = (1_u64 << (1 << op.qubits[0])) % modulus;
                assert_eq!(matrix.nnz(), matrix.ncols());
                let mut seen = vec![false; matrix.ncols()];
                for (output, input, value) in matrix.triplet_iter() {
                    let residue = input as u64 >> 1;
                    let active = input & 1 == 1 && residue < modulus;
                    let expected = if active {
                        ((residue * multiplier % modulus) << 1) as usize | 1
                    } else {
                        input
                    };
                    assert_eq!(output, expected);
                    assert_eq!(*value, Complex::new(1.0, 0.0));
                    assert!(!std::mem::replace(&mut seen[input], true));
                }
            }
        }
    }

    #[test]
    fn fourier_amplitudes_match_the_defining_sum_on_both_moduli() {
        for (name, modulus, count) in [("period_finding_15", 15, 4), ("period_finding_221", 221, 6)]
        {
            let circuit = load_template(name).unwrap();
            let result = circuit.run_readout_prefix(circuit.steps.len());
            assert!(result.diagnostics.is_empty(), "{:?}", result.diagnostics);
            let actual = result.final_state_vector.unwrap();
            let mut expected = vec![Complex::<f64>::default(); actual.len()];
            let bins = 1 << count;
            let witness_bit = actual.len() / 2;
            let mut y = 1;
            for x in 0..bins {
                for frequency in 0..bins {
                    // Independent definition of the inverse DFT of the states |2^x mod N>.
                    let phase = -std::f64::consts::TAU * (x * frequency) as f64 / bins as f64;
                    let contribution = Complex::from_polar(1.0 / bins as f64, phase);
                    let address = (y << count) | frequency;
                    expected[address] += 0.5 * contribution;
                    expected[address | witness_bit] += 3.0_f64.sqrt() * 0.5 * contribution;
                }
                y = (2 * y) % modulus;
            }
            let max_error = actual
                .iter()
                .zip(&expected)
                .map(|(a, e)| (Complex::new(f64::from(a.re), f64::from(a.im)) - e).norm())
                .fold(0.0, f64::max);
            assert!(max_error < 1e-6, "{name} amplitude error {max_error:e}");
        }
    }
}
