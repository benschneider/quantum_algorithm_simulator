//! Pick a preparation from the solved, signed determinant coefficients.
pub(super) mod compiler;
mod exchange;
use quantsim_core::circuit::{Circuit, CircuitSection};

#[derive(Debug, PartialEq, Eq, Clone, Copy)]
pub(super) enum Method {
    Packed,
    SpinExchange,
}

pub(super) struct Preparation {
    pub circuit: Circuit,
    /// Circuit address of each determinant in the Hamiltonian's row order.
    pub addresses: Vec<usize>,
    pub method: Method,
}

pub(super) fn preparation(amplitudes: &[f64]) -> Result<Preparation, String> {
    if amplitudes.len() < 2 || !amplitudes.iter().all(|x| x.is_finite()) {
        return Err("State preparation needs at least two finite determinant coefficients.".into());
    }
    let norm = amplitudes.iter().copied().fold(0_f64, f64::hypot);
    if !norm.is_finite() || norm == 0. {
        return Err("The determinant vector needs a finite, nonzero norm.".into());
    }
    let values: Vec<_> = amplitudes.iter().map(|x| x / norm).collect();
    let alternative = exchange::candidate(&values);
    let packed = compiler::compile(values, "index");
    // Both compilers emit one primitive per step; preserve the direct ordering on ties.
    if let Some(alternative) = alternative {
        if alternative.circuit.steps.len() < packed.steps.len() {
            return Ok(alternative);
        }
    }
    let mut circuit = packed;
    if circuit.steps.is_empty() {
        // |0> needs no gates, but leave a column for the student to edit.
        circuit.steps.push(Vec::new());
    }
    Ok(Preparation {
        circuit,
        addresses: (0..amplitudes.len()).collect(),
        method: Method::Packed,
    })
}

fn section(circuit: &mut Circuit, start: usize, label: String, description: String) {
    circuit
        .set_section(
            None,
            CircuitSection {
                automatic: false,
                start,
                end: circuit.steps.len(),
                label,
                description,
            },
        )
        .expect("generated layers contain disjoint, consecutive gates");
}

#[cfg(test)]
mod tests {
    use super::*;

    fn replay(values: &[f64], expected_method: Method) -> Preparation {
        let plan = preparation(values).unwrap();
        assert_eq!(plan.method, expected_method);
        let n = 1 << plan.circuit.num_qubits;
        assert!(n <= values.len().next_power_of_two());
        let mut target = vec![0.; n];
        let norm = values.iter().copied().fold(0_f64, f64::hypot);
        for (&address, &value) in plan.addresses.iter().zip(values) {
            target[address] = value / norm;
        }
        let res = plan.circuit.run_readout_prefix(plan.circuit.steps.len());
        assert!(res.diagnostics.is_empty());
        for (actual, want) in res.final_state_vector.unwrap().iter().zip(target) {
            assert!((f64::from(actual.re) - want).abs() < 2e-6);
            assert_eq!(actual.im, 0.);
        }
        plan
    }

    #[test]
    fn symmetric_ci_state_uses_a_cheaper_exchange_preparation() {
        let mut values = vec![0.; 400];
        for a in 0..20 {
            for b in a..20 {
                let value = ((a + 20 * b + 1) as f64 * 4.3).sin();
                values[a + 20 * b] = value;
                values[b + 20 * a] = value;
            }
        }
        let p = replay(&values, Method::SpinExchange);
        let last = p.circuit.sections.last().unwrap();
        assert_eq!(last.label, "Split exchanged spin pairs");
        assert_eq!(last.end, p.circuit.steps.len());
        assert_eq!(p.circuit.num_qubits, 9);
        assert!(p.circuit.steps.len() < 512);
        values[1] += 1e-6;
        replay(&values, Method::Packed);
    }

    #[test]
    fn split_only_occupied_orientations() {
        let mut values = vec![0.; 400];
        for a in 0..20 {
            values[21 * a] = (a as f64 + 1.).cos();
        }
        let diagonal = replay(&values, Method::SpinExchange);
        assert!(diagonal
            .circuit
            .sections
            .iter()
            .all(|s| s.label != "Split exchanged spin pairs"));

        for a in 0..20 {
            values[21 * a] = 0.;
            for b in a + 1..20 {
                let value = ((a + 20 * b + 1) as f64 * 4.3).sin();
                values[a + 20 * b] = value;
                values[b + 20 * a] = value;
            }
        }
        let off_diagonal = replay(&values, Method::SpinExchange);
        let split = off_diagonal.circuit.sections.last().unwrap();
        assert_eq!(split.label, "Split exchanged spin pairs");
        assert_eq!(split.end, split.start);
    }

    #[test]
    fn sparse_and_asymmetric_states_keep_packed_addresses() {
        let plan = replay(&[1., 0., 0., 0.], Method::Packed);
        assert_eq!(plan.circuit.steps.len(), 1);
        assert!(plan.circuit.steps[0].is_empty());
        assert!(plan.circuit.sections.is_empty());
        for len in [3, 5, 400] {
            let values: Vec<_> = (0..len)
                .map(|i| {
                    if i % 7 == 0 {
                        ((i + 1) as f64 * 4.3).sin()
                    } else {
                        0.
                    }
                })
                .collect();
            let plan = replay(&values, Method::Packed);
            assert!(plan.addresses.iter().copied().eq(0..len));
            assert_eq!(
                plan.circuit.sections.last().unwrap().end,
                plan.circuit.steps.len()
            );
        }
        assert!(preparation(&[0.; 9]).is_err());
        assert!(preparation(&[f64::INFINITY, 0.]).is_err());
    }

    #[test]
    fn exchange_never_increases_register_width() {
        // A symmetric 5x5 state fits five packed wires; exchange would need six.
        let values = vec![1.; 25];
        replay(&values, Method::Packed);
    }
}
