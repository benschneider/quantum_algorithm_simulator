//! Research driver. Evaluate a sequence of parameter settings with the public batch solver.
use quantsim_core::{
    circuit::{Circuit, CircuitData},
    types::Param,
    BasisIndex,
};
use serde::Deserialize;
use std::{collections::BTreeMap, io, time::Instant};

#[derive(Deserialize)]
struct Window {
    start: usize,
    end: usize,
    wires: Vec<u32>,
    matrices: Vec<Vec<[f64; 2]>>,
}

#[derive(Deserialize)]
struct Sweep {
    #[serde(default)]
    window: Option<Window>,
    circuit: CircuitData,
    addresses: Vec<u64>,
    // Step, operation, parameter, central angle and slope (radians per unit).
    varied: Vec<(usize, usize, usize, f64, f64)>,
    settings: Vec<f64>,
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let input: Sweep = serde_json::from_reader(io::stdin().lock())?;
    let mut c = Circuit::new(input.circuit.num_qubits);
    c.update_from_data(input.circuit)?;
    for &(step, op, param, _, _) in &input.varied {
        if c.steps
            .get(step)
            .and_then(|layer| layer.get(op))
            .and_then(|gate| gate.params.get(param))
            .is_none()
        {
            return Err(format!("No parameter {param} on operation {op} at step {step}").into());
        }
    }
    let addresses: Vec<_> = input.addresses.into_iter().map(BasisIndex::from).collect();
    let mut values = Vec::with_capacity(input.settings.len());
    let mut methods = BTreeMap::new();
    let start = Instant::now();
    if let Some(window) = input.window {
        let plan = c
            .try_local_amplitude_response(
                c.steps.len(),
                window.start..window.end,
                &window.wires,
                &addresses,
                window.matrices.len(),
            )
            .ok_or("Local response declined")?;
        for row in window.matrices {
            let operator: Vec<_> = row
                .into_iter()
                .map(|[re, im]| num_complex::Complex64::new(re, im))
                .collect();
            values.push(
                plan.apply(&operator)
                    .ok_or("Invalid local matrix")?
                    .into_iter()
                    .map(|v| [v.re, v.im])
                    .collect::<Vec<_>>(),
            );
        }
        methods.insert("LocalAmplitudeResponse".to_string(), 1);
    } else {
        for x in input.settings {
            for &(step, op, param, center, slope) in &input.varied {
                let angle = (center + slope * x) as f32;
                if !angle.is_finite() {
                    return Err("Angle exceeds the finite f32 range".into());
                }
                c.steps[step][op].params[param] = Param::Scalar(angle);
            }
            let batch = c
                .amplitudes_prefix(c.steps.len(), &addresses)
                .map_err(|e| e.message)?;
            *methods
                .entry(format!("{:?}", batch.method()))
                .or_insert(0usize) += 1;
            values.push(
                batch
                    .amplitudes()
                    .iter()
                    .map(|v| [v.re, v.im])
                    .collect::<Vec<_>>(),
            );
        }
    }
    let seconds = start.elapsed().as_secs_f64();
    serde_json::to_writer(
        io::stdout().lock(),
        &serde_json::json!({
            "seconds": seconds, "methods": methods, "amplitudes": values,
        }),
    )?;
    Ok(())
}
