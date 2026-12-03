use nalgebra::{Complex, DMatrix};
use quantsim_core::{
    circuit::{Circuit, CircuitData},
    types::GateMatrix,
};
use serde_json::{json, Value};

type C = Complex<f32>;

fn data(matrix: Value, wires: &[u32]) -> CircuitData {
    serde_json::from_value(json!({
        "num_qubits": 4,
        "steps": [[{"id": "Custom", "qubits": wires, "matrix": matrix}]]
    }))
    .unwrap()
}

fn load(data: CircuitData) -> Circuit {
    let mut circuit = Circuit::new(data.num_qubits);
    circuit.update_from_data(data).unwrap();
    circuit
}

fn amplitudes(circuit: &Circuit) -> Vec<(u32, u32)> {
    let result = circuit.run(&Default::default());
    assert!(result.diagnostics.is_empty(), "{:?}", result.diagnostics);
    result
        .final_state_vector
        .unwrap()
        .into_iter()
        .map(|z| (z.re.to_bits(), z.im.to_bits()))
        .collect()
}

#[test]
fn sparse_custom_export_runs_and_round_trips_in_engine_order() {
    let tiny = 1e-15f32;
    let mut matrix = DMatrix::zeros(8, 8);
    // Permute output rows, then mix the first two columns by a tiny angle.
    for col in 0..8 {
        matrix[((5 * col + 3) % 8, col)] = C::new(0.0, 1.0);
    }
    matrix[(0, 0)] = C::new(0.0, tiny);
    matrix[(3, 1)] = C::new(0.0, -tiny);
    let rows: Vec<Vec<_>> = (0..8)
        .map(|r| (0..8).map(|c| matrix[(r, c)]).collect())
        .collect();
    let mut editable = data(json!({"BigEndian": rows}), &[3, 0, 2]);
    let saved = serde_json::to_string(&editable).unwrap();
    let expected = amplitudes(&load(editable.clone()));
    assert!(expected.contains(&(0, tiny.to_bits())));
    assert_eq!(
        amplitudes(&load(serde_json::from_str(&saved).unwrap())),
        expected
    );

    editable.compact_custom_gate_matrices();
    let encoded = serde_json::to_value(&editable).unwrap();
    let csr = &encoded["steps"][0][0]["matrix"]["LittleEndian"];
    assert_eq!(csr["nrows"], 8);
    assert_eq!(csr["ncols"], 8);
    assert_eq!(csr["row_offsets"].as_array().unwrap().len(), 9);
    assert_eq!(csr["col_indices"].as_array().unwrap().len(), 10);
    assert_eq!(csr["values"].as_array().unwrap().len(), 10);
    assert!(csr["values"]
        .as_array()
        .unwrap()
        .iter()
        .all(|v| v != &json!([0.0, 0.0])));

    let mut sparse: CircuitData = serde_json::from_value(encoded.clone()).unwrap();
    sparse.compact_custom_gate_matrices();
    assert_eq!(serde_json::to_value(&sparse).unwrap(), encoded);
    let mut circuit = load(sparse);
    assert_eq!(amplitudes(&circuit), expected);
    for _ in 0..2 {
        assert!(circuit.prepare_for_execution().is_empty());
        assert_eq!(amplitudes(&circuit), expected);
    }
}

#[test]
fn fully_populated_custom_gate_keeps_dense_export() {
    let mut circuit = data(json!({"BigEndian": [[0.707,0.707],[0.707,-0.707]]}), &[1]);
    let dense = serde_json::to_value(&circuit).unwrap();
    circuit.compact_custom_gate_matrices();
    assert_eq!(serde_json::to_value(&circuit).unwrap(), dense);
}

#[test]
fn malformed_sparse_storage_is_rejected_at_decode() {
    let empty = json!({"nrows":2,"ncols":2,"row_offsets":[0,0,0],"col_indices":[],"values":[]});
    for (key, bad_value) in [
        ("nrows", json!(usize::MAX)),
        ("row_offsets", json!([0, 2, 0])),
        ("row_offsets", json!([1, 0, 0])),
        ("row_offsets", json!([0])),
        ("row_offsets", json!([0, 0, 2])),
        ("values", json!([[1, 0]])),
    ] {
        let mut bad = empty.clone();
        bad[key] = bad_value;
        assert!(serde_json::from_value::<GateMatrix>(json!({"LittleEndian": bad})).is_err());
    }
    for indices in [[0, 0], [1, 0], [0, 2]] {
        let mut bad = empty.clone();
        bad["row_offsets"] = json!([0, 2, 2]);
        bad["col_indices"] = json!(indices);
        bad["values"] = json!([[1, 0], [1, 0]]);
        assert!(serde_json::from_value::<GateMatrix>(json!({"LittleEndian": bad})).is_err());
    }
}

#[test]
fn sparse_gate_dimensions_must_match_target_arity_before_execution() {
    for (rows, cols) in [(0, 0), (2, 3), (3, 3), (4, 4)] {
        let json = json!({"num_qubits":1, "steps":[[{"id":"Custom","qubits":[0],
            "matrix":{"LittleEndian":{"nrows":rows, "ncols":cols,
                "row_offsets":vec![0; rows+1], "col_indices":[], "values":[]}}}]]});
        if let Ok(data) = serde_json::from_value::<CircuitData>(json) {
            let result = load(data).run(&Default::default());
            assert!(!result.diagnostics.is_empty());
            assert!(result.final_state_vector.is_none());
        }
    }
}

#[test]
fn named_gate_matrix_overrides_round_trip_in_both_layouts() {
    let dense = json!({"BigEndian": [[[0, 0], [1, 0], [1, 0], [0, 0]], 2, 2]});
    let sparse = json!({"LittleEndian": {
        "nrows": 2, "ncols": 2, "row_offsets": [0, 1, 2],
        "col_indices": [1, 0], "values": [[1, 0], [1, 0]]
    }});
    for matrix in [dense, sparse] {
        let mut circuit = data(matrix.clone(), &[1]);
        // The label is Z, but the saved matrix applies X to wire 1.
        let gate = &mut circuit.steps[0][0];
        gate.id = quantsim_core::types::Gate::Z;
        let json = serde_json::to_value(&circuit).unwrap();
        let expected: GateMatrix = serde_json::from_value(matrix).unwrap();
        assert_eq!(json["steps"][0][0]["matrix"], serde_json::to_value(expected).unwrap());
        let restored: CircuitData = serde_json::from_value(json).unwrap();
        assert_eq!(restored.steps, circuit.steps);
        let actual = amplitudes(&load(restored));
        for (i, value) in actual.into_iter().enumerate() {
            assert_eq!(value, (f32::from(i == 2).to_bits(), 0));
        }
    }
}
