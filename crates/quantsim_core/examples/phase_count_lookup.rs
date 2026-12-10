//! Public amplitude lookup for the exact phase-counting benchmark.
use quantsim_core::{
    circuit::{Circuit, CircuitData},
    BasisIndex,
};
use std::{borrow::Cow, env, fs::File, time::Instant};

fn main() {
    let mut args = env::args().skip(1);
    let data: CircuitData =
        serde_json::from_reader(File::open(args.next().expect("circuit JSON")).unwrap()).unwrap();
    let words = std::fs::read(args.next().expect("addresses JSON")).unwrap();
    // Existing benchmark files use JSON integers. Decimal strings also cover
    // high physical bits on registers wider than 128 wires.
    let addresses = match serde_json::from_slice::<Vec<u128>>(&words) {
        Ok(words) => words.into_iter().map(BasisIndex::from).collect(),
        Err(_) => serde_json::from_slice::<Vec<String>>(&words)
            .expect("array of integers or decimal strings")
            .iter()
            .map(|s| s.parse::<BasisIndex>().expect("unsigned basis address"))
            .collect::<Vec<_>>(),
    };
    let mut circuit = Circuit::new(data.num_qubits);
    circuit.update_from_data(data).unwrap();
    let mode = args.next();
    let page_size: usize = args
        .next()
        .map(|s| s.parse().expect("addresses per page"))
        .unwrap_or(addresses.len().max(1));
    assert!(page_size > 0);
    let depth = circuit.steps.len();
    let start = Instant::now();
    let view = match mode.as_deref() {
        Some("--prepare-once") => Some(circuit.prepare_amplitude_prefix(depth).unwrap()),
        Some("--replan") | None => None,
        _ => panic!("expected --prepare-once or --replan"),
    };
    let setup = start.elapsed();
    let mut values = Vec::with_capacity(addresses.len());
    let mut page_seconds = 0.0;
    let mut method = quantsim_core::core::compact::AmplitudeBatchMethod::Empty;
    for query in addresses.chunks(page_size) {
        let page_start = Instant::now();
        let batch;
        let page = match &view {
            Some(view) => {
                method = view.method();
                Cow::Owned(view.amplitudes_wide(query).unwrap())
            }
            None => {
                batch = circuit.amplitudes_prefix(depth, query).unwrap();
                method = batch.method();
                Cow::Borrowed(batch.amplitudes())
            }
        };
        page_seconds += page_start.elapsed().as_secs_f64();
        values.extend_from_slice(&page);
    }
    let amplitudes: Vec<_> = values.iter().map(|v| [v.re, v.im]).collect();
    println!(
        "{}",
        serde_json::json!({
            "method": format!("{method:?}"), "seconds": setup.as_secs_f64() + page_seconds,
            "setup_seconds": setup.as_secs_f64(), "lookup_seconds": page_seconds, "pages": addresses.len().div_ceil(page_size),
            "amplitudes": amplitudes
        })
    );
}
