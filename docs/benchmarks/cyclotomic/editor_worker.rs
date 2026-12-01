use quantsim_core::{
    circuit::Circuit,
    types::{Gate, Operation},
};
use quantsim_ui::{messages::Message, QCSimApp};
use std::{fs, io::Write, time::Instant};
fn main() {
    let args: Vec<_> = std::env::args().collect();
    let n: usize = args[1].parse().unwrap();
    let mut c = Circuit::new(n);
    for line in fs::read_to_string(&args[2]).unwrap().lines() {
        let f: Vec<_> = line.split_whitespace().collect();
        let step: usize = f[0].parse().unwrap();
        if c.steps.len() == step {
            c.steps.push(vec![]);
        }
        let (gate, params) = match f[1] {
            "H" => (Gate::H, vec![]),
            "T" => (Gate::ZPow, vec![0.25]),
            "S" => (Gate::SqrtZ, vec![]),
            "Z" => (Gate::Z, vec![]),
            "Tdag" => (Gate::ZPow, vec![-0.25]),
            "CX" => (Gate::CX, vec![]),
            _ => panic!(),
        };
        c.steps[step].push(Operation::new(
            gate,
            f[2..].iter().map(|q| q.parse().unwrap()).collect(),
            params,
        ));
    }
    let end = c.steps.len() - 2;
    let mut app = QCSimApp::default();
    app.state.circuit_state.circuit = c;
    for (name, step) in [
        ("last-t", end - 1),
        ("last-cx", end),
        ("after-h", end + 1),
        ("after-cx", end + 2),
        ("back", end),
    ] {
        let start = Instant::now();
        app.handle_message(Message::SelectTimestep(step));
        let ms = start.elapsed().as_secs_f64() * 1e3;
        assert_eq!(app.state.ui_state.error_message, None);
        assert_eq!(app.state.ui_state.current_timestep, step);
        println!("{name},{ms}");
        if let Ok(dir) = std::env::var("VECTORS") {
            let mut f = std::io::BufWriter::new(fs::File::create(format!("{dir}/{name}")).unwrap());
            for z in app
                .state
                .simulation_state
                .quantum_state
                .as_ref()
                .unwrap()
                .state_vector
                .iter()
            {
                f.write_all(&z.re.to_le_bytes()).unwrap();
                f.write_all(&z.im.to_le_bytes()).unwrap();
            }
            f.flush().unwrap();
        }
    }
}
