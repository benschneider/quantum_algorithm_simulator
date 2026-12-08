//! Replay the Hubbard template as one joint state, placing the two spins of each site together.
use quantsim_core::{circuit::Circuit, circuits::load_template, core::compact::CompactState};
use std::time::Instant;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let authored = load_template("hubbard_dimer_quench")?;
    let depth = authored.steps.len();
    let sites = authored.num_qubits / 2;
    let site_wire = |q: usize| 2 * (q % sites) + q / sites;
    assert_eq!(authored.num_qubits, 2 * sites);
    assert!(authored.initial_state.is_none(), "expected a product input");

    let original = authored
        .plan_compact_prefix(depth)
        .map_err(|e| e.message)?
        .method();
    let mut circuit = Circuit::new(authored.num_qubits);
    for (q, prep) in authored.initial_preps.into_iter().enumerate() {
        circuit.initial_preps[site_wire(q)] = prep;
    }
    circuit.steps = authored.steps;
    for op in circuit.steps.iter_mut().flatten() {
        for q in &mut op.qubits {
            *q = site_wire(*q as usize) as u32;
        }
    }

    let start = Instant::now();
    let (method, result) = circuit
        .run_compact_prefix_with_method(depth)
        .map_err(|e| e.message)?;
    let elapsed = start.elapsed();
    let CompactState::PairedSite(state) = result else {
        return Err("expected a paired-site MPS for the site ordering".into());
    };
    let gates: usize = circuit.steps.iter().map(Vec::len).sum();
    println!("{gates} gates in {depth} steps. Plans in authored and site order: {original:?}, {method:?}");
    println!(
        "Evolution {elapsed:?}, largest final bond {}, retained tensor bytes {}",
        state.max_bond(),
        state.retained_bytes()
    );

    let one = state.computational_readout().probability_one;
    println!("Site    P(up)    P(down)");
    for site in 0..sites {
        println!(
            "{site:>4}    {:.4}    {:.4}",
            one[site_wire(site)],
            one[site_wire(sites + site)]
        );
    }
    let shots = state.sample_wide(1024, 311);
    let conserved = shots
        .iter()
        .filter(|shot| {
            [0, sites].into_iter().all(|offset| {
                (0..sites)
                    .filter(|&s| shot.bit(site_wire(offset + s) as u64))
                    .count()
                    == sites / 2
            })
        })
        .count();
    println!(
        "{conserved}/{} joint shots contain {} electrons of each spin (seed 311)",
        shots.len(),
        sites / 2
    );
    assert_eq!(conserved, shots.len());
    Ok(())
}
