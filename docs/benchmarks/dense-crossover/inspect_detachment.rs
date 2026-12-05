//! Inspect retained factors separately from the timed grouped runs.
#[allow(dead_code)]
mod schedule_prefix;
fn main() {
    println!("wires,case,largest_group,stored");
    for n in [16, 20, 22] {
        for tail in [
            "0",
            "undo",
            "forward",
            "shuffle",
            "imaginary",
            "unequal",
            "tilted",
        ] {
            let c = schedule_prefix::phase_sequence(n, tail);
            let s = c.run_grouped_prefix(c.steps.len()).unwrap();
            println!(
                "{n},{tail},{},{}",
                s.largest_group_size(),
                s.stored_amplitudes()
            );
        }
    }
}
