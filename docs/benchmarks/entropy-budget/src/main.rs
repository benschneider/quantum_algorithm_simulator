#[path = "../../gate-dominance/src/heap.rs"]
mod heap;
mod star_shots;
mod transition;
use std::sync::atomic::{AtomicUsize, Ordering};
static BUDGET: AtomicUsize = AtomicUsize::new(250_000_000);
fn memory_budget() -> usize {
    BUDGET.load(Ordering::Relaxed)
}
use num_complex::Complex64;
use quantsim_core::{
    circuit::Circuit,
    core::compact::CompactState,
    types::{Gate, Operation},
};
const N: usize = 100;

fn main() {
    let a: Vec<_> = std::env::args().collect();
    BUDGET.store(a[5].parse().unwrap(), Ordering::Relaxed);
    let family = &a[1];
    let edges: usize = a[2].parse().unwrap();
    let k: usize = a[3].parse().unwrap();
    let bytes: Vec<u8> = a[4]
        .as_bytes()
        .chunks_exact(2)
        .map(|s| u8::from_str_radix(std::str::from_utf8(s).unwrap(), 16).unwrap())
        .collect();
    let bit = |i: usize| i < k && bytes[i / 8] & (1 << (i % 8)) != 0;
    let mut c = Circuit::new(N);
    c.steps.push(
        (0..N)
            .map(|q| Operation::new(Gate::H, vec![q as u32], vec![]))
            .collect(),
    );
    c.steps.push(
        (0..N)
            .filter(|&q| bit(q))
            .map(|q| Operation::new(Gate::Z, vec![q as u32], vec![]))
            .collect(),
    );
    let control = family == "star-control";
    let control_targets = if control {
        a[6].split(',')
            .map(|q| q.parse::<u32>().unwrap())
            .collect::<Vec<_>>()
    } else {
        Vec::new()
    };
    // Wire 99 is a spectator for every star-control fixture.
    let early_spectator = control && a.get(7).is_some_and(|s| s == "early-spectator");
    if early_spectator {
        assert!(edges < 99 && control_targets.contains(&99));
        c.steps
            .push(vec![Operation::new(Gate::H, vec![99], vec![])]);
    }
    // Pair phases are in units of pi/2. Keep the analytic probes outside the timed state.
    let mut phases = vec![0i8; N * N];
    let mut add = |x: usize, y: usize, phase: i8| {
        phases[x * N + y] += phase;
        if family == "graph-hcxh" {
            for (gate, qs) in [
                (Gate::H, vec![y as u32]),
                (Gate::CX, vec![x as u32, y as u32]),
                (Gate::H, vec![y as u32]),
            ] {
                c.steps.push(vec![Operation::new(gate, qs, vec![])]);
            }
            return;
        }
        let gate = if phase == 2 {
            Operation::new(Gate::CZ, vec![x as u32, y as u32], vec![])
        } else {
            Operation::new(
                Gate::CZPow,
                vec![x as u32, y as u32],
                vec![0.5 * phase as f32],
            )
        };
        c.steps.push(vec![gate]);
    };
    match family.as_str() {
        "graph-cz" | "graph-hcxh" => {
            let mut i = N;
            for x in 0..N {
                for y in x + 1..N {
                    if bit(i) {
                        add(x, y, 2);
                    }
                    i += 1;
                }
            }
        }
        "four-phase" | "four-phase-h" => {
            // Each pair independently takes i^w, w = 0,1,2,3. Use the same
            // signed CZPow primitive throughout, including two +i gates for -1.
            let mut i = N;
            for x in 0..N {
                for y in x + 1..N {
                    match usize::from(bit(i)) + 2 * usize::from(bit(i + 1)) {
                        1 => add(x, y, 1),
                        2 => {
                            add(x, y, 1);
                            add(x, y, 1);
                        }
                        3 => add(x, y, -1),
                        _ => {}
                    }
                    i += 2;
                }
            }
        }
        "chain" | "star" | "star-hh" | "star-five-h" | "star-control" => {
            for e in 0..edges {
                add(
                    if family == "chain" { e } else { 0 },
                    e + 1,
                    if bit(N + e) { -1 } else { 1 },
                );
            }
        }
        _ => unreachable!(),
    }
    let mixed: &[u32] = match family.as_str() {
        "star-hh" => &[0, 1],
        "star-five-h" => &[0, 1, 2, 3, 4],
        "star-control" => &control_targets,
        "four-phase-h" => &[0],
        _ => &[],
    };
    if !mixed.is_empty() {
        c.steps.push(
            mixed
                .iter()
                .filter(|&&q| !(early_spectator && q == 99))
                .map(|&q| Operation::new(Gate::H, vec![q], vec![]))
                .collect(),
        );
    }
    if let Some(mode) = a.get(6).filter(|_| !control) {
        assert_eq!(family, "star-hh");
        if mode == "transition" {
            transition::measure(&c, edges, &bit);
            return;
        }
        if mode == "reference-shots" {
            for seed in [42, 53, 314159] {
                for shot in star_shots::reference(edges, mixed, &bit, seed) {
                    println!("{shot:x}");
                }
            }
            return;
        }
        let depth = c.steps.len();
        let state = match mode.as_str() {
            "grouped-shots" => c.run_grouped_prefix(depth).unwrap(),
            "auto-shots" => match c.run_compact_prefix(depth).unwrap() {
                CompactState::Grouped(state) => state,
                _ => panic!("expected grouped for the two-H star"),
            },
            _ => panic!("unknown verification mode"),
        };
        for seed in [42, 53, 314159] {
            for shot in state.sample(256, seed) {
                println!("{shot:x}");
            }
        }
        return;
    }
    let gates = c.steps.iter().map(|s| s.len()).sum::<usize>();
    let baseline = heap::start();
    let start = std::time::Instant::now();
    let state = c.run_compact_prefix(c.steps.len()).unwrap();
    let ns = start.elapsed().as_nanos();
    let peak = heap::peak() - baseline;
    let retained = heap::start() - baseline;
    let route = match &state {
        CompactState::Product(_) => "product",
        CompactState::Grouped(_) => "grouped",
        CompactState::PairedSite(_) => "mps",
        CompactState::Stabilizer(_) => "tableau",
        CompactState::CliffordDiagonal(_) => "clifford-diagonal",
    };
    let view = if let CompactState::Stabilizer(s) = &state {
        Some(s.amplitude_view())
    } else {
        None
    };
    let all = (1u128 << N) - 1;
    let mut error = 0.0f64;
    for addr in [
        0,
        1,
        all,
        all / 3,
        (all / 3) << 1,
        all / 5,
        all >> 1,
        (1 << 99) | 1,
    ] {
        let amp = match &state {
            CompactState::Product(s) => s.amplitude(addr),
            CompactState::CliffordDiagonal(s) => s.amplitude(addr),
            CompactState::Grouped(s) => s.amplitude(addr),
            CompactState::PairedSite(s) => s.amplitude_wide(&addr.into()),
            CompactState::Stabilizer(_) => view.as_ref().unwrap().amplitude(addr),
        }
        .unwrap();
        // A terminal H on m wires combines 2^m pre-H amplitudes. Only
        // the diagnostic oracle expands those terms, after timed evolution.
        let mixed_mask = mixed.iter().fold(0u128, |mask, &q| mask | (1u128 << q));
        let (mut re, mut im) = (0i32, 0i32);
        for local in 0..1usize << mixed.len() {
            let mut source = addr & !mixed_mask;
            for (i, &q) in mixed.iter().enumerate() {
                source |= (((local >> i) & 1) as u128) << q;
            }
            let mut phase = 2 * (source & addr & mixed_mask).count_ones() as i32;
            for x in 0..N {
                if source >> x & 1 != 0 {
                    if bit(x) {
                        phase += 2;
                    }
                    for y in x + 1..N {
                        if source >> y & 1 != 0 {
                            phase += phases[x * N + y] as i32;
                        }
                    }
                }
            }
            let (r, i) = [(1, 0), (0, 1), (-1, 0), (0, -1)][phase.rem_euclid(4) as usize];
            re += r;
            im += i;
        }
        let expected =
            Complex64::new(f64::from(re), f64::from(im)) * 2f64.powf(-(mixed.len() as f64) / 2.0);
        let relative_error = (amp * 2f64.powi(50) - expected).norm();
        assert!(relative_error.is_finite());
        error = error.max(relative_error);
    }
    assert!(error < 1e-5, "{family} {k} {error}");
    if control {
        let CompactState::Grouped(grouped) = &state else {
            panic!("expected grouped star");
        };
        if a.get(7).is_some_and(|mode| mode == "check-five-shots") {
            assert_eq!(mixed.len(), 5);
            let mut matches = 0;
            let mut sampling_ns = 0;
            for seed in [42, 53, 314159] {
                let start = std::time::Instant::now();
                let actual = grouped.sample(256, seed);
                sampling_ns += start.elapsed().as_nanos();
                let expected = star_shots::reference(edges, mixed, &bit, seed);
                matches += actual.iter().zip(&expected).filter(|(a, b)| a == b).count();
            }
            println!("{matches},{sampling_ns}");
            return;
        }
        println!(
            "{route},{gates},{retained},{peak},{error:e},{ns},{},{}",
            grouped.stored_amplitudes(),
            grouped.largest_group_size()
        );
    } else {
        println!("{route},{gates},{retained},{peak},{error:e},{ns}");
    }
}
