//! Capacity replay for the fixed signed binary tree. One fresh process per trial.
#[path = "../../../gate-dominance/src/heap.rs"]
mod heap;

use num_complex::Complex64;
use quantsim_core::{
    circuit::Circuit,
    core::compact::CompactState,
    types::{Gate, Operation},
    BasisIndex,
};
use rand::{rngs::StdRng, seq::SliceRandom, Rng, SeedableRng};
use std::{
    env,
    fs::File,
    io::{self, BufWriter, Read, Write},
    time::{Duration, Instant},
};

fn memory_budget() -> usize {
    5_000_000_000
}

fn stage(name: &str) {
    println!("stage,{name}");
    io::stdout().flush().unwrap();
}

struct Tree {
    n: usize,
    permutation: Option<Vec<u32>>,
    mask: Vec<u8>,
}

fn target(q: usize) -> bool {
    (q + 1).ilog2() % 2 == 1
}

impl Tree {
    fn wire(&self, q: usize) -> u32 {
        self.permutation.as_ref().map_or(q as u32, |p| p[q])
    }
    fn bit(&self, i: usize) -> u8 {
        (self.mask[i / 8] >> (i % 8)) & 1
    }
    fn turn(&self, child: usize) -> u8 {
        1 + 2 * self.bit(self.n + child - 1)
    }

    fn circuit(&self) -> Circuit {
        let single = |id, q| Operation::new(id, vec![q], vec![]);
        let mut c = Circuit::new(self.n);
        c.steps
            .push((0..self.n as u32).map(|q| single(Gate::H, q)).collect());
        let mut signs = vec![false; self.n];
        for q in 0..self.n {
            signs[self.wire(q) as usize] = self.bit(q) != 0;
        }
        c.steps.push(
            signs
                .into_iter()
                .enumerate()
                .filter(|(_, s)| *s)
                .map(|(q, _)| single(Gate::Z, q as u32))
                .collect(),
        );
        for q in 1..self.n {
            c.steps.push(vec![Operation::new(
                Gate::CZPow,
                vec![self.wire((q - 1) / 2), self.wire(q)],
                vec![if self.turn(q) == 3 { -0.5 } else { 0.5 }],
            )]);
        }
        c.steps.push(
            (1..self.n)
                .filter(|&q| target(q))
                .map(|q| single(Gate::H, self.wire(q)))
                .collect(),
        );
        c
    }

    fn phase(&self, q: usize, x: &BasisIndex) -> u8 {
        let selected = |q| u8::from(x.bit(self.wire(q) as u64));
        let mut p = 2 * self.bit(q) + self.turn(q) * selected((q - 1) / 2);
        for child in 2 * q + 1..(2 * q + 3).min(self.n) {
            p += self.turn(child) * selected(child);
        }
        p % 4
    }

    fn probe(&self, rng: &mut StdRng, supported: bool) -> BasisIndex {
        let mut data = vec![0; self.n.div_ceil(32)];
        for q in 0..self.n {
            let w = self.wire(q) as usize;
            data[w / 32] |= u32::from(rng.gen::<bool>()) << (w % 32);
        }
        let mut x = BasisIndex::new(data);
        if supported {
            for q in (1..self.n).filter(|&q| target(q)) {
                let p = self.phase(q, &x);
                if p % 2 == 0 {
                    x.set_bit(self.wire(q) as u64, p == 2);
                }
            }
        }
        x
    }

    // For a fixed exterior every target contributes 0, sqrt(2) or a unit
    // eighth turn. Check representability separately from exact support.
    fn expected(&self, x: &BasisIndex) -> Option<Complex64> {
        let mut free = self.n;
        let mut angle = 0i64;
        for q in 0..self.n {
            let bit = u8::from(x.bit(self.wire(q) as u64));
            if target(q) {
                match (self.phase(q, x) + 2 * bit) % 4 {
                    0 => free -= 1,
                    1 => angle += 1,
                    2 => return None,
                    _ => angle -= 1,
                }
            } else {
                angle += i64::from(4 * bit * self.bit(q));
            }
        }
        let (re, im) = [
            (1., 0.),
            (1., 1.),
            (0., 1.),
            (-1., 1.),
            (-1., 0.),
            (-1., -1.),
            (0., -1.),
            (1., -1.),
        ][angle.rem_euclid(8) as usize];
        let scale = 2f64.powf(-0.5 * (free + (angle & 1) as usize) as f64);
        Some(Complex64::new(re * scale, im * scale))
    }
}

// Attribute live requested bytes on the already-authored tree. This mode ends
// before evolution and does not include the profiling walk in normal timings.
fn profile_storage(c: &Circuit, authored_bytes: usize, gates: usize) {
    use std::mem::{size_of, size_of_val};
    let slot = size_of::<Operation>();
    let slots: usize = c.steps.iter().map(Vec::capacity).sum();
    let column_bytes = c.steps.capacity() * size_of::<Vec<Operation>>();
    let role_bytes = c.qubit_roles.capacity() * size_of_val(&c.qubit_roles[0]);
    let prep_bytes = c.initial_preps.capacity() * size_of_val(&c.initial_preps[0]);
    let mut operand_heap = 0;
    let mut param_heap = 0;
    for op in c.steps.iter().flatten() {
        if op.qubits.spilled() {
            operand_heap += op.qubits.capacity() * size_of::<u32>();
        }
        if op.params.spilled() {
            param_heap += op.params.capacity() * size_of_val(&op.params[0]);
        }
        assert!(op.name.is_none() && op.matrix.is_none());
    }

    // Measure the registry separately rather than calling a residual its size.
    // The fresh empty circuit contains only its registry and two wire vectors.
    let before = heap::start();
    let empty = Circuit::new(1);
    let registry_bytes = heap::start()
        - before
        - empty.qubit_roles.capacity() * size_of_val(&empty.qubit_roles[0])
        - empty.initial_preps.capacity() * size_of_val(&empty.initial_preps[0]);
    drop(empty);
    let accounted = slots * slot
        + column_bytes
        + role_bytes
        + prep_bytes
        + operand_heap
        + param_heap
        + registry_bytes;
    assert_eq!(accounted, authored_bytes);

    let example = &c.steps[0][0];
    let id = size_of_val(&example.id);
    let name = size_of_val(&example.name);
    let params = size_of_val(&example.params);
    let wires = size_of_val(&example.qubits);
    let matrix = size_of_val(&example.matrix);
    let fields = [
        ("qubits", c.num_qubits),
        ("columns", c.steps.len()),
        ("column_capacity", c.steps.capacity()),
        ("gates", gates),
        ("gate_slots", slots),
        ("gate_bytes", slot),
        ("slot_id_bytes", id),
        ("slot_name_bytes", name),
        ("slot_params_bytes", params),
        ("slot_wires_bytes", wires),
        ("slot_matrix_bytes", matrix),
        (
            "slot_padding_bytes",
            slot - id - name - params - wires - matrix,
        ),
        ("occupied_gate_bytes", gates * slot),
        ("unused_gate_bytes", (slots - gates) * slot),
        ("column_vector_bytes", column_bytes),
        ("wire_role_bytes", role_bytes),
        ("wire_prep_bytes", prep_bytes),
        ("operand_spill_bytes", operand_heap),
        ("param_spill_bytes", param_heap),
        ("registry_bytes", registry_bytes),
        ("authored_bytes", authored_bytes),
    ];
    for (name, value) in fields {
        println!("storage,{name},{value}");
    }
}

fn main() {
    let args: Vec<_> = env::args().collect();
    let n: usize = args[1].parse().unwrap();
    assert!((54..=u32::MAX as usize).contains(&n));
    stage("fixture");
    let mut mask = vec![0; (2 * n - 1).div_ceil(8)];
    File::open(&args[3]).unwrap().read_exact(&mut mask).unwrap();
    let permutation = match args[2].as_str() {
        "natural" => None,
        "shuffled" => {
            let mut p: Vec<_> = (0..n as u32).collect();
            p.shuffle(&mut StdRng::seed_from_u64(4517));
            Some(p)
        }
        _ => panic!("invalid layout"),
    };
    let tree = Tree {
        n,
        permutation,
        mask,
    };
    stage("author");
    let start_heap = heap::start();
    let start = Instant::now();
    let c = tree.circuit();
    let authored = start.elapsed();
    let gates: usize = c.steps.iter().map(Vec::len).sum();
    let mut peak = heap::peak();
    let input_heap = heap::start();
    println!(
        "authored,{gates},{},{}",
        input_heap - start_heap,
        authored.as_nanos()
    );
    if args.get(4).is_some_and(|arg| arg == "profile-storage") {
        profile_storage(&c, input_heap - start_heap, gates);
        return;
    }
    stage("evolve");
    let start = Instant::now();
    let CompactState::Grouped(g) = c.run_compact_prefix(c.steps.len()).unwrap() else {
        panic!("unexpected automatic route")
    };
    let evolved = start.elapsed();
    peak = peak.max(heap::peak());
    let state_heap = heap::start();
    println!("evolved,{},{}", state_heap - input_heap, evolved.as_nanos());
    // Optional comparison evidence is streamed outside the lookup and sampling timers.
    let mut evidence = env::var_os("TREE_CAPACITY_EVIDENCE")
        .map(|path| BufWriter::new(File::create(path).unwrap()));
    stage("lookup");
    let mut rng = StdRng::seed_from_u64(1841);
    let mut elapsed = Duration::ZERO;
    let (mut occupied, mut underflow, mut forbidden) = (0, 0, 0);
    for i in 0..64 {
        let x = tree.probe(&mut rng, i % 2 == 0);
        let start = Instant::now();
        let amp = g.amplitude_wide(&x).unwrap();
        elapsed += start.elapsed();
        if let Some(f) = &mut evidence {
            f.write_all(&amp.re.to_le_bytes()).unwrap();
            f.write_all(&amp.im.to_le_bytes()).unwrap();
        }
        match tree.expected(&x) {
            Some(value) => {
                assert_eq!(amp, value);
                if value == Complex64::ZERO {
                    underflow += 1;
                } else {
                    occupied += 1;
                }
            }
            None => {
                assert!(i % 2 == 1);
                assert_eq!(amp, Complex64::ZERO);
                forbidden += 1;
            }
        }
    }
    println!(
        "looked,{},{occupied},{underflow},{forbidden}",
        elapsed.as_nanos()
    );
    stage("sample");
    let start = Instant::now();
    let shots = g.sample_wide(256, 42);
    println!("sampled,{}", start.elapsed().as_nanos());
    if let Some(mut f) = evidence {
        for shot in &shots {
            let mut bytes = shot.to_bytes_le();
            bytes.resize(n.div_ceil(8), 0);
            f.write_all(&bytes).unwrap();
        }
        f.flush().unwrap();
    }
    stage("verify");
    assert_eq!(shots.len(), 256);
    let mut checked = 0usize;
    for x in &shots {
        assert!(x.bits() <= n as u64);
        for q in (1..n).filter(|&q| target(q)) {
            let phase = tree.phase(q, x);
            if phase % 2 == 0 {
                assert_eq!(x.bit(tree.wire(q) as u64), phase == 2);
                checked += 1;
            }
        }
    }
    assert!(checked > 0);
    println!("done,{},{}", peak.max(heap::peak()), checked);
}
