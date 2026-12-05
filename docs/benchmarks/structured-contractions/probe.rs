//! Compare the public FFT-backed batch with the signed Fourier window kernel.
use num_complex::{Complex32, Complex64};
use quantsim_core::{
    circuit::{forward_qft_steps, Circuit},
    types::{Gate, Operation, Param},
    BasisIndex,
};
use std::{hint::black_box, time::Instant};

fn fixture(wires: usize, support: usize, windows: usize) -> Circuit {
    let mut c = Circuit::new(wires);
    let n = 1usize << wires;
    let mut state = vec![Complex32::ZERO; n];
    let scale = (support as f32).sqrt().recip();
    for i in 0..support {
        let x = (193 * i + 7) % n;
        state[x] = [Complex32::ONE, Complex32::I, -Complex32::ONE, -Complex32::I]
            [(i ^ (i >> 2)) % 4]
            * scale;
    }
    c.initial_state = Some(state);
    let qft = forward_qft_steps(0, wires).unwrap();
    c.steps = qft.clone();
    c.steps.push(vec![Operation::new(
        Gate::Z,
        vec![(wires - 1) as u32],
        vec![],
    )]);
    if windows == 8 {
        c.steps.push(vec![Operation::new(
            Gate::ZPow,
            vec![(wires - 3) as u32],
            vec![0.25],
        )]);
    }
    c.steps.extend(qft);
    c
}

// Compile constant frequency intervals by inspecting the authored diagonal gates.
struct Window {
    mean: Complex64,
    jump_dft: Vec<Complex64>,
    support: Vec<(usize, Complex64)>,
}

fn plan(c: &Circuit) -> Option<Window> {
    let qft = forward_qft_steps(0, c.num_qubits).ok()?;
    let (first, after) = c.steps.split_at_checked(qft.len())?;
    let (middle, last) = after.split_at_checked(after.len().checked_sub(qft.len())?)?;
    if first != qft || last != qft || middle.is_empty() {
        return None;
    }
    let mut gates = Vec::new();
    for op in middle.iter().flatten() {
        let &[wire] = op.qubits.as_slice() else {
            return None;
        };
        if op.matrix.is_some() || wire as usize >= c.num_qubits {
            return None;
        }
        let phase = match (&op.id, op.params.as_slice()) {
            (Gate::Z, []) => -Complex64::ONE,
            (Gate::ZPow, [Param::Scalar(p)]) if p.is_finite() => {
                Complex64::from_polar(1., std::f64::consts::PI * f64::from(*p))
            }
            _ => return None,
        };
        gates.push((wire as usize, phase));
    }
    let min_wire = gates.iter().map(|g| g.0).min()?;
    let intervals = 1usize << (c.num_qubits - min_wire);
    if intervals > 32 {
        return None;
    }
    let values: Vec<Complex64> = (0..intervals)
        .map(|i| {
            gates
                .iter()
                .filter(|(q, _)| i >> (q - min_wire) & 1 != 0)
                .map(|(_, phase)| phase)
                .product()
        })
        .collect();
    let mean = values.iter().sum::<Complex64>() / intervals as f64;
    let mut jump_dft: Vec<_> = (0..intervals)
        .map(|r| {
            values
                .iter()
                .enumerate()
                .map(|(k, v)| {
                    let prev = values[(k + intervals - 1) % intervals];
                    let turn = (r * k) % intervals;
                    let root = match turn {
                        0 => Complex64::ONE,
                        x if 2 * x == intervals => -Complex64::ONE,
                        x if 4 * x == intervals => Complex64::I,
                        x if 4 * x == 3 * intervals => -Complex64::I,
                        x => Complex64::from_polar(
                            1.,
                            std::f64::consts::TAU * (x as f64 / intervals as f64),
                        ),
                    };
                    (v - prev) * root
                })
                .sum::<Complex64>()
        })
        .collect();
    jump_dft[0] = Complex64::ZERO; // the jumps telescope exactly
    let support = c
        .initial_state
        .as_ref()?
        .iter()
        .enumerate()
        .filter(|(_, v)| **v != Complex32::ZERO)
        .map(|(i, v)| (i, Complex64::new(v.re.into(), v.im.into())))
        .collect();
    Some(Window {
        mean,
        jump_dft,
        support,
    })
}

fn kernel(n: usize, window: &Window, x: usize, y: usize) -> Complex64 {
    let t = (x + y) % n;
    if t == 0 {
        return window.mean;
    }
    let weight = window.jump_dft[t % window.jump_dft.len()];
    if weight == Complex64::ZERO {
        return Complex64::ZERO;
    }
    // Signed distance to the coincident node keeps both ends accurate.
    let t = if t > n / 2 {
        t as isize - n as isize
    } else {
        t as isize
    };
    let angle = std::f64::consts::PI * t as f64 / n as f64;
    weight * Complex64::new(1., angle.tan().recip()) / (2 * n) as f64
}

fn contract(n: usize, window: &Window, queries: &[usize]) -> Vec<Complex64> {
    queries
        .iter()
        .map(|&y| {
            window
                .support
                .iter()
                .map(|&(x, v)| kernel(n, window, x, y) * v)
                .sum()
        })
        .collect()
}
fn public(c: &Circuit, addresses: &[BasisIndex]) -> Vec<Complex64> {
    c.amplitudes_prefix(c.steps.len(), addresses)
        .unwrap()
        .amplitudes()
        .to_vec()
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let wires: usize = args[1].parse().unwrap();
    let n = 1usize << wires;
    let support: usize = args[2].parse().unwrap();
    let count: usize = args[3].parse().unwrap();
    let windows: usize = args[4].parse().unwrap();
    let c = fixture(wires, support, windows);
    let mut queries: Vec<_> = (0..count).map(|i| (16381 * i + 17) % n).collect();
    if count < n {
        queries[..3].copy_from_slice(&[n - 7, n - 6, n - 8]);
    }
    let addresses: Vec<_> = queries.iter().copied().map(Into::into).collect();
    if wires == 6 {
        let mut edited = c.clone();
        let op = edited
            .steps
            .iter_mut()
            .flatten()
            .rev()
            .find(|op| op.id == Gate::H)
            .unwrap();
        *op = Operation::new(Gate::X, op.qubits.to_vec(), vec![]);
        assert!(plan(&edited).is_none());
        let all: Vec<_> = (0..n).collect();
        let all_indices: Vec<_> = all.iter().copied().map(Into::into).collect();
        let wrong = contract(n, &plan(&c).unwrap(), &all);
        let actual = public(&edited, &all_indices);
        let error = wrong
            .iter()
            .zip(actual)
            .map(|(a, b)| (a - b).norm())
            .fold(0., f64::max);
        assert!(error > 1e-4, "edited QFT must differ: {error}");
        eprintln!("edited final Hadamard: declined; stale formula max error {error:e}");
    }
    if wires == 6 {
        // Examine every column of the actual circuit, including the coincident nodes.
        let all: Vec<_> = (0..n).collect();
        let addresses: Vec<_> = all.iter().copied().map(Into::into).collect();
        let mut basis = c.clone();
        let window = plan(&c).unwrap();
        let mut max_error = 0f64;
        for x in 0..n {
            let state = basis.initial_state.as_mut().unwrap();
            state.fill(Complex32::ZERO);
            state[x] = Complex32::ONE;
            for (y, observed) in public(&basis, &addresses).into_iter().enumerate() {
                max_error = max_error.max((kernel(n, &window, x, y) - observed).norm());
            }
        }
        assert!(max_error < 2e-6);
        eprintln!("complete {n}x{n} circuit matrix: max error {max_error:e}");
    }
    for i in 0..8 {
        let timed_public = || {
            let start = Instant::now();
            let values = black_box(public(&c, &addresses));
            (start.elapsed().as_secs_f64() * 1e3, values)
        };
        let timed_direct = || {
            let start = Instant::now();
            let occupied = black_box(plan(&c).unwrap());
            let setup = start.elapsed().as_secs_f64() * 1e3;
            let values = black_box(contract(n, &occupied, &queries));
            (setup, start.elapsed().as_secs_f64() * 1e3, values)
        };
        let (fft, direct) = if i % 2 == 0 {
            let fft = timed_public();
            (fft, timed_direct())
        } else {
            let direct = timed_direct();
            (timed_public(), direct)
        };
        let (fft_ms, actual) = fft;
        let (plan_ms, direct_ms, predicted) = direct;
        let delta = actual
            .iter()
            .zip(predicted)
            .map(|(a, b)| (a - b).norm())
            .fold(0., f64::max);
        assert!(delta < 2e-5, "physical amplitude error {delta:e}");
        if i != 0 {
            println!("{wires},{windows},{support},{count},{i},{fft_ms:.6},{plan_ms:.6},{direct_ms:.6},{delta:.12e}");
        }
    }
}
