#[path = "worker_box.rs"]
mod worker_box;
use super::{Gate, Instant};
use quantsim_core::core::pauli_response::LinearParityPlan;
pub(super) fn run(n: usize, params: usize, gates: &[Gate], args: &[String]) {
    let lines = std::fs::read_to_string(&args[4]).unwrap();
    let rows: Vec<Vec<usize>> = lines
        .lines()
        .map(|s| s.split_whitespace().map(|x| x.parse().unwrap()).collect())
        .collect();
    let p: Vec<f64> = std::fs::read_to_string(&args[5])
        .unwrap()
        .split_whitespace()
        .map(|x| x.parse().unwrap())
        .collect();
    let checks: usize = args[6].parse().unwrap();
    let count: usize = args[7].parse().unwrap();
    let raw = args[8] == "raw";
    let start = Instant::now();
    let plan = LinearParityPlan::with_uniform(n, params, gates, &rows, 4096).unwrap();
    let build = start.elapsed();
    if args[8] == "stream" {
        stream(&plan, rows.len(), checks);
        return;
    }
    let start = Instant::now();
    let s = plan.sampler(&p, 0., 0).unwrap();
    let mut mask = vec![0; s.words()];
    for i in 0..checks {
        mask[i / 64] |= 1 << (i % 64);
    }
    let mut shot = vec![0; s.words()];
    let mut c = s
        .conditioned(&mask, &shot, 4096, 1 << 20, 37605)
        .unwrap()
        .unwrap();
    let prep = start.elapsed();
    let start = Instant::now();
    let means = std::hint::black_box(c.factor_marginals());
    let marginal = start.elapsed();
    if raw {
        assert!(plan.offset().iter().all(|x| *x == 0));
        println!("{:?}", plan.basis());
        println!("{:?}", means);
    }
    let start = Instant::now();
    let mut digest = 0u64;
    for _ in 0..count {
        c.draw(&mut shot).unwrap();
        for (v, m) in shot.iter().zip(&mask) {
            assert_eq!(v & m, 0);
            digest = digest.rotate_left(7) ^ v;
        }
        if raw {
            for v in &shot {
                print!("{v} ");
            }
            println!();
        }
    }
    let draw = start.elapsed();
    let e = c.event();
    println!(
        "{} {} {} {} {} {} {} {} {}",
        e.log_probability,
        e.peak_states,
        e.transitions,
        c.edges(),
        build.as_nanos(),
        prep.as_nanos(),
        marginal.as_nanos(),
        draw.as_nanos(),
        digest
    );
}

// Reuse the circuit plan across parameter vectors supplied by an optimizer.
fn stream(plan: &LinearParityPlan, rows: usize, checks: usize) {
    use std::io::{BufRead, Write};
    assert!(plan.offset().iter().all(|x| *x == 0));
    let mut mask = vec![0; rows.div_ceil(64)];
    let value = mask.clone();
    for i in 0..checks {
        mask[i / 64] |= 1 << (i % 64);
    }
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
    writeln!(out, "{:?}", plan.basis()).unwrap();
    out.flush().unwrap();
    for line in std::io::stdin().lock().lines() {
        let line = line.unwrap();
        if let Some((method, rest)) = line.split_once('|') {
            let (indices, params) = rest.split_once('|').unwrap();
            let perm: Vec<usize> = indices
                .split_whitespace()
                .map(|s| s.parse().unwrap())
                .collect();
            let k: Vec<f64> = params
                .split_whitespace()
                .map(|s| s.parse().unwrap())
                .collect();
            let start = Instant::now();
            let matrix = if matches!(method, "box" | "step" | "hessian" | "means") {
                fit_step(plan, &mask, &value, &perm, &k, method)
            } else {
                sensitivity(plan, &mask, &value, &perm, &k, method)
            };
            let elapsed = start.elapsed().as_nanos();
            writeln!(out, "{elapsed}").unwrap();
            for v in matrix {
                out.write_all(&v.to_le_bytes()).unwrap();
            }
            out.flush().unwrap();
            continue;
        }
        let angles: Vec<f64> = line
            .split_whitespace()
            .map(|x| x.parse().unwrap())
            .collect();
        let start = Instant::now();
        let sampler = plan.sampler(&angles, 0., 0).unwrap();
        let c = sampler
            .conditioned(&mask, &value, 4096, 1 << 20, 0)
            .unwrap()
            .unwrap();
        let means = c.factor_marginals();
        write!(
            out,
            "{} {}",
            start.elapsed().as_nanos(),
            c.event().log_probability
        )
        .unwrap();
        for m in means {
            assert_eq!(m.len(), 2);
            write!(out, " {}", m[0] - m[1]).unwrap();
        }
        writeln!(out).unwrap();
        out.flush().unwrap();
    }
}

fn sensitivity(
    plan: &LinearParityPlan,
    mask: &[u64],
    value: &[u64],
    perm: &[usize],
    k: &[f64],
    method: &str,
) -> Vec<f64> {
    let n = k.len();
    assert_eq!(perm.len(), n);
    let angle = |x: f64| 2. * (-x).exp().atan();
    let mut angles: Vec<_> = k
        .iter()
        .copied()
        .map(angle)
        .chain([std::f64::consts::FRAC_PI_2])
        .collect();
    if method == "precision" || method == "solve" {
        let s = plan.sampler(&angles, 0., 0).unwrap();
        let c = s
            .conditioned(mask, value, 4096, 1 << 20, 0)
            .unwrap()
            .unwrap();
        let inv = c
            .factor_precision(&vec![vec![1., -1.]; n + 1], 16, 1e-12)
            .unwrap();
        let values = if method == "precision" {
            inv.diagonal().unwrap()
        } else {
            let mut rhs = vec![0.; n + 1];
            for (j, &a) in perm.iter().enumerate() {
                rhs[a] = ((j * 17 % 31) as f64 - 15.) / 16.;
            }
            inv.solve(&rhs).unwrap()
        };
        let mut result: Vec<_> = perm.iter().map(|&a| values[a]).collect();
        result.push(inv.coefficients() as f64);
        return result;
    }
    let mut matrix = vec![0.; n * n];
    if method == "cov" {
        let s = plan.sampler(&angles, 0., 0).unwrap();
        let c = s
            .conditioned(mask, value, 4096, 1 << 20, 0)
            .unwrap()
            .unwrap();
        let full = c
            .factor_covariance(&vec![vec![1., -1.]; n + 1], 1 << 16)
            .unwrap();
        for (i, &a) in perm.iter().enumerate() {
            for (j, &b) in perm.iter().enumerate() {
                matrix[i * n + j] = full[a * (n + 1) + b];
            }
        }
    } else {
        assert_eq!(method, "fd");
        let means = |angles: &[f64]| {
            let s = plan.sampler(angles, 0., 0).unwrap();
            let c = s
                .conditioned(mask, value, 4096, 1 << 20, 0)
                .unwrap()
                .unwrap();
            c.factor_marginals()
        };
        let h = 1e-4;
        for i in 0..n {
            angles[i] = angle(k[i] + h);
            let plus = means(&angles);
            angles[i] = angle(k[i] - h);
            let minus = means(&angles);
            angles[i] = angle(k[i]);
            for (j, &b) in perm.iter().enumerate() {
                matrix[i * n + j] =
                    ((plus[b][0] - plus[b][1]) - (minus[b][0] - minus[b][1])) / (2. * h);
            }
        }
        for i in 0..n {
            for j in 0..i {
                let avg = 0.5 * (matrix[i * n + j] + matrix[j * n + i]);
                matrix[i * n + j] = avg;
                matrix[j * n + i] = avg;
            }
        }
    }
    matrix
}

// Return means and optional curvature from the same conditional trace.
fn fit_step(
    plan: &LinearParityPlan,
    mask: &[u64],
    value: &[u64],
    perm: &[usize],
    data: &[f64],
    method: &str,
) -> Vec<f64> {
    let n = perm.len();
    let (k, obs) = data.split_at(n);
    let angles: Vec<_> = k
        .iter()
        .map(|x| 2. * (-x).exp().atan())
        .chain([std::f64::consts::FRAC_PI_2])
        .collect();
    let s = plan.sampler(&angles, 0., 0).unwrap();
    let c = s
        .conditioned(mask, value, 4096, 1 << 20, 0)
        .unwrap()
        .unwrap();
    let m = c.factor_marginals();
    let mut result = vec![c.event().log_probability];
    for &a in perm {
        result.push(m[a][0] - m[a][1]);
    }
    if method == "means" {
        return result;
    }
    let mut f = vec![vec![1., -1.]; n + 1];
    if method == "box" {
        let mut x = vec![0.; n + 1];
        let mut rhs = vec![0.; n + 1];
        for (j, &a) in perm.iter().enumerate() {
            x[a] = k[j];
            rhs[a] = obs[j] - result[j + 1];
        }
        let (d, calls, fallback) = worker_box::direction(&c, &x, &rhs);
        for &a in perm {
            result.push(d[a]);
        }
        result.extend([calls as f64, fallback as f64]);
        return result;
    }
    if method == "hessian" {
        let full = c.factor_covariance(&f, 1 << 16).unwrap();
        for &i in perm {
            for &j in perm {
                result.push(full[i * (n + 1) + j]);
            }
        }
    } else {
        let mut rhs = vec![0.; n + 1];
        let mut shift = vec![0.; n + 1];
        for (j, &a) in perm.iter().enumerate() {
            let r = obs[j] - result[j + 1];
            if k[j].abs() == 3. && r * k[j] >= 0. {
                shift[a] = 1.;
                f[a].fill(0.);
            } else {
                rhs[a] = r;
            }
        }
        let dir = c
            .factor_shifted_precision(&f, &shift, 16, 1e-14)
            .unwrap()
            .solve(&rhs)
            .unwrap();
        for &a in perm {
            result.push(dir[a]);
        }
    }
    result
}
