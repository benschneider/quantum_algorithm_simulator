// Benchmark quadratic subproblem with box constraints.
use quantsim_core::core::pauli_response::ConditionalParitySampler;
use std::collections::BTreeSet;

pub(super) fn direction(
    c: &ConditionalParitySampler<'_>,
    k: &[f64],
    r: &[f64],
) -> (Vec<f64>, usize, usize) {
    // min 0.5*d'Hd - r'd subject to |k+d| <= 3.
    let n = k.len();
    let features = vec![vec![1., -1.]; n];
    let full = c.factor_precision(&features, 16, 1e-14).unwrap();
    let mut solves = 0;
    let mut reduced = |active: &[i8]| {
        solves += 1;
        if active.iter().all(|x| *x == 0) {
            return full.solve(r).unwrap();
        }
        let mut fixed = vec![0.; n];
        let mut shift = vec![0.; n];
        let mut f = features.clone();
        for i in 0..n {
            if active[i] != 0 {
                fixed[i] = 3. * active[i] as f64 - k[i];
                shift[i] = 1.;
                f[i].fill(0.);
            }
        }
        let mut rhs = full.covariance_product(&fixed).unwrap();
        for i in 0..n {
            rhs[i] = if active[i] != 0 {
                fixed[i]
            } else {
                r[i] - rhs[i]
            };
        }
        c.factor_shifted_precision(&f, &shift, 16, 1e-14)
            .unwrap()
            .solve(&rhs)
            .unwrap()
    };
    let init: Vec<i8> = (0..n)
        .map(|i| {
            if k[i].abs() == 3. && k[i] * r[i] >= 0. {
                k[i].signum() as i8
            } else {
                0
            }
        })
        .collect();
    let mut active = init.clone();
    let mut seen = BTreeSet::new();
    let tol = 1e-13;
    for _ in 0..32 {
        if !seen.insert(active.clone()) {
            break;
        }
        let d = reduced(&active);
        if active.iter().all(|&x| x == 0)
            && k.iter().zip(&d).all(|(x, y)| (x + y).abs() <= 3. + tol)
        {
            return (d, solves, 0);
        }
        let grad = full.covariance_product(&d).unwrap();
        let mut change = false;
        for i in 0..n {
            let y = k[i] + d[i];
            if active[i] == 0 && y.abs() > 3. + tol {
                active[i] = y.signum() as i8;
                change = true;
            } else if active[i] != 0 && (grad[i] - r[i]) * active[i] as f64 > tol {
                active[i] = 0;
                change = true;
            }
        }
        if !change {
            return (d, solves, 0);
        }
    }
    // Feasible active-set fallback for cycles. Move only as far as the
    // first blocking bound, or release the most violated multiplier.
    active = init;
    let mut d = vec![0.; n];
    for _ in 0..8 * n {
        let target = reduced(&active);
        let mut block = None;
        let mut scale = 1.;
        for i in 0..n {
            let y = k[i] + target[i];
            if active[i] == 0 && y.abs() > 3. + tol {
                let t = ((3. * y.signum() - k[i] - d[i]) / (target[i] - d[i])).clamp(0., 1.);
                if block.is_none() || t < scale {
                    scale = t;
                    block = Some((i, y.signum() as i8));
                }
            }
        }
        if let Some((j, sign)) = block {
            for i in 0..n {
                d[i] += scale * (target[i] - d[i]);
            }
            active[j] = sign;
            d[j] = 3. * sign as f64 - k[j];
        } else {
            d = target;
            let grad = full.covariance_product(&d).unwrap();
            let mut worst = tol;
            let mut release = None;
            for i in 0..n {
                let v = (grad[i] - r[i]) * active[i] as f64;
                if v > worst {
                    worst = v;
                    release = Some(i);
                }
            }
            if let Some(j) = release {
                active[j] = 0;
            } else {
                return (d, solves, 1);
            }
        }
    }
    panic!("box subproblem budget exhausted");
}
