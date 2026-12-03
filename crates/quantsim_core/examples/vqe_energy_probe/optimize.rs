//! Scalar inverse-BFGS with a capped step and Armijo backtracking.
use super::*;
use std::f64::consts::FRAC_PI_2;

#[derive(Debug)]
struct Step {
    theta: f64,
    energy: f64,
    gradient: f64,
}

#[derive(Clone, Copy, PartialEq)]
enum Method {
    PerTerm,
    Planned,
    Adjoint,
    FastAdjoint,
}

fn shift_gradient(n: usize, mut shifted_energy: impl FnMut(usize, f64) -> f64) -> f64 {
    (0..LAYERS * n)
        .map(|gate| {
            let plus = shifted_energy(gate, FRAC_PI_2);
            let minus = shifted_energy(gate, -FRAC_PI_2);
            (plus - minus) * 0.5
        })
        .sum()
}

fn optimize(n: usize, method: Method) -> (Vec<Step>, usize) {
    let terms = hamiltonian(n);
    let plan = (method != Method::PerTerm).then(|| {
        let (layout, obs) = layout_and_terms(n);
        LocalExpectationPlan::new(&layout, &obs).unwrap()
    });
    let evaluations = std::cell::Cell::new(0);
    let evaluate = |theta, shift| {
        evaluations.set(evaluations.get() + 1);
        let state = prepare_shifted(n, theta, shift);
        let values = match &plan {
            Some(plan) => plan.evaluate(&state).unwrap(),
            None => independent(state.tensors(), &terms),
        };
        (energy(&terms, &values), state)
    };
    let trace = minimize(
        n,
        |theta| evaluate(theta, None),
        |theta, state| match method {
            Method::Adjoint => adjoint::gradient(state, n, theta),
            Method::FastAdjoint => adjoint::gradient_fast(state, n, theta),
            Method::PerTerm | Method::Planned => {
                shift_gradient(n, |gate, delta| evaluate(theta, Some((gate, delta))).0)
            }
        },
    );
    (trace, evaluations.get())
}

fn minimize<T>(
    n: usize,
    mut evaluate: impl FnMut(f64) -> (f64, T),
    gradient_at: impl Fn(f64, T) -> f64,
) -> Vec<Step> {
    let mut theta = 0.37;
    let (mut value, mut state) = evaluate(theta);
    let mut trace: Vec<Step> = Vec::new();
    loop {
        let gradient = gradient_at(theta, state);
        let mut inverse_curvature = 1. / n as f64;
        if let Some(last) = trace.last() {
            let secant = (theta - last.theta) / (gradient - last.gradient);
            if secant.is_finite() && secant > 0. {
                inverse_curvature = secant;
            }
        }
        trace.push(Step {
            theta,
            energy: value,
            gradient,
        });
        if gradient.abs() < 1e-6 {
            return trace;
        }
        assert!(trace.len() < 40, "optimizer failed to converge");
        let mut step = (-gradient * inverse_curvature).clamp(-0.35, 0.35);
        loop {
            let (next, next_state) = evaluate(theta + step);
            if next <= value + 1e-4 * step * gradient {
                theta += step;
                value = next;
                state = next_state;
                break;
            }
            step *= 0.5;
            assert!(step.abs() > 1e-14, "line search stalled");
        }
    }
}

pub(super) fn run(compare_adjoint: bool) {
    let extra = if compare_adjoint {
        ",same_angle_adjoint_gradient"
    } else {
        ""
    };
    println!("wires,method,trial,elapsed_s,evaluations,iteration,theta,energy,gradient,finite_difference_gradient{extra}");
    for n in [8, 64] {
        for trial in 0..2 {
            let mut traces = Vec::new();
            let mut methods = if compare_adjoint {
                [Method::Planned, Method::Adjoint]
            } else {
                [Method::PerTerm, Method::Planned]
            };
            if trial % 2 != 0 {
                methods.reverse();
            }
            for method in methods {
                let start = Instant::now();
                let (trace, evaluations) = optimize(n, method);
                let elapsed = start.elapsed().as_secs_f64();
                let method = match method {
                    Method::Adjoint => "adjoint",
                    Method::FastAdjoint => "adjoint-cz",
                    Method::Planned => "planned",
                    Method::PerTerm => "per-term",
                };
                // Check the tied parameter directly, outside the optimizer timer.
                let terms = hamiltonian(n);
                let reference = |x| {
                    let v = if n == 8 {
                        dense_terms(n, x)
                    } else {
                        independent(prepare(n, x).tensors(), &terms)
                    };
                    energy(&terms, &v)
                };
                for (i, step) in trace.iter().enumerate() {
                    let h = 1e-4;
                    let d = (reference(step.theta - 2. * h) - 8. * reference(step.theta - h)
                        + 8. * reference(step.theta + h)
                        - reference(step.theta + 2. * h))
                        / (12. * h);
                    assert!(
                        (d - step.gradient).abs() < 1e-7
                            && (reference(step.theta) - step.energy).abs() < 1e-10
                    );
                    let extra = if compare_adjoint {
                        let check = if method == "planned" {
                            adjoint::gradient(prepare(n, step.theta), n, step.theta)
                        } else {
                            step.gradient
                        };
                        assert!((step.gradient - check).abs() < 1e-8);
                        format!(",{check:.16}")
                    } else {
                        String::new()
                    };
                    println!("{n},{method},{trial},{elapsed:.9},{evaluations},{i},{:.16},{:.16},{:.16},{d:.16}{extra}",step.theta,step.energy,step.gradient);
                }
                traces.push((trace, evaluations));
            }
            let (a, b) = (&traces[0], &traces[1]);
            assert_eq!(a.0.len(), b.0.len());
            let shifted_preparations = if compare_adjoint {
                a.0.len() * 2 * LAYERS * n
            } else {
                0
            };
            assert_eq!(a.1.abs_diff(b.1), shifted_preparations);
            for (x, y) in a.0.iter().zip(&b.0) {
                assert!(
                    (x.theta - y.theta).abs() < 1e-9
                        && (x.gradient - y.gradient).abs() < 1e-8
                        && (x.energy - y.energy).abs() < 1e-10
                );
            }
        }
    }
}

fn optimize_windows(n: usize, batched: bool) -> (Vec<Step>, usize) {
    let mut windows = windows::Windows::new(n, batched);
    let mut evaluations = 0;
    let evaluate = |theta| {
        evaluations += 1;
        windows.evaluate(theta)
    };
    let trace = minimize(n, evaluate, |_, gradient| gradient);
    (trace, evaluations)
}

/// Rotated trials include plan/window construction and every line-search probe.
pub(super) fn run_windows() {
    println!("wires,method,trial,solve_ms,evaluations,iteration,theta,energy,gradient");
    for n in [8, 64] {
        let (reference, expected_calls) = optimize(n, Method::Adjoint);
        let methods = ["adjoint", "adjoint-cz", "serial-windows", "batched-windows"];
        for trial in 0..8 {
            for offset in 0..methods.len() {
                let method = methods[(trial + offset) % methods.len()];
                let start = Instant::now();
                let (trace, calls) = match method {
                    "adjoint" => optimize(n, Method::Adjoint),
                    "adjoint-cz" => optimize(n, Method::FastAdjoint),
                    _ => optimize_windows(n, method == "batched-windows"),
                };
                let elapsed = start.elapsed().as_secs_f64() * 1000.;
                assert_eq!((trace.len(), calls), (reference.len(), expected_calls));
                for (i, (step, r)) in trace.iter().zip(&reference).enumerate() {
                    assert!(
                        (step.theta - r.theta).abs() < 1e-9
                            && (step.energy - r.energy).abs() < 1e-10
                            && (step.gradient - r.gradient).abs() < 1e-8,
                        "{method} at n={n}, step={i}: {step:?}, expected {r:?}"
                    );
                    println!(
                        "{n},{method},{trial},{elapsed:.6},{calls},{i},{:.16},{:.16},{:.16}",
                        step.theta, step.energy, step.gradient
                    );
                }
            }
        }
    }
}

struct AutoResult {
    method: &'static str,
    trace: Vec<Step>,
    calls: usize,
    state: Option<ColumnMps>,
}

fn optimize_auto(n: usize, outputs: plan::Outputs) -> Result<AutoResult, &'static str> {
    outputs.check_state_width(n)?;
    // The CLI returns a global state only at convergence. During line search
    // every proposal needs just the objective, regardless of the final readout.
    let mut plan = plan::Plan::new(n, plan::Outputs::EnergyGradient)?;
    let method = plan.method();
    let mut calls = 0;
    let trace = match &mut plan {
        plan::Plan::Local(_) => minimize(
            n,
            |theta| {
                calls += 1;
                let (e, g, _) = plan.evaluate(theta);
                (e, g)
            },
            |_, g| g,
        ),
        plan::Plan::Chain { .. } => minimize(
            n,
            |theta| {
                calls += 1;
                plan.probe(theta)
            },
            |theta, candidate| candidate.finish(theta, false).0,
        ),
    };
    let state = outputs
        .needs_state()
        .then(|| prepare(n, trace.last().unwrap().theta));
    Ok(AutoResult {
        method,
        trace,
        calls,
        state,
    })
}

/// Verify every accepted window-optimizer angle by shifting individual
/// parameter occurrences on an independently evolved full MPS.
pub(super) fn check_window_shifts() {
    println!(
        "wires,iteration,theta,energy,full_mps_energy,gradient,shift_gradient,shifted_preparations"
    );
    for n in [8, 64] {
        let solution = optimize_auto(n, plan::Outputs::EnergyGradient).unwrap();
        let (layout, observables) = layout_and_terms(n);
        let readout = LocalExpectationPlan::new(&layout, &observables).unwrap();
        let terms = hamiltonian(n);
        for (iteration, step) in solution.trace.iter().enumerate() {
            let objective = |shift| {
                let state = prepare_shifted(n, step.theta, shift);
                energy(&terms, &readout.evaluate(&state).unwrap())
            };
            let e = objective(None);
            let g = shift_gradient(n, |gate, delta| objective(Some((gate, delta))));
            assert!((step.energy - e).abs() < 1e-10 && (step.gradient - g).abs() < 1e-8);
            println!(
                "{n},{iteration},{:.16},{:.16},{e:.16},{:.16},{g:.16},{}",
                step.theta,
                step.energy,
                step.gradient,
                2 * LAYERS * n
            );
        }
    }
}

pub(super) fn run_auto(outputs: plan::Outputs) {
    println!("wires,objective_method,solve_ms,evaluations,updates,theta,energy,gradient,final_mps_preparations,retained_bytes");
    for n in [8, 64] {
        let start = Instant::now();
        let result = optimize_auto(n, outputs).unwrap();
        let elapsed = start.elapsed().as_secs_f64() * 1000.;
        let last = result.trace.last().unwrap();
        println!(
            "{n},{},{elapsed:.6},{},{},{:.16},{:.16},{:.16},{},{}",
            result.method,
            result.calls,
            result.trace.len() - 1,
            last.theta,
            last.energy,
            last.gradient,
            usize::from(result.state.is_some()),
            result.state.as_ref().map_or(0, ColumnMps::state_bytes)
        );
    }
}

#[cfg(test)]
mod auto_tests {
    use super::*;

    #[test]
    fn final_state_only_tracks_the_converged_angle() {
        for n in [4, 8, 64] {
            let only = optimize_auto(n, plan::Outputs::EnergyGradient).unwrap();
            let both = optimize_auto(n, plan::Outputs::EnergyGradientAndState).unwrap();
            assert!(only.state.is_none());
            assert_eq!(both.method, only.method);
            assert_eq!(
                (both.calls, both.trace.len()),
                (only.calls, only.trace.len())
            );
            let last = both.trace.last().unwrap();
            assert_eq!(last.theta, only.trace.last().unwrap().theta);
            let retained = both.state.unwrap();
            let terms = hamiltonian(n);
            let readout = independent(retained.tensors(), &terms);
            assert!((energy(&terms, &readout) - last.energy).abs() < 1e-10);
            if n <= 8 {
                assert_eq!(retained.statevector(), prepare(n, last.theta).statevector());
            }
        }
        assert!(optimize_auto(7, plan::Outputs::EnergyGradientAndState).is_err());
    }
}
