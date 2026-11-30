//! Readout planning for this fixed open-chain Ising ansatz.
use super::*;

#[derive(Clone, Copy, PartialEq)]
pub(super) enum Outputs {
    EnergyGradient,
    EnergyGradientAndState,
}

pub(super) enum Plan {
    Local(windows::Windows),
    Chain {
        n: usize,
        coefficients: Vec<f64>,
        readout: LocalExpectationPlan,
        retain_state: bool,
        factored_cz: bool,
    },
}

/// The expensive chain adjoint runs only after the line search accepts the energy.
pub(super) enum Gradient {
    Ready(f64),
    Reverse {
        n: usize,
        state: ColumnMps,
        factored_cz: bool,
    },
}

impl Gradient {
    pub(super) fn finish(self, theta: f64, retain: bool) -> (f64, Option<ColumnMps>) {
        match self {
            Self::Ready(value) => (value, None),
            Self::Reverse {
                n,
                state,
                factored_cz,
            } => {
                let retained = retain.then(|| state.clone());
                let gradient = if factored_cz {
                    adjoint::gradient_fast(state, n, theta)
                } else {
                    adjoint::gradient(state, n, theta)
                };
                (gradient, retained)
            }
        }
    }
}

impl Outputs {
    pub(super) fn needs_state(self) -> bool {
        self == Self::EnergyGradientAndState
    }
    pub(super) fn check_state_width(self, n: usize) -> Result<(), &'static str> {
        if self.needs_state() && (n == 0 || n % 2 != 0) {
            return Err("the paired-site state requires a positive even wire count");
        }
        Ok(())
    }
}

impl Plan {
    pub(super) fn new(n: usize, outputs: Outputs) -> Result<Self, &'static str> {
        if outputs == Outputs::EnergyGradient && n >= windows::WIDTH {
            return Ok(Self::Local(windows::Windows::new(n, true)));
        }
        if n == 0 || n % 2 != 0 {
            return Err("the paired-site state requires a positive even wire count");
        }
        let (layout, observables) = layout_and_terms(n);
        Ok(Self::Chain {
            n,
            coefficients: observables
                .iter()
                .map(|op| match op {
                    LocalPauliTerm::One(..) => X_COEFFICIENT,
                    LocalPauliTerm::Two(..) => -1.0,
                })
                .collect(),
            readout: LocalExpectationPlan::new(&layout, &observables)?,
            factored_cz: n >= 64,
            retain_state: outputs == Outputs::EnergyGradientAndState,
        })
    }

    pub(super) fn method(&self) -> &'static str {
        match self {
            Self::Local(_) => "batched-windows",
            Self::Chain {
                factored_cz: true, ..
            } => "adjoint-cz",
            Self::Chain { .. } => "adjoint",
        }
    }

    pub(super) fn probe(&mut self, theta: f64) -> (f64, Gradient) {
        match self {
            Self::Local(windows) => {
                let (e, g) = windows.evaluate(theta);
                (e, Gradient::Ready(g))
            }
            Self::Chain {
                n,
                coefficients,
                readout,
                factored_cz,
                ..
            } => {
                let state = prepare(*n, theta);
                let e = readout
                    .evaluate(&state)
                    .unwrap()
                    .into_iter()
                    .zip(coefficients.iter())
                    .map(|(value, weight)| value * weight)
                    .sum();
                (
                    e,
                    Gradient::Reverse {
                        n: *n,
                        state,
                        factored_cz: *factored_cz,
                    },
                )
            }
        }
    }

    /// Single-angle requests can return the primal alongside its gradient.
    pub(super) fn evaluate(&mut self, theta: f64) -> (f64, f64, Option<ColumnMps>) {
        let retain = matches!(
            self,
            Self::Chain {
                retain_state: true,
                ..
            }
        );
        let (e, candidate) = self.probe(theta);
        let (g, state) = candidate.finish(theta, retain);
        (e, g, state)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn combined_outputs_share_a_preparation_and_preserve_final_amplitudes() {
        let mut local = Plan::new(8, Outputs::EnergyGradient).unwrap();
        let mut full = Plan::new(8, Outputs::EnergyGradientAndState).unwrap();
        for theta in [0.37, 1.2] {
            let (e, g, state) = full.evaluate(theta);
            let (local_e, local_g, local_state) = local.evaluate(theta);
            assert!((e - local_e).abs() < 1e-11 && (g - local_g).abs() < 1e-11);
            assert!(local_state.is_none());
            assert_eq!(
                state.unwrap().statevector(),
                prepare(8, theta).statevector()
            );
        }
    }

    #[test]
    fn small_energy_query_uses_chain_and_requested_state_is_never_dropped() {
        assert_eq!(
            Plan::new(4, Outputs::EnergyGradient).unwrap().method(),
            "adjoint"
        );
        assert!(Plan::new(7, Outputs::EnergyGradientAndState).is_err());
        assert_eq!(
            Plan::new(64, Outputs::EnergyGradientAndState)
                .unwrap()
                .method(),
            "adjoint-cz"
        );
    }
}
