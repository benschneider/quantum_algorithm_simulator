use quantsim_core::{
    circuit::{Circuit, CircuitSection, QubitLayout},
    core::engine::QuantumState,
    types::{Gate, Operation},
};

pub(crate) const EDGES: [(usize, usize); 6] = [(0, 1), (1, 2), (2, 3), (0, 3), (0, 2), (1, 3)];
pub(crate) const DEFAULT_SQUARE: [bool; 6] = [true, true, true, true, false, false];
const PETERSEN_EDGES: [(usize, usize); 15] = [
    (0, 1),
    (1, 2),
    (2, 3),
    (3, 4),
    (0, 4),
    (0, 5),
    (1, 6),
    (2, 7),
    (3, 8),
    (4, 9),
    (5, 7),
    (7, 9),
    (6, 9),
    (6, 8),
    (5, 8),
];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Graph {
    Square([bool; EDGES.len()]),
    Petersen,
}

impl Default for Graph {
    fn default() -> Self {
        Self::Square(DEFAULT_SQUARE)
    }
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct Readout {
    pub(crate) expected_cut: f64,
    pub(crate) optimal_probability: f64,
}

impl Graph {
    pub(crate) fn positions(&self) -> &'static [[i64; 2]] {
        match self {
            Self::Square(_) => &[[0, 0], [1, 0], [1, 1], [0, 1]],
            Self::Petersen => &[
                [0, -10],
                [10, -3],
                [6, 8],
                [-6, 8],
                [-10, -3],
                [0, -5],
                [5, -2],
                [3, 4],
                [-3, 4],
                [-5, -2],
            ],
        }
    }

    pub(crate) fn vertices(&self) -> usize {
        self.positions().len()
    }

    pub(crate) fn edges(&self) -> impl Iterator<Item = (usize, usize)> + '_ {
        let (edges, enabled): (&[_], &[_]) = match self {
            Self::Square(mask) => (&EDGES, mask),
            Self::Petersen => (&PETERSEN_EDGES, &[true; PETERSEN_EDGES.len()]),
        };
        edges
            .iter()
            .zip(enabled)
            .filter_map(|(&edge, &on)| on.then_some(edge))
    }

    pub(crate) fn cut(&self, assignment: usize) -> usize {
        self.edges()
            .filter(|(a, b)| ((assignment >> a) ^ (assignment >> b)) & 1 == 1)
            .count()
    }

    fn enumerate_optimum(&self) -> (usize, usize) {
        let mut best = 0;
        let mut count = 0;
        for bits in 0..(1 << self.vertices()) {
            let cut = self.cut(bits);
            if cut > best {
                best = cut;
                count = 0;
            }
            if cut == best {
                count += 1;
            }
        }
        (best, count)
    }

    /// Returns the maximum cut and the number of labeled assignments attaining it.
    pub(crate) fn exact_solution(&self) -> (usize, usize) {
        static PETERSEN_SOLUTION: std::sync::OnceLock<(usize, usize)> = std::sync::OnceLock::new();
        match self {
            Self::Square(_) => self.enumerate_optimum(),
            Self::Petersen => *PETERSEN_SOLUTION.get_or_init(|| self.enumerate_optimum()),
        }
    }

    pub(crate) fn optimum(&self) -> usize {
        self.exact_solution().0
    }

    pub(crate) fn circuit(&self, gamma: f32, beta: f32) -> Circuit {
        let mut circuit = Circuit::new(self.vertices());
        circuit.layout = Some(QubitLayout {
            positions: self.positions().to_vec(),
            links: self.edges().map(|(a, b)| [a, b]).collect(),
            ..QubitLayout::default()
        });
        circuit.steps.push(
            (0..self.vertices() as u32)
                .map(|q| Operation::new(Gate::H, vec![q], vec![]))
                .collect(),
        );
        label_section(
            &mut circuit,
            1,
            "Prepare",
            "Hadamard gates give all vertex assignments equal probability.",
        );
        for (a, b) in self.edges() {
            let parity = Operation::new(Gate::CX, vec![a as u32, b as u32], vec![]);
            circuit.steps.push(vec![parity.clone()]);
            // Up to global phase, exp(-i γ (I - Za Zb)/2) = CX Rz(-γ) CX.
            circuit
                .steps
                .push(vec![Operation::new(Gate::Rz, vec![b as u32], vec![-gamma])]);
            circuit.steps.push(vec![parity]);
        }
        if circuit.steps.len() > 1 {
            label_section(
                &mut circuit,
                2,
                "Cost phase",
                "Each crossing edge contributes the same phase to its assignment.",
            );
        }
        let mixer = circuit.steps.len() + 1;
        circuit.steps.push(
            (0..self.vertices() as u32)
                .map(|q| Operation::new(Gate::Rx, vec![q], vec![2. * beta]))
                .collect(),
        );
        label_section(
            &mut circuit,
            mixer,
            "Mix",
            "X rotations mix the assignments so their phases affect the measurement probabilities.",
        );
        circuit
    }

    pub(crate) fn readout(&self, state: &QuantumState) -> Option<Readout> {
        if state.num_qubits != self.vertices() || state.state_vector.len() != 1 << self.vertices() {
            return None;
        }
        let best = self.optimum();
        let mut norm = 0.;
        let mut score = 0.;
        let mut optimal = 0.;
        for (bits, amp) in state.state_vector.iter().enumerate() {
            let weight = f64::from(amp.re).powi(2) + f64::from(amp.im).powi(2);
            let cut = self.cut(bits);
            norm += weight;
            score += cut as f64 * weight;
            if cut == best {
                optimal += weight;
            }
        }
        (norm.is_finite() && norm > 0.).then(|| Readout {
            expected_cut: score / norm,
            optimal_probability: optimal / norm,
        })
    }
}

fn label_section(circuit: &mut Circuit, start: usize, label: &str, description: &str) {
    circuit
        .set_section(
            None,
            CircuitSection {
                automatic: false,
                start,
                end: circuit.steps.len(),
                label: label.into(),
                description: description.into(),
            },
        )
        .expect("disjoint sections cover the generated QAOA gates");
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f32::consts::{FRAC_PI_2, FRAC_PI_4, FRAC_PI_8};

    fn read(graph: Graph, circuit: &Circuit, step: usize) -> Readout {
        let result = circuit.run_readout_prefix(step);
        assert!(result.diagnostics.is_empty());
        let state =
            QuantumState::from_evolved_vector(graph.vertices(), result.final_state_vector.unwrap())
                .unwrap();
        graph.readout(&state).unwrap()
    }

    #[test]
    fn four_cycle_matches_one_layer_analytic_expectation() {
        let graph = Graph::default();
        assert_eq!(graph.optimum(), 4);
        assert_eq!(graph.cut(0b0101), 4);
        let circuit = graph.circuit(FRAC_PI_4, FRAC_PI_8);
        assert_eq!(circuit.sections.len(), 3);
        assert_eq!(
            circuit.layout.as_ref().unwrap().links,
            [[0, 1], [1, 2], [2, 3], [0, 3]]
        );
        for step in [1, circuit.steps.len() - 1] {
            let uniform = read(graph, &circuit, step);
            assert!((uniform.expected_cut - 2.).abs() < 1e-6);
            assert!((uniform.optimal_probability - 2. / 16.).abs() < 1e-6);
        }
        let mixed = read(graph, &circuit, circuit.steps.len());
        assert!((mixed.expected_cut - 3.).abs() < 1e-6);
        assert!((mixed.optimal_probability - 17. / 32.).abs() < 1e-6);
    }

    #[test]
    fn petersen_distribution_matches_a_direct_phase_and_mixer_sum() {
        let graph = Graph::Petersen;
        // Derive cut costs from cyclic vertex labels, independently of the edge list.
        let costs: Vec<_> = (0_usize..1024)
            .map(|bits| {
                let side = |q: usize| (bits >> q) & 1;
                (0..5)
                    .map(|i| {
                        (side(i) ^ side((i + 1) % 5))
                            + (side(i) ^ side(i + 5))
                            + (side(i + 5) ^ side(5 + (i + 2) % 5))
                    })
                    .sum::<usize>()
            })
            .collect();
        for (bits, &cost) in costs.iter().enumerate() {
            assert_eq!(graph.cut(bits), cost);
        }
        assert_eq!(graph.exact_solution(), (12, 10));
        let gamma = FRAC_PI_4;
        let beta = FRAC_PI_8;
        let circuit = graph.circuit(gamma, beta);
        circuit.layout.as_ref().unwrap().validate(10).unwrap();
        for step in [1, circuit.steps.len() - 1] {
            let uniform = read(graph, &circuit, step);
            assert!((uniform.expected_cut - 7.5).abs() < 1e-6);
            assert!((uniform.optimal_probability - 10. / 1024.).abs() < 1e-6);
        }

        // The mixer connects x to y with one factor -i sin(β) per differing bit
        // and cos(β) per matching bit. Sum over all inputs in double precision.
        use nalgebra::Complex;
        let phases: Vec<_> = costs
            .iter()
            .map(|&cost| Complex::from_polar(1. / 32., -f64::from(gamma) * cost as f64))
            .collect();
        let beta = f64::from(beta);
        let kernels: Vec<_> = (0..=10)
            .map(|d| Complex::new(0., -beta.sin()).powu(d) * beta.cos().powi(10 - d as i32))
            .collect();
        let result = circuit.run_readout_prefix(circuit.steps.len());
        assert!(result.diagnostics.is_empty());
        let state =
            QuantumState::from_evolved_vector(10, result.final_state_vector.unwrap()).unwrap();
        for (y, amp) in state.state_vector.iter().enumerate() {
            let direct: Complex<f64> = phases
                .iter()
                .enumerate()
                .map(|(x, phase)| phase * kernels[(x ^ y).count_ones() as usize])
                .sum();
            assert!(
                (f64::from(amp.norm_sqr()) - direct.norm_sqr()).abs() < 1e-6,
                "address {y}"
            );
        }
        let mixed = graph.readout(&state).unwrap();
        assert!((mixed.expected_cut - 10.15165042945).abs() < 1e-5);
        assert!((mixed.optimal_probability - 0.19772271698).abs() < 1e-6);
        assert!(graph.readout(&QuantumState::new(4)).is_none());
    }

    #[test]
    fn graph_edits_change_the_cost_gates_and_exact_optimum() {
        let mut edges = [false; 6];
        let graph = Graph::Square(edges);
        let circuit = graph.circuit(FRAC_PI_2, FRAC_PI_8);
        assert_eq!(circuit.sections.len(), 2);
        let empty = read(graph, &circuit, circuit.steps.len());
        assert_eq!(empty.expected_cut, 0.);
        assert_eq!(empty.optimal_probability, 1.);

        edges[4] = true;
        let graph = Graph::Square(edges);
        assert_eq!(graph.cut(0b0001), 1);
        assert_eq!(graph.cut(0b0101), 0);
        let circuit = graph.circuit(FRAC_PI_2, FRAC_PI_8);
        assert_eq!(circuit.layout.as_ref().unwrap().links, [[0, 2]]);
        let single = read(graph, &circuit, circuit.steps.len());
        assert!((single.expected_cut - 1.).abs() < 1e-6);
        assert!((single.optimal_probability - 1.).abs() < 1e-6);

        edges[0] = true;
        edges[1] = true;
        let graph = Graph::Square(edges);
        assert_eq!(graph.optimum(), 2); // triangle plus isolated vertex
        assert!(graph.readout(&QuantumState::new(3)).is_none());
    }
}
