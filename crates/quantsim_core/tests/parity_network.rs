//! Independent full state and forward derivative states for small circuits.
use num_complex::Complex64 as C;
use quantsim_core::core::parity_network::{Gate, ParityPlan};

fn mask(wires: &[usize]) -> usize {
    wires.iter().fold(0, |m, &w| m | (1 << w))
}
fn dense(n: usize, gates: &[Gate], measured: &[usize], p: &[f64]) -> (f64, Vec<f64>) {
    let d = 1usize << n;
    let mut a = vec![vec![C::ZERO; d]; p.len() + 1];
    a[0].fill(C::from(1. / (d as f64).sqrt()));
    for g in gates {
        match g {
            Gate::Phase { wires, slot, scale } => {
                let m = mask(wires);
                let z = C::from_polar(1., -p[*slot] * scale);
                for i in 0..d {
                    if (i & m).count_ones() % 2 == 1 {
                        for v in &mut a {
                            v[i] *= z;
                        }
                        let change = C::new(0., -scale) * a[0][i];
                        a[slot + 1][i] += change;
                    }
                }
            }
            Gate::Mix { wire, slot, scale } => {
                let (s, c) = (p[*slot] * scale).sin_cos();
                for i in 0..d {
                    let j = i ^ (1 << wire);
                    if i < j {
                        for v in &mut a {
                            let (x, y) = (v[i], v[j]);
                            v[i] = c * x - C::I * s * y;
                            v[j] = c * y - C::I * s * x;
                        }
                        let (x, y) = (a[0][i], a[0][j]);
                        a[slot + 1][i] += C::new(0., -scale) * y;
                        a[slot + 1][j] += C::new(0., -scale) * x;
                    }
                }
            }
        }
    }
    let m = mask(measured);
    let mut energy = 0.;
    let mut grad = vec![0.; p.len()];
    for i in 0..d {
        let z = if (i & m).count_ones().is_multiple_of(2) {
            1.
        } else {
            -1.
        };
        energy += z * a[0][i].norm_sqr();
        for (x, v) in grad.iter_mut().zip(&a[1..]) {
            *x += 2. * z * (a[0][i].conj() * v[i]).re;
        }
    }
    (energy, grad)
}

#[test]
fn random_weighted_hypergraphs_all_derivatives_match_dense() {
    let mut state = 311u64;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 32) as usize
    };
    for trial in 0..50 {
        let n = 3 + next() % 5;
        let mut gates = Vec::new();
        for _ in 0..24 {
            let slot = next() % 4;
            let scale = (next() % 31) as f64 / 9. - 1.25;
            let wire = next() % n;
            if next() % 2 == 0 {
                gates.push(Gate::Mix { wire, slot, scale });
            } else {
                let mut wires = vec![wire];
                for _ in 0..next() % 4 {
                    let q = next() % n;
                    if !wires.contains(&q) {
                        wires.push(q);
                    }
                }
                gates.push(Gate::Phase { wires, slot, scale });
            }
        }
        let measured: Vec<_> = (0..n).filter(|_| next() % 2 == 1).collect();
        let plan = ParityPlan::new(n, 5, &gates, &measured).unwrap();
        for p in [
            [0.; 5],
            [0.1, 0.7, -0.5, -0.4, 2.],
            [1e-16, 0., std::f64::consts::FRAC_PI_2, 0.33, 0.],
        ] {
            let (e, g) = plan.evaluate(&p).unwrap();
            let (v, d) = dense(n, &gates, &measured, &p);
            assert!((e - v).abs() < 5e-13, "{trial}");
            assert_eq!(g.len(), 5);
            for (x, y) in g.iter().zip(d) {
                assert!((x - y).abs() < 5e-13, "{trial}: {x} vs {y}");
            }
            assert_eq!(g[4], 0.);
        }
    }
}

#[test]
fn identity_and_disconnected_components() {
    for n in [0, 1, 128] {
        let plan = ParityPlan::new(n, 0, &[], &[]).unwrap();
        assert_eq!(plan.evaluate(&[]).unwrap(), (1., vec![]));
    }
    let gs = [
        Gate::Phase {
            wires: vec![99],
            scale: 1.,
            slot: 0,
        },
        Gate::Mix {
            wire: 99,
            scale: 1.,
            slot: 1,
        },
    ];
    let plan = ParityPlan::new(128, 2, &gs, &[99]).unwrap();
    let (v, g) = plan.evaluate(&[0., 0.31]).unwrap();
    assert!(v.abs() < 1e-15);
    assert!((g[0] + 0.62_f64.sin()).abs() < 1e-15);
    assert!(g[1].abs() < 1e-15);
    assert!(plan.max_scope() <= 2);
}

#[test]
fn invalid_input_and_cost_limits_decline_before_evaluation() {
    let phase = |wires| Gate::Phase {
        wires,
        slot: 0,
        scale: 1.,
    };
    for w in [vec![], vec![0, 0], vec![32]] {
        assert!(ParityPlan::new(32, 1, &[phase(w)], &[]).is_err());
    }
    for ws in [&[1, 1][..], &[2]] {
        assert!(ParityPlan::new(2, 0, &[], ws).is_err());
    }
    assert!(ParityPlan::new(1, 0, &[phase(vec![0])], &[]).is_err());
    assert!(ParityPlan::new(usize::MAX, 1, &[], &[]).is_err());
    assert!(ParityPlan::new(20, 1, &[phase((0..20).collect())], &[]).is_err());
    let mix = |scale| Gate::Mix {
        wire: 0,
        slot: 0,
        scale,
    };
    assert!(ParityPlan::new(1, 1, &vec![mix(0.); 256], &[]).is_err());
    assert!(ParityPlan::new(1, 1, &[mix(f64::NAN)], &[]).is_err());
    let p = ParityPlan::new(1, 1, &[mix(2.)], &[]).unwrap();
    for v in [&[][..], &[f64::INFINITY], &[f64::MAX]] {
        assert!(p.evaluate(v).is_err());
    }
    // Tiny leaves, large induced clique.
    let mut gates = Vec::new();
    for i in 0..21 {
        for j in 0..i {
            gates.push(phase(vec![i, j]));
        }
    }
    assert!(ParityPlan::new(21, 1, &gates, &[]).is_err());
}

// Seed 311, local term 96 in the depth-four 128-wire graph. Reference
// generated by https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/maxcut/torch_reference.py (complex128).
#[test]
fn cyclic_depth_four_term_matches_independent_autograd() {
    let edges = [
        (0, 1),
        (0, 2),
        (0, 3),
        (1, 4),
        (1, 5),
        (2, 6),
        (2, 7),
        (3, 8),
        (3, 9),
        (4, 10),
        (4, 11),
        (5, 12),
        (5, 13),
        (6, 14),
        (6, 15),
        (7, 16),
        (7, 17),
        (8, 18),
        (8, 19),
        (9, 20),
        (9, 21),
        (10, 18),
        (10, 22),
        (11, 23),
        (11, 24),
        (12, 14),
        (12, 25),
        (13, 26),
        (13, 27),
        (14, 28),
        (15, 29),
        (15, 30),
        (16, 19),
        (16, 31),
        (17, 32),
        (17, 33),
        (18, 34),
        (19, 35),
        (20, 36),
        (20, 37),
        (21, 28),
        (21, 38),
        (22, 39),
        (22, 40),
        (23, 41),
        (23, 42),
        (24, 42),
        (24, 43),
        (25, 27),
        (25, 40),
        (26, 36),
        (26, 44),
        (27, 45),
    ];
    let plan = four_layers(46, 28, &edges);
    assert!(plan.arena_bytes() <= 32 << 20);
    assert!(plan.assignments() <= 4);
    let (e, grad) = plan
        .evaluate(&[0.43, 0.27, -0.61, 0.19, 0.72, -0.23, 0.39, 0.37])
        .unwrap();
    assert!(((1. - e) * 0.5 - 0.6506460594290968).abs() < 2e-12);
    let expected = [
        0.09627652283859575,
        0.37070087173943567,
        -0.004619479778680607,
        -0.24550180347586098,
        -0.17688575675933604,
        0.21284014713835972,
        -0.05369475378644581,
        0.22079375282751654,
    ];
    assert_eq!(grad.len(), 8);
    for (v, w) in grad.iter().zip(expected) {
        assert!((-0.5 * v - w).abs() < 2e-12);
    }
}

#[test]
fn workspace_reuse_after_size_changes_and_errors_is_bit_exact() {
    use quantsim_core::core::parity_network::ParityWorkspace;
    let zero = ParityPlan::new(0, 0, &[], &[]).unwrap();
    let single = ParityPlan::new(
        1,
        1,
        &[
            Gate::Phase {
                wires: vec![0],
                slot: 0,
                scale: 1.,
            },
            Gate::Mix {
                wire: 0,
                slot: 0,
                scale: 2.,
            },
        ],
        &[0],
    )
    .unwrap();
    let mut gs = vec![];
    for k in 0..4 {
        gs.push(Gate::Phase {
            wires: vec![2, 1, 0],
            slot: 0,
            scale: 0.5,
        });
        gs.push(Gate::Mix {
            wire: k % 3,
            slot: 1,
            scale: -2.,
        });
    }
    let large = ParityPlan::new(3, 3, &gs, &[1]).unwrap();
    for mut ws in [
        ParityWorkspace::default(),
        ParityWorkspace::for_plans([]),
        ParityWorkspace::for_plans([&single, &large, &zero]),
    ] {
        for (plan, params) in [
            (&zero, &[][..]),
            (&single, &[0.2]),
            (&large, &[-0.3, 0.2, 0.]),
            (&single, &[0.]),
            (&large, &[0., -0., 1.]),
            (&zero, &[]),
            (&large, &[-0.3, 0.2, 0.]),
        ] {
            assert!(plan.evaluate_into(params, &mut ws, &mut [0.; 4]).is_err());
            assert!(single
                .evaluate_into(&[f64::NAN], &mut ws, &mut [0.])
                .is_err());
            // Fails after leaf evaluation begins, leaving partially written buffers.
            assert!(large
                .evaluate_into(&[0., f64::MAX, 0.], &mut ws, &mut [0.; 3])
                .is_err());
            let (want, gs) = plan.evaluate(params).unwrap();
            let mut grad = vec![f64::NAN; params.len()];
            let got = plan.evaluate_into(params, &mut ws, &mut grad).unwrap();
            assert_eq!(got.to_bits(), want.to_bits());
            for (x, y) in gs.iter().zip(grad) {
                assert_eq!(x.to_bits(), y.to_bits());
            }
        }
    }
}

fn four_layers(n: usize, first: usize, edges: &[(usize, usize)]) -> ParityPlan {
    layers(n, &[first, 14, 6, 2], edges)
}

fn layers(n: usize, sizes: &[usize], edges: &[(usize, usize)]) -> ParityPlan {
    let gates = layer_gates(sizes, edges);
    ParityPlan::new(n, sizes.len() * 2, &gates, &[0, 1]).unwrap()
}
fn layer_gates(sizes: &[usize], edges: &[(usize, usize)]) -> Vec<Gate> {
    let mut gates = Vec::new();
    for (layer, &size) in sizes.iter().enumerate() {
        for &(a, b) in edges {
            if a < size {
                gates.push(Gate::Phase {
                    wires: vec![a, b],
                    slot: 2 * layer,
                    scale: 1.,
                });
            }
        }
        for wire in 0..size {
            gates.push(Gate::Mix {
                wire,
                slot: 2 * layer + 1,
                scale: 1.,
            });
        }
    }
    gates
}

#[test]
fn conditioning_large_tables_recovers_cyclic_term() {
    let plan = four_layers(
        47,
        29,
        &[
            (0, 1),
            (0, 2),
            (0, 3),
            (1, 4),
            (1, 5),
            (2, 6),
            (2, 7),
            (3, 8),
            (3, 9),
            (4, 10),
            (4, 11),
            (5, 12),
            (5, 13),
            (6, 14),
            (6, 15),
            (7, 16),
            (7, 17),
            (8, 18),
            (8, 19),
            (9, 20),
            (9, 21),
            (10, 22),
            (10, 23),
            (11, 24),
            (11, 25),
            (12, 26),
            (12, 27),
            (13, 25),
            (13, 28),
            (14, 26),
            (14, 29),
            (15, 30),
            (15, 31),
            (16, 32),
            (16, 33),
            (17, 25),
            (17, 34),
            (18, 26),
            (18, 35),
            (19, 36),
            (19, 37),
            (20, 24),
            (20, 38),
            (21, 23),
            (21, 39),
            (22, 40),
            (22, 41),
            (23, 42),
            (24, 43),
            (27, 37),
            (27, 44),
            (28, 45),
            (28, 46),
        ],
    );
    assert!(plan.arena_bytes() <= 32 << 20);
    assert!(plan.assignments() <= 4);
    let (e, g) = plan
        .evaluate(&[0.43, 0.27, -0.61, 0.19, 0.72, -0.23, 0.39, 0.37])
        .unwrap();
    // Independent autograd, seed 1209, original neighborhood 119.
    let expected = [
        0.6505108081493924,
        0.09550304614074112,
        0.3702623161871616,
        -0.004889809037589659,
        -0.24673988750367998,
        -0.17730344505164672,
        0.21328955942708194,
        -0.05385230398947992,
        0.22059859680183505,
    ];
    assert_eq!(g.len(), 8);
    assert!(((1. - e) * 0.5 - expected[0]).abs() < 2e-12);
    for (got, want) in g.iter().zip(&expected[1..]) {
        assert!((-0.5 * got - want).abs() < 2e-12);
    }
}

#[test]
fn one_bit_replay_matches_independent_autograd() {
    // Endpoint pairs from class 29 of the five-layer graph, seed 311.
    let endpoints = [
        0, 1, 0, 2, 0, 3, 1, 4, 1, 5, 2, 6, 2, 7, 3, 8, 3, 9, 4, 10, 4, 11, 5, 12, 5, 13, 6, 14, 6,
        15, 7, 16, 7, 17, 8, 18, 8, 19, 9, 20, 9, 21, 10, 21, 10, 22, 11, 23, 11, 24, 12, 25, 12,
        26, 13, 27, 13, 28, 14, 29, 14, 30, 15, 31, 15, 32, 16, 33, 16, 34, 17, 35, 17, 36, 18, 37,
        18, 38, 19, 39, 19, 40, 20, 41, 20, 42, 21, 43, 22, 44, 22, 45, 23, 46, 23, 47, 24, 48, 24,
        49, 25, 50, 25, 51, 26, 52, 26, 53, 27, 32, 27, 54, 28, 55, 28, 56, 29, 57, 29, 58, 30, 59,
        30, 60, 31, 61, 31, 62, 32, 63, 33, 64, 33, 65, 34, 66, 34, 67, 35, 68, 35, 69, 36, 70, 36,
        71, 37, 72, 37, 73, 38, 74, 38, 75, 39, 76, 39, 77, 40, 78, 40, 79, 41, 80, 41, 81, 42, 82,
        42, 83, 43, 84, 43, 85, 44, 86, 44, 87, 45, 88, 45, 89, 46, 90, 46, 91, 47, 92, 47, 93, 48,
        94, 48, 95, 49, 96, 49, 97, 50, 98, 50, 99, 51, 100, 51, 101, 52, 102, 52, 103, 53, 104,
        53, 105, 54, 106, 54, 107, 55, 108, 55, 109, 56, 110, 56, 111,
    ];
    let edges: Vec<_> = endpoints.chunks_exact(2).map(|x| (x[0], x[1])).collect();
    let plan = layers(112, &[57, 29, 14, 6, 2], &edges);
    assert!(plan.arena_bytes() <= 32 << 20);
    assert!(plan.input_visits() <= 1 << 24);
    let (z, g) = plan
        .evaluate(&[
            0.43, 0.27, -0.61, 0.19, 0.72, -0.23, 0.39, 0.37, -0.49, 0.31,
        ])
        .unwrap();
    let expected = [
        0.5241264865730372,
        0.13022115065790915,
        -0.13140816903160862,
        0.19744364065306677,
        -0.16093613760341866,
        0.20343404170044954,
        0.005313356252196366,
        0.15398425769522736,
        -0.3381515003665216,
        0.0879628452299627,
        -0.6730776713164879,
    ];
    assert_eq!(g.len(), 10);
    assert!(((1. - z) * 0.5 - expected[0]).abs() < 2e-12);
    for (got, want) in g.iter().zip(&expected[1..]) {
        assert!((-0.5 * got - want).abs() < 2e-12);
    }
}

#[test]
fn delayed_symmetry_pin_matches_independent_autograd() {
    // Endpoint pairs from class 140 of the five-layer graph, seed 311.
    let endpoints = [
        0, 1, 0, 2, 0, 3, 1, 4, 1, 5, 2, 6, 2, 7, 3, 8, 3, 9, 4, 9, 4, 10, 5, 11, 5, 12, 6, 13, 6,
        14, 7, 15, 7, 16, 8, 17, 8, 18, 9, 19, 10, 20, 10, 21, 11, 22, 11, 23, 12, 24, 12, 25, 13,
        26, 13, 27, 14, 28, 14, 29, 15, 30, 15, 31, 16, 32, 16, 33, 17, 34, 17, 35, 18, 29, 18, 36,
        19, 37, 19, 38, 20, 39, 20, 40, 21, 41, 21, 42, 22, 43, 22, 44, 23, 45, 23, 46, 24, 47, 24,
        48, 25, 49, 25, 50, 26, 51, 26, 52, 27, 53, 27, 54, 28, 55, 28, 56, 29, 57, 30, 58, 30, 59,
        31, 46, 31, 60, 32, 61, 32, 62, 33, 63, 33, 64, 34, 65, 34, 66, 35, 67, 35, 68, 36, 69, 36,
        70, 37, 71, 37, 72, 38, 73, 38, 74, 39, 75, 39, 76, 40, 77, 40, 78, 41, 79, 41, 80, 42, 81,
        42, 82, 43, 83, 43, 84, 44, 85, 44, 86, 45, 85, 45, 87, 46, 88, 47, 89, 47, 90, 48, 91, 48,
        92, 49, 93, 49, 94, 50, 95, 50, 96,
    ];
    let edges: Vec<_> = endpoints.chunks_exact(2).map(|x| (x[0], x[1])).collect();
    let plan = layers(97, &[51, 26, 13, 6, 2], &edges);
    assert!(plan.arena_bytes() <= 32 << 20);
    assert!(plan.input_visits() <= 1 << 24);
    let (z, g) = plan
        .evaluate(&[
            0.43, 0.27, -0.61, 0.19, 0.72, -0.23, 0.39, 0.37, -0.49, 0.31,
        ])
        .unwrap();
    let expected = [
        0.520869837580229,
        0.182297465737578,
        -0.07220826280927004,
        0.2235779326919073,
        -0.20188936722090162,
        0.20275552320527043,
        0.040827597073891775,
        0.15032762504330877,
        -0.3424310099332372,
        0.10907195885738245,
        -0.6890390817962295,
    ];
    assert_eq!(g.len(), 10);
    assert!(((1. - z) * 0.5 - expected[0]).abs() < 2e-12);
    for (got, want) in g.iter().zip(&expected[1..]) {
        assert!((-0.5 * got - want).abs() < 2e-12);
    }
}

#[test]
fn batch_preserves_every_bit_with_uneven_plans_and_limited_storage() {
    use quantsim_core::core::parity_network::ParityBatch;
    let mut plans = Vec::new();
    for n in [3, 1, 7, 2, 5, 6, 4, 9, 1, 2, 3, 7, 2, 3, 1] {
        let mut g = vec![Gate::Phase {
            wires: (0..n).collect(),
            slot: 0,
            scale: 2.,
        }];
        for wire in 0..n {
            g.push(Gate::Mix {
                wire,
                slot: 1,
                scale: (wire as f64 + 1.) * 0.3,
            });
        }
        plans.push(ParityPlan::new(n, 2, &g, &(0..n).collect::<Vec<_>>()).unwrap());
    }
    let max = plans.iter().map(ParityPlan::arena_bytes).max().unwrap();
    assert!(ParityBatch::new(&plans, 0, max).is_err());
    assert!(ParityBatch::new(&plans, 4, max - 1).is_err());
    let other = ParityPlan::new(0, 0, &[], &[]).unwrap();
    assert!(ParityBatch::new([&plans[0], &other], 2, max).is_err());
    let mut empty = ParityBatch::new([], 1, 0).unwrap();
    assert_eq!(empty.arena_bytes(), 0);
    assert_eq!(empty.evaluate(&[]).unwrap().len(), 0);
    for workers in [1, 2, 4, 8] {
        for budget in [max, 2 * max, usize::MAX] {
            let mut batch = ParityBatch::new(&plans, workers, budget).unwrap();
            assert!(batch.arena_bytes() <= budget);
            assert!(batch.lanes() <= workers);
            #[cfg(target_arch = "wasm32")]
            assert_eq!(batch.lanes(), 1);
            for point in [[0., -0.], [-0.32, 0.71], [0.51, 0.22]] {
                assert!(batch.evaluate(&[1.]).is_err());
                assert!(batch.evaluate(&[0., f64::NAN]).is_err());
                assert!(batch.evaluate(&[0., f64::MAX]).is_err());
                let rows = batch.evaluate(&point).unwrap();
                assert_eq!(rows.len(), plans.len());
                for ((z, grad), p) in rows.zip(&plans) {
                    let (v, g) = p.evaluate(&point).unwrap();
                    assert_eq!(z.to_bits(), v.to_bits());
                    assert_eq!(grad.len(), g.len());
                    for (a, b) in grad.iter().zip(g) {
                        assert_eq!(a.to_bits(), b.to_bits());
                    }
                }
            }
        }
    }
}

#[test]
fn linear_reduction_needs_no_separate_derivative_storage() {
    use quantsim_core::core::parity_network::ParityWorkspace;
    // One two-entry trace, one scalar sum and the terminal scalar product.
    let trace = ParityPlan::new(1, 0, &[], &[]).unwrap();
    let sign = ParityPlan::new(1, 0, &[], &[0]).unwrap();
    let unit = ParityPlan::new(0, 0, &[], &[]).unwrap();
    assert_eq!(trace.arena_bytes(), 4 * 16);
    assert_eq!(unit.arena_bytes(), 16);
    let mut ws = ParityWorkspace::default();
    for (plan, want) in [
        (&unit, 1.0_f64),
        (&trace, 1.),
        (&sign, 0.),
        (&unit, 1.),
        (&trace, 1.),
    ] {
        assert_eq!(
            plan.evaluate_into(&[], &mut ws, &mut []).unwrap().to_bits(),
            want.to_bits()
        );
    }
}

#[test]
fn explicit_work_allowance_recovers_five_layer_term_with_same_storage_limit() {
    // Seed 1259, term 257. Grow a cubic tree with three back edges.
    let mut edges = vec![(0, 1)];
    let mut next = 2;
    for i in 0..53 {
        for (u, v) in [(8, 17), (12, 18), (22, 38)] {
            if u == i {
                edges.push((u, v));
            }
        }
        let degree = edges.iter().filter(|&&(a, b)| a == i || b == i).count();
        for _ in degree..3 {
            edges.push((i, next));
            next += 1;
        }
    }
    assert_eq!(next, 102);
    let gates = layer_gates(&[53, 28, 14, 6, 2], &edges);
    assert!(ParityPlan::new(102, 10, &gates, &[0, 1]).is_err());
    let plan = ParityPlan::with_work_limit(102, 10, &gates, &[0, 1], 1 << 25).unwrap();
    assert!(plan.input_visits() <= 1 << 25);
    assert!(plan.arena_bytes() <= 32 << 20);
    assert!(plan.assignments() >= 8);
    let p = [
        0.43, 0.27, -0.61, 0.19, 0.72, -0.23, 0.39, 0.37, -0.49, 0.31,
    ];
    let (v, g) = plan.evaluate(&p).unwrap();
    // A terminal odd phase disables the complement shortcut. It
    // commutes with the readout even when sharing a nonzero parameter.
    let mut asymmetric = gates;
    asymmetric.push(Gate::Phase {
        wires: vec![0],
        slot: 1,
        scale: 1.3,
    });
    let other = ParityPlan::with_work_limit(102, 10, &asymmetric, &[0, 1], 1 << 27).unwrap();
    assert!(other.input_visits() <= 1 << 27);
    assert!(other.arena_bytes() <= 32 << 20);
    let (w, h) = other.evaluate(&p).unwrap();
    assert!((v - w).abs() < 2e-12);
    for (x, y) in g.iter().zip(h) {
        assert!((x - y).abs() < 2e-12);
    }
    assert!(((1. - v) / 2. - 0.5240561110279693).abs() < 2e-12);
    let want = [
        0.1294801030166513,
        -0.1328163033060402,
        0.1973094113808496,
        -0.16148615276643669,
        0.20359036290589683,
        0.004248813442897577,
        0.154139983715719,
        -0.3388239884748583,
        0.08819535044317336,
        -0.6730904517778167,
    ];
    assert_eq!(g.len(), want.len());
    for (a, b) in g.iter().zip(want) {
        assert!((-a / 2. - b).abs() < 2e-12);
    }
}

#[test]
fn explicit_work_limit_handles_tight_boundaries_and_invalid_inputs() {
    // Conditioning the trace bit leaves one scalar input per assignment.
    assert_eq!(
        ParityPlan::with_work_limit(1, 0, &[], &[0], 2)
            .unwrap()
            .input_visits(),
        2
    );
    assert!(ParityPlan::with_work_limit(1, 0, &[], &[0], 1).is_err());
    assert_eq!(
        ParityPlan::with_work_limit(1, 0, &[], &[0], 3)
            .unwrap()
            .input_visits(),
        3
    );
    assert!(ParityPlan::with_work_limit(513, 0, &[], &[], usize::MAX).is_err());
    assert_eq!(
        ParityPlan::with_work_limit(1, 0, &[], &[1], usize::MAX).err(),
        Some("invalid measured wires")
    );
    // Leaf storage limits are independent of the requested work.
    let gates = [Gate::Phase {
        wires: (0..21).collect(),
        slot: 0,
        scale: 1.,
    }];
    assert!(ParityPlan::with_work_limit(21, 1, &gates, &[], usize::MAX).is_err());
}

#[test]
fn unequal_lanes_share_exactly_their_combined_budget() {
    use quantsim_core::core::parity_network::ParityBatch;
    let large = ParityPlan::new(
        2,
        1,
        &[
            Gate::Phase {
                wires: vec![0, 1],
                slot: 0,
                scale: -0.9,
            },
            Gate::Mix {
                wire: 1,
                slot: 0,
                scale: 1.2,
            },
        ],
        &[0, 1],
    )
    .unwrap();
    let small = ParityPlan::new(
        1,
        1,
        &[
            Gate::Phase {
                wires: vec![0],
                slot: 0,
                scale: 1.7,
            },
            Gate::Mix {
                wire: 0,
                slot: 0,
                scale: -0.3,
            },
        ],
        &[0],
    )
    .unwrap();
    assert!(large.arena_bytes() > small.arena_bytes());
    let total = large.arena_bytes() + small.arena_bytes();
    let serial = large.arena_bytes();
    #[cfg(target_arch = "wasm32")]
    let parallel = false;
    #[cfg(not(target_arch = "wasm32"))]
    let parallel = rayon::current_num_threads() > 1;
    for budget in [total - 1, total, total + 1] {
        let mut batch = ParityBatch::new([&small, &large], 2, budget).unwrap();
        let fits = parallel && budget >= total;
        assert_eq!(batch.lanes(), if fits { 2 } else { 1 });
        assert_eq!(batch.arena_bytes(), if fits { total } else { serial });
        for p in [[0.31], [-0.52]] {
            assert!(batch.evaluate(&[f64::MAX]).is_err());
            let rows = batch.evaluate(&p).unwrap();
            for ((v, g), plan) in rows.zip([&small, &large]) {
                let (w, h) = plan.evaluate(&p).unwrap();
                assert_eq!(v.to_bits(), w.to_bits());
                assert_eq!(g[0].to_bits(), h[0].to_bits());
            }
        }
    }
}
