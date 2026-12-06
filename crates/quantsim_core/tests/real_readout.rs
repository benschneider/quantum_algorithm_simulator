//! Test the synthesized readout via a separate Pauli response plan.
use quantsim_core::core::pauli_response::{Gate as G, Pauli as P, RealReadout, ResponsePlan};

fn rotate(w: usize, axis: P, slot: usize, scale: f64) -> G {
    G::Rotate {
        string: vec![(w, axis)],
        slot,
        scale,
    }
}

#[test]
fn product_readout_finds_both_signed_quadratures_on_distinct_wires() {
    let mut gates = vec![rotate(0, P::X, 0, 1.), rotate(1, P::Y, 1, 1.)];
    let plan = RealReadout::design(2, 2, &gates).unwrap().unwrap();
    assert_eq!(plan.y_wires(), [0]);
    assert_eq!(plan.score(&[0]).unwrap(), [-1., 1.]);
    assert_eq!(plan.score(&[1]).unwrap(), [1., 1.]);
    assert!(plan.score(&[]).is_err());
    gates.extend(plan.basis_change());
    for (i, sign) in [(0, -1.), (1, 1.)] {
        let v = ResponsePlan::new(2, 2, &gates, &[(i, P::Z)]).unwrap();
        let params = [0.29, -0.43];
        let (value, grad) = v.evaluate(&params).unwrap();
        assert!((value - sign * params[i].sin()).abs() < 1e-14);
        assert!((grad[i] - sign * params[i].cos()).abs() < 1e-14);
        assert_eq!(grad[1 - i], 0.);
    }
}

#[test]
fn conflicting_quadratures_and_sufficient_test_limits() {
    let both = [rotate(0, P::X, 0, 1.), rotate(0, P::Y, 1, 1.)];
    assert!(RealReadout::design(1, 2, &both).unwrap().is_none());
    // A leading diagonal pulse contributes only global phase here.
    // The stronger per-generator condition still declines.
    let scalar = [rotate(0, P::Z, 0, 1.), rotate(0, P::X, 1, 1.)];
    assert!(RealReadout::design(1, 2, &scalar).unwrap().is_none());
    assert!(RealReadout::design(1, 1, &[rotate(2, P::X, 0, 1.)]).is_err());
    assert!(RealReadout::design(1, 1, &vec![rotate(0, P::X, 0, 1.); 512]).is_err());
    let empty = RealReadout::design(0, 0, &[]).unwrap().unwrap();
    assert!(empty.score(&[]).unwrap().is_empty());
}

#[test]
fn tied_opposite_pulses_cancel_in_score_and_keep_the_parity() {
    let gates = [rotate(0, P::X, 0, 1.), rotate(0, P::X, 0, -1.)];
    let r = RealReadout::design(1, 1, &gates).unwrap().unwrap();
    assert_eq!(r.parities().len(), 1);
    assert_eq!(r.score(&[0]).unwrap(), [0.]);
    assert!(r.parities()[0].coefficients().is_empty());
}

#[test]
fn wide_pivots_cross_both_wire_and_generator_words() {
    let inputs: Vec<_> = (0..130)
        .map(|i| rotate(i, if i % 3 == 0 { P::Y } else { P::X }, i, 1.))
        .collect();
    let r = RealReadout::design(130, 130, &inputs).unwrap().unwrap();
    assert_eq!(r.parities().len(), 130);
    let signs = r.score(&[0, u64::MAX, 2]).unwrap();
    for (i, s) in signs.iter().enumerate() {
        assert_eq!(
            *s,
            if (i % 3 == 0) ^ ((64..128).contains(&i) || i == 129) {
                1.
            } else {
                -1.
            }
        );
    }
}

#[test]
fn undo_handles_all_cliffords_and_mirror_cancellation() {
    let tail = vec![
        G::S(0),
        G::Sdg(1),
        G::X(1),
        G::H(0),
        G::Cx(0, 1),
        G::Y(0),
        G::Z(1),
        G::Swap(0, 1),
        G::Cz(0, 1),
    ];
    let mut g = vec![rotate(0, P::X, 0, 1.)];
    g.extend(tail.clone());
    let r = RealReadout::design(2, 1, &g).unwrap().unwrap();
    assert_eq!(r.undo().len(), tail.len());
    let mut mirror = g.clone();
    mirror.extend_from_slice(r.undo());
    assert!(RealReadout::design(2, 1, &mirror)
        .unwrap()
        .unwrap()
        .undo()
        .is_empty());
    g.extend(r.basis_change());
    let (v, grad) = ResponsePlan::new(2, 1, &g, &[(0, P::Z)])
        .unwrap()
        .evaluate(&[0.])
        .unwrap();
    assert_eq!((v, grad), (0., vec![-1.]));
}

fn schedule_gram(n: usize, gates: &[G], count: usize) -> (usize, Vec<Vec<f64>>) {
    use quantsim_core::core::pauli_response::ProbeSchedule;
    let p = ProbeSchedule::design(n, count, gates).unwrap().unwrap();
    assert!(p.input(0).unwrap().is_empty());
    assert!(p.input(p.settings()).is_err());
    let mut gram = vec![vec![0.; count]; count];
    for i in 0..p.settings() {
        let mut g: Vec<_> = p.input(i).unwrap().into_iter().map(G::X).collect();
        g.extend_from_slice(gates);
        let read = RealReadout::design(n, count, &g).unwrap().unwrap();
        for row in read.parities() {
            for &(j, a) in row.coefficients() {
                for &(k, b) in row.coefficients() {
                    gram[j][k] += a * b / p.settings() as f64;
                }
            }
        }
    }
    (p.settings(), gram)
}

fn marker(w: usize, markers: &[usize], slot: usize) -> G {
    let mut string = vec![(w, P::X)];
    string.extend(markers.iter().map(|&j| (j, P::Z)));
    G::Rotate {
        string,
        slot,
        scale: 1.,
    }
}

#[test]
fn pair_contrasts_preserve_the_first_order_information_per_shot() {
    let mut gates = vec![];
    for j in 0..70 {
        gates.push(marker(j, &[], j));
        gates.push(marker(j, &[j + 70], j + 70));
    }
    let (settings, gram) = schedule_gram(140, &gates, 140);
    assert_eq!(settings, 2);
    for (i, row) in gram.iter().enumerate() {
        for (j, &x) in row.iter().enumerate() {
            assert_eq!(x, f64::from(i == j));
        }
    }
}

#[test]
fn odd_dependency_needs_several_input_masks() {
    let mut gates = vec![];
    for (j, z) in [vec![3], vec![4], vec![3, 4]].iter().enumerate() {
        gates.push(marker(j, &[], 2 * j));
        gates.push(marker(j, z, 2 * j + 1));
    }
    let (settings, gram) = schedule_gram(5, &gates, 6);
    assert_eq!(settings, 4);
    for (i, row) in gram.iter().enumerate() {
        for (j, &x) in row.iter().enumerate() {
            assert_eq!(x, f64::from(i == j));
        }
    }
}

#[test]
fn same_label_stays_aliased_across_all_inputs() {
    use quantsim_core::core::pauli_response::ProbeSchedule;
    let gates = [marker(0, &[1], 0), marker(0, &[1], 1), marker(0, &[], 2)];
    let p = ProbeSchedule::design(2, 3, &gates).unwrap().unwrap();
    assert_eq!((p.labels(), p.largest_group()), (2, 2));
    let (_, gram) = schedule_gram(2, &gates, 3);
    assert_eq!(gram[0], vec![1., 1., 0.]);
    assert_eq!(gram[0], gram[1]);
    let empty = ProbeSchedule::design(0, 0, &[]).unwrap().unwrap();
    assert_eq!((empty.labels(), empty.settings()), (0, 1));
    assert!(ProbeSchedule::design(1, 1, &[rotate(0, P::Z, 0, 1.)])
        .unwrap()
        .is_none());
}

#[test]
fn mixed_clifford_frame_preserves_orthogonality_with_tied_scales() {
    // Include repeated generators, negative scales, noncommuting
    // neighbors, and a nontrivial common Clifford endpoint.
    let mut gates = vec![G::H(0), G::Cx(0, 1), G::H(2), G::Cx(2, 3)];
    gates.extend([
        marker(0, &[2], 0),
        marker(1, &[3], 1),
        G::Rotate {
            string: vec![(0, P::X), (2, P::Z)],
            scale: -0.25,
            slot: 0,
        },
        rotate(2, P::X, 2, -1.5),
        rotate(3, P::X, 3, 0.5),
        G::S(1),
        G::Cz(2, 3),
    ]);
    let (settings, gram) = schedule_gram(4, &gates, 4);
    assert_eq!(settings, 2);
    for (i, row) in gram.iter().enumerate() {
        for (j, &x) in row.iter().enumerate() {
            assert_eq!(
                x,
                if i == j {
                    [0.5625, 1., 2.25, 0.25][i]
                } else {
                    0.
                }
            );
        }
    }
}

#[test]
fn local_reference_changes_separate_bell_rail_offsets() {
    use quantsim_core::core::pauli_response::ReferenceDesign;
    let gates = [
        G::H(0),
        G::Cx(0, 65),
        rotate(0, P::X, 0, 1.),
        rotate(65, P::X, 1, 1.),
    ];
    let old = RealReadout::design(66, 2, &gates).unwrap().unwrap();
    assert_eq!(old.parities().len(), 1);
    let plan = ReferenceDesign::search(66, 2, &gates, &[64, 65], 3)
        .unwrap()
        .unwrap();
    assert_eq!(plan.wires(), [65]);
    assert_eq!(plan.trials(), 3);
    assert_eq!(plan.readout().parities().len(), 2);
    let mut post = plan.circuit().to_vec();
    post.extend(plan.readout().basis_change());
    for row in plan.readout().parities() {
        let read: Vec<_> = (0..66)
            .filter(|i| row.mask()[i / 64] >> (i % 64) & 1 != 0)
            .map(|i| (i, P::Z))
            .collect();
        let r = ResponsePlan::new(66, 2, &post, &read).unwrap();
        let (v, grad) = r.evaluate(&[0., 0.]).unwrap();
        assert_eq!(v, 0.);
        let mut expected = vec![0.; 2];
        assert_eq!(row.coefficients().len(), 1);
        for &(j, s) in row.coefficients() {
            expected[j] = s;
        }
        assert_eq!(expected, grad);
    }
}

#[test]
fn reference_search_respects_limits_and_intermixed_cliffords() {
    use quantsim_core::core::pauli_response::ReferenceDesign as D;
    // The suffix H converts the X on wire 1 into a second Z
    // in the original frame. Both wires must change.
    let gates = [rotate(0, P::Z, 0, 1.), G::H(1), rotate(1, P::X, 1, 1.)];
    let p = D::search(2, 2, &gates, &[1, 0], 4).unwrap().unwrap();
    assert_eq!(p.wires(), [1, 0]);
    assert_eq!(p.trials(), 4);
    assert_eq!(p.readout().parities().len(), 2);
    assert!(D::search(2, 2, &gates, &[1], 2).unwrap().is_none());
    assert_eq!(
        D::search(2, 2, &gates, &[1, 0], 3).unwrap_err(),
        "reference trial budget exhausted"
    );
    assert!(D::search(2, 2, &gates, &[2], 2).is_err());
    assert!(D::search(2, 2, &gates, &[1, 1], 2).is_err());
    assert!(D::search(1, 2, &gates, &[], 1).is_err());
    assert!(D::search(0, 0, &[], &[], 0).is_err());
    assert!(D::search(0, 0, &[], &[], 1)
        .unwrap()
        .unwrap()
        .wires()
        .is_empty());
}

#[test]
fn reference_labels_ignore_sign_and_zero_scales() {
    use quantsim_core::core::pauli_response::ReferenceDesign as D;
    let gates = [
        rotate(0, P::Y, 0, 1.),
        G::H(0),
        rotate(0, P::Y, 0, 1.),
        rotate(0, P::X, 1, 0.),
    ];
    let p = D::search(1, 2, &gates, &[0], 1).unwrap().unwrap();
    assert!(p.wires().is_empty());
    assert_eq!(p.readout().parities().len(), 1);
    assert_eq!(p.readout().score(&[0]).unwrap(), [0., 0.]);
}

#[test]
fn nuisance_classes_reduce_across_words_and_unpivoted_bits() {
    let r = |ws: &[usize], slot| G::Rotate {
        string: ws.iter().map(|&w| (w, P::X)).collect(),
        slot,
        scale: 1.,
    };
    let gates = [
        r(&[130], 0),
        r(&[130, 1, 65], 1),
        r(&[65, 1], 2),
        r(&[65, 2], 3),
        r(&[1, 2], 4),
    ];
    // These three target X masks have an odd dependency, so choose Y
    // on wire 65 of the third target to permit the real readout.
    let mut gates = gates;
    gates[2] = G::Rotate {
        string: vec![(65, P::Y), (1, P::X)],
        slot: 2,
        scale: 1.,
    };
    let (plan, c) = RealReadout::with_nuisance(131, 3, 5, &gates)
        .unwrap()
        .unwrap();
    assert_eq!(c.rank(), 2);
    let mut ids = [0; 3];
    for (row, &id) in plan.parities().iter().zip(c.ids()) {
        ids[row.coefficients()[0].0] = id;
    }
    assert_eq!(ids, [1, 1, 0]);
}

#[test]
fn nuisance_only_can_alias_a_signal_through_two_faults() {
    // Two independent Y rotations each give an X expectation. The
    // product readout has a false signal sin(a) sin(b) at zero target.
    let target = G::Rotate {
        string: vec![(0, P::Y), (1, P::X)],
        slot: 0,
        scale: 1.,
    };
    let mut gates = vec![rotate(0, P::Y, 1, 1.), target, rotate(1, P::Y, 2, 1.)];
    let (p, c) = RealReadout::with_nuisance(2, 1, 3, &gates)
        .unwrap()
        .unwrap();
    assert_eq!(c.ids(), [0]);
    let (_, one) = RealReadout::with_nuisance(2, 1, 3, &gates[..2])
        .unwrap()
        .unwrap();
    assert_eq!(one.ids(), [1]);
    gates.extend(p.basis_change());
    let r = ResponsePlan::new(2, 3, &gates, &[(0, P::Z), (1, P::Z)]).unwrap();
    for (a, b) in [(0.17f64, -0.51f64), (0., 0.37), (-1., 0.)] {
        assert!((r.evaluate(&[0., a, b]).unwrap().0 - a.sin() * b.sin()).abs() < 1e-14);
    }
}

#[test]
fn nuisance_design_validates_before_filtering_and_keeps_the_ideal_basis() {
    let run = |t, p, g: &[G]| RealReadout::with_nuisance(1, t, p, g);
    assert!(run(1, 0, &[]).is_err());
    assert!(run(1, 2, &[rotate(1, P::Z, 1, 0.)]).is_err());
    assert!(run(1, 2, &[rotate(0, P::Y, 2, 1.)]).is_err());
    assert!(run(1, 2, &[rotate(0, P::Z, 0, 1.)]).unwrap().is_none());
    let (p, c) = run(1, 2, &[rotate(0, P::X, 0, 1.), rotate(0, P::Y, 1, 1.)])
        .unwrap()
        .unwrap();
    assert_eq!(p.y_wires(), [0]);
    assert_eq!(p.score(&[0]).unwrap(), [-1.]);
    assert_eq!(c.ids(), [0]); // allowed, although the quadrature differs
    let (_, c) = run(1, 2, &[rotate(0, P::X, 0, 1.), rotate(0, P::Y, 1, 0.)])
        .unwrap()
        .unwrap();
    assert_eq!(c.rank(), 0);
    assert_eq!(c.ids(), [1]);
}

#[test]
fn calibration_batches_across_words_and_skips_empty_slots() {
    use quantsim_core::core::pauli_response::CalibrationPlan as D;
    let gates: Vec<_> = (0..130).map(|i| rotate(i, P::Y, 2 * i, -0.75)).collect();
    let plan = D::design(130, 260, 260, &gates).unwrap().unwrap();
    assert_eq!(plan.batches().len(), 1);
    assert_eq!(plan.batches()[0].len(), 130);
    for probe in &plan.batches()[0] {
        assert_eq!(probe.frequency, Some(0.75));
        assert!(probe.odd);
        assert_eq!(probe.rows.len(), 1);
        assert_eq!(
            plan.readout().parities()[probe.rows[0]].coefficients()[0].0,
            probe.slot
        );
    }
}

#[test]
fn calibration_frequency_requires_compatible_repeated_pulses() {
    use quantsim_core::core::pauli_response::CalibrationPlan as D;
    let r = |g: &[G]| D::design(2, 1, 2, g).unwrap().unwrap();
    let y = || rotate(0, P::Y, 0, 1.);
    let f = |g: &[G]| r(g).batches()[0][0].frequency;
    assert_eq!(f(&[y(), G::H(0), y()]), Some(0.));
    assert_eq!(f(&[y(), rotate(0, P::Y, 1, 1.), y()]), Some(2.));
    assert_eq!(f(&[y(), rotate(0, P::Z, 1, 1.), y()]), None);
    let g = [y(), rotate(1, P::Y, 0, 1.)];
    assert_eq!(f(&g), None);
    assert_eq!(r(&g).batches()[0][0].rows.len(), 2);
    assert!(!r(&g).batches()[0][0].odd);
    assert!(!r(&[y(), rotate(0, P::X, 1, 1.)]).batches()[0][0].odd);
    assert!(r(&[]).batches().is_empty());
    assert!(D::design(1, 1, 1, &[rotate(0, P::Z, 0, 1.)])
        .unwrap()
        .is_none());
    assert!(D::design(1, 1, 0, &[]).is_err());
}

#[test]
fn calibration_detects_indirect_conflicts_through_nuisance() {
    use quantsim_core::core::pauli_response::CalibrationPlan as D;
    let mut gates = vec![rotate(0, P::Y, 0, 1.), rotate(1, P::Y, 1, 1.)];
    let run = |g: &[G]| D::design(2, 2, 3, g).unwrap().unwrap().batches().len();
    assert_eq!(run(&gates), 1);
    // Z0 Z1 has zero flip mask, so the nuisance classes remain
    // distinct. Backward expansion can still reach the other probe.
    gates.push(G::Rotate {
        string: vec![(0, P::Z), (1, P::Z)],
        slot: 2,
        scale: 1.,
    });
    assert_eq!(run(&gates), 2);
    gates.rotate_right(1);
    assert_eq!(run(&gates), 1);
}
