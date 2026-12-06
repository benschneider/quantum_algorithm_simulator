use quantsim_core::{core::pauli_sector::PauliSector as Sector, BasisIndex as B};
fn b(x: usize) -> B {
    B::from(x)
}
// Multiply single-wire phases independently, using the local Pauli matrices.
fn phase(x: usize, z: usize, a: usize) -> usize {
    (0..4)
        .map(|i| match ((x >> i) & 1, (z >> i) & 1, (a >> i) & 1) {
            (1, 1, 0) => 1,
            (1, 1, 1) => 3,
            (0, 1, 1) => 2,
            _ => 0,
        })
        .sum::<usize>()
        % 4
}
#[test]
fn all_four_wire_paulis_on_affine_sectors() {
    for flips in [
        vec![],
        vec![15],
        vec![5, 10, 15],
        vec![3, 6, 12],
        vec![7, 9, 11, 4],
        vec![1, 2, 4, 8],
    ] {
        for origin in [0, 5, 15] {
            let mut reachable = vec![origin];
            for &f in &flips {
                reachable.extend(reachable.clone().into_iter().map(|a| a ^ f));
            }
            reachable.sort_unstable();
            reachable.dedup();
            let mut masks = flips.iter().copied().map(b).collect::<Vec<_>>();
            let s = Sector::new(4, b(origin), &masks).unwrap();
            masks.reverse();
            let reversed = Sector::new(4, b(origin), &masks).unwrap();
            assert_eq!(1 << s.rank(), reachable.len());
            for a in 0..16 {
                assert_eq!(s.project(&b(a)).unwrap().is_some(), reachable.contains(&a));
            }
            for x in 0..16 {
                for z in 0..16 {
                    let p = s.restrict(&b(x), &b(z)).unwrap();
                    assert_eq!(p.is_some(), reachable.contains(&(origin ^ x)));
                    if let Some(p) = p {
                        let u = usize::try_from(p.x).unwrap();
                        let v = usize::try_from(p.z).unwrap();
                        for i in 0..reachable.len() {
                            let a = s.lift(&b(i)).unwrap();
                            assert_eq!(reversed.lift(&b(i)).unwrap(), a);
                            assert_eq!(s.project(&a).unwrap(), Some(b(i)));
                            assert_eq!(s.lift(&b(i ^ u)).unwrap(), &a ^ b(x));
                            assert_eq!(
                                phase(x, z, usize::try_from(a).unwrap()),
                                (phase(u, v, i) + 2 * usize::from(p.negative)) % 4
                            );
                        }
                    }
                }
            }
        }
    }
}
#[test]
fn wide_masks_cross_words_and_rank_can_exceed_a_word() {
    let hi = b(1) << 256usize;
    let masks: Vec<_> = (0..70).map(|i| (&hi) ^ (b(1) << i)).collect();
    let s = Sector::new(257, hi.clone(), &masks).unwrap();
    assert_eq!(s.rank(), 70);
    let c = b(1) << 69usize;
    assert_eq!(s.lift(&c).unwrap(), c);
    assert_eq!(s.project(&c).unwrap(), Some(c.clone()));
    let p = s.restrict(&masks[69], &hi).unwrap().unwrap();
    assert_eq!(p.x, c);
    assert_eq!(p.z.count_ones(), 70);
    assert!(p.negative);
    assert_eq!(s.restrict(&hi, &b(0)).unwrap(), None);
}
#[test]
fn bounds_and_empty_register() {
    assert!(Sector::new(0, b(1), &[]).is_err());
    assert!(Sector::new(3, b(0), &[b(8)]).is_err());
    let s = Sector::new(0, b(0), &[b(0)]).unwrap();
    assert_eq!(s.rank(), 0);
    assert_eq!(s.lift(&b(0)).unwrap(), b(0));
    assert!(s.lift(&b(1)).is_err());
    assert!(s.project(&b(1)).is_err());
    assert!(s.restrict(&b(0), &b(1)).is_err());
    assert!(s.restrict(&b(1), &b(0)).is_err());
}

#[test]
fn rotations_match_dense_after_each_gate() {
    use num_complex::Complex64 as C;
    let phases = [C::new(1., 0.), C::i(), C::new(-1., 0.), -C::i()];
    for flips in [vec![0], vec![0, 3, 6, 5], vec![0, 7, 11, 9, 1, 2]] {
        let sector =
            Sector::new(4, b(13), &flips.iter().copied().map(b).collect::<Vec<_>>()).unwrap();
        let mut full = vec![C::default(); 16];
        full[13] = phases[0];
        let mut compact = vec![C::default(); 1 << sector.rank()];
        compact[0] = phases[0];
        for k in 0..75 {
            let x = flips[k % flips.len()];
            let z = (k * 7 + k / 3) % 16;
            let angle = (k as f64 * 1.73).sin() * 3.7;
            let (s, c) = (angle * 0.5).sin_cos();
            let mut next = vec![C::default(); 16];
            for (i, a) in full.iter().enumerate() {
                next[i] += c * a;
                next[i ^ x] += -C::i() * s * phases[phase(x, z, i)] * a;
            }
            full = next;
            sector
                .restrict(&b(x), &b(z))
                .unwrap()
                .unwrap()
                .rotate_in_place(angle, &mut compact)
                .unwrap();
            for (i, v) in full.iter().enumerate() {
                let expected = sector
                    .project(&b(i))
                    .unwrap()
                    .map_or(C::default(), |k| compact[usize::try_from(k).unwrap()]);
                assert!((expected - v).norm() < 1e-13);
            }
        }
    }
}
#[test]
fn invalid_rotation_is_transactional() {
    use num_complex::Complex64 as C;
    let s = Sector::new(2, b(0), &[b(1), b(2)]).unwrap();
    let p = s.restrict(&b(1), &b(2)).unwrap().unwrap();
    for (len, angle) in [(0, 0.), (2, 1.), (3, 0.), (4, f64::NAN)] {
        let mut v = vec![C::i(); len];
        assert!(p.rotate_in_place(angle, &mut v).is_err());
        assert!(v.iter().all(|&a| a == C::i()));
    }
}

#[test]
fn dynamic_growth_preserves_every_old_coordinate() {
    use quantsim_core::core::pauli_sector::PauliSectorState as State;
    let masks = [12, 12, 10, 6, 9, 4, 8, 1, 15, 0, 3];
    let mut state = State::new(4, b(13), 16).unwrap();
    let mut full = State::with_plan(
        Sector::new(4, b(13), &[b(1), b(2), b(4), b(8)]).unwrap(),
        16,
    )
    .unwrap();
    for (i, &mask) in masks.iter().enumerate() {
        let before = state.sector().clone();
        let x = b(mask);
        let z = b((7 * i + 3) % 16);
        let a = (i as f64 + 0.7).sin();
        let grows = before.restrict(&x, &z).unwrap().is_none();
        state.rotate(&x, &z, a).unwrap();
        full.rotate(&x, &z, a).unwrap();
        assert_eq!(state.sector().rank(), before.rank() + usize::from(grows));
        for j in 0..1 << before.rank() {
            assert_eq!(state.sector().lift(&b(j)), before.lift(&b(j)));
        }
        for j in 0..16 {
            assert!(
                (state.amplitude(&b(j)).unwrap() - full.amplitude(&b(j)).unwrap()).norm() < 1e-14
            );
        }
    }
}

#[test]
fn dynamic_limits_leave_state_usable() {
    use quantsim_core::core::pauli_sector::PauliSectorState as State;
    assert!(State::new(3, b(0), 0).is_err());
    let plan = Sector::new(70, b(0), &(0..70).map(|i| b(1) << i).collect::<Vec<_>>()).unwrap();
    assert!(State::with_plan(plan, usize::MAX).is_err());
    let hi = b(1) << 256usize;
    let mut state = State::new(257, b(5), 3).unwrap();
    state.rotate(&hi, &hi, 1e-80).unwrap();
    assert_eq!(state.sector().rank(), 1);
    assert_eq!(state.amplitude(&(&hi ^ b(5))).unwrap().re, 5e-81);
    state.rotate(&b(1), &b(0), -0.).unwrap();
    let before = state.amplitudes().to_vec();
    assert!(state.rotate(&b(1), &b(0), 1e-80).is_err());
    assert!(state.rotate(&hi, &b(0), f64::NAN).is_err());
    assert!(state.rotate(&(&hi << 1usize), &b(0), 0.).is_err());
    assert!(state.rotate(&hi, &(&hi << 1usize), 1.).is_err());
    assert_eq!(state.sector().rank(), 1);
    assert_eq!(state.amplitudes(), before);
    assert!(state.amplitude(&(&hi << 1usize)).is_err());
    state.rotate(&hi, &hi, -1e-80).unwrap();
    assert_eq!(state.amplitude(&(&hi ^ b(5))).unwrap().re, 0.);
    assert_eq!(state.sector().rank(), 1);
}

#[test]
fn seeded_samples_match_physical_order_even_on_wide_unsorted_pivots() {
    use quantsim_core::core::pauli_sector::PauliSectorState as State;
    use rand::{rngs::StdRng, Rng, SeedableRng};
    let mut rng = StdRng::seed_from_u64(666);
    for trial in 0..24 {
        let origin = (b(rng.gen_range(0..256)) << 180usize) ^ b(rng.gen_range(0..256));
        let mut state = State::new(200, origin, 256).unwrap();
        for _ in 0..trial % 9 {
            let x = (b(rng.gen_range(0..256)) << 180usize) ^ b(rng.gen_range(0..256));
            state.rotate(&x, &b(7), rng.gen_range(-2.5..2.5)).unwrap();
        }
        let mut pairs = state
            .amplitudes()
            .iter()
            .enumerate()
            .map(|(i, a)| (state.sector().lift(&b(i)).unwrap(), a.norm_sqr()))
            .collect::<Vec<_>>();
        pairs.sort_by(|a, b| a.0.cmp(&b.0));
        let mut total = 0.;
        for (_, p) in &mut pairs {
            total += *p;
            *p = total;
        }
        let mut reference = StdRng::seed_from_u64(311);
        assert!(state.sample_wide(0, 311).is_empty());
        for v in state.sample_wide(4096, 311) {
            let draw = reference.gen::<f64>() * total;
            assert_eq!(v, pairs[pairs.partition_point(|p| p.1 <= draw)].0);
        }
    }
}

#[test]
fn reserve_changes_neither_rank_nor_values() {
    use quantsim_core::core::pauli_sector::PauliSectorState as State;
    let mut s = State::new(100, b(4), 16).unwrap();
    s.rotate(&b(5), &b(7), 0.9).unwrap();
    let before = s.amplitudes().to_vec();
    s.reserve_rank(4).unwrap();
    s.reserve_rank(0).unwrap();
    assert!(s.reserve_rank(5).is_err());
    assert!(s.reserve_rank(usize::BITS as usize).is_err());
    assert!(s.reserve_rank(101).is_err());
    assert_eq!(s.sector().rank(), 1);
    assert_eq!(s.amplitudes(), before);
    let ptr = s.amplitudes().as_ptr();
    for x in [1, 2, 8] {
        s.rotate(&b(x), &b(0), 0.3).unwrap();
    }
    assert_eq!(s.amplitudes().as_ptr(), ptr);
    assert_eq!(s.sector().rank(), 4);
}

#[test]
fn repeated_paulis_on_twenty_thousand_wires_match_logical_rotations() {
    use quantsim_core::core::pauli_sector::PauliSectorState as State;
    // Copy a 12-wire address 1709 times. On the repetition subspace
    // each repeated X flips all copies, Z contributes the original sign,
    // and i^1709 = i preserves the phase of each repeated Y.
    let copies = 1709;
    let width = 12 * copies;
    let ones = ((b(1) << width) - b(1)) / b(4095);
    let encode = |x: &B| &ones * x;
    let mut small = State::new(12, b(91), 4096).unwrap();
    let mut wide = State::new(width, encode(&b(91)), 4096).unwrap();
    for k in 0..96 {
        let x = if k % 8 == 0 {
            1 << (k / 8)
        } else {
            (k * 899) % (1 << (k / 8 + 1))
        };
        let z = b((k * 971 + 5) % 4096);
        let angle = (k as f64 + 1.3).cos() * 2.;
        small.rotate(&b(x), &z, angle).unwrap();
        wide.rotate(&encode(&b(x)), &encode(&z), angle).unwrap();
        assert_eq!(small.amplitudes(), wide.amplitudes());
        assert_eq!(wide.sector().rank(), k / 8 + 1);
    }
    let expected = small
        .sample_wide(512, 311)
        .iter()
        .map(encode)
        .collect::<Vec<_>>();
    assert_eq!(wide.sample_wide(512, 311), expected);
    assert_eq!(
        wide.amplitude(&b(1)).unwrap(),
        num_complex::Complex64::default()
    );
}
