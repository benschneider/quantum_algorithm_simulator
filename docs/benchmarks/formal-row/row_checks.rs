// Rust replay of the two experimental kernels captured in the benchmark patches.
fn multiply_row(target: &mut [u64], phase: &mut u8, pivot: &[u64], pivot_phase: u8, words: usize) {
    let (target_x, target_z) = target.split_at_mut(words);
    let (pivot_x, pivot_z) = pivot.split_at(words);
    let mut lanes = [0u64; 2];
    let (xs, xt) = target_x.as_chunks_mut::<2>();
    let (zs, zt) = target_z.as_chunks_mut::<2>();
    let (pxs, pxt) = pivot_x.as_chunks::<2>();
    let (pzs, pzt) = pivot_z.as_chunks::<2>();
    for (((x, z), px), pz) in xs.iter_mut().zip(zs).zip(pxs).zip(pzs) {
        for i in 0..2 {
            lanes[i] ^= z[i] & px[i];
            x[i] ^= px[i];
            z[i] ^= pz[i];
        }
    }
    for (((x, z), px), pz) in xt.iter_mut().zip(zt).zip(pxt).zip(pzt) {
        lanes[0] ^= *z & px;
        *x ^= px;
        *z ^= pz;
    }
    let parity = lanes[0] ^ lanes[1];
    *phase = (*phase + pivot_phase + 2 * (parity.count_ones() & 1) as u8) & 3;
}

fn multiply_pair(
    target: &mut [u64],
    phase: &mut u8,
    first: &[u64],
    second: &[u64],
    phases_sum: u8,
    words: usize,
) {
    let (x, z) = target.split_at_mut(words);
    let (ax, az) = first.split_at(words);
    let (bx, bz) = second.split_at(words);
    let mut parity = 0u64;
    for (((((x, z), ax), az), bx), bz) in x.iter_mut().zip(z).zip(ax).zip(az).zip(bx).zip(bz) {
        let mid_z = *z ^ az;
        parity ^= (*z & ax) ^ (mid_z & bx);
        *x ^= ax ^ bx;
        *z = mid_z ^ bz;
    }
    *phase = (*phase + phases_sum + 2 * (parity.count_ones() as u8 & 1)) & 3;
}

fn scalar(target: &mut [u64], phase: &mut u8, pivot: &[u64], q: u8) {
    let words = target.len() / 2;
    let mut sign = 0;
    for word in 0..words {
        for bit in 0..64 {
            sign ^= ((target[words + word] >> bit) & (pivot[word] >> bit) & 1) as u8;
        }
    }
    for (out, input) in target.iter_mut().zip(pivot) {
        *out ^= input;
    }
    *phase = (*phase + q + 2 * sign) % 4;
}

fn check(target: &[u64], a: &[u64], b: &[u64]) {
    let words = target.len() / 2;
    for p in 0..4 {
        for q in 0..4 {
            let mut expected = target.to_vec();
            let mut expected_phase = p;
            scalar(&mut expected, &mut expected_phase, a, q);
            let mut row = target.to_vec();
            let mut phase = p;
            multiply_row(&mut row, &mut phase, a, q, words);
            assert_eq!((&row, phase), (&expected, expected_phase));
            for r in 0..4 {
                let mut twice = expected.clone();
                let mut twice_phase = expected_phase;
                scalar(&mut twice, &mut twice_phase, b, r);
                let mut fused = target.to_vec();
                let mut fused_phase = p;
                multiply_pair(&mut fused, &mut fused_phase, a, b, q + r, words);
                assert_eq!((fused, fused_phase), (twice, twice_phase));
            }
        }
    }
}

#[test]
fn every_single_qubit_pauli_product_and_phase() {
    let rows = [[0, 0], [0, 1], [1, 0], [1, 1]];
    for t in rows {
        for a in rows {
            for b in rows {
                check(&t, &a, &b);
            }
        }
    }
}

#[test]
fn packed_rows_match_bitwise_reference() {
    let mut seed = 0x20261128u64;
    let mut random = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed
    };
    for words in [0, 1, 2, 3, 4, 5, 7, 8, 31, 32, 33, 159, 160, 319, 320, 321] {
        for _ in 0..5 {
            let mut row = || (0..2 * words).map(|_| random()).collect::<Vec<_>>();
            check(&row(), &row(), &row());
        }
    }
}
