//! Check complete ordered shots for each recorded frame against fresh layouts.
use quantsim_core::{circuit::Circuit, ry_preparation::RyPreparation};
use std::{num::NonZeroUsize, path::PathBuf};

fn main() {
    let folder = PathBuf::from(std::env::args_os().nth(1).unwrap());
    let serial = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .unwrap();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(8)
        .build()
        .unwrap();
    for (n, len, count) in [(28, 1023, 67), (60, 4095, 74)] {
        let bytes = std::fs::read(folder.join(format!("{n}.angles"))).unwrap();
        assert_eq!(bytes.len(), 8 * len * count);
        let angles: Vec<_> = bytes
            .chunks_exact(8)
            .map(|x| f64::from_le_bytes(x.try_into().unwrap()))
            .collect();
        let frames: Vec<_> = angles.chunks_exact(len).collect();
        let read = |_: usize, c: &Circuit| {
            let state = c.run_grouped_prefix(c.steps.len()).unwrap();
            [42, 159, 1027].map(|seed| {
                let shots = state.sample_wide(256, seed);
                assert_eq!(shots.len(), 256);
                shots
            })
        };
        let expected: Vec<_> = serial.install(|| {
            frames
                .iter()
                .enumerate()
                .map(|(i, frame)| RyPreparation::new(frame).map(|p| read(i, p.circuit())))
                .collect()
        });
        assert!(expected.iter().all(Result::is_ok));
        for cap in [1, 2, 4, 8] {
            let actual = pool.install(|| {
                RyPreparation::evaluate_batch(&frames, NonZeroUsize::new(cap).unwrap(), read)
            });
            assert_eq!(actual, expected);
        }
        println!("{n} orbitals, {} ordered shots per cap", count * 3 * 256);
    }
}
