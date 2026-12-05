//! Compare repeated conditional Ry angle updates and export every stored f32.
use quantsim_core::{ry_preparation::RyPreparation, types::Param};
use std::{
    env,
    fs::File,
    hint::black_box,
    io::{BufWriter, Write},
    time::Instant,
};

fn angles(width: usize, case: &str, mut seed: u64) -> Vec<f64> {
    let stride = case.strip_prefix("1/").map(|s| s.parse::<u64>().unwrap());
    let mut paired = 0.;
    (0..(1 << width) - 1)
        .map(|i| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let value = ((seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5) * 5.7;
            if let Some(stride) = stride {
                return if (seed >> 24).is_multiple_of(stride) {
                    value
                } else {
                    0.
                };
            }
            match case {
                "random" => value,
                "sparse" => {
                    if i % 71 == 0 {
                        value
                    } else {
                        0.
                    }
                }
                "repeated" => [0.003, 1.291, 0.77, -1.251][i % 4],
                "perturbed" => {
                    [0.003, 1.291, 0.77, -1.251][i % 4]
                        + if i == (3usize << (width - 2)) {
                            1e-11
                        } else {
                            0.
                        }
                }
                "paired" => {
                    if i % 2 == 1 || i == 0 {
                        paired = value;
                    }
                    paired
                }
                "almost-uniform" => 1. + 1e-12 * value,
                "wide-range" => value * 2f64.powi((seed % 220) as i32 - 110),
                _ => unreachable!(),
            }
        })
        .collect()
}
fn main() {
    let args = env::args().collect::<Vec<_>>();
    let density = args.get(2).is_some_and(|v| v == "density");
    let seed = args.get(3).map_or(311, |v| v.parse().unwrap());
    let mut output = BufWriter::new(File::create(&args[1]).unwrap());
    for width in [6, 8, 10, 12, 14, 16] {
        if density && width != 16 {
            continue;
        }
        let repeats = match width {
            _ if density => 12,
            6 => 1024,
            8 => 256,
            10 => 32,
            12 => 6,
            14 => 1,
            _ => 1,
        };
        let mut plan = RyPreparation::new(&vec![0.; (1 << width) - 1]).unwrap();
        let mut cases = vec!["random", "sparse", "repeated", "wide-range"];
        if args.get(2).is_some_and(|v| v == "extended") {
            cases.extend(["perturbed", "paired", "almost-uniform"]);
        } else if density {
            cases = vec!["sparse", "1/1024", "1/128", "1/32", "1/8", "1/2", "random"];
        }
        for case in cases {
            let params = angles(width, case, seed);
            if density {
                plan.update(&params).unwrap();
            }
            let start = Instant::now();
            for _ in 0..repeats {
                plan.update(black_box(&params)).unwrap();
                black_box(plan.circuit());
            }
            let ms = start.elapsed().as_secs_f64() * 1e3 / repeats as f64;
            for step in &plan.circuit().steps {
                if let Some(Param::Scalar(angle)) = step[0].params.first() {
                    output.write_all(&angle.to_le_bytes()).unwrap();
                }
            }
            println!("{width},{case},{ms:.9}");
        }
    }
}
