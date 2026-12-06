mod worker_feedback;
mod worker_audit;
mod worker_branch;
mod worker_condition;
mod worker_cost;
use quantsim_core::core::pauli_response::{Gate, Pauli, RealReadout};
use std::time::Instant;

fn string(tokens: std::str::SplitWhitespace<'_>) -> Vec<(usize, Pauli)> {
    tokens
        .map(|x| {
            (
                x[1..].parse().unwrap(),
                match &x[..1] {
                    "X" => Pauli::X,
                    "Y" => Pauli::Y,
                    "Z" => Pauli::Z,
                    _ => panic!(),
                },
            )
        })
        .collect()
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    let file = std::fs::read_to_string(&args[1]).unwrap();
    let mut lines = file.lines();
    let n = lines.next().unwrap().parse().unwrap();
    let read = string(lines.next().unwrap().split_whitespace());
    let gates: Vec<_> = lines
        .map(|l| {
            let mut t = l.split_whitespace();
            let name = t.next().unwrap();
            let a = t.next().unwrap().parse().unwrap();
            match name {
                "H" => Gate::H(a),
                "X" => Gate::X(a),
                "S" => Gate::S(a),
                "D" => Gate::Sdg(a),
                "C" => Gate::Cx(a, t.next().unwrap().parse().unwrap()),
                "R" => Gate::Rotate {
                    slot: a,
                    scale: t.next().unwrap().parse().unwrap(),
                    string: string(t),
                },
                _ => panic!(),
            }
        })
        .collect();
    drop(file);
    assert_eq!(read.len(), 1);
    let params = args[2].parse().unwrap();
    if args.get(3).is_some_and(|x| x == "feedback") {
        worker_feedback::run(n, params, &gates, args[4].parse().unwrap());
        return;
    }
    let start = Instant::now();
    if args.get(3).is_some_and(|x| x == "schedule") {
        use quantsim_core::core::pauli_response::ProbeSchedule;
        let s = ProbeSchedule::design(n, params, &gates).unwrap().unwrap();
        println!(
            "{} {} {} {}",
            start.elapsed().as_nanos(),
            s.settings(),
            s.labels(),
            s.largest_group()
        );
        assert!(s.settings() <= 1024);
        for k in 0..s.settings() {
            println!("{:?}", s.input(k).unwrap());
        }
        return;
    }
    if args.get(3).is_some_and(|x| x == "reference") {
        use quantsim_core::core::pauli_response::ReferenceDesign;
        let wires: Vec<usize> = args[4..].iter().map(|s| s.parse().unwrap()).collect();
        match ReferenceDesign::search(n, params, &gates, &wires, 1024).unwrap() {
            Some(r) => println!(
                "{} {} {:?}",
                start.elapsed().as_nanos(),
                r.trials(),
                r.wires()
            ),
            None => println!("-"),
        }
        return;
    }
    if args.get(3).is_some_and(|x| x == "nuisance") {
        let targets = args[4].parse().unwrap();
        let (r, c) = RealReadout::with_nuisance(n, targets, params, &gates)
            .unwrap()
            .unwrap();
        println!("{}", c.rank());
        for (row, id) in r.parities().iter().zip(c.ids()) {
            assert_eq!(row.mask().len(), 1);
            println!("{} {}", row.mask()[0], id);
        }
        return;
    }
    if args.get(3).is_some_and(|x| x == "batches") {
        use quantsim_core::core::pauli_response::CalibrationPlan;
        let targets = args[4].parse().unwrap();
        let r = CalibrationPlan::design(n, targets, params, &gates)
            .unwrap()
            .unwrap();
        for (b, group) in r.batches().iter().enumerate() {
            for p in group {
                print!(
                    "{} {} {} {}",
                    b,
                    p.slot,
                    p.frequency.unwrap_or(-1.),
                    usize::from(p.odd)
                );
                for row in &p.rows {
                    print!(" {row}");
                }
                println!();
            }
        }
        return;
    }
    if args.get(3).is_some_and(|x| x == "moments") {
        use quantsim_core::core::pauli_response::ResponsePlan;
        let moments = std::fs::read_to_string(&args[4]).unwrap();
        let plans: Vec<_> = moments
            .lines()
            .map(|line| {
                ResponsePlan::new(n, params, &gates, &string(line.split_whitespace())).unwrap()
            })
            .collect();
        let build = start.elapsed();
        let points = std::fs::read_to_string(&args[5]).unwrap();
        let grad = std::env::var_os("MOMENT_GRADIENT").is_some();
        let mut elapsed = std::time::Duration::ZERO;
        for line in points.lines() {
            let p: Vec<f64> = line
                .split_whitespace()
                .map(|v| v.parse().unwrap())
                .collect();
            let start = Instant::now();
            let values: Vec<_> = plans
                .iter()
                .map(|r| {
                    if grad {
                        r.evaluate(&p).unwrap().0
                    } else {
                        r.expectation(&p).unwrap()
                    }
                })
                .collect();
            elapsed += start.elapsed();
            for v in values {
                print!("{v} ");
            }
            println!();
        }
        eprintln!(
            "build_ns {} evaluation_ns {}",
            build.as_nanos(),
            elapsed.as_nanos()
        );
        return;
    }
    if args.get(3).is_some_and(|x| x == "joint") {
        use quantsim_core::core::pauli_response::JointParityPlan;
        let parities = std::fs::read_to_string(&args[4]).unwrap();
        let parities: Vec<Vec<usize>> = parities
            .lines()
            .map(|line| {
                line.split_whitespace()
                    .map(|s| s.parse().unwrap())
                    .collect()
            })
            .collect();
        let rate = args[6].parse().unwrap();
        let start = Instant::now();
        let plan = JointParityPlan::new(n, params, &gates, &parities, rate, 4096).unwrap();
        let build = start.elapsed();
        let points = std::fs::read_to_string(&args[5]).unwrap();
        println!("{:?}", plan.partition().groups());
        let mut elapsed = std::time::Duration::ZERO;
        for line in points.lines() {
            let p: Vec<f64> = line
                .split_whitespace()
                .map(|v| v.parse().unwrap())
                .collect();
            let start = Instant::now();
            let values = plan.probabilities(&p).unwrap();
            elapsed += start.elapsed();
            println!("{values:?}");
        }
        eprintln!(
            "build_ns {} evaluation_ns {}",
            build.as_nanos(),
            elapsed.as_nanos()
        );
        return;
    }
    if args.get(3).is_some_and(|x| x == "sample") {
        use quantsim_core::core::pauli_response::{ParityPartition, ParitySamplingPlan};
        let parities = std::fs::read_to_string(&args[4]).unwrap();
        let parities: Vec<Vec<usize>> = parities
            .lines()
            .map(|line| {
                line.split_whitespace()
                    .map(|s| s.parse().unwrap())
                    .collect()
            })
            .collect();
        let rate = args[6].parse().unwrap();
        let count: usize = args[7].parse().unwrap();
        let report = &args[8];
        let points = std::fs::read_to_string(&args[5]).unwrap();
        let p: Vec<f64> = points
            .split_whitespace()
            .map(|v| v.parse().unwrap())
            .collect();
        let start = Instant::now();
        if report.starts_with("linear_") || report.starts_with("uniform_") {
            use quantsim_core::core::pauli_response::LinearParityPlan;
            let plan = if report.starts_with("uniform_") {
                LinearParityPlan::with_uniform(n, params, &gates, &parities, 4096).unwrap()
            } else {
                LinearParityPlan::design(n, params, &gates, &parities, 4096)
                    .unwrap()
                    .unwrap()
            };
            let build = start.elapsed();
            let start = Instant::now();
            let sampler = plan.sampler(&p, rate, 36301).unwrap();
            let limit = args[9].parse().unwrap();
            if report.starts_with("uniform_cost") {
                worker_cost::run(&plan, &p, rate, count, limit, report, build.as_nanos());
                return;
            }
            if report == "uniform_table" {
                let t = sampler.output_table(65536, 1 << 26).unwrap();
                println!("0 0 0 0");
                println!("{:?}", t.offset());
                println!("{:?}", t.basis());
                println!("{:?}", t.probabilities());
                return;
            }
            let mut sampler = if let Some(spec) = report.strip_prefix("uniform_tune_") {
                let mut fields = spec.split('_');
                let bits = fields.next().unwrap().parse().unwrap();
                let work = fields.next().unwrap().parse().unwrap();
                sampler.with_sampling_lookup(limit, work, bits)
            } else if report.starts_with("uniform_output") {
                sampler.with_output_lookup(limit, 1 << 26)
            } else {
                sampler.with_lookup(limit)
            };
            let prep = start.elapsed();
            let mut shot = vec![0; sampler.words()];
            let mut digest = 0u64;
            let raw = report.ends_with("_raw");
            if raw {
                println!("0 0 0 0");
            }
            let start = Instant::now();
            for _ in 0..count {
                sampler.draw(&mut shot).unwrap();
                for &w in &shot {
                    digest = digest.rotate_left(5) ^ w;
                }
                if raw {
                    for &w in &shot {
                        print!("{w} ");
                    }
                    println!();
                }
            }
            if !raw {
                println!(
                    "{} {} {} {}",
                    build.as_nanos(),
                    prep.as_nanos(),
                    start.elapsed().as_nanos(),
                    digest
                );
                let part = ParityPartition::new(n, params, &gates, &parities, false).unwrap();
                println!(
                    "{} {} {} {} {}",
                    plan.basis().len(),
                    plan.basis().iter().map(Vec::len).max().unwrap(),
                    plan.basis()
                        .iter()
                        .map(|g| (1 << g.len()) - 1)
                        .sum::<usize>(),
                    part.groups().len(),
                    sampler.lookup_bytes()
                );
            }
            return;
        }
        let plan = ParitySamplingPlan::new(n, params, &gates, &parities, 4096).unwrap();
        let build = start.elapsed();
        let start = Instant::now();
        let mut sampler = plan.sampler(&p, rate, 36301).unwrap();
        if let Some(b) = args.get(9) {
            sampler = sampler.with_lookup(b.parse().unwrap());
        }
        let prep = start.elapsed();
        let mut shot = vec![0; sampler.words()];
        if report == "raw" {
            println!("0 0 0 0");
            for _ in 0..count {
                sampler.draw(&mut shot).unwrap();
                for w in &shot {
                    print!("{w} ");
                }
                println!();
            }
            return;
        }
        let mut hist = if report == "hist" {
            vec![0usize; 1 << parities.len()]
        } else {
            vec![]
        };
        let mut digest = 0u64;
        let start = Instant::now();
        for _ in 0..count {
            sampler.draw(&mut shot).unwrap();
            if !hist.is_empty() {
                hist[shot[0] as usize] += 1;
            }
            for &w in &shot {
                digest = digest.rotate_left(5) ^ w;
            }
        }
        let elapsed = start.elapsed();
        println!(
            "{} {} {} {}",
            build.as_nanos(),
            prep.as_nanos(),
            elapsed.as_nanos(),
            digest
        );
        if report == "hist" {
            println!("{hist:?}");
            for (s, k) in plan.flip_patterns() {
                println!("{} {}", s[0], k);
            }
        } else {
            let part =
                ParityPartition::new(n, params, &gates, &parities, rate > 0. && rate < 1.).unwrap();
            println!(
                "{} {} {} {} {}",
                sampler.lookup_bytes(),
                plan.ideal().partition().moments().unwrap(),
                plan.flip_patterns().len(),
                part.groups().len(),
                part.groups().iter().map(Vec::len).max().unwrap()
            );
        }
        return;
    }
    if args.get(3).is_some_and(|s| s == "branch") {
        worker_branch::run(n, params, &gates, &args);
        return;
    }
    if args.get(3).is_some_and(|s| s == "audit") {
        worker_audit::run(n, params, &gates, &args);
        return;
    }
    if args.get(3).is_some_and(|s| s == "recover") {
        use quantsim_core::core::pauli_response::LinearParityPlan;
        let rows = (0..n).map(|j| vec![j]).collect::<Vec<_>>();
        let plan = LinearParityPlan::design(n, params, &gates, &rows, 4096)
            .unwrap()
            .unwrap();
        let w = u128::from_str_radix(&args[4], 16).unwrap();
        let short = u128::from_str_radix(&args[5], 16).unwrap();
        let rate = args[6].parse().unwrap();
        let count: usize = args[7].parse().unwrap();
        let seed: u64 = args[8].parse().unwrap();
        let mask = [w as u64, (w >> 64) as u64];
        let start = Instant::now();
        let rec = plan.recovery(&mask[..n.div_ceil(64)], rate, 65536).unwrap();
        println!(
            "{} {} {}",
            rec.checks().len(),
            rec.attenuation(),
            start.elapsed().as_nanos()
        );
        for (i, line) in std::fs::read_to_string(&args[9])
            .unwrap()
            .lines()
            .enumerate()
        {
            let p = line
                .split_whitespace()
                .map(|s| s.parse().unwrap())
                .collect::<Vec<f64>>();
            let mut sampler = plan
                .sampler(&p, rate, seed + i as u64)
                .unwrap()
                .with_lookup(1 << 20);
            let mut shot = [0u64; 2];
            for _ in 0..count {
                let mut sums = [0; 3];
                for _ in 0..1024 {
                    sampler.draw(&mut shot[..n.div_ceil(64)]).unwrap();
                    let v = shot[0] as u128 | ((shot[1] as u128) << 64);
                    sums[0] += usize::from((v & w).count_ones() % 2 == 0);
                    sums[1] += usize::from((v & short).count_ones() % 2 == 0);
                    sums[2] += usize::from(!rec.corrected(&shot[..n.div_ceil(64)]).unwrap());
                }
                println!("{} {} {}", sums[0], sums[1], sums[2]);
            }
        }
        return;
    }
    if args.get(3).is_some_and(|s| s == "condition") {
        worker_condition::run(n, params, &gates, &args);
        return;
    }
    if args.get(3).is_some_and(|s| s == "events") {
        use quantsim_core::core::pauli_response::LinearParityPlan;
        let lines = std::fs::read_to_string(&args[4]).unwrap();
        let rows: Vec<Vec<usize>> = lines
            .lines()
            .map(|s| s.split_whitespace().map(|x| x.parse().unwrap()).collect())
            .collect();
        let start = Instant::now();
        let plan = LinearParityPlan::with_uniform(n, params, &gates, &rows, 4096).unwrap();
        println!("{}", start.elapsed().as_nanos());
        for point in std::fs::read_to_string(&args[5]).unwrap().lines() {
            let p: Vec<f64> = point
                .split_whitespace()
                .map(|x| x.parse().unwrap())
                .collect();
            let start = Instant::now();
            let s = plan.sampler(&p, 0., 37501).unwrap();
            let zero = vec![0u64; s.words()];
            let mut m = zero.clone();
            for j in 0..rows.len() - 2 {
                m[j / 64] |= 1 << (j % 64);
            }
            let y = s.event(&m, &zero, 4096, 1 << 20).unwrap();
            for j in rows.len() - 2..rows.len() {
                m[j / 64] |= 1 << (j % 64);
            }
            let f = s.event(&m, &zero, 4096, 1 << 20).unwrap();
            println!(
                "{} {} {} {} {}",
                y.log_probability,
                f.log_probability,
                y.peak_states.max(f.peak_states),
                y.transitions + f.transitions,
                start.elapsed().as_nanos()
            );
        }
        return;
    }
    if args.get(3).is_some_and(|s| s == "linear" || s == "uniform") {
        use quantsim_core::core::pauli_response::LinearParityPlan;
        let lines = std::fs::read_to_string(&args[4]).unwrap();
        let rows: Vec<Vec<usize>> = lines
            .lines()
            .map(|s| s.split_whitespace().map(|x| x.parse().unwrap()).collect())
            .collect();
        let result = if args[3] == "uniform" {
            LinearParityPlan::with_uniform(n, params, &gates, &rows, 4096).ok()
        } else {
            LinearParityPlan::design(n, params, &gates, &rows, 4096).unwrap()
        };
        let Some(plan) = result else {
            println!("null");
            return;
        };
        if args[3] == "uniform" {
            println!("{}", plan.uniform_bits());
        }
        println!("{:?}", plan.offset());
        println!("{:?}", plan.basis());
        for point in std::fs::read_to_string(&args[5]).unwrap().lines() {
            let p: Vec<f64> = point
                .split_whitespace()
                .map(|s| s.parse().unwrap())
                .collect();
            println!("{:?}", plan.probabilities(&p).unwrap());
        }
        return;
    }
    let result = RealReadout::design(n, params, &gates).unwrap();
    println!("{}", start.elapsed().as_nanos());
    let Some(plan) = result else {
        println!("-1");
        return;
    };
    println!(
        "{} {} {}",
        plan.undo().len(),
        plan.y_wires().len(),
        plan.parities().len()
    );
    for g in plan.undo() {
        match g {
            Gate::H(i) => println!("H {i}"),
            Gate::X(i) => println!("X {i}"),
            Gate::S(i) => println!("S {i}"),
            Gate::Sdg(i) => println!("D {i}"),
            Gate::Cx(i, j) => println!("C {i} {j}"),
            _ => unreachable!(),
        }
    }
    for w in plan.y_wires() {
        println!("{w}");
    }
    for row in plan.parities() {
        for w in row.mask().iter().rev() {
            print!("{w:016x}");
        }
        for (j, v) in row.coefficients() {
            print!(" {j} {v}");
        }
        println!();
    }
    if let Some(file) = args.get(3) {
        use quantsim_core::core::pauli_response::ResponsePlan;
        let points: Vec<Vec<f64>> = std::fs::read_to_string(file)
            .unwrap()
            .lines()
            .map(|l| l.split_whitespace().map(|x| x.parse().unwrap()).collect())
            .collect();
        let mut gates = gates;
        gates.extend_from_slice(plan.undo());
        assert!(plan.parities().len() <= 8);
        for subset in 0..(1 << plan.parities().len()) {
            let mut mask = vec![0u64; n.div_ceil(64)];
            for (k, row) in plan.parities().iter().enumerate() {
                if subset >> k & 1 != 0 {
                    for (a, b) in mask.iter_mut().zip(row.mask()) {
                        *a ^= *b;
                    }
                }
            }
            let read: Vec<_> = (0..n)
                .filter(|i| mask[i / 64] >> (i % 64) & 1 != 0)
                .map(|i| {
                    (
                        i,
                        if plan.y_wires().contains(&i) {
                            Pauli::Y
                        } else {
                            Pauli::X
                        },
                    )
                })
                .collect();
            let r = ResponsePlan::new(n, params, &gates, &read).unwrap();
            for p in &points {
                let (v, g) = r.evaluate(p).unwrap();
                print!("{v}");
                for x in g {
                    print!(" {x}");
                }
                println!();
            }
        }
    }
}
