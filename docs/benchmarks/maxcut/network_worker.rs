#[cfg(profile)]
mod allocations;
mod neighborhoods;
use quantsim_core::core::parity_network::{Gate, ParityPlan, ParityWorkspace};
use std::time::Instant;

fn main() {
    let args: Vec<_> = std::env::args().collect();
    let input = std::fs::read_to_string(&args[1]).unwrap();
    let bindings = std::fs::read_to_string(&args[2]).unwrap();
    let points: Vec<Vec<f64>> = bindings
        .lines()
        .map(|l| l.split_whitespace().map(|x| x.parse().unwrap()).collect())
        .collect();
    let visit_limit = std::env::var("PARITY_VISITS")
        .ok()
        .map(|s| s.parse::<usize>().unwrap());
    let p = points[0].len() / 2;
    let start = Instant::now();
    let native = args.get(3).is_some();
    let groups = if native {
        neighborhoods::extract(&input, p)
    } else {
        input
            .lines()
            .map(|line| {
                let mut words = line.split_whitespace().map(|x| x.parse::<usize>().unwrap());
                (words.next().unwrap(), words.collect())
            })
            .collect()
    };
    if args.get(3).is_some_and(|s| s == "keys") {
        for (count, key) in groups {
            print!("{count}");
            for v in key {
                print!(" {v}");
            }
            println!();
        }
        return;
    }
    let detail = args.get(3).is_some_and(|v| v == "detail");
    let survey = detail || args.get(3).is_some_and(|v| v == "survey");
    let classes = args.get(3).is_some_and(|s| s == "classes");
    let refined = classes || survey || args.get(3).is_some_and(|v| v == "refine");
    let (groups, back) = if refined {
        neighborhoods::refine(groups)
    } else {
        (groups, vec![])
    };
    if classes {
        for j in back {
            print!("{j} ");
        }
        println!();
        for (count, key) in groups {
            print!("{count}");
            for v in key {
                print!(" {v}");
            }
            println!();
        }
        return;
    }
    #[cfg(profile)]
    allocations::record("extract");
    let extract_ns = start.elapsed().as_nanos();
    let build = |(count, key): (usize, Vec<usize>)| {
        let mut t = key.into_iter();
        let n = t.next().unwrap();
        let root = t.next().unwrap();
        let mut gates = vec![];
        for i in 0..p {
            for _ in 0..t.next().unwrap() {
                gates.push(Gate::Phase {
                    wires: vec![t.next().unwrap(), t.next().unwrap()],
                    slot: 2 * i,
                    scale: 1.,
                });
            }
            for _ in 0..t.next().unwrap() {
                gates.push(Gate::Mix {
                    wire: t.next().unwrap(),
                    slot: 2 * i + 1,
                    scale: 1.,
                });
            }
        }
        assert!(t.next().is_none());
        let plan = if let Some(budget) = visit_limit {
            ParityPlan::with_work_limit(n, 2 * p, &gates, &[root, root + 1], budget)
        } else {
            ParityPlan::new(n, 2 * p, &gates, &[root, root + 1])
        };
        if survey {
            if detail && std::env::var_os("PARITY_PROFILE").is_some() {
                print!("{} ", plan.as_ref().map_or(0, |p| p.input_visits()));
            }
            if detail {
                print!("{} ", plan.as_ref().map_or(0, |p| p.assignments()));
            }
            match plan {
                Ok(plan) => println!("{count} {n} {} {}", plan.max_scope(), plan.arena_bytes()),
                Err(e) => {
                    assert_eq!(e, "parity network exceeds contraction budget");
                    println!("{count} {n} -1 0");
                }
            }
            None
        } else {
            Some((count, plan.unwrap()))
        }
    };
    #[cfg(batch)]
    let config = std::env::var("PARITY_BATCH").ok().map(|s| {
        let (workers, mib) = s.split_once(',').unwrap();
        (
            workers.parse::<usize>().unwrap(),
            mib.parse::<usize>().unwrap() << 20,
        )
    });
    #[cfg(batch)]
    let plans: Vec<_> = if !survey && config.is_some_and(|(n, _)| n > 1) {
        use rayon::prelude::*;
        assert_eq!(rayon::current_num_threads(), config.unwrap().0);
        groups.into_par_iter().map(|g| build(g).unwrap()).collect()
    } else {
        groups.into_iter().filter_map(build).collect()
    };
    #[cfg(not(batch))]
    let plans: Vec<_> = groups.into_iter().filter_map(build).collect();
    if survey {
        return;
    }
    #[cfg(profile)]
    allocations::record("compile");
    let plan_ns = start.elapsed().as_nanos();
    let scope = plans.iter().map(|(_, v)| v.max_scope()).max().unwrap();
    let bytes = plans.iter().map(|(_, v)| v.arena_bytes()).max().unwrap();
    let mut rows = vec![vec![plan_ns as f64, scope as f64, bytes as f64]];
    if native {
        rows[0].push(extract_ns as f64);
    }
    if refined {
        rows[0].push(plans.len() as f64);
    }
    let shared = match std::env::var("PARITY_BUFFERS").as_deref() {
        Err(std::env::VarError::NotPresent) | Ok("shared") => true,
        Ok("fresh") => false,
        _ => panic!("unknown buffer mode"),
    };
    #[cfg(batch)]
    let mut batch = None;
    #[cfg(batch)]
    let shared = shared && config.is_none();
    let mut workspace = None;
    let mut gradient = vec![0.; 2 * p];
    for (i, point) in points.iter().enumerate() {
        let mut total = vec![0.; 1 + 2 * p];
        let mut local = vec![];
        let begin = Instant::now();
        if shared && workspace.is_none() {
            workspace = Some(ParityWorkspace::for_plans(plans.iter().map(|(_, v)| v)));
        }
        #[cfg(profile)]
        allocations::record("buffers");
        #[cfg(batch)]
        let mut results = if let Some((workers, budget)) = config {
            let batch = batch.get_or_insert_with(|| {
                quantsim_core::core::parity_network::ParityBatch::new(
                    plans.iter().map(|(_, p)| p),
                    workers,
                    budget,
                )
                .unwrap()
            });
            if i == 0 {
                rows[0].extend([batch.arena_bytes() as f64, batch.lanes() as f64]);
            }
            Some(batch.evaluate(point).unwrap())
        } else {
            None
        };
        #[cfg(not(batch))]
        let mut results: Option<std::iter::Empty<(f64, &[f64])>> = None;
        for (count, plan) in &plans {
            let fresh;
            let (z, d): (f64, &[f64]) = if let Some(ref mut r) = results {
                r.next().unwrap()
            } else if let Some(ws) = &mut workspace {
                #[cfg(profile)]
                let calls = allocations::requests();

                let value = plan.evaluate_into(point, ws, &mut gradient).unwrap();
                #[cfg(profile)]
                assert_eq!(allocations::requests(), calls);

                (value, &gradient)
            } else {
                fresh = plan.evaluate(point).unwrap();
                (fresh.0, &fresh.1)
            };
            let mut v = vec![(1. - z) * 0.5];
            v.extend(d.iter().map(|g| -0.5 * g));
            for (sum, x) in total.iter_mut().zip(&v) {
                *sum += *count as f64 * x;
            }
            if i == 0 {
                local.push(v);
            }
        }
        #[cfg(profile)]
        allocations::record("evaluate");
        total.insert(0, begin.elapsed().as_nanos() as f64);
        rows.push(total);
        if refined && i == 0 {
            rows.extend(back.iter().map(|&i| local[i].clone()));
        } else {
            rows.extend(local);
        }
    }
    println!("{}", start.elapsed().as_nanos());
    for r in rows {
        for x in r {
            print!("{x} ");
        }
        println!();
    }
}
