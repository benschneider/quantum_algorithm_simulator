use quantsim_core::core::pauli_response::{Gate, Pauli, ResponsePlan};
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
    let points: Vec<Vec<f64>> = std::fs::read_to_string(&args[2])
        .unwrap()
        .lines()
        .map(|l| l.split_whitespace().map(|x| x.parse().unwrap()).collect())
        .collect();
    let build = if std::env::var_os("ENUMERATE").is_some() {
        ResponsePlan::enumerated
    } else {
        ResponsePlan::new
    };
    let start = Instant::now();
    let plan = build(n, points[0].len(), &gates, &read);
    let ns = start.elapsed().as_nanos();
    if let Err(e) = plan.as_ref() {
        assert!(e.starts_with("Pauli response") && e.ends_with("budget"));
        eprintln!("{e}");
    }
    let d = plan
        .as_ref()
        .map(|p| p.stats())
        .unwrap_or_else(|_| ResponsePlan::dimensions(n, points[0].len(), &gates, &read).unwrap());
    let paths = plan
        .as_ref()
        .map_or(-1, |p| p.paths().map_or(-2, |n| n as i64));
    let nodes = plan
        .as_ref()
        .ok()
        .and_then(|p| p.contraction_nodes())
        .unwrap_or(0);
    let mut rows = vec![];
    if let Ok(p) = plan {
        for point in &points {
            let t = Instant::now();
            let (v, g) = p.evaluate(point).unwrap();
            rows.push((t.elapsed().as_nanos(), v, g));
        }
    }
    println!("{}", start.elapsed().as_nanos());
    println!(
        "{} {} {} {} {} {} {nodes} {paths} {ns}",
        gates.len(),
        d.rotations,
        d.active,
        d.rank,
        d.free,
        usize::from(d.consistent)
    );
    for (ns, v, g) in rows {
        print!("{ns} {v}");
        for x in g {
            print!(" {x}");
        }
        println!();
    }
}
