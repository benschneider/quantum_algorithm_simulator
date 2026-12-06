//! Thin adapter around the same benchmark loop as the native worker.
use quantsim_core::core::pauli_response::{Gate, LinearParityPlan, Pauli};
use std::cell::RefCell;
use std::fmt::Write;

#[link(wasm_import_module = "env")]
extern "C" {
    fn now() -> f64;
}
struct Instant(f64);
impl Instant {
    fn now() -> Self {
        Self(unsafe { now() })
    }
    fn elapsed(&self) -> std::time::Duration {
        std::time::Duration::from_secs_f64((Self::now().0 - self.0) * 0.001)
    }
}

thread_local! {
    static INPUT: RefCell<Vec<u8>> = const {RefCell::new(Vec::new())};
    static OUTPUT: RefCell<String> = const {RefCell::new(String::new())};
}
fn emit(args: std::fmt::Arguments<'_>, nl: bool) {
    OUTPUT.with_borrow_mut(|s| {
        s.write_fmt(args).unwrap();
        if nl {
            s.push('\n')
        }
    });
}
macro_rules! print { ($($arg:tt)*) => {super::emit(format_args!($($arg)*),false)} }
macro_rules! println { () => {super::emit(format_args!(""),true)}; ($($arg:tt)*) => {super::emit(format_args!($($arg)*),true)} }
mod worker_cost;

#[no_mangle]
pub extern "C" fn input(n: usize) -> *mut u8 {
    INPUT.with_borrow_mut(|s| {
        s.resize(n, 0);
        s.as_mut_ptr()
    })
}
#[no_mangle]
pub extern "C" fn length() -> usize {
    OUTPUT.with_borrow(|s| s.len())
}
#[no_mangle]
pub extern "C" fn run(shots: usize, budget: usize) -> *const u8 {
    OUTPUT.with_borrow_mut(|s| s.clear());
    let (plan, p, rate, spec) = parse();
    worker_cost::run(&plan, &p, rate, shots, budget, &spec, 0);
    OUTPUT.with_borrow(|s| s.as_ptr())
}
fn parse() -> (LinearParityPlan, Vec<f64>, f64, String) {
    INPUT.with_borrow(|s| {
        let mut l = std::str::from_utf8(s).unwrap().lines();
        let spec = l.next().unwrap();
        let n = l.next().unwrap().parse().unwrap();
        let rate = l.next().unwrap().parse().unwrap();
        let p: Vec<f64> = l
            .next()
            .unwrap()
            .split_whitespace()
            .map(|v| v.parse().unwrap())
            .collect();
        let ng = l.next().unwrap().parse().unwrap();
        let gates = l
            .by_ref()
            .take(ng)
            .map(|line| {
                let mut t = line.split_whitespace();
                let op = t.next().unwrap();
                let a = t.next().unwrap().parse().unwrap();
                match op {
                    "C" => Gate::Cx(a, t.next().unwrap().parse().unwrap()),
                    "R" => Gate::Rotate {
                        slot: a,
                        scale: t.next().unwrap().parse().unwrap(),
                        string: t
                            .map(|x| {
                                (
                                    x[1..].parse().unwrap(),
                                    match &x[..1] {
                                        "Y" => Pauli::Y,
                                        "Z" => Pauli::Z,
                                        _ => panic!(),
                                    },
                                )
                            })
                            .collect(),
                    },
                    _ => panic!(),
                }
            })
            .collect::<Vec<_>>();
        let rows = l
            .map(|line| {
                line.split_whitespace()
                    .map(|q| q.parse().unwrap())
                    .collect()
            })
            .collect::<Vec<_>>();
        let plan = LinearParityPlan::with_uniform(n, p.len(), &gates, &rows, 4096).unwrap();
        (plan, p, rate, spec.to_owned())
    })
}
mod browser_call;
