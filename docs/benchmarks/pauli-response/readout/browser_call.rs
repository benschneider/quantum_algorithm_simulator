//! Prepare the layout without creating a sampler or probing any option.
use super::{LinearParityPlan, RefCell};
struct Case {
    plan: LinearParityPlan,
    p: Vec<f64>,
    rate: f64,
    weights: Vec<f64>,
    choice: usize,
    payload: usize,
}
thread_local! { static CASE: RefCell<Option<Case>> = const {RefCell::new(None)}; }
#[no_mangle]
pub extern "C" fn prepare() {
    let (plan, p, rate, spec) = super::parse();
    let weights: Vec<f64> = spec
        .split(',')
        .skip(1)
        .map(|s| s.parse().unwrap())
        .collect();
    assert_eq!(weights.len(), 11);
    assert_eq!(weights[10], 1.25);
    CASE.set(Some(Case {
        plan,
        p,
        rate,
        weights,
        choice: usize::MAX,
        payload: 0,
    }));
}
#[no_mangle]
pub extern "C" fn sample(shots: usize, bytes: usize, adjusted: usize) -> u64 {
    CASE.with_borrow_mut(|state| {
        let case = state.as_mut().unwrap();
        let s = case.plan.sampler(&case.p, case.rate, 37640).unwrap();
        let scale = if adjusted == 0 { 1. } else { case.weights[10] };
        let (choice, c) = super::worker_cost::choose(
            s.lookup_costs(bytes, 1 << 26).unwrap(),
            shots,
            &case.weights,
            scale,
        );
        let mut s = s.with_sampling_lookup(bytes, c.convolution_work, c.group_bits);
        case.payload = s.lookup_bytes();
        assert_eq!(case.payload, c.payload_bytes);
        case.choice = choice;
        let mut buf = vec![0; s.words()];
        let mut digest = 0u64;
        for _ in 0..shots {
            s.draw(&mut buf).unwrap();
            for &x in &buf {
                digest = digest.rotate_left(7) ^ x;
            }
        }
        digest
    })
}
#[no_mangle]
pub extern "C" fn choice() -> usize {
    CASE.with_borrow(|s| s.as_ref().unwrap().choice)
}
#[no_mangle]
pub extern "C" fn payload() -> usize {
    CASE.with_borrow(|s| s.as_ref().unwrap().payload)
}
