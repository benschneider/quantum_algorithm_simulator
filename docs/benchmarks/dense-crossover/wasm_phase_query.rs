//! WebAssembly adapter for the public 64-address phase query.
#[allow(dead_code)]
mod schedule_prefix;
use quantsim_core::BasisIndex;
thread_local! {
    static BYTES:std::cell::RefCell<Vec<u8>>=const{std::cell::RefCell::new(Vec::new())};
}
#[no_mangle]
pub fn query(n: u32, case: usize) -> usize {
    let c = schedule_prefix::phase_sequence(
        n,
        [
            "128",
            "tilted",
            "reroute",
            "third",
            "ring",
            "triple",
            "detach",
            "interleaved",
            "spectator",
            "zero",
            "one",
            "latejoin",
            "hub",
            "unequal",
            "real-forward",
            "real-chain",
            "real-tree",
            "real-shuffle",
            "real-mixed",
            "real-triple",
            "real-tail",
        ][case],
    );
    let end = (1usize << n) - 1;
    let addresses: Vec<_> = (0..64).map(|i| BasisIndex::from(i * end / 63)).collect();
    let b = c.amplitudes_prefix(c.steps.len(), &addresses).unwrap();
    assert_eq!(b.amplitudes().len(), 64);
    BYTES.with(|bytes| {
        let mut v = bytes.borrow_mut();
        v.clear();
        for z in b.amplitudes() {
            v.extend(z.re.to_le_bytes());
            v.extend(z.im.to_le_bytes());
        }
        v.as_ptr() as usize
    })
}
