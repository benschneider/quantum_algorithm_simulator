//! WebAssembly benchmark adapter for the same circuits used by the native runner.
#![allow(dead_code)]
include!("small_factors.rs");

thread_local! {
    static BYTES: std::cell::RefCell<Vec<u8>> = const { std::cell::RefCell::new(Vec::new()) };
}

#[no_mangle]
pub fn len() -> usize {
    BYTES.with(|bytes| bytes.borrow().len())
}

// The returned bytes remain valid until the next call to test_case.
#[no_mangle]
pub fn test_case(n: u32, seed: u32, depth: usize, family: usize) -> usize {
    let c = fixture(
        n,
        seed as u64,
        ["", "matrix", "coupled", "exchange", "phase"][family],
    );
    let s = c.run_grouped_prefix(depth).unwrap();
    BYTES.with(|bytes| {
        let mut out = bytes.borrow_mut();
        out.clear();
        for i in 0..1u128 << n {
            let z = s.amplitude(i).unwrap();
            out.extend(z.re.to_le_bytes());
            out.extend(z.im.to_le_bytes());
        }
        out.extend(format!("{:?}", s.sample_wide(256, 42)).bytes());
        out.as_ptr() as usize
    })
}
