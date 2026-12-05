//! Check rejoin_capacity fixtures with the public grouped API in WebAssembly.
#[allow(dead_code)]
#[path = "tensor_order.rs"]
mod order;
#[allow(dead_code)]
#[path = "rejoin_capacity.rs"]
mod runner;
use std::io::Write;
thread_local! {
    static OUTPUT:std::cell::RefCell<Vec<u8>>=const{std::cell::RefCell::new(Vec::new())};
}

#[no_mangle]
pub fn len() -> usize {
    OUTPUT.with(|o| o.borrow().len())
}

// Return zero on expected budget denial, otherwise a pointer valid until
// the next run. Policy 0 is unrestricted, 1 tight, 2 one byte too short.
#[no_mangle]
pub fn run(n: u32, kind: usize, extra: usize, policy: u32) -> usize {
    let ordered = (4..8).contains(&kind);
    let rotated = kind == 8;
    let (c, inputs) = if ordered {
        let k = (kind - 4) as u32;
        (
            order::fixture(n, k),
            order::sizes(n, k).iter().map(|b| 1u64 << b).sum::<u64>(),
        )
    } else {
        (
            runner::fixture(
                n,
                if rotated {
                    "rotated"
                } else {
                    ["zero", "one", "plus", "three"][kind]
                },
                extra,
            ),
            2u64 << (n / 2),
        )
    };
    let limit = 16 * ((1u64 << n) + inputs);
    let budget = match policy {
        0 => None,
        1 => Some(limit),
        2 => Some(limit - 1),
        _ => unreachable!(),
    };
    let state = match c.run_grouped_prefix_with_budget(c.steps.len(), budget) {
        Ok(s) => s,
        Err(e) => {
            assert!(e.message.contains("grouped dense-buffer limit"));
            let first = c.steps.len() - extra;
            assert_eq!(
                e.step,
                if ordered {
                    first - 1
                } else if policy == 2 {
                    first - 2 - 3 * usize::from(kind == 3)
                } else {
                    first
                }
            );
            return 0;
        }
    };
    assert_eq!(
        state.largest_group_size(),
        n as usize - usize::from(!ordered) * (1 - extra % 2) * (1 + usize::from(kind == 3))
    );
    OUTPUT.with(|o| {
        let mut out = o.borrow_mut();
        out.clear();
        for i in 0..1u128 << n {
            let z = state.amplitude(i).unwrap();
            if ordered || rotated {
                assert!(z.re != 0. || z.im != 0.);
            }
            out.extend(z.re.to_le_bytes());
            out.extend(z.im.to_le_bytes());
        }
        writeln!(out, "{:?}", state.sample_wide(256, 42)).unwrap();
        out.as_ptr() as usize
    })
}
