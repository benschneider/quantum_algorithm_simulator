//! Diagnostic only. Track live allocations of at least 512 KiB.
//! No formatting or allocation inside the allocator callbacks.
mod bench {
    include!("group_growth.rs");
    pub fn execute() {
        main()
    }
}
use std::{
    alloc::{GlobalAlloc, Layout, System},
    sync::atomic::{AtomicUsize, Ordering::SeqCst},
};
const MIN: usize = 512 << 10;
const LIMIT: usize = 4096;
static COUNT: AtomicUsize = AtomicUsize::new(0);
static OLD: [AtomicUsize; LIMIT] = [const { AtomicUsize::new(0) }; LIMIT];
static NEW: [AtomicUsize; LIMIT] = [const { AtomicUsize::new(0) }; LIMIT];
static SAME: [AtomicUsize; LIMIT] = [const { AtomicUsize::new(0) }; LIMIT];
fn record(old: usize, new: usize, same: bool) {
    if old.max(new) < MIN {
        return;
    }
    let i = COUNT.fetch_add(1, SeqCst);
    if i < LIMIT {
        OLD[i].store(old, SeqCst);
        NEW[i].store(new, SeqCst);
        SAME[i].store(same as usize, SeqCst);
    }
}
static MODE: AtomicUsize = AtomicUsize::new(0);
static REFUSED: AtomicUsize = AtomicUsize::new(0);

struct Meter;
#[global_allocator]
static ALLOCATOR: Meter = Meter;
// SAFETY: Normal calls forward to System with their original layouts.
// Diagnostic growth uses the same alignment and copies the old bytes.
// Refusal leaves the old pointer and its contents valid.
unsafe impl GlobalAlloc for Meter {
    unsafe fn alloc(&self, l: Layout) -> *mut u8 {
        let p = System.alloc(l);
        if !p.is_null() {
            record(0, l.size(), false)
        }
        p
    }
    unsafe fn alloc_zeroed(&self, l: Layout) -> *mut u8 {
        let p = System.alloc_zeroed(l);
        if !p.is_null() {
            record(0, l.size(), false)
        }
        p
    }
    unsafe fn realloc(&self, p: *mut u8, l: Layout, n: usize) -> *mut u8 {
        if n >= 8 << 20 && n > l.size() {
            match MODE.load(SeqCst) {
                1 => {
                    let Ok(layout) = Layout::from_size_align(n, l.align()) else {
                        return std::ptr::null_mut();
                    };
                    let dst = self.alloc(layout);
                    if !dst.is_null() {
                        // SAFETY: the new allocation is disjoint and larger.
                        std::ptr::copy_nonoverlapping(p, dst, l.size());
                        self.dealloc(p, l);
                    }
                    return dst;
                }
                2 => {
                    REFUSED.fetch_add(1, SeqCst);
                    return std::ptr::null_mut();
                }
                _ => {}
            }
        }
        let q = System.realloc(p, l, n);
        if !q.is_null() {
            record(l.size(), n, p == q)
        }
        q
    }
    unsafe fn dealloc(&self, p: *mut u8, l: Layout) {
        record(l.size(), 0, false);
        System.dealloc(p, l)
    }
}
fn main() {
    let mode = match std::env::var("GROWTH").as_deref() {
        Ok("move") => 1,
        Ok("fail") => 2,
        Ok("normal") | Err(_) => 0,
        _ => panic!("invalid diagnostic"),
    };
    MODE.store(mode, SeqCst);
    bench::execute();
    println!("{}", REFUSED.load(SeqCst));
    let count = COUNT.load(SeqCst);
    assert!(count <= LIMIT);
    eprintln!("old,new,same_pointer,live_large");
    let mut live = 0;
    for i in 0..count {
        let old = OLD[i].load(SeqCst);
        let new = NEW[i].load(SeqCst);
        if old >= MIN {
            live -= old
        }
        if new >= MIN {
            live += new
        }
        eprintln!("{old},{new},{},{live}", SAME[i].load(SeqCst));
    }
}
