//! Diagnostic requested heap bytes. All operations delegate to the system allocator.
use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::{AtomicUsize as A, Ordering::Relaxed};
static LIVE: A = A::new(0);
static PEAK: A = A::new(0);
static REQUESTS: A = A::new(0);
static BYTES: A = A::new(0);
static LARGE: A = A::new(0);

struct Meter;
#[global_allocator]
static ALLOCATOR: Meter = Meter;
fn change(old: usize, new: usize) {
    if new > 0 {
        REQUESTS.fetch_add(1, Relaxed);
        BYTES.fetch_add(new, Relaxed);
        if new >= 1 << 20 {
            LARGE.fetch_add(1, Relaxed);
        }
    }
    if new > old {
        let d = new - old;
        PEAK.fetch_max(LIVE.fetch_add(d, Relaxed) + d, Relaxed);
    } else {
        LIVE.fetch_sub(old - new, Relaxed);
    }
}
// SAFETY: Calls and layouts are forwarded unchanged. Counters update after
// successful allocations only. No allocation occurs inside the counters.
unsafe impl GlobalAlloc for Meter {
    unsafe fn alloc(&self, l: Layout) -> *mut u8 {
        let p = unsafe { System.alloc(l) };
        if !p.is_null() {
            change(0, l.size());
        }
        p
    }
    unsafe fn alloc_zeroed(&self, l: Layout) -> *mut u8 {
        let p = unsafe { System.alloc_zeroed(l) };
        if !p.is_null() {
            change(0, l.size());
        }
        p
    }
    unsafe fn dealloc(&self, p: *mut u8, l: Layout) {
        unsafe {
            System.dealloc(p, l);
        }
        change(l.size(), 0);
    }
    unsafe fn realloc(&self, p: *mut u8, l: Layout, n: usize) -> *mut u8 {
        let p = unsafe { System.realloc(p, l, n) };
        if !p.is_null() {
            change(l.size(), n);
        }
        p
    }
}

pub fn record(stage: &str) {
    let live = LIVE.load(Relaxed);
    let peak = PEAK.swap(live, Relaxed);
    let requests = REQUESTS.swap(0, Relaxed);
    let bytes = BYTES.swap(0, Relaxed);
    let large = LARGE.swap(0, Relaxed);
    let mut info = std::mem::MaybeUninit::uninit();
    // SAFETY: getrusage initializes info on success.
    let raw = unsafe {
        assert_eq!(libc::getrusage(libc::RUSAGE_SELF, info.as_mut_ptr()), 0);
        info.assume_init().ru_maxrss
    };
    let rss = raw as usize * if cfg!(target_os = "macos") { 1 } else { 1024 };
    eprintln!("{stage},{live},{peak},{requests},{bytes},{large},{rss}");
}

pub fn requests() -> usize {
    REQUESTS.load(Relaxed)
}
