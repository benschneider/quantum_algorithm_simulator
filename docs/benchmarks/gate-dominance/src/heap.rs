use std::{
    alloc::{GlobalAlloc, Layout, System},
    sync::atomic::{AtomicUsize, Ordering::Relaxed},
};

struct Meter;
static LIVE: AtomicUsize = AtomicUsize::new(0);
static PEAK: AtomicUsize = AtomicUsize::new(0);

#[global_allocator]
static ALLOCATOR: Meter = Meter;

fn add(bytes: usize) {
    let now = LIVE.fetch_add(bytes, Relaxed) + bytes;
    PEAK.fetch_max(now, Relaxed);
}

// SAFETY: Allocation operations forward their inputs to System unchanged.
// Atomics record requested live bytes without allocating.
unsafe impl GlobalAlloc for Meter {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        guard(layout.size());
        let ptr = unsafe { System.alloc(layout) };
        if !ptr.is_null() {
            add(layout.size());
        }
        ptr
    }

    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        guard(layout.size());
        let ptr = unsafe { System.alloc_zeroed(layout) };
        if !ptr.is_null() {
            add(layout.size());
        }
        ptr
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        LIVE.fetch_sub(layout.size(), Relaxed);
        unsafe { System.dealloc(ptr, layout) };
    }

    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, bytes: usize) -> *mut u8 {
        guard(bytes.saturating_sub(layout.size()));
        let result = unsafe { System.realloc(ptr, layout, bytes) };
        if !result.is_null() {
            if bytes >= layout.size() {
                add(bytes - layout.size());
            } else {
                LIVE.fetch_sub(layout.size() - bytes, Relaxed);
            }
        }
        result
    }
}

pub fn start() -> usize {
    let baseline = LIVE.load(Relaxed);
    PEAK.store(baseline, Relaxed);
    baseline
}

pub fn peak() -> usize {
    PEAK.load(Relaxed)
}

fn guard(extra: usize) {
    if LIVE.load(Relaxed).saturating_add(extra) > super::memory_budget() {
        unsafe { libc::_exit(86) }
    }
    if extra >= 1_048_576 {
        let mut info = std::mem::MaybeUninit::<libc::proc_taskinfo>::uninit();
        let size = std::mem::size_of::<libc::proc_taskinfo>() as i32;
        unsafe {
            if libc::proc_pidinfo(
                libc::getpid(),
                libc::PROC_PIDTASKINFO,
                0,
                info.as_mut_ptr().cast(),
                size,
            ) != size
            {
                libc::_exit(88);
            }
            if info.assume_init().pti_resident_size + extra as u64 + 1_048_576
                > super::memory_budget() as u64
            {
                libc::_exit(87);
            }
        }
    }
}
