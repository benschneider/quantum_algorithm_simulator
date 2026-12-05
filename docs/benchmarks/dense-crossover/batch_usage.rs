fn usage() -> libc::rusage {
    let mut info = std::mem::MaybeUninit::<libc::rusage>::uninit();
    // SAFETY: getrusage writes a valid rusage on successful return.
    unsafe {
        assert_eq!(libc::getrusage(libc::RUSAGE_SELF, info.as_mut_ptr()), 0);
        info.assume_init()
    }
}

fn cpu_time() -> f64 {
    let r = usage();
    let seconds = |time: libc::timeval| time.tv_sec as f64 + time.tv_usec as f64 * 1e-6;
    seconds(r.ru_utime) + seconds(r.ru_stime)
}

fn rss() -> f64 {
    usage().ru_maxrss as f64
        / if cfg!(target_os = "macos") {
            1048576.
        } else {
            1024.
        }
}
