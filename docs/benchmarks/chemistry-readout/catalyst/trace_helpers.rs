use quantsim_core::{core::pauli_sector::PauliSectorState, BasisIndex as B};
use std::io::Write;
pub fn peak() -> f64 {
    let mut r = std::mem::MaybeUninit::<libc::rusage>::uninit();
    // getrusage writes a full initialized record on success.
    let rss = unsafe {
        assert_eq!(libc::getrusage(libc::RUSAGE_SELF, r.as_mut_ptr()), 0);
        r.assume_init().ru_maxrss
    };
    rss as f64
        / if cfg!(target_os = "macos") {
            1048576.
        } else {
            1024.
        }
}
pub fn word(out: &mut impl Write, x: u64) {
    out.write_all(&x.to_le_bytes()).unwrap();
}
pub fn trace(out: &mut impl Write, state: &PauliSectorState) {
    let s = state.sector();
    word(out, s.rank() as u64);
    let origin = s.lift(&B::default()).unwrap();
    word(out, u64::try_from(&origin).unwrap());
    for i in 0..s.rank() {
        word(
            out,
            u64::try_from(s.lift(&B::from(1usize << i)).unwrap() ^ &origin).unwrap(),
        );
    }
    for a in state.amplitudes() {
        word(out, a.re.to_bits());
        word(out, a.im.to_bits());
    }
}
