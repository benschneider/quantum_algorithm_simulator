//! Measure coordinate-hashed coefficients against the full-register custom gate kernel.
use nalgebra::{Complex, DVector};
use nalgebra_sparse::CsrMatrix;
use std::{hint::black_box, mem::size_of_val, time::Instant};

type C = Complex<f32>;

fn matrix(n: usize) -> CsrMatrix<C> {
    // Independently permuted rows/columns of phased unitary four-point Fourier blocks,
    // using the sparse_gate_load mix4 formula in the kernel's own index order.
    let mut inverse = 1usize;
    for _ in 0..6 {
        inverse = inverse.wrapping_mul(2usize.wrapping_sub(7usize.wrapping_mul(inverse)));
    }
    let mut cols = Vec::with_capacity(4 * n);
    let mut vals = Vec::with_capacity(4 * n);
    for row in 0..n {
        let r = (5 * row + 3) & (n - 1);
        let mut entries = std::array::from_fn::<_, 4, _>(|k| {
            let c = (r & !3) + k;
            let col = c.wrapping_sub(1).wrapping_mul(inverse) & (n - 1);
            let phase = ((r / 4) + (r % 4) * k) % 4;
            (
                col,
                [
                    C::new(0.5, 0.),
                    C::new(0., 0.5),
                    C::new(-0.5, 0.),
                    C::new(0., -0.5),
                ][phase],
            )
        });
        entries.sort_unstable_by_key(|x| x.0);
        for (col, val) in entries {
            cols.push(col);
            vals.push(val);
        }
    }
    CsrMatrix::try_from_csr_data(n, n, (0..=n).map(|i| 4 * i).collect(), cols, vals).unwrap()
}

fn bits(c: C) -> (u32, u32) {
    (c.re.to_bits(), c.im.to_bits())
}

struct Hash {
    rmask: usize,
    cmask: usize,
    cbits: usize,
    table: Vec<C>,
}
impl Hash {
    fn build(csr: &CsrMatrix<C>) -> Option<Self> {
        // Smallest matching low-bit projection, up to 256 complex entries.
        // Visit stored coordinates only; CSR supplies the exact support.
        for total in 0..=8 {
            for cbits in 0..=total {
                let rmask = (1 << (total - cbits)) - 1;
                let cmask = (1 << cbits) - 1;
                let mut table = vec![None; 1 << total];
                let valid = csr.row_iter().enumerate().all(|(r, row)| {
                    row.col_indices().iter().zip(row.values()).all(|(&c, &v)| {
                        let slot = &mut table[((r & rmask) << cbits) | (c & cmask)];
                        bits(*slot.get_or_insert(v)) == bits(v)
                    })
                });
                if valid {
                    return Some(Self {
                        rmask,
                        cmask,
                        cbits,
                        table: table.into_iter().map(Option::unwrap_or_default).collect(),
                    });
                }
            }
        }
        None
    }
    fn value(&self, r: usize, c: usize) -> C {
        self.table[((r & self.rmask) << self.cbits) | (c & self.cmask)]
    }
}

enum Operator {
    Production(CsrMatrix<C>),
    Rows(Vec<usize>, Vec<usize>, Vec<C>),
    Hashed(Vec<usize>, Vec<usize>, Hash),
}
impl Operator {
    fn from_csr(mode: &str, csr: CsrMatrix<C>) -> Self {
        match mode {
            "production" => Self::Production(csr),
            "rows" => {
                let (offset, col, values) = csr.disassemble();
                Self::Rows(offset, col, values)
            }
            "hash" => {
                let hash = Hash::build(&csr).expect("unrepresentable fixture");
                let (offset, col, _) = csr.disassemble();
                Self::Hashed(offset, col, hash)
            }
            _ => panic!("unknown mode: {mode}"),
        }
    }
    fn bytes(&self) -> usize {
        match self {
            Self::Production(csr) => {
                size_of_val(csr.row_offsets())
                    + size_of_val(csr.col_indices())
                    + size_of_val(csr.values())
            }
            Self::Rows(off, col, val) => {
                size_of_val(&off[..]) + size_of_val(&col[..]) + size_of_val(&val[..])
            }
            Self::Hashed(off, col, h) => {
                size_of_val(&off[..]) + size_of_val(&col[..]) + size_of_val(&h.table[..])
            }
        }
    }
    fn apply(&self, state: &DVector<C>) -> DVector<C> {
        fn apply_rows(
            state: &DVector<C>,
            off: &[usize],
            cols: &[usize],
            value: impl Fn(usize, usize, usize) -> C,
        ) -> DVector<C> {
            DVector::from_iterator(
                state.len(),
                off.windows(2).enumerate().map(|(row, limits)| {
                    let mut sum = C::default();
                    for (k, &col) in cols[limits[0]..limits[1]].iter().enumerate() {
                        sum += value(row, col, limits[0] + k) * state[col];
                    }
                    sum
                }),
            )
        }
        match self {
            Self::Production(op) => op * state,
            Self::Rows(off, col, val) => apply_rows(state, off, col, |_, _, i| val[i]),
            Self::Hashed(off, col, h) => apply_rows(state, off, col, |r, c, _| h.value(r, c)),
        }
    }
}

fn input(n: usize) -> DVector<C> {
    let mut word = 73u32;
    let mut sample = || {
        word ^= word << 13;
        word ^= word >> 17;
        word ^= word << 5;
        (word >> 9) as f32 * (1.0 / 4194304.0) - 1.0
    };
    let mut state = DVector::from_fn(n, |_, _| C::new(sample(), sample()));
    let norm = state.norm();
    state /= C::new(norm, 0.);
    state
}

fn main() {
    let args: Vec<_> = std::env::args().collect();
    let mode = args[1].as_str();
    let width: u32 = args[2].parse().unwrap();
    assert!((4..=20).contains(&width));
    let n = 1 << width;
    let reps: usize = args[3].parse().unwrap();
    let mut state = input(n);
    if mode == "check" {
        let prod = Operator::Production(matrix(n));
        let hashed = Operator::from_csr("hash", matrix(n));
        let rows = Operator::from_csr("rows", matrix(n));
        for _ in 0..reps {
            let next = prod.apply(&state);
            for alt in [&hashed, &rows] {
                for (a, b) in alt.apply(&state).iter().zip(next.iter()) {
                    assert_eq!(bits(*a), bits(*b));
                }
            }
            state = next;
        }
        let mut changed = matrix(n);
        // A single row phase preserves unitarity but violates the low-bit periodicity.
        for v in changed.row_mut(n - 1).values_mut() {
            *v = -*v;
        }
        assert!(Hash::build(&changed).is_none());
        println!("checked {} intermediate amplitudes per candidate", n * reps);
        return;
    }
    let start = Instant::now();
    let csr = matrix(n);
    let built = Instant::now();
    let op = Operator::from_csr(mode, csr);
    let prepared = Instant::now();
    for _ in 0..reps {
        state = op.apply(&state);
    }
    black_box(&state);
    let end = Instant::now();
    let ms = |a: Instant, b: Instant| (b - a).as_secs_f64() * 1000.;
    println!(
        "{:.6},{:.6},{:.6},{:.6},{}",
        ms(start, built),
        ms(built, prepared),
        ms(prepared, end),
        ms(start, end),
        op.bytes()
    );
}
