//! A Hermitian block stores one real per charge address. An address and its
//! conjugate supply the real and imaginary parts of one complex coefficient.
use super::{allocation, Join, Meter};
use num_complex::Complex64;

#[derive(Clone, Copy, Default)]
pub(super) struct Symmetry {
    carry: u32,
    fixed: [u32; 12],
}

impl Symmetry {
    pub(super) fn new(axes: &[usize], cuts: &[usize]) -> Option<Self> {
        let mut result = Self::default();
        for (pos, &axis) in axes.iter().enumerate() {
            if axis % 2 == 0 {
                continue;
            }
            let bit = 1u32.checked_shl((axes.len() - 1 - pos) as u32)?;
            if let Some(j) = cuts.iter().position(|&cut| cut == axis - 1) {
                result.fixed[j] |= bit;
            } else if pos > 0 && axes[pos - 1] == axis - 1 {
                result.carry |= bit;
            } else {
                return None;
            }
        }
        Some(result)
    }

    pub(super) fn at(self, word: u16) -> Conjugation {
        let mut bits = word;
        let mut flip = 0;
        while bits != 0 {
            flip ^= self.fixed[bits.trailing_zeros() as usize];
            bits &= bits - 1;
        }
        Conjugation {
            carry: self.carry,
            flip,
        }
    }
}

#[derive(Clone, Copy)]
pub(super) struct Conjugation {
    pub(super) carry: u32,
    pub(super) flip: u32,
}

impl Conjugation {
    #[inline]
    fn partner(self, i: u32) -> u32 {
        i ^ ((i >> 1) & self.carry) ^ self.flip
    }
}

pub(super) struct Packed {
    data: Vec<f64>,
    support: Vec<u64>,
    columns: u32,
    conjugation: Conjugation,
}

impl Packed {
    pub(super) fn bytes(entries: usize) -> u64 {
        allocation::<f64>(entries) + allocation::<u64>(entries.div_ceil(64))
    }

    pub(super) fn zeros(entries: usize, columns: u32, conjugation: Conjugation) -> Self {
        Self {
            data: vec![0.; entries],
            support: vec![0; entries.div_ceil(64)],
            columns,
            conjugation,
        }
    }

    #[inline]
    fn slots(&self, lower: u32, upper: u32) -> (usize, usize) {
        // For distinct rows both components are contiguous along the column
        // direction. Within one row the imaginary part occupies the partner.
        let low = self.columns - 1;
        let imaginary = if (lower ^ upper) > low {
            (upper & !low) | (lower & low)
        } else {
            upper
        };
        (lower as usize, imaginary as usize)
    }

    #[inline]
    pub(super) fn get(&self, i: u32) -> Option<Complex64> {
        let partner = self.conjugation.partner(i);
        let (re, im) = self.slots(i.min(partner), i.max(partner));
        if !self.support.is_empty() && (self.support[re / 64] >> (re % 64)) & 1 == 0 {
            return None;
        }
        let imag = match i.cmp(&partner) {
            std::cmp::Ordering::Less => self.data[im],
            std::cmp::Ordering::Equal => 0.,
            std::cmp::Ordering::Greater => -self.data[im],
        };
        Some(Complex64::new(self.data[re], imag))
    }

    pub(super) fn set(&mut self, i: u32, value: Complex64) {
        let partner = self.conjugation.partner(i);
        if i > partner {
            return;
        }
        let (re, im) = self.slots(i, partner);
        self.support[re / 64] |= 1 << (re % 64);
        self.data[re] = value.re;
        if i != partner {
            self.data[im] = value.im;
        }
    }
}

#[derive(Clone, Copy, Default)]
struct Site {
    index: u32,
    partner: u32,
}

#[derive(Clone, Copy, Default)]
struct Lane {
    site: Site,
    value: Complex64,
}

pub(super) fn scratch_bytes(m: usize, n: usize) -> u64 {
    allocation::<Lane>(m)
        + allocation::<Lane>(n)
        + allocation::<Site>(m)
        + allocation::<Site>(n)
        + 5 * allocation::<u64>(n.div_ceil(64))
}

struct ColumnClasses {
    sites: Vec<Site>,
    counts: [usize; 3],
    representatives: Vec<u64>,
    with_fixed: Vec<u64>,
}

// The three classes are the earlier member, a self-conjugate address, and
// the later member. Only a representative row needs all three columns.
fn class(i: u32, partner: u32) -> usize {
    match i.cmp(&partner) {
        std::cmp::Ordering::Less => 0,
        std::cmp::Ordering::Equal => 1,
        std::cmp::Ordering::Greater => 2,
    }
}

impl ColumnClasses {
    fn new(n: usize, conjugation: Conjugation) -> Self {
        let words = n.div_ceil(64);
        let mut classes = Self {
            sites: vec![Site::default(); n],
            counts: [0; 3],
            representatives: vec![0; words],
            with_fixed: vec![0; words],
        };
        for i in 0..n {
            let c = class(i as u32, conjugation.partner(i as u32));
            classes.counts[c] += 1;
            if c == 0 {
                classes.representatives[i / 64] |= 1 << (i % 64);
            }
            if c <= 1 {
                classes.with_fixed[i / 64] |= 1 << (i % 64);
            }
        }
        let [rep, fixed, _] = classes.counts;
        let mut cursor = [0, rep, rep + fixed];
        for index in 0..n as u32 {
            let partner = conjugation.partner(index);
            let c = class(index, partner);
            classes.sites[cursor[c]] = Site { index, partner };
            cursor[c] += 1;
        }
        classes
    }
}

fn row_mask(dst: &mut [u64], start: usize, n: usize, src: &[u64]) {
    if n < 64 {
        dst[start / 64] |= src[0] << (start % 64);
    } else {
        for (a, &b) in dst[start / 64..][..src.len()].iter_mut().zip(src) {
            *a |= b;
        }
    }
}

/// Charge-conserving contraction. For two self-conjugate output lanes the
/// shared pair contributes twice its real part; its partner needs no MAC.
pub(super) fn multiply(
    left: &Packed,
    right: &Packed,
    join: &Join,
    output: Symmetry,
    slice: u16,
    meter: &mut Meter,
) -> Option<Packed> {
    let m = join.left_rows.len();
    let n = join.right_cols.len();
    let k = join.left_inner.len();
    let cells = m.checked_mul(n)?;
    let words = n.div_ceil(64);
    meter.charge((250 + cells + cells.div_ceil(64) + 5 * words + 3 * (m + 2 * n) + k) as u64)?;
    let mut out = Packed::zeros(cells, n as u32, output.at(slice));
    let mut full = left.support.is_empty() && right.support.is_empty();
    let row_symmetry = join.rows.at(slice);
    let inner_symmetry = join.inner.at(slice);
    let mut rows = vec![Site::default(); m];
    let (mut representative_rows, mut fixed_rows) = (0, 0);
    for index in 0..m as u32 {
        let partner = row_symmetry.partner(index);
        if index < partner {
            rows[representative_rows] = Site { index, partner };
            representative_rows += 1;
        } else if index == partner {
            fixed_rows += 1;
            rows[m - fixed_rows] = Site { index, partner };
        }
    }
    let cols = ColumnClasses::new(n, join.cols.at(slice));
    let mut a = vec![Lane::default(); m];
    let mut b = vec![Lane::default(); n];
    let mut all = vec![0u64; words];
    let mut half = vec![0u64; words];
    let mut with_fixed = vec![0u64; words];
    for x in 0..k {
        let partner = inner_symmetry.partner(x as u32) as usize;
        // Debit visits before gathering. Count only supported products below.
        // A short budget must also cover the writes for any gathered lanes.
        if meter.remaining() < (2 * (representative_rows + fixed_rows)) as u64 {
            return None;
        }
        meter.charge((representative_rows + fixed_rows) as u64)?;
        let (mut nr, mut nf) = (0, 0);
        for &site in &rows[..representative_rows] {
            if let Some(value) = left.get(join.left_rows[site.index as usize] | join.left_inner[x])
            {
                a[nr] = Lane { site, value };
                nr += 1;
            }
        }
        for &site in rows[m - fixed_rows..].iter().rev() {
            if let Some(value) = left.get(join.left_rows[site.index as usize] | join.left_inner[x])
            {
                nf += 1;
                a[m - nf] = Lane { site, value };
            }
        }
        if nr + nf == 0 {
            continue;
        }
        let [rc, fc, _] = cols.counts;
        let used_cols = if nr == 0 { rc + fc } else { n };
        if meter.remaining() < (2 * used_cols + nr + nf + 10 + words) as u64 {
            return None;
        }
        meter.charge((used_cols + nr + nf + 10) as u64)?;
        if !full {
            meter.charge(words as u64)?;
            all.fill(if n < 64 { (1u64 << n) - 1 } else { u64::MAX });
        }
        let (mut count, mut rep, mut fixed) = (0, 0, 0);
        for (i, &site) in cols.sites[..used_cols].iter().enumerate() {
            let j = site.index as usize;
            if let Some(value) = right.get(join.right_inner[x] | join.right_cols[j]) {
                b[count] = Lane { site, value };
                count += 1;
                rep += usize::from(i < rc);
                fixed += usize::from((rc..rc + fc).contains(&i));
            } else if !full {
                all[j / 64] &= !(1 << (j % 64));
            }
        }
        meter.charge((count + if full { 0 } else { used_cols - count }) as u64)?;
        if nr == representative_rows
            && nf == fixed_rows
            && count == used_cols
            && (nf == 0 || fixed == 0 || x <= partner)
        {
            full = true;
        }
        if !full {
            meter.charge(((nr + nf + if nf == 0 { 0 } else { 2 }) * words) as u64)?;
            if nf != 0 {
                for j in 0..words {
                    half[j] = all[j] & cols.representatives[j];
                    with_fixed[j] = all[j] & cols.with_fixed[j];
                }
            }
        }
        let macs = nr as u64 * count as u64
            + nf as u64 * (rep + if x <= partner { fixed } else { 0 }) as u64;
        meter.charge(macs)?;
        for entry in &a[..nr] {
            let row = entry.site.index as usize * n;
            let imag = entry.site.partner as usize * n;
            if !full {
                row_mask(&mut out.support, row, n, &all);
            }
            let (lo, hi) = out.data.split_at_mut(imag);
            let (re, im) = (&mut lo[row..row + n], &mut hi[..n]);
            for other in &b[..count] {
                let j = other.site.index as usize;
                let product = entry.value * other.value;
                re[j] += product.re;
                im[j] += product.im;
            }
        }
        for entry in &a[m - nf..] {
            let row = entry.site.index as usize * n;
            if !full {
                row_mask(
                    &mut out.support,
                    row,
                    n,
                    if x <= partner { &with_fixed } else { &half },
                );
            }
            let values = &mut out.data[row..row + n];
            for other in &b[..rep] {
                let product = entry.value * other.value;
                values[other.site.index as usize] += product.re;
                values[other.site.partner as usize] += product.im;
            }
            if x < partner {
                for other in &b[rep..rep + fixed] {
                    values[other.site.index as usize] += 2. * (entry.value * other.value).re;
                }
            } else if x == partner {
                for other in &b[rep..rep + fixed] {
                    values[other.site.index as usize] += entry.value.re * other.value.re;
                }
            }
        }
    }
    if full {
        out.support = Vec::new();
    }
    Some(out)
}
