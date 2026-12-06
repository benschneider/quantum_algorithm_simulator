//! Uniform output translations from the annihilator of the active flip span.
use super::{Bits, Frame, Gate, JointParityPlan, LinearParityPlan, OutputMap, Result};
use std::collections::BTreeSet;

// Wire rows contain output labels followed by generator labels. Eliminate
// high labels first. Rows with only output labels span all translations
// induced by a Z string commuting with every active generator.
fn translations(f: &Frame, n: usize) -> Vec<(usize, Bits)> {
    let mut piv = vec![None; f.anti.len() + 1];
    for &v in f.flips() {
        let mut v = v;
        while let Some(j) = v.high() {
            if let Some(p) = piv[j] {
                v.xor(p)
            } else {
                piv[j] = Some(v);
                break;
            }
        }
    }
    let mut free: Vec<(usize, Bits)> = vec![];
    for (i, v) in piv.into_iter().enumerate().take(n + 1).skip(1) {
        if let Some(mut v) = v {
            for &(j, p) in &free {
                if v.has(j + 1) {
                    v.xor(p)
                }
            }
            free.push((i - 1, v));
        }
    }
    free
}

impl LinearParityPlan {
    /// Factor out uniform random translations before compiling the
    /// remaining measured parities. Uses the diagonal latent method
    /// when applicable, otherwise a change of parity basis. The
    /// moment allowance covers computed nonconstant moments. Uniform
    /// bits have constant tables and cost no computed moments. The
    /// original frame and reduced requests must fit the input limits.
    /// Returns an error if the residual plan exceeds its budget.
    /// Existing design callers and automatic dispatch are unchanged.
    pub fn with_uniform(
        width: usize,
        params: usize,
        gates: &[Gate],
        parities: &[Vec<usize>],
        max_moments: usize,
    ) -> Result<Self> {
        let n = parities.len();
        let f = Frame::parities(width, params, gates, parities)?;
        let free = translations(&f, n);
        if free.is_empty() {
            let (ideal, map) = Self::residual(f, params, n, max_moments)?;
            return Ok(Self::assemble(ideal, map, width, parities));
        }
        drop(f);
        let mut keep = vec![];
        let mut rows = vec![];
        for (j, original) in parities.iter().enumerate() {
            if free.binary_search_by_key(&j, |(i, _)| *i).is_ok() {
                continue;
            }
            let mut row: BTreeSet<_> = original.iter().copied().collect();
            for &(i, v) in &free {
                if v.has(j + 1) {
                    for &w in &parities[i] {
                        if !row.insert(w) {
                            row.remove(&w);
                        }
                    }
                }
            }
            keep.push(j);
            rows.push(row.into_iter().collect());
        }
        let f = Frame::parities(width, params, gates, &rows)?;
        let (mut ideal, mut map) = Self::residual(f, params, rows.len(), max_moments)?;
        for m in std::iter::once(&mut map.offset).chain(map.basis.iter_mut().flatten()) {
            let mut v = vec![0; n.div_ceil(64)];
            for (i, &j) in keep.iter().enumerate() {
                v[j / 64] |= ((m[i / 64] >> (i % 64)) & 1) << (j % 64);
            }
            *m = v;
        }
        ideal.append_uniform(free.len());
        for (_, t) in free {
            let mut m = vec![0; n.div_ceil(64)];
            for j in t.ones() {
                m[(j - 1) / 64] |= 1 << ((j - 1) % 64);
            }
            map.basis.push(vec![m]);
        }
        Ok(Self::assemble(ideal, map, width, parities))
    }
    fn residual(
        f: Frame,
        params: usize,
        n: usize,
        budget: usize,
    ) -> Result<(JointParityPlan, OutputMap)> {
        let mut outputs = Bits::default();
        for j in 1..=n {
            outputs.set(j);
        }
        if f.flips().iter().all(|v| v.and(outputs).empty()) {
            return Ok(Self::diagonal(f, params, n, budget)?.expect("diagonal output masks"));
        }
        super::phase::compile(f, params, n, budget)
    }
    /// Number of independent uniform bits explicitly extracted. They
    /// appear as the final one-bit factors. Other tables may also be
    /// uniform for particular circuits or parameter values.
    pub fn uniform_bits(&self) -> usize {
        self.plan.ideal().uniform_bits()
    }
}
